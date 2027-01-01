"""Check Conductors_WireCover: a covered conductor over a fire, against a separate solution of its heat conduction.

Reads conductors/conductor_cover.dat and conductors/conductor_temperature.dat. At the node with the hottest cover it takes the
logged fire irradiance of every step (none in the first: the lines see the fire of the step before), and solves the metal and the cover again:
explicit in time, with 2.5 times the rings, and the IEEE Std 738-2023 losses written out here. No code is shared with
FLARE. Standard library only.
"""
import argparse
import math
import sys

D, COVER, K, RHO_C, MCP = 0.0185, 4.2e-3, 0.29, 2.116e6, 173.6
ALPHA = EPS = 0.9
CURRENT, R25, R75 = 200.0, 5.348e-4, 6.426e-4
T_DAMAGE = 460.0
DT = 0.5


def loss(t, t_air, v):
    """Convection (wind across the wire) and radiation of a bare cylinder of diameter D [W/m]."""
    film = 0.5 * (t + t_air)
    mu = 1.458e-6 * (film + 273.0) ** 1.5 / (film + 383.4)
    rho = 1.293 / (1.0 + 0.00367 * film)
    k = 2.424e-2 + 7.477e-5 * film - 4.407e-9 * film**2
    re = D * rho * v / mu
    forced = max(1.01 + 1.35 * re**0.52, 0.754 * re**0.6) * k * (t - t_air)
    natural = math.copysign(3.645 * math.sqrt(rho) * D**0.75 * abs(t - t_air) ** 1.25, t - t_air)
    convection = forced if abs(forced) >= abs(natural) else natural
    return convection + 17.8 * D * EPS * (((t + 273.0) / 100.0) ** 4 - ((t_air + 273.0) / 100.0) ** 4)


def joule(t):
    return CURRENT**2 * (R25 + (R75 - R25) * (t - 25.0) / 50.0)


def solve(e_fire, t_air, v, times, n=50):
    """(metal, fire-facing surface, mean surface) at `times` under e_fire, a [(end of the step, W/m^2)], from the steady state without it."""
    r0, r1 = 0.5 * D - COVER, 0.5 * D
    dr = COVER / n
    mid = [r0 + (i + 0.5) * dr for i in range(n)]
    cap = [RHO_C * 2.0 * math.pi * m * dr for m in mid]
    g = [2.0 * math.pi * K * (r0 + 0.25 * dr) / (0.5 * dr)]
    g += [2.0 * math.pi * K * (r0 + i * dr) / dr for i in range(1, n)]
    g_out = 2.0 * math.pi * K * (r1 - 0.25 * dr) / (0.5 * dr)

    def surface(t_last, absorbed):
        lo, hi = t_last - 200.0, t_last + 2000.0
        for _ in range(40):
            m = 0.5 * (lo + hi)
            if absorbed - loss(m, t_air, v) - g_out * (m - t_last) > 0.0:
                lo = m
            else:
                hi = m
        return 0.5 * (lo + hi)

    # the steady start: fixed-point on the metal's temperature
    metal = t_air
    for _ in range(200):
        q = joule(metal)
        lo, hi = t_air - 1.0, t_air + 500.0
        for _ in range(60):
            m = 0.5 * (lo + hi)
            lo, hi = (m, hi) if loss(m, t_air, v) < q else (lo, m)
        metal = lo + q * math.log(r1 / r0) / (2.0 * math.pi * K)
    start = [metal - q * math.log(m / r0) / (2.0 * math.pi * K) for m in mid]
    both = [list(start), list(start)]
    out = []
    t = 0.0
    dt = 0.4 * dr**2 * RHO_C / K / 2.0
    for end, e in e_fire:
        absorbed = [ALPHA * D * e, math.pi * ALPHA * D * e]
        steps = max(1, math.ceil((end - t) / dt - 1e-9))
        h = (end - t) / steps
        for _ in range(steps):
            new_metal = metal + h / MCP * (joule(metal) - g[0] * (metal - both[0][0]))
            for s in (0, 1):
                u = both[s]
                top = surface(u[-1], absorbed[s])
                flux = [g[0] * (metal - u[0])] + [g[i] * (u[i - 1] - u[i]) for i in range(1, n)] + [g_out * (u[-1] - top)]
                both[s] = [u[i] + h / cap[i] * (flux[i] - flux[i + 1]) for i in range(n)]
            metal = new_metal
        t = end
        if end in times:
            out.append((metal, surface(both[1][-1], absorbed[1]), surface(both[0][-1], absorbed[0])))
    return out


def rows(path, line):
    with open(path) as f:
        return [r.split() for r in f if not r.startswith("#") and r.split()[1] == line]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dir", default="conductors")
    a = p.parse_args()
    fails = []

    def check(name, ok, text):
        print(("PASS " if ok else "FAIL ") + name + ": " + text)
        if not ok:
            fails.append(name)

    cover = rows(a.dir + "/conductor_cover.dat", "S1")
    temp = rows(a.dir + "/conductor_temperature.dat", "S1")
    bare = rows(a.dir + "/conductor_temperature.dat", "B1")
    check("rows", len(cover) == len(temp) == len(bare) == 120 and not rows(a.dir + "/conductor_cover.dat", "B1"),
          f"{len(cover)} cover rows for the covered line, none for the bare one")
    node = cover[-1][4]
    at = [r for r in cover if r[4] == node]
    e = float(at[-1][7])
    check("fire", len(at) == 120 and float(cover[0][7]) == 0.0 and all(abs(float(r[7]) - e) < 0.02 * e for r in at if float(r[0]) > DT)
          and 25e3 < e < 80e3,
          f"{e / 1e3:.1f} kW/m^2 at node {node}, none in the first step, then steady, within the range of the cone calorimeter tests")
    t_air, v = float(temp[-1][6]), float(temp[-1][7])
    pick = [r for r in at if float(r[0]) in (5.0, 10.0, 20.0, 40.0, 60.0)]
    ref = solve([(float(r[0]), float(r[7])) for r in at], t_air, v, [float(r[0]) for r in pick])
    for r, (metal, facing, around) in zip(pick, ref):
        d = (float(r[3]) - facing, float(r[6]) - metal, float(r[5]) - around)
        check(f"t={r[0]}", abs(d[0]) < 3.0 and abs(d[1]) < 1.0 and abs(d[2]) < 2.0,
              f"facing surface {float(r[3]):.1f} C ({facing:.1f}), metal {float(r[6]):.1f} C ({metal:.1f}), "
              f"mean surface {float(r[5]):.1f} C ({around:.1f})")
    check("picked", len(pick) == 5, f"{len(pick)} times compared")
    first = next(float(r[0]) for r in cover if float(r[3]) >= T_DAMAGE)
    n = [int(r[8]) for r in cover]
    check("damage", float(cover[-1][10]) == first and n == sorted(n) and 0 < n[-1] < int(cover[-1][9])
          and all((k > 0) == (float(r[0]) >= first) for k, r in zip(n, cover)),
          f"first at {first} s, {n[-1]} of {cover[-1][9]} nodes at the end, none before")
    half = next(int(r[8]) for r in cover if float(r[0]) == 40.0)
    check("more damage after the restart's checkpoint at 40 s", 0 < half < n[-1], f"{half} nodes at 40 s, {n[-1]} at 60 s")
    check("metal", float(temp[-1][4]) < float(bare[-1][4]) and float(at[-1][6]) < 0.5 * T_DAMAGE,
          f"the covered metal is at {float(temp[-1][4]):.0f} C, the bare wire at {float(bare[-1][4]):.0f} C")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
