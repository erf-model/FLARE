#!/usr/bin/env python3
"""Check the ratings along a route (line_ratings) against an independent calculation.

It reads the deck, the route file and the two logs, and shares no code with FLARE. For every row it recomputes:

1. the points of the span: equal steps in x and y no longer than point_spacing, on the parabola of sag
   w L^2 / (8 H) between the two attachments;
2. the weather there: with --u and --v (value at z = 0 and slope) the wind, and T = theta - g z / c_p for
   theta = 300 K and 1000 hPa at the ground;
3. with --fire-dx, the irradiance of the prescribed disc's fire cells (point sources) from the second step on;
4. the rating: the lowest point's sqrt((losses - gains) / R(T_max)), with IEEE Std 738-2023's terms written out here,
   and the point that sets it, with the fire's radiation and without; and per line the lowest span.

With --ridge H the ground is the ridge H (1 - cos(2 pi x / Lx)) / 2, and the flow over it is not known in closed form: the
points' heights and the air's temperature are checked, and the rating against the row's own wind (--logged-wind).

Pure Python (no numpy). Exit status 0 when every check passes.
"""
import argparse
import math
import sys

G, CP = 9.81, 1004.5


def deck(path):
    keys = {}
    for line in open(path):
        line = line.split("#")[0]
        if "=" in line:
            k, v = line.split("=", 1)
            keys[k.strip()] = v.split()
    return keys


def route(path):
    lines = []
    for row in open(path):
        f = row.split("#")[0].replace(",", " ").split()
        if not f:
            continue
        if not lines or lines[-1][0] != f[0]:
            lines.append((f[0], []))
        lines[-1][1].append((f[1], float(f[2]), float(f[3]), float(f[4])))
    return lines


def convection(D, V, phi, T, Ta, elev):
    """IEEE 738-2023 eqs 6 to 10 with the air of eqs 13, 15 and 17 and K_angle of eq 19 (T > Ta here)."""
    tf = 0.5 * (T + Ta)
    mu = 1.458e-6 * (tf + 273.0) ** 1.5 / (tf + 383.4)
    rho = (1.293 - 1.525e-4 * elev + 6.379e-9 * elev ** 2) / (1.0 + 0.00367 * tf)
    k = 2.424e-2 + 7.477e-5 * tf - 4.407e-9 * tf ** 2
    ka = 1.194 - math.cos(phi) + 0.194 * math.cos(2 * phi) + 0.368 * math.sin(2 * phi)
    re = D * rho * V / mu
    forced = ka * k * (T - Ta) * max(1.01 + 1.35 * re ** 0.52, 0.754 * re ** 0.6)
    return max(forced, 3.645 * math.sqrt(rho) * D ** 0.75 * (T - Ta) ** 1.25)


def rating(w, Ta, V, phi, E, elev, sun):
    T = w["tmax"]
    R = w["R"][0] + (w["R"][1] - w["R"][0]) * (T - w["RT"][0]) / (w["RT"][1] - w["RT"][0])
    rad = 17.8 * w["D"] * w["eps"] * (((T + 273.0) / 100.0) ** 4 - ((Ta + 273.0) / 100.0) ** 4)
    q = convection(w["D"], V, phi, T, Ta, elev) + rad - w["alpha"] * w["D"] * (sun + E)
    return math.sqrt(q / R) if q > 0.0 else 0.0


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--deck", required=True)
    p.add_argument("--dir", default="line_ratings")
    p.add_argument("--dt", type=float, required=True)
    p.add_argument("--rows", type=int, required=True, help="the output steps the run must have written")
    p.add_argument("--every", type=int, default=1, help="output_int")
    p.add_argument("--u", type=float, nargs=2, default=[0.0, 0.0])
    p.add_argument("--v", type=float, nargs=2, default=[0.0, 0.0])
    p.add_argument("--fire-dx", type=float, default=0.0, help="the fire's cells [m]")
    p.add_argument("--fire-lags", type=int, default=1, help="1: the first step sees no fire yet")
    p.add_argument("--ridge", type=float, default=0.0, help="the ridge's height [m]")
    p.add_argument("--logged-wind", action="store_true")
    a = p.parse_args()
    d = deck(a.deck)

    def num(key, default=None):
        return float(d[key][0]) if key in d else default
    Lx, Ly = float(d["geometry.prob_hi"][0]), float(d["geometry.prob_hi"][1])
    elev, sun = num("line_ratings.elevation", 0.0), num("line_ratings.solar_flux", 0.0)
    spacing = num("line_ratings.point_spacing")
    wires = {}
    for name in {k.split(".")[1] for k in d if k.startswith("line_ratings.") and k.count(".") == 2}:
        k = "line_ratings." + name + "."
        wires[name] = {"D": num(k + "diameter"), "m": num(k + "mass_per_length"), "H": num(k + "horizontal_tension"),
                       "alpha": num(k + "absorptivity"), "eps": num(k + "emissivity"), "tmax": num(k + "max_operating_temperature"),
                       "R": [float(x) for x in d[k + "resistance"]], "RT": [float(x) for x in d[k + "resistance_temperatures"]]}

    dx = Lx / float(d["amr.n_cell"][0])

    def ground(x):
        """The ridge as the mesh holds it: linear between its nodes."""
        i = math.floor(x / dx)
        h = [0.5 * a.ridge * (1.0 - math.cos(2.0 * math.pi * k * dx / Lx)) for k in (i, i + 1)]
        return h[0] + (x / dx - i) * (h[1] - h[0])

    cells = []
    if a.fire_dx:
        cx, cy = (float(x) for x in d["erf.fire.prescribed_heat.center"])
        rad, flux = num("erf.fire.prescribed_heat.radius"), num("erf.fire.prescribed_heat.flux")
        for j in range(int(round(Ly / a.fire_dx))):
            for i in range(int(round(Lx / a.fire_dx))):
                x, y = (i + 0.5) * a.fire_dx, (j + 0.5) * a.fire_dx
                if (x - cx) ** 2 + (y - cy) ** 2 <= rad ** 2:
                    cells.append((x, y, flux * a.fire_dx ** 2))
        chi, cutoff, zs = num("line_ratings.radiative_fraction"), num("line_ratings.cutoff_radius"), num("line_ratings.source_height")

    def irradiance(x, t):
        s = 0.0
        for (cx, cy, Q) in cells:
            r = [x[0] - cx, x[1] - cy, x[2] - zs]
            r[0] -= Lx * round(r[0] / Lx)
            r[1] -= Ly * round(r[1] / Ly)
            r2 = sum(c * c for c in r)
            if r2 > cutoff ** 2:
                continue
            cross = (t[1] * r[2] - t[2] * r[1], t[2] * r[0] - t[0] * r[2], t[0] * r[1] - t[1] * r[0])
            s += Q * math.sqrt(sum(c * c for c in cross) / r2) / (4.0 * math.pi * max(r2, a.fire_dx ** 2 / math.pi))
        return chi * s

    # every span's points: (line, span, wire, [(number along the line, position, unit axis)])
    spans = []
    for name, sup in route(d["line_ratings.route_file"][0]):
        first = 0
        for k in range(len(sup) - 1):
            w = wires[sup[k][0]]
            (x0, y0, h0), (x1, y1, h1) = sup[k][1:], sup[k + 1][1:]
            L = math.hypot(x1 - x0, y1 - y0)
            n = max(2, math.ceil(L / spacing - 1e-9))
            sag = w["m"] * G * L * L / (8.0 * w["H"])
            pts = []
            for m in range(n + 1):
                f = m / n
                pts.append([x0 + f * (x1 - x0), y0 + f * (y1 - y0),
                            (1 - f) * (ground(x0) + h0) + f * (ground(x1) + h1) - 4.0 * sag * f * (1 - f)])
            out = []
            for m in range(n + 1):
                b, c = pts[max(m - 1, 0)], pts[min(m + 1, n)]
                t = [c[i] - b[i] for i in range(3)]
                tl = math.sqrt(sum(v * v for v in t))
                out.append((first + m, pts[m], [v / tl for v in t]))
            spans.append((name, k, w, out))
            first += n
    bad, worst = [], {"rating": 0.0, "T": 0.0, "wind": 0.0, "angle": 0.0, "E": 0.0, "z": 0.0}
    log = [r.split() for r in open(a.dir + "/line_rating.dat") if not r.startswith("#")]
    lim = [r.split() for r in open(a.dir + "/line_limit.dat") if not r.startswith("#")]
    names = list(dict.fromkeys(s[0] for s in spans))
    if len(log) != a.rows * len(spans) or len(lim) != a.rows * len(names):
        print("FAIL: %d rating rows and %d limit rows for %d output steps" % (len(log), len(lim), a.rows))
        return 1

    def close(what, value, expected, tol):
        worst[what] = max(worst[what], abs(float(value) - expected))
        if not abs(float(value) - expected) <= tol:
            bad.append("%s: %s, the calculation gives %.9g" % (what, value, expected))
    # ERF reads a node's height 1e-3 m past the node (ERF_ProbCommon.H), on a slope of up to pi H / Lx
    z_tol = 1e-3 * math.pi * a.ridge / Lx + 1e-6
    lowered = 0
    for s in range(a.rows):
        t = s * a.every * a.dt
        results = {n: [] for n in names}
        for i, (name, k, w, pts) in enumerate(spans):
            q = log[s * len(spans) + i]
            if abs(float(q[0]) - t) > 1e-9 or q[1] != name or int(q[2]) != k or float(q[3]) != w["tmax"]:
                bad.append("row %s: expected time %g, line %s, span %d, limit %g" % (" ".join(q[:4]), t, name, k, w["tmax"]))
                continue
            at, at0 = int(q[5]), int(q[11])
            if a.logged_wind:
                n, x, ax = pts[at - pts[0][0]]
                Ta = 300.0 - G * x[2] / CP - 273.15
                close("T", q[6], Ta, 0.15)
                close("rating", q[4], rating(w, float(q[6]), float(q[7]), math.radians(float(q[8])), 0.0, elev, sun), 1e-3)
                results[name].append((float(q[4]), k, at, float(q[10]), x))
                continue
            I, I0, W = [], [], []
            for n, x, ax in pts:
                u = (a.u[0] + a.u[1] * x[2], a.v[0] + a.v[1] * x[2], 0.0)
                V = math.hypot(u[0], u[1])
                phi = math.acos(min(1.0, abs(sum(u[c] * ax[c] for c in range(3))) / V)) if V > 0.0 else 0.5 * math.pi
                Ta = 300.0 - G * x[2] / CP - 273.15
                E = irradiance(x, ax) if cells and not (s * a.every == 0 and a.fire_lags) else 0.0
                I.append(rating(w, Ta, V, phi, E, elev, sun))
                I0.append(rating(w, Ta, V, phi, 0.0, elev, sun))
                W.append((Ta, V, math.degrees(phi), E))
            j, j0 = at - pts[0][0], at0 - pts[0][0]
            if not (0 <= j < len(pts) and 0 <= j0 < len(pts)):
                bad.append("line %s, span %d: point %d or %d is not on it" % (name, k, at, at0))
                continue
            close("rating", q[4], min(I), 5e-3)
            close("rating", q[10], min(I0), 5e-3)
            # two points tie on a symmetric span: the logged one must be one of the lowest
            if I[j] - min(I) > 1e-3 or I0[j0] - min(I0) > 1e-3:
                bad.append("line %s, span %d: point %d or %d is not the lowest" % (name, k, at, at0))
            close("T", q[6], W[j][0], 1e-4)
            close("wind", q[7], W[j][1], 1e-6)
            if W[j][1] > 1e-6:   # in still air the angle is that of the round-off
                close("angle", q[8], W[j][2], 1e-4)
            close("E", q[9], W[j][3], 1e-6 * max(1.0, W[j][3]))
            lowered += float(q[4]) < 0.9 * float(q[10])
            results[name].append((float(q[4]), k, at, float(q[10]), pts[j][1]))
        for i, name in enumerate(names):
            q, r = lim[s * len(names) + i], results[name]
            if not r:
                continue
            lowest, lowest0 = min(r, key=lambda v: v[0]), min(r, key=lambda v: v[3])
            if [q[1], float(q[2]), int(q[3]), int(q[4]), float(q[8]), int(q[9])] != [name, *lowest[:3], lowest0[3], lowest0[1]]:
                bad.append("limit row %s: the lowest span is %s" % (" ".join(q), lowest))
            for c, v in zip((5, 6), lowest[4]):
                close("z", q[c], v, 1e-6)
            close("z", q[7], lowest[4][2], z_tol)
    if bool(cells) != bool(lowered):
        bad.append("%d rows lie more than 10 %% below the rating without the fire's radiation" % lowered)
    print("%d rows of %d spans; largest differences: %s" % (len(log), len(spans), ", ".join("%s %.1e" % kv for kv in worst.items())))
    for b in bad[:20]:
        print("FAIL:", b)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
