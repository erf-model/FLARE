#!/usr/bin/env python3
"""Check a Conductors_SteelPole run against an independent calculation.

From the deck's numbers alone (no code shared with ERF) the script recomputes:

1. the sections of the pole's members: the shaft's ten segments at their mid-height diameter, the peak at the top
   diameter and the round cross-arm (conductors/frame_<tower>_members.dat);
2. at t = 0, before the pole has moved: the wind's drag on the shaft, the peak and the cross-arm, 1/2 rho Cd w L
   |U_n| U_n with U_n the wind normal to the member, the base shear, the overturning moment about the base and
   the vertical load on the one foundation, which is the pole's weight less the line's vertical pull;
3. at t = 0, the base segment's utilisation: sqrt((M c / I + N / A)^2 + 3 tau_v^2) / F_a, with the thin-walled 12-sided section of
   ASCE/SEI 48-19 Appendix B and F_a of its eqs (5.2-8) and (5.2-9);
4. over the run's last 40 s, when the pole has settled: the same foundation loads under the wind and the line's
   pull (means), and the base segment's utilisation with its steel's yield strength and modulus at its
   temperature (EN 1993-1-2 Table 3.1), which must have passed 400 C;
5. the capacity record: one footing_overturning component against conductors.pole.allowable_overturning, over
   it from the first step, and one member component per member, each with capacity Fy A at its last temperature;
   the base segment's demand is its utilisation times Fy A.

With --release it checks a short run with conductors.tower_failure = release instead: one row in
tower_failures.dat and one in breaks.dat, both by the footing_overturning component, and the console line of the
exceedance with the moment and its capacity in N m.

Pure Python (no numpy). Exit status 0 when every check passes.
"""
import argparse
import csv
import math
import sys

G = 9.81   # ERF's gravity
RHO_STEEL = 7850.0
E20 = 2.0e11
KY = [(20, 1), (100, 1), (200, 1), (300, 1), (400, 1), (500, .78), (600, .47), (700, .23), (800, .11), (900, .06),
      (1000, .04), (1100, .02), (1200, 0)]
KE = [(20, 1), (100, 1), (200, .9), (300, .8), (400, .7), (500, .6), (600, .31), (700, .13), (800, .09), (900, .0675),
      (1000, .045), (1100, .0225), (1200, 0)]


def table(tab, th):
    if th <= tab[0][0]:
        return tab[0][1]
    for (a, fa), (b, fb) in zip(tab, tab[1:]):
        if th <= b:
            return fa + (fb - fa) * (th - a) / (b - a)
    return 0.0


def polygon(Do, t, n, br):
    """Area, second moment, extreme fibre and flat width of a thin regular polygon on its mid-line (Appendix B)."""
    D = Do - t
    tn = math.tan(math.pi / n)
    A = n * tn * D * t
    I = n * tn * D ** 3 * t * (1.0 / 8.0 + tn * tn / 24.0)
    return A, I, 0.5 * Do / math.cos(math.pi / n), tn * (Do - 2.0 * t - 2.0 * br)


def fa_12(w, t, fy, e):
    """ASCE/SEI 48-19 eqs (5.2-8) and (5.2-9), a 12-sided tube."""
    lam = w / t * math.sqrt(fy / e)
    if lam <= 1.41:
        return fy
    assert lam <= 2.20, "the section is beyond eq (5.2-9)"
    return 1.45 * fy * (1.0 - 0.220 * lam)


def check_release(a):
    """The pole over its allowable overturning moment lets go of its line, and the console gives the moment in N m."""
    bad = []
    comp = a.tower + "_footing_overturning"
    fails = [l.split() for l in open(a.dir + "/conductors/tower_failures.dat")][1:]
    if len(fails) != 1 or fails[0][1] != a.tower or fails[0][2] != comp or int(fails[0][3]) != 1:
        bad.append("tower_failures.dat needs one row: %s on %s with 1 release; it holds %s" % (a.tower, comp, fails))
    breaks = [l.split() for l in open(a.dir + "/conductors/breaks.dat")][1:]
    if len(breaks) != 1 or breaks[0][3] != comp:
        bad.append("breaks.dat needs one release, by %s; it holds %s" % (comp, breaks))
    lines = [l for l in open(a.dir + "/" + a.log) if "CAPACITY EXCEEDED" in l and comp in l]
    if len(lines) != 1 or " N m > capacity %g N m " % a.allowable not in lines[0]:
        bad.append("the console must give the overturning moment and its capacity in N m once: %s" % lines)
    if lines and "heated strength" in lines[0]:
        bad.append("a foundation's exceedance is not a heated conductor's")
    for b in bad:
        print("FAIL: " + b)
    if not bad:
        print("the pole lets go of its line at t = %s s, its overturning moment over %g N m" % (fails[0][0], a.allowable))
    return 1 if bad else 0


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--dir", default=".")
    p.add_argument("--tower", default="S1_t1")
    p.add_argument("--base", type=float, default=0.9)
    p.add_argument("--top", type=float, default=0.4)
    p.add_argument("--wall", type=float, default=0.010)
    p.add_argument("--sides", type=int, default=12)
    p.add_argument("--bend-radius", type=float, default=0.02)
    p.add_argument("--arm-height", type=float, default=30.0)
    p.add_argument("--arm-length", type=float, default=6.0)
    p.add_argument("--arm-tube", type=float, nargs=2, default=[0.25, 0.008])
    p.add_argument("--peak", type=float, default=2.0)
    p.add_argument("--segments", type=int, default=10)
    p.add_argument("--fy", type=float, default=4.48e8)
    p.add_argument("--allowable", type=float, default=1.2e5)
    p.add_argument("--wind", type=float, nargs=2, default=[15.0, 20.0], help="along the line and across it (m/s)")
    p.add_argument("--rho", type=float, default=1.17)
    p.add_argument("--settled", type=float, default=40.0, help="s at the run's end to average over")
    p.add_argument("--release", action="store_true",
                   help="check a short run with conductors.tower_failure = release instead: the pole lets go of its line")
    p.add_argument("--log", default="run.log", help="the run's console output (with --release)")
    a = p.parse_args()
    if a.release:
        return check_release(a)
    bad = []

    def close(got, want, rel, what, floor=0.0):
        if not abs(got - want) <= rel * abs(want) + floor:
            bad.append("%s: the run gives %.9g, the calculation %.9g" % (what, got, want))

    # 1. the sections
    n, H = a.segments, a.arm_height
    dz = H / n
    Do = [a.base + (a.top - a.base) * (i + 0.5) / n for i in range(n)]
    rows = [l.split() for l in open("%s/conductors/frame_%s_members.dat" % (a.dir, a.tower)) if not l.startswith("#")]
    npeak = max(1, int(math.ceil(a.peak / dz - 1e-9)))
    if len(rows) != n + npeak + 4:
        bad.append("%d members in the design file, expected %d" % (len(rows), n + npeak + 4))
    for i, r in enumerate(rows):
        want = (Do[i], a.wall, a.sides, a.bend_radius) if i < n else \
               (a.top, a.wall, a.sides, a.bend_radius) if i < n + npeak else (a.arm_tube[0], a.arm_tube[1], 0, 0.0)
        got = (float(r[3]), float(r[4]), int(r[5]), float(r[6]))
        # the diameter at the member's upper end, where a shaft segment is narrower than at its mid-height
        top_want = a.base + (a.top - a.base) * (i + 1.0) / n if i < n else want[0]
        if len(r) < 8 or abs(float(r[7]) - top_want) > 1e-9:
            bad.append("member %s: its upper end's diameter is %s, expected %.9g" % (r[0], r[7:8], top_want))
        if r[1] != "pole" or any(abs(g - w) > 1e-9 for g, w in zip(got, want)) or abs(float(r[2]) - a.fy) > 1.0:
            bad.append("member %s is %s, expected a pole member %s" % (r[0], r[1:], want))

    # the pole's weight: the shaft, the peak, and the round cross-arm from tip to tip
    mass = sum(RHO_STEEL * polygon(d, a.wall, a.sides, 0.0)[0] * dz for d in Do)
    mass += RHO_STEEL * polygon(a.top, a.wall, a.sides, 0.0)[0] * a.peak
    mass += RHO_STEEL * math.pi * (a.arm_tube[0] - a.arm_tube[1]) * a.arm_tube[1] * a.arm_length

    # 2. the wind's drag (tower axes: x along the line, y along the cross-arm, which this case's axes are)
    ux, uy = a.wind
    U = math.hypot(ux, uy)
    q = 0.5 * a.rho
    Fx = Fy = Mx = My = 0.0     # the moment about the base centre of horizontal forces at height z: (-z Fy, z Fx)
    shaft = [(Do[i], dz, (i + 0.5) * dz) for i in range(n)]
    dp = a.peak / npeak
    shaft += [(a.top, dp, H + (k + 0.5) * dp) for k in range(npeak)]
    first = None                  # the drag on the first segment, at its mid-height
    for (w, L, z) in shaft:       # a 12-sided shaft: shape factor 1.0 (RUS Bulletin 1724E-204), the wind normal to it
        fx, fy = q * w * L * U * ux, q * w * L * U * uy
        if first is None:
            first = (fx, fy)
        Fx += fx
        Fy += fy
        Mx -= z * fy
        My += z * fx
    # the cross-arm along y, outside the shaft: only the wind's x component is normal to it
    arm = q * a.arm_tube[0] * (a.arm_length - a.top) * abs(ux) * ux
    Fx += arm
    My += H * arm

    log = [l.split() for l in open(a.dir + "/conductors/towers.dat")]
    col = {name: i for i, name in enumerate(log[0])}
    data = [[float(v) for v in r] for r in log[1:]]

    def get(r, name):
        return r[col["%s_%s" % (a.tower, name)]]

    def foundation(r):
        """The shear, overturning moment and vertical load under the drag above and the row's line pull at the cross-arm's centre."""
        lx, ly, lz = get(r, "line_Fx"), get(r, "line_Fy"), get(r, "line_Fz")
        return (math.hypot(Fx + lx, Fy + ly), math.hypot(Mx - H * ly, My + H * lx), mass * G - lz)

    def base_shear(r):
        """The shear in the base segment: the base shear less the half of the first segment's drag that the lever
        rule puts on the base joint itself."""
        return math.hypot(Fx - 0.5 * first[0] + get(r, "line_Fx"), Fy - 0.5 * first[1] + get(r, "line_Fy"))

    r0 = data[0]
    close(get(r0, "drag_Fx"), Fx, 1e-6, "drag along the line at t = 0")
    close(get(r0, "drag_Fy"), Fy, 1e-6, "drag across the line at t = 0")
    S0, M0, V0 = foundation(r0)
    close(get(r0, "shear"), S0, 1e-6, "base shear at t = 0")
    close(get(r0, "overturning"), M0, 1e-6, "overturning moment at t = 0")
    close(get(r0, "vertical"), V0, 1e-6, "vertical load at t = 0")
    close(get(r0, "max_compression"), V0, 1e-6, "the one foundation's compression at t = 0")
    if get(r0, "max_uplift") != 0.0:
        bad.append("a pole under its weight has no uplift")
    if V0 < 0.9 * mass * G or V0 > 1.2 * mass * G:
        bad.append("the vertical load %.6g N is not about the pole's weight %.6g N" % (V0, mass * G))

    # 3. the base segment's utilisation at t = 0: the moment and the compression at the base on the first segment's section
    A, I, c, w = polygon(Do[0], a.wall, a.sides, a.bend_radius)

    # the largest flexural shear stress per unit shear, Q / (2 t I), Q the first moment of half the wall
    beta, Dm = math.tan(math.pi / a.sides), Do[0] - a.wall
    shear = (a.wall * Dm * Dm * (2.0 + beta * beta) / 4.0) / (2.0 * a.wall * I)

    def base_utilisation(M, N, S, theta):
        # the compression fibre with the flexural shear, which the code adds at every point it checks (the shear
        # and the moment reach it as magnitudes): 0.04 % of the ratio here
        fy, e = table(KY, theta) * a.fy, table(KE, theta) * E20
        return math.hypot(M * c / I + N / A, math.sqrt(3.0) * S * shear) / fa_12(w, a.wall, fy, e), fy
    u0, _ = base_utilisation(M0, V0, base_shear(r0), 20.0)
    if int(get(r0, "member")) != 1:
        bad.append("the governing member at t = 0 is %d, not the base segment" % int(get(r0, "member")))
    close(get(r0, "utilisation"), u0, 1e-6, "the base segment's utilisation at t = 0")

    # 4. settled: the means over the run's end
    tend = data[-1][0]
    late = [r for r in data if r[0] > tend - a.settled]
    mean = lambda name: sum(get(r, name) for r in late) / len(late)
    f = [foundation(r) for r in late]
    S1, M1, V1 = (sum(v[k] for v in f) / len(f) for k in range(3))
    close(mean("shear"), S1, 0.01, "settled base shear")
    close(mean("overturning"), M1, 0.01, "settled overturning moment")
    close(mean("vertical"), V1, 0.002, "settled vertical load")
    temps = [l.split() for l in open("%s/conductors/tower_%s_member_temperature.dat" % (a.dir, a.tower)) if not l.startswith("#")]
    theta = {round(float(r[0]), 6): [float(v) for v in r[1:]] for r in temps}
    # a row holds the pole at the start of its step, with the steel's temperature from the step before
    th1 = theta[round(late[-1][0], 6)][0]
    u1 = sum(base_utilisation(get(r, "overturning"), get(r, "vertical"), base_shear(r), theta[round(r[0], 6)][0])[0] for r in late) / len(late)
    if all(int(get(r, "member")) == 1 for r in late):
        # the frame is rebuilt as its steel softens, which sets the pole swaying a little each time: the means agree
        close(mean("utilisation"), u1, 0.01, "the heated base segment's utilisation over the run's end")
    else:
        bad.append("the governing member at the run's end is not the base segment throughout")
    if th1 < 400.0:
        bad.append("the base segment reached %.1f C only: under 400 C its yield strength has not fallen, so the heated check tests nothing" % th1)

    # 5. the capacity record
    cap = list(csv.DictReader(open(a.dir + "/conductors/capacities.csv")))
    over = [r for r in cap if r["kind"] == "footing_overturning"]
    members = [r for r in cap if r["kind"] == "member"]
    if len(over) != 1 or over[0]["component"] != a.tower + "_footing_overturning":
        bad.append("capacities.csv needs one footing_overturning component of the tower")
    else:
        close(float(over[0]["capacity"]), a.allowable, 1e-9, "the overturning capacity")
        if over[0]["exceeded"] != "1":
            bad.append("the overturning moment %.6g N m is over its allowable %.6g N m, but capacities.csv does not say so" % (M1, a.allowable))
        if float(over[0]["first_demand"]) <= a.allowable or float(over[0]["first_time"]) > 2.0:
            bad.append("the first exceedance must be in the first step, over the allowable")
        if float(over[0]["peak_demand"]) < max(get(r, "overturning") for r in data[1:]) * (1.0 - 1e-9):
            bad.append("the peak overturning demand is under the largest in towers.dat")
    if len(members) != len(rows):
        bad.append("capacities.csv holds %d member components, expected %d" % (len(members), len(rows)))
    else:
        # at the last check the steel is at the member log's last temperatures
        final = [float(v) for v in temps[-1][1:]]
        for i, m in enumerate(members):
            if i < len(shaft):
                area = polygon(shaft[i][0], a.wall, a.sides, 0.0)[0]
            else:
                area = math.pi * (a.arm_tube[0] - a.arm_tube[1]) * a.arm_tube[1]
            close(float(m["capacity"]), table(KY, final[i]) * a.fy * area, 1e-6, "member %d's capacity Fy A at %.1f C" % (i + 1, final[i]))
        # a pole member's demand is its utilisation times Fy A: the base segment's under the last overturning moment
        # (the footing's last demand) and the settled vertical load. The member's forces are the elastic and damping
        # forces of the swaying frame and the footing's the reactions with the inertia, so the two agree to a few per cent
        if len(over) == 1:
            ub, fyb = base_utilisation(float(over[0]["demand"]), V1, base_shear(data[-1]), final[0])
            close(float(members[0]["demand"]), ub * fyb * A, 0.03, "the base segment's last demand, utilisation times Fy A")
    print("pole %.1f kg; t = 0: shear %.1f N, overturning %.1f N m, vertical %.1f N, utilisation %.5f" % (mass, S0, M0, V0, u0))
    print("settled: shear %.1f N, overturning %.1f N m; base segment at %.1f C, utilisation %.5f (run %.5f)"
          % (S1, M1, th1, u1, mean("utilisation")))
    for b in bad:
        print("FAIL: " + b)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
