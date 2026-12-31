#!/usr/bin/env python3
"""Check a Conductors_WoodPole run against an independent calculation.

From the deck's numbers alone (no code shared with ERF) the script recomputes:

1. the sections of the pole's members: the shaft's segments at their mid-height diameter with the diameter at
   their upper end, the peak at the top diameter and the timber cross-arm (conductors/frame_<tower>_members.dat);
2. every member's fire irradiance, the three-point Gauss mean of the point-source sum over the fire's cells, and
   from it every member's char depth at every logged time: char_rate times the time the irradiance has been at
   least char_onset_flux (conductors/tower_<tower>_member_char.dat). At least one member must char and at least
   one must not;
3. the summary log (conductors/wood_char.dat): the largest char depth and its member, the longest exposure,
   the largest irradiance, the least fraction left of a member's narrowest dimension, and the number of times
   the frame was rebuilt, which follows from the stiffness rule |1 - (x_now / x_frame)^4| > tolerance;
4. at t = 0, before the pole has moved: the wind's drag on the round shaft and on the flat timber cross-arm
   (coefficient 0.004 / 0.00256 on its depth), the base shear, the overturning moment and the vertical load on
   the one foundation;
5. the governing utilisation of the shaft, (M / S + N / A) / F_b over the two ends of every segment with S and
   A of the solid round section left there: at t = 0 on the whole section, and over the run's last 40 s on the
   section less the char depth and the zero-strength layer, which is still building up; the vertical load stays
   the pole's weight less the line's pull, since a charred member keeps its mass;
6. the capacity record: one footing_overturning component, not exceeded, and one member component per member
   with capacity F_b times the area left at mid-height; the governing member's demand is its utilisation times
   that.

Pure Python (no numpy). Exit status 0 when every check passes.
"""
import argparse
import csv
import os
import math
import sys

G = 9.81            # ERF's gravity
FLAT = 0.004 / 0.00256   # flat-surface over round-surface wind pressure, RUS Bulletin 1724E-200
NOTIONAL = 1.23     # a rectangle's notional char depth over the one-dimensional one (Koenig 2005)
FLOOR_CHECK, FLOOR_FRAME = 0.01, 0.25


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--dir", default=".")
    p.add_argument("--tower", default="S1_t1")
    p.add_argument("--base", type=float, default=0.371094)
    p.add_argument("--top", type=float, default=0.218186)
    p.add_argument("--arm-height", type=float, default=14.478)
    p.add_argument("--arm-length", type=float, default=3.0)
    p.add_argument("--arm-timber", type=float, nargs=2, default=[0.092, 0.238], help="width along the line, vertical depth")
    p.add_argument("--peak", type=float, default=0.5)
    p.add_argument("--segments", type=int, default=10)
    p.add_argument("--fb", type=float, default=5.5158e7)
    p.add_argument("--arm-fb", type=float, default=5.1021e7)
    p.add_argument("--density", type=float, default=800.9)
    p.add_argument("--allowable", type=float, default=2.0e5)
    p.add_argument("--char-rate", type=float, default=1.5, help="mm/min")
    p.add_argument("--onset", type=float, default=23000.0, help="W/m^2")
    p.add_argument("--layer", type=float, default=0.007, help="the zero-strength layer (m)")
    p.add_argument("--layer-time", type=float, default=600.0, help="the exposure over which it builds up (s)")
    p.add_argument("--tol", type=float, default=0.02, help="conductors.thermal.tower_reduction_tolerance")
    p.add_argument("--min-rebuilds", type=int, default=5)
    p.add_argument("--steel-tower", default="", help="a steel frame tower of the same run that the fire must heat (Conductors_WoodSteelPoles)")
    p.add_argument("--modulus", type=float, default=1.3238e10, help="wood_modulus (Pa)")
    p.add_argument("--dt", type=float, default=2.0)
    p.add_argument("--fire-lags", type=int, default=1, help="1: the first step sees no fire yet")
    p.add_argument("--fire-dx", type=float, default=10.0)
    p.add_argument("--extent", type=float, nargs=2, default=[1500.0, 1000.0])
    p.add_argument("--flux", type=float, default=1.6e5)
    p.add_argument("--radius", type=float, default=20.0)
    p.add_argument("--centre", type=float, nargs=2, default=[755.0, 510.0])
    p.add_argument("--chi", type=float, default=0.3)
    p.add_argument("--cutoff", type=float, default=300.0)
    p.add_argument("--source-height", type=float, default=2.0)
    p.add_argument("--position", type=float, nargs=3, default=[750.0, 500.0, 0.0], help="the pole's base")
    p.add_argument("--wind", type=float, nargs=2, default=[15.0, 20.0], help="along the line and across it (m/s)")
    p.add_argument("--rho", type=float, default=1.17)
    p.add_argument("--settled", type=float, default=40.0, help="s at the run's end to average over")
    a = p.parse_args()
    bad = []

    def close(got, want, rel, what, floor=0.0):
        if not abs(got - want) <= rel * abs(want) + floor:
            bad.append("%s: the run gives %.9g, the calculation %.9g" % (what, got, want))

    # 1. the members: (kind, mid-height diameter or width, upper-end diameter or depth, joint a, joint b), frame axes
    n, H = a.segments, a.arm_height
    dz = H / n
    dia = lambda z: a.base + (a.top - a.base) * min(z, H) / H
    npeak = max(1, int(math.ceil(a.peak / dz - 1e-9))) if a.peak > 0.0 else 0
    members = []
    for i in range(n):
        members.append(("round", dia((i + 0.5) * dz), dia((i + 1.0) * dz), (0.0, 0.0, i * dz), (0.0, 0.0, (i + 1) * dz)))
    for k in range(npeak):
        members.append(("round", a.top, 0.0, (0.0, 0.0, H + a.peak * k / npeak), (0.0, 0.0, H + a.peak * (k + 1) / npeak)))
    bw, bd = a.arm_timber
    half, inner = 0.5 * a.arm_length, 0.5 * a.top
    for side in (-1.0, 1.0):
        ym = side * 0.5 * (inner + half)
        members.append(("timber", bw, bd, (0.0, 0.0, H), (0.0, ym, H)))
        members.append(("timber", bw, bd, (0.0, ym, H), (0.0, side * half, H)))
    nm = len(members)
    rows = [l.split() for l in open("%s/conductors/frame_%s_members.dat" % (a.dir, a.tower)) if not l.startswith("#")]
    if len(rows) != nm:
        bad.append("%d members in the design file, expected %d" % (len(rows), nm))
    for r, m in zip(rows, members):
        # a member that does not taper (the peak) is written with its one diameter at both ends
        want = (m[1], m[2] if m[2] > 0.0 else m[1], 0.0, 0.0) if m[0] == "round" else (0.0, 0.0, m[1], m[2])
        got = tuple(float(v) for v in r[3:7])
        fb = a.fb if m[0] == "round" else a.arm_fb
        if r[1] != "wood" or abs(float(r[2]) - fb) > 1e-6 * fb or any(abs(g - w) > 1e-6 for g, w in zip(got, want)):
            bad.append("member %s is %s, expected a wood member %s" % (r[0], r[1:], want))

    # 2. the irradiance and the char depths
    cells = []
    for j in range(int(round(a.extent[1] / a.fire_dx))):
        for i in range(int(round(a.extent[0] / a.fire_dx))):
            x, y = (i + 0.5) * a.fire_dx, (j + 0.5) * a.fire_dx
            if (x - a.centre[0]) ** 2 + (y - a.centre[1]) ** 2 <= a.radius ** 2:
                cells.append((x, y, a.flux * a.fire_dx ** 2))
    rmin2 = a.fire_dx ** 2 / math.pi

    def irradiance(pt, t):
        s = 0.0
        for (x, y, Q) in cells:
            r = (pt[0] - x, pt[1] - y, pt[2] - a.source_height)
            r2 = sum(v * v for v in r)
            if r2 > a.cutoff ** 2:
                continue
            c = (t[1] * r[2] - t[2] * r[1], t[2] * r[0] - t[0] * r[2], t[0] * r[1] - t[1] * r[0])
            s += Q * min(1.0, math.sqrt(sum(v * v for v in c) / r2)) / (4.0 * math.pi * max(r2, rmin2))
        return a.chi * s

    g5 = 0.5 * math.sqrt(0.6)
    gs, gw = (0.5 - g5, 0.5, 0.5 + g5), (5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0)
    E = []
    for m in members:
        # the frame's x axis along the line (ERF's x here), y along the cross-arm
        pa = [a.position[c] + m[3][c] for c in range(3)]
        pb = [a.position[c] + m[4][c] for c in range(3)]
        L = math.sqrt(sum((pb[c] - pa[c]) ** 2 for c in range(3)))
        ax = [(pb[c] - pa[c]) / L for c in range(3)]
        E.append(sum(w * irradiance([pa[c] + s * (pb[c] - pa[c]) for c in range(3)], ax) for s, w in zip(gs, gw)))
    chars = [e >= a.onset for e in E]
    if not any(chars) or all(chars):
        bad.append("the irradiances %s must lie on both sides of the onset flux %g, or the onset tests nothing"
                   % (["%.0f" % e for e in E], a.onset))
    if any(abs(e - a.onset) < 0.05 * a.onset for e in E):
        bad.append("a member's irradiance is within 5 % of the onset flux: the case would turn on round-off")
    rate = a.char_rate * 1.0e-3 / 60.0

    def depths(time):
        """Char depth and exposure of every member at a logged time (the end of a step)."""
        steps = int(round(time / a.dt)) - a.fire_lags
        return [(rate * a.dt * steps, a.dt * steps) if c and steps > 0 else (0.0, 0.0) for c in chars]

    def effective(m, d, x):
        """The depth the checks take off member m's faces."""
        if d <= 0.0:
            return 0.0
        grown = min(1.0, x / a.layer_time) if a.layer_time > 0.0 else 1.0
        return (NOTIONAL if members[m][0] == "timber" else 1.0) * d + a.layer * grown

    log = [l.split() for l in open("%s/conductors/tower_%s_member_char.dat" % (a.dir, a.tower)) if not l.startswith("#")]
    if len(log) < 100:
        bad.append("only %d rows in the members' char log" % len(log))
    worst = 0.0
    for r in log:
        want = depths(float(r[0]))
        if len(r) != nm + 1:
            bad.append("a row of the members' char log has %d columns, expected %d" % (len(r), nm + 1))
            break
        worst = max(worst, max(abs(float(v) - w[0]) for v, w in zip(r[1:], want)))
    if worst > 1e-9:
        bad.append("the members' char depths differ from rate x exposure by up to %.3g m" % worst)

    # 3. the summary log, with the frame's rebuilds
    def narrow(m):
        return members[m][1] if members[m][0] == "round" else min(members[m][1], members[m][2])

    summary = [l.split() for l in open(a.dir + "/conductors/wood_char.dat") if not l.startswith("#") and l.split()[1] == a.tower]
    tend = float(summary[-1][0])
    built, rebuilds, built_at = [0.0] * nm, 0, {}
    for k in range(1, int(round(tend / a.dt)) + 1):
        now = [effective(m, *dx) for m, dx in enumerate(depths(k * a.dt))]
        moved = False
        for m in range(nm):
            for x in ((members[m][1],) if members[m][0] == "round" else (members[m][1], members[m][2])):
                xa, xb = max(x - 2.0 * built[m], FLOOR_FRAME * x), max(x - 2.0 * now[m], FLOOR_FRAME * x)
                moved = moved or abs(1.0 - (xb / xa) ** 4) > a.tol
        if moved:
            built, rebuilds = now, rebuilds + 1
        built_at[k] = list(built)
    last = summary[-1]
    final = depths(tend)
    dmax = max(d for d, _ in final)
    close(float(last[2]), dmax, 1e-9, "the largest char depth")
    if final[int(last[3]) - 1][0] != dmax:
        bad.append("member %s is not one with the largest char depth" % last[3])
    close(float(last[4]), max(x for _, x in final), 1e-9, "the longest exposure")
    close(float(last[5]), max(E), 1e-6, "the largest member irradiance")
    left = min(max(narrow(m) - 2.0 * effective(m, *final[m]), FLOOR_CHECK * narrow(m)) / narrow(m) for m in range(nm))
    close(float(last[6]), left, 1e-8, "the least fraction left of a member's narrowest dimension")
    if int(last[7]) != rebuilds:
        bad.append("the frame was rebuilt %s times, the stiffness rule gives %d" % (last[7], rebuilds))
    if rebuilds < a.min_rebuilds:
        bad.append("only %d rebuilds: the frame's reduced sections are not tested" % rebuilds)
    if int(last[8]) != 0:
        bad.append("%s members charred through, expected none" % last[8])
    if int(last[9]) != 0:
        bad.append("%s members under the least width of the one-dimensional rate, expected none" % last[9])

    # 4. the foundation at t = 0 (tower axes: x along the line, y along the cross-arm, which this case's axes are)
    area = lambda m: 0.25 * math.pi * members[m][1] ** 2 if members[m][0] == "round" else members[m][1] * members[m][2]
    length = lambda m: math.sqrt(sum((members[m][4][c] - members[m][3][c]) ** 2 for c in range(3)))
    weight = [a.density * area(m) * length(m) * G for m in range(nm)]
    ux, uy = a.wind
    U = math.hypot(ux, uy)
    q = 0.5 * a.rho
    # the drag on the shaft's and the peak's members at their mid-heights: a round shaft, coefficient 1
    drag = []
    for m in range(n + npeak):
        w, L = members[m][1], length(m)
        drag.append((q * w * L * U * ux, q * w * L * U * uy, 0.5 * (members[m][3][2] + members[m][4][2])))
    # the cross-arm along y, outside the shaft: only the wind's x component is normal to it; its depth faces the wind
    drag.append((q * FLAT * bd * (a.arm_length - a.top) * abs(ux) * ux, 0.0, H))
    Fx, Fy = sum(d[0] for d in drag), sum(d[1] for d in drag)

    tlog = [l.split() for l in open(a.dir + "/conductors/towers.dat")]
    col = {name: i for i, name in enumerate(tlog[0])}
    data = [[float(v) for v in r] for r in tlog[1:]]
    get = lambda r, name: r[col["%s_%s" % (a.tower, name)]]

    def moment(r, z):
        """The bending moment's two components at height z on the shaft: of the drag above and of the line's pull at H."""
        lx, ly = get(r, "line_Fx"), get(r, "line_Fy")
        mx = sum(d[0] * (d[2] - z) for d in drag if d[2] > z) + lx * (H - z)
        my = sum(d[1] * (d[2] - z) for d in drag if d[2] > z) + ly * (H - z)
        return math.hypot(mx, my)

    r0 = data[0]
    close(get(r0, "drag_Fx"), Fx, 1e-6, "drag along the line at t = 0")
    close(get(r0, "drag_Fy"), Fy, 1e-6, "drag across the line at t = 0")
    close(get(r0, "shear"), math.hypot(Fx + get(r0, "line_Fx"), Fy + get(r0, "line_Fy")), 1e-6, "base shear at t = 0")
    close(get(r0, "overturning"), moment(r0, 0.0), 1e-6, "overturning moment at t = 0")
    close(get(r0, "vertical"), sum(weight) - get(r0, "line_Fz"), 1e-6, "vertical load at t = 0")
    if get(r0, "max_uplift") != 0.0:
        bad.append("a pole under its weight has no uplift")

    # 5. the shaft's governing utilisation: both ends of every segment, on the diameter there less twice the depth
    def shaft_utilisation(r, eff):
        best = (0.0, 0)
        for i in range(n):
            above = sum(weight[i + 1:]) - get(r, "line_Fz")
            for (z, d, N) in ((i * dz, 2.0 * members[i][1] - members[i][2], above + weight[i]), ((i + 1) * dz, members[i][2], above)):
                dl = max(d - 2.0 * eff[i], FLOOR_CHECK * d)
                u = (moment(r, z) * 32.0 / (math.pi * dl ** 3) + N * 4.0 / (math.pi * dl ** 2)) / a.fb
                if u > best[0]:
                    best = (u, i + 1)
        return best

    u0, m0 = shaft_utilisation(r0, [0.0] * nm)
    if int(get(r0, "member")) != m0:
        bad.append("the governing member at t = 0 is %d, the calculation gives %d" % (int(get(r0, "member")), m0))
    close(get(r0, "utilisation"), u0, 1e-6, "the governing utilisation at t = 0")

    # settled: a row holds the pole at the start of its step, with the char depths of the step before
    late = [r for r in data if r[0] > data[-1][0] - a.settled]
    pairs = []
    for r in late:
        k = int(round(r[0] / a.dt))
        pairs.append(shaft_utilisation(r, [effective(m, *dx) for m, dx in enumerate(depths(k * a.dt))]))
    u1 = sum(u for u, _ in pairs) / len(pairs)
    run1 = sum(get(r, "utilisation") for r in late) / len(late)
    if any(int(get(r, "member")) != m for r, (_, m) in zip(late, pairs)):
        bad.append("the governing member at the run's end is not the calculation's (%d) throughout" % pairs[-1][1])
    # a rebuild keeps the member forces, so the pole does not sway from it: the means agree closely
    close(run1, u1, 0.002, "the charred shaft's governing utilisation over the run's end")

    # 5b. the frame itself is on the reduced sections: the cross-arm's deflection across the line is that of the
    # stepped cantilever the frame was last rebuilt as (the unit-load integral of M (H - z) / (E I)); the forces
    # above do not depend on the frame's stiffness, this does
    def arm_deflection(r, off):
        total = 0.0
        for i in range(n):
            dia = max(members[i][1] - 2.0 * off[i], FLOOR_FRAME * members[i][1])
            EI = a.modulus * math.pi * dia ** 4 / 64.0
            sub = 200
            for j in range(sub):
                z = (i + (j + 0.5) / sub) * dz
                ly = get(r, "line_Fy")
                my = sum(d[1] * (d[2] - z) for d in drag if d[2] > z) + ly * (H - z)
                total += my * (H - z) / EI * dz / sub
        return total

    run_dy = sum(get(r, "arm_dy") for r in late) / len(late)
    calc_dy = sum(arm_deflection(r, built_at[int(round(r[0] / a.dt))]) for r in late) / len(late)
    cold_dy = sum(arm_deflection(r, [0.0] * nm) for r in late) / len(late)
    close(run_dy, calc_dy, 0.01, "the cross-arm's deflection across the line on the rebuilt frame")
    if calc_dy < 1.15 * cold_dy:
        bad.append("the rebuilt frame deflects %.4f m against %.4f m uncharred: the rebuild is hardly tested" % (calc_dy, cold_dy))
    # the pole keeps its mass as it chars: the vertical load stays the weight less the line's pull
    close(sum(get(r, "vertical") for r in late) / len(late), sum(weight) - sum(get(r, "line_Fz") for r in late) / len(late), 0.002,
          "settled vertical load")
    if not chars[pairs[-1][1] - 1]:
        bad.append("the governing member at the run's end is not charred, so the charred check tests nothing")
    if u1 < 1.3 * u0:
        bad.append("the utilisation rose from %.4f to %.4f only: the reduced section is hardly tested" % (u0, u1))

    # 6. the capacity record
    cap = list(csv.DictReader(open(a.dir + "/conductors/capacities.csv")))
    # this tower's rows: another tower of the run (--steel-tower) has its own
    cap = [r for r in cap if r["component"].startswith(a.tower + "_")]
    over = [r for r in cap if r["kind"] == "footing_overturning"]
    mem = [r for r in cap if r["kind"] == "member"]
    if len(over) != 1 or over[0]["component"] != a.tower + "_footing_overturning":
        bad.append("capacities.csv needs one footing_overturning component of the tower")
    else:
        close(float(over[0]["capacity"]), a.allowable, 1e-9, "the overturning capacity")
        if over[0]["exceeded"] != "0":
            bad.append("the overturning moment is under its allowable, but capacities.csv says it was exceeded")
    if len(mem) != nm:
        bad.append("capacities.csv holds %d member components, expected %d" % (len(mem), nm))
    else:
        for m in range(nm):
            e = effective(m, *final[m])
            if members[m][0] == "round":
                A = 0.25 * math.pi * max(members[m][1] - 2.0 * e, FLOOR_CHECK * members[m][1]) ** 2
            else:
                A = max(bw - 2.0 * e, FLOOR_CHECK * bw) * max(bd - 2.0 * e, FLOOR_CHECK * bd)
            close(float(mem[m]["capacity"]), (a.fb if members[m][0] == "round" else a.arm_fb) * A, 1e-6, "member %d's capacity F_b A on the section left" % (m + 1))
        ug, mg = pairs[-1]
        close(float(mem[mg - 1]["demand"]), get(data[-1], "utilisation") * float(mem[mg - 1]["capacity"]), 0.03,
              "the governing member's last demand, utilisation times F_b A")
    # 7. a steel pole beside the wood one is heated by the same fire, in its own log, while the wood pole chars as alone
    if a.steel_tower:
        rows = [l.split() for l in open(a.dir + "/conductors/tower_temperature.dat") if not l.startswith("#")]
        if any(r[1] != a.steel_tower for r in rows) or not rows:
            bad.append("tower_temperature.dat must hold the steel tower %s only" % a.steel_tower)
        elif not (float(rows[-1][3]) > float(rows[0][3]) + 5.0 and float(rows[-1][5]) > 1000.0):
            bad.append("the steel tower's hottest member rose from %s to %s C only" % (rows[0][3], rows[-1][3]))
        if any(l.split()[1] != a.tower for l in open(a.dir + "/conductors/wood_char.dat") if not l.startswith("#")):
            bad.append("wood_char.dat must hold the wood pole %s only" % a.tower)
        if not os.path.exists("%s/conductors/tower_%s_member_temperature.dat" % (a.dir, a.steel_tower)):
            bad.append("the steel tower's member temperature log is missing")
        if os.path.exists("%s/conductors/tower_%s_member_temperature.dat" % (a.dir, a.tower)):
            bad.append("the wood pole has a member temperature log")
    print("irradiance (W/m^2): " + " ".join("%.0f" % e for e in E))
    print("%d of %d members char; largest char depth %.2f mm, %d rebuilds; governing utilisation %.5f cold (member %d), "
          "%.5f charred (member %d; run %.5f)" % (sum(chars), nm, 1e3 * dmax, rebuilds, u0, m0, u1, pairs[-1][1], run1))
    for b in bad:
        print("FAIL: " + b)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
