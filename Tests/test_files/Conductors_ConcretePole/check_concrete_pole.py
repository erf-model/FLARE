#!/usr/bin/env python3
"""Check a Conductors_ConcretePole run against an independent calculation.

From the deck's numbers alone (no code shared with ERF) the script recomputes:

1. the shaft's segments (outside diameter and wall at both ends) and their cold ultimate and cracking moments
   (conductors/frame_<tower>_members.dat). The ultimate moment is a sum over thin strips of the wall, where the
   code integrates chords of rings in closed form;
2. every shaft member's fire irradiance, the three-point Gauss mean of the point-source sum over the fire's cells;
3. every shaft member's wall temperatures, by an explicit scheme in the heat content on its own grid with short steps
   (the code: implicit steps of erf.fixed_dt), with the spalling: the strands' peak temperature and the fraction of
   the ultimate moment left at the end (conductors/tower_<tower>_member_concrete.dat), and the summary log
   (conductors/concrete_heat.dat). Some members must spall and some must not;
4. at t = 0: the drag on the pole, the base shear, the overturning moment and the vertical load;
5. the shaft's governing utilisation M / M_n + N / N_n at t = 0 and over the run's last 40 s;
6. the cross-arm's deflection across the line at the end, of the cantilever stepped and spalled as the frame is;
7. the capacity record: a footing_overturning component and one member component per member.

Pure Python (no numpy). Exit status 0 when every check passes.
"""
import argparse
import csv
import math
import sys

G = 9.81                     # ERF's gravity
SIGMA = 5.670374419e-8
ES, CAP, CRUSH = 1.9719e11, 0.90, 0.003
PSI = 6894.757293            # Pa
# the strands' strength while hot, read from the hot-rolled and prestressing steel figure of NIST TN 1681 (Fig. 4.15): deg F, fraction
STRAND = [(200, 1.0), (300, .983), (400, .94), (500, .865), (600, .76), (700, .64), (800, .50), (900, .375), (1000, .273),
          (1100, .185), (1200, .116), (1300, .069), (1400, .036)]


def strand_hot(T):
    f = 1.8 * T + 32.0
    if f <= STRAND[0][0]:
        return 1.0
    for (a, x), (b, y) in zip(STRAND, STRAND[1:]):
        if f <= b:
            return x + (y - x) * (f - a) / (b - a)
    return STRAND[-1][1]


def strand_factor(now, peak):
    """The lower of the hot strength now and the strength after cooling from the peak (Myers and Bailey 2009, Eq. 1)."""
    return min(strand_hot(now), 0.25 + 0.75 / (1.0 + (max(peak, 0.0) / 550.0) ** 6.5))


def concrete_factor(T):
    if T <= 50.0:
        return 1.0
    if T <= 100.0:
        return 1.28 - 0.0056 * T
    if T <= 350.0:
        return 0.72
    return max(0.0, 1.31 - 0.00168 * T)


def capacity(T):
    """TN 1681's volumetric heat capacity (J/(m^3 K))."""
    if T < 200.0:
        return 1e6 * (0.005 * T + 1.7)
    if T < 400.0:
        return 2.7e6
    if T < 500.0:
        return 1e6 * (0.013 * T - 2.5)
    return 1e6 * (10.5 - 0.013 * T) if T < 600.0 else 2.7e6


def conductivity(T):
    return 1.9 - 0.00085 * min(max(T, 0.0), 800.0)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--dir", default=".")
    p.add_argument("--tower", default="S1_t1")
    a = p.parse_args()
    bad = []
    base, top, walls, H, arm_length = 0.69088, 0.28448, (0.08763, 0.0635), 22.555, 3.0
    arm_d, arm_t, peak, n, density = 0.2, 0.006, 0.5, 10, 2450.0
    fc, Ec, ns, As, fpu, fpe, ds = 6.2053e7, 3.73e10, 16, 9.8709e-5, 1.8616e9, 6.4315e8, 0.03048
    eps, spall, trigger, h = 0.85, 0.025, 250.0, 30.0
    allowable, dt, Ta, rho, wind = 1.0e6, 2.0, 300.0 - 273.15, 1.17, (15.0, 20.0)

    def close(got, want, rel, what, floor=0.0):
        if not abs(got - want) <= rel * abs(want) + floor:
            bad.append("%s: the run gives %.9g, the calculation %.9g" % (what, got, want))

    def rows(name):
        return [l.split() for l in open("%s/conductors/%s" % (a.dir, name)) if not l.startswith("#")]

    area = lambda D, t: math.pi * t * (D - t)
    inertia = lambda D, t: math.pi * (D ** 4 - (D - 2 * t) ** 4) / 64.0

    def ultimate(D, t, conc, kp, strips=1500, low=1.0):
        """conc(depth) is the concrete's factor at a depth under the whole outer face; -1 where it is gone."""
        R = 0.5 * D
        beta = min(0.85, max(0.65, 0.85 - 0.05 * (fc / 6894.757293168 - 4000.0) / 1000.0))
        held = min(fpe, CAP * low * fpu)      # the prestress the strands kept at their hottest
        e0 = held / ES + ns * As * held / (area(D, t) * Ec)
        rings = 60
        face = R
        prof = []
        for i in range(rings):
            d = (i + 0.5) * t / rings
            f = conc(d)
            if f < 0.0:
                face = R - (i + 1) * t / rings
            prof.append(max(f, 0.0))
        # the width of the wall at height y over the axis, weighted with the factors: chords of the rings
        dy = 2.0 * R / strips
        width = []
        for k in range(strips):
            y = R - (k + 0.5) * dy
            w = 0.0
            for i in range(rings):
                ro, ri = R - i * t / rings, R - (i + 1) * t / rings
                w += prof[i] * 2.0 * (math.sqrt(max(ro * ro - y * y, 0.0)) - math.sqrt(max(ri * ri - y * y, 0.0)))
            width.append(w)
        C, S = [0.0], [0.0]
        for k, w in enumerate(width):
            C.append(C[-1] + w * dy)
            S.append(S[-1] + w * dy * (R - (k + 0.5) * dy))
        best = None
        for turn in (0.0, 0.5):
            ys = [(R - ds) * math.cos(2.0 * math.pi * (i + turn) / ns) for i in range(ns)]

            def balance(c):
                x = min(max((R - face + beta * c) / dy, 0.0), float(strips))
                k = min(int(x), strips - 1)
                comp = 0.85 * fc * (C[k] + (x - k) * (C[k + 1] - C[k]))
                mom = 0.85 * fc * (S[k] + (x - k) * (S[k + 1] - S[k]))
                lim = CAP * kp * fpu
                pull = 0.0
                for y in ys:
                    f = min(lim, max(-lim, ES * (e0 + CRUSH * ((face - y) - c) / c)))
                    pull += As * f
                    mom -= As * f * y
                return comp - pull, mom
            lo, hi = 1e-6, 4.0 * D
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if balance(mid)[0] < 0.0:
                    lo = mid
                else:
                    hi = mid
            m = balance(hi)[1]
            best = m if best is None else min(best, m)
        return best

    def squash(D, t, conc, kp, low=1.0):
        """0.85 f'c over the area left, less the pull the strands keep at the crushing strain."""
        R, rings, s = 0.5 * D, 400, 0.0
        for i in range(rings):
            ro, ri = R - i * t / rings, R - (i + 1) * t / rings
            s += max(conc((i + 0.5) * t / rings), 0.0) * math.pi * (ro * ro - ri * ri)
        held = min(fpe, CAP * low * fpu)      # the prestress the strands kept at their hottest
        e0 = held / ES + ns * As * held / (area(D, t) * Ec)
        lim = CAP * kp * fpu
        return 0.85 * fc * s - ns * As * min(lim, max(-lim, ES * (e0 - CRUSH)))

    # 1. the members
    dz = H / n
    at = lambda z: (base + (top - base) * min(z, H) / H, walls[0] + (walls[1] - walls[0]) * min(z, H) / H)
    shaft = []       # (section below, section above, mid-height section, z0, z1)
    for i in range(n):
        shaft.append((at(i * dz), at((i + 1) * dz), at((i + 0.5) * dz), i * dz, (i + 1) * dz))
    shaft.append((at(H), at(H), at(H), H, H + peak))
    whole = lambda d: 1.0
    cold = [tuple(ultimate(D, t, whole, 1.0) for D, t in (s[0], s[1])) for s in shaft]
    design = rows("frame_%s_members.dat" % a.tower)
    if len(design) != n + 5 or any(r[1] != "concrete" for r in design[:n + 1]) or any(r[1] != "pole" for r in design[n + 1:]):
        bad.append("the design file must hold %d concrete and 4 pole members" % (n + 1))
    for i, r in enumerate(design[:n + 1]):
        for k in (0, 1):
            close(float(r[7 + k]), cold[i][k], 1e-3, "member %d's cold ultimate moment at end %d" % (i + 1, k + 1))
            # cracking: 7.5 sqrt(f'c) in psi, plus the prestress over the whole section
            D, t = shaft[i][k]
            crack = 7.5 * math.sqrt(fc / PSI) * PSI + ns * As * fpe / area(D, t)
            close(float(r[9 + k]), crack * inertia(D, t) / (0.5 * D), 1e-6, "member %d's cracking moment at end %d" % (i + 1, k + 1))

    # 2. the irradiance
    cells = [((i + 0.5) * 10.0, (j + 0.5) * 10.0) for j in range(100) for i in range(150)]
    cells = [c for c in cells if (c[0] - 755.0) ** 2 + (c[1] - 510.0) ** 2 <= 400.0]
    g5 = 0.5 * math.sqrt(0.6)
    E = []
    for s in shaft:
        e = 0.0
        for x, w in zip((0.5 - g5, 0.5, 0.5 + g5), (5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0)):
            z = s[3] + x * (s[4] - s[3])
            for cx, cy in cells:
                rx, ry, rz = 750.0 - cx, 500.0 - cy, z - 2.0
                r2 = rx * rx + ry * ry + rz * rz
                e += w * 0.3 * 2.4e5 * 100.0 * math.sqrt((rx * rx + ry * ry) / r2) / (4.0 * math.pi * max(r2, 100.0 / math.pi))
        E.append(e)

    # 3. the walls
    summary = [r for r in rows("concrete_heat.dat") if r[1] == a.tower]
    log = rows("tower_%s_member_concrete.dat" % a.tower)
    tend = float(summary[-1][0])
    hot, strand_peak, strand_now, spalled, faces = [], [], [], [], []
    for (D, t), e in zip([s[2] for s in shaft], E):
        R, m = 0.5 * D, int(round(t / 0.00125))
        # a uniform grid whose edge nearest the spalled depth is moved onto it
        k = max(1, int(round(m * spall / t)))
        edge = [R - spall * i / k for i in range(k)] + [R - spall - (t - spall) * i / (m - k) for i in range(m - k + 1)]   # from the face in
        mid = [0.5 * (edge[i] + edge[i + 1]) for i in range(m)]
        vol = [0.5 * (edge[i] ** 2 - edge[i + 1] ** 2) for i in range(m)]
        T, pk, first, sp, gone = [Ta] * m, [Ta] * m, 0, Ta, False
        rs = R - ds
        step = 0.1
        for it in range(int(round(tend / step))):
            q_fire = e if it * step >= dt - 1e-9 else 0.0
            # the face: conduction from the first ring balances the surface's heat
            Gf = conductivity(T[first]) / math.log(edge[first] / mid[first])
            Tf = T[first]
            for _ in range(30):
                q = eps * q_fire + h * (Ta - Tf) + eps * SIGMA * ((Ta + 273.15) ** 4 - (Tf + 273.15) ** 4)
                f = Gf * (Tf - T[first]) - edge[first] * q
                d = f / (Gf + edge[first] * (h + 4.0 * eps * SIGMA * (Tf + 273.15) ** 3))
                Tf -= d
                if abs(d) < 1e-7:
                    break
            flow = conductivity(0.5 * (T[first] + Tf)) / math.log(edge[first] / mid[first]) * (Tf - T[first])
            new = list(T)
            for i in range(first, m):
                out = conductivity(0.5 * (T[i] + T[i + 1])) / math.log(mid[i] / mid[i + 1]) * (T[i] - T[i + 1]) if i + 1 < m else 0.0
                new[i] = T[i] + step * (flow - out) / (vol[i] * capacity(T[i]))
                flow = out
            T = new
            pk = [max(x, y) for x, y in zip(pk, T)]
            if not gone and Tf >= trigger:
                gone, first = True, k
                Tf = T[first]
            if rs >= edge[first]:
                now = Tf
            else:
                i = next((j for j in range(first, m) if mid[j] <= rs), m - 1)
                ra, Ra = (mid[i - 1], T[i - 1]) if i > first else (edge[first], Tf)
                now = Ra + (T[i] - Ra) * (ra - rs) / (ra - mid[i])
            sp = max(sp, now)
        spalled.append(gone)
        strand_peak.append(sp)
        strand_now.append(now)
        faces.append(Tf)

        def conc(d, edge=edge, pk=pk, first=first, R=R, m=m):
            i = next((j for j in range(m) if R - d >= edge[j + 1]), m - 1)
            return -1.0 if i < first else concrete_factor(pk[i])
        hot.append(conc)
    left, kp = [], [strand_factor(x, y) for x, y in zip(strand_now, strand_peak)]
    for i, s in enumerate(shaft):
        left.append(tuple(ultimate(D, t, hot[i], kp[i], low=strand_hot(strand_peak[i])) for D, t in (s[0], s[1])))
    fraction = [min(l[0] / c[0], l[1] / c[1]) for l, c in zip(left, cold)]
    if not any(spalled) or all(spalled[:n]):
        bad.append("some members must spall and some must not: %s" % spalled)
    last = log[-1]
    if len(log) < 100 or len(last) != 1 + 2 * (n + 1):
        bad.append("the member log has %d rows of %d columns" % (len(log), len(last)))
    for i in range(n + 1):
        close(float(last[1 + 2 * i]), strand_peak[i], 0.0, "member %d's strand peak temperature" % (i + 1), 0.02 * (strand_peak[i] - Ta) + 0.1)
        close(float(last[2 + 2 * i]), fraction[i], 0.0, "member %d's ultimate moment left" % (i + 1), 0.01)
    s = summary[-1]
    close(float(s[2]), max(faces), 0.0, "the hottest outer face", 0.02 * max(faces))
    close(float(s[3]), max(strand_peak), 0.0, "the hottest strands", 0.02 * max(strand_peak))
    if int(s[4]) != strand_peak.index(max(strand_peak)) + 1:
        bad.append("member %s does not have the hottest strands" % s[4])
    close(float(s[5]), max(E), 1e-6, "the largest irradiance")
    if int(s[6]) != sum(spalled):
        bad.append("%s members have spalled, the calculation gives %d" % (s[6], sum(spalled)))
    close(float(s[7]), min(fraction), 0.0, "the least ultimate moment left", 0.01)
    if not (1 <= int(s[9]) <= sum(spalled)):
        bad.append("the frame was rebuilt %s times for %d spalled members" % (s[9], sum(spalled)))

    # 4. the foundation at t = 0
    weight = [density * area(*s[2]) * (s[4] - s[3]) * G for s in shaft]
    arm_weight = 7850.0 * area(arm_d, arm_t) * arm_length * G
    U, q = math.hypot(*wind), 0.5 * rho
    drag = [(q * s[2][0] * (s[4] - s[3]) * U * wind[0], q * s[2][0] * (s[4] - s[3]) * U * wind[1], 0.5 * (s[3] + s[4])) for s in shaft]
    drag.append((q * arm_d * (arm_length - top) * abs(wind[0]) * wind[0], 0.0, H))
    tlog = [l.split() for l in open(a.dir + "/conductors/towers.dat")]
    col = {name: i for i, name in enumerate(tlog[0])}
    data = [[float(v) for v in r] for r in tlog[1:]]
    get = lambda r, name: r[col["%s_%s" % (a.tower, name)]]

    def moment(r, z):
        mx = sum(d[0] * (d[2] - z) for d in drag if d[2] > z) + get(r, "line_Fx") * (H - z)
        my = sum(d[1] * (d[2] - z) for d in drag if d[2] > z) + get(r, "line_Fy") * (H - z)
        return math.hypot(mx, my)
    r0 = data[0]
    close(get(r0, "drag_Fx"), sum(d[0] for d in drag), 1e-6, "drag along the line at t = 0")
    close(get(r0, "drag_Fy"), sum(d[1] for d in drag), 1e-6, "drag across the line at t = 0")
    close(get(r0, "overturning"), moment(r0, 0.0), 1e-6, "overturning moment at t = 0")
    close(get(r0, "vertical"), sum(weight) + arm_weight - get(r0, "line_Fz"), 1e-6, "vertical load at t = 0")

    # 5. the governing utilisation
    def governing(r, Mn, conc, k, low):
        best = (0.0, 0)
        for i in range(n):
            Nn = min(squash(D, t, conc[i], k[i], low[i]) for D, t in shaft[i][:2])
            above = sum(weight[i + 1:]) + arm_weight - get(r, "line_Fz")
            for e, z, N in ((0, shaft[i][3], above + weight[i]), (1, shaft[i][4], above)):
                u = moment(r, z) / Mn[i][e] + N / Nn
                if u > best[0]:
                    best = (u, i + 1)
        return best
    u0, m0 = governing(r0, cold, [whole] * n, [1.0] * n, [1.0] * n)
    close(get(r0, "utilisation"), u0, 2e-3, "the governing utilisation at t = 0")
    if int(get(r0, "member")) != m0:
        bad.append("the governing member at t = 0 is %d, the calculation gives %d" % (int(get(r0, "member")), m0))
    late = [r for r in data if r[0] > data[-1][0] - 40.0]
    mean = [sum(r[i] for r in late) / len(late) for i in range(len(late[0]))]
    u1, m1 = governing(mean, left, hot, kp, [strand_hot(x) for x in strand_peak])
    close(get(mean, "utilisation"), u1, 0.015, "the governing utilisation over the run's end")
    if int(get(data[-1], "member")) != m1:
        bad.append("the governing member at the end is %d, the calculation gives %d" % (int(get(data[-1], "member")), m1))
    if u1 < 1.1 * u0:
        bad.append("the utilisation rose from %.4f to %.4f only: the heated strength is hardly tested" % (u0, u1))

    # 6. the deflection of the frame on its spalled sections
    def deflection(off):
        total = 0.0
        for i in range(n):
            D, t = shaft[i][2]
            EI = Ec * inertia(D - 2.0 * off[i], t - off[i])
            for j in range(200):
                z = (i + (j + 0.5) / 200.0) * dz
                my = sum(d[1] * (d[2] - z) for d in drag if d[2] > z) + get(mean, "line_Fy") * (H - z)
                total += my * (H - z) / EI * dz / 200.0
        return total
    dy, dy0 = deflection([spall if g else 0.0 for g in spalled]), deflection([0.0] * n)
    close(get(mean, "arm_dy"), dy, 0.01, "the cross-arm's deflection across the line")
    if dy < 1.05 * dy0:
        bad.append("the spalled frame deflects %.4f m against %.4f m whole: the rebuild is hardly tested" % (dy, dy0))
    close(get(mean, "vertical"), sum(weight) + arm_weight - get(mean, "line_Fz"), 2e-3, "settled vertical load")

    # 7. the capacity record
    cap = [r for r in csv.DictReader(open(a.dir + "/conductors/capacities.csv")) if r["component"].startswith(a.tower + "_")]
    over = [r for r in cap if r["kind"] == "footing_overturning"]
    mem = [r for r in cap if r["kind"] == "member"]
    if len(over) != 1 or len(mem) != n + 5:
        bad.append("capacities.csv needs one footing_overturning and %d member components of the tower" % (n + 5))
    else:
        close(float(over[0]["capacity"]), allowable, 1e-9, "the overturning capacity")
        r = mem[m1 - 1]
        close(float(r["demand"]) / float(r["capacity"]), get(data[-1], "utilisation"), 0.03, "the governing member's demand over its capacity")
    print("irradiance (W/m^2): " + " ".join("%.0f" % e for e in E))
    print("strand peak (C): " + " ".join("%.1f" % x for x in strand_peak) + "; moment left: " + " ".join("%.3f" % f for f in fraction))
    print("%d of %d members spall; utilisation %.5f cold (member %d; run %.5f), %.5f heated (member %d; run %.5f); deflection %.4f m (run %.4f)"
          % (sum(spalled), n + 1, u0, m0, get(r0, "utilisation"), u1, m1, get(mean, "utilisation"), dy, get(mean, "arm_dy")))
    for b in bad:
        print("FAIL: " + b)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
