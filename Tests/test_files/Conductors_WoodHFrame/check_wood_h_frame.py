#!/usr/bin/env python3
"""Check a Conductors_WoodHFrame run against an independent calculation.

From the deck's numbers alone (no code shared with ERF) the script builds its own model of the H-frame and
recomputes:

1. the members (conductors/frame_<tower>_members.dat): the two poles' segments at their mid-height diameter,
   cut also where the X-brace meets them, their peaks, the timber cross-arm's four members, the two bolts
   and the X-brace's four members with their unbraced length (half the diagonal between the poles' faces,
   RUS Bulletin 1724E-200 Table 13-3) and their hardware's capacity;
2. every member's fire irradiance and, from it, every wood member's char depth at every logged time
   (conductors/tower_<tower>_member_char.dat); the bolts do not char. At least one pole segment and one brace
   must char and at least one of each must not;
3. the summary log (conductors/wood_char.dat), with the number of times the frame was rebuilt;
4. the wind's drag on the two shafts, the cross-arm and the braces, and with it and the run's line pull a
   static solution of the frame by the script's own beam model (Euler-Bernoulli beams, the cross-arm hinged
   to the poles by bolts without torsional stiffness, the loads tied to the two ends of the nearest member);
   at t = 0 it gives the base shear, the overturning moment, the vertical load, each pole's foundation load
   and the governing utilisation and member, which must be the run's;
5. the same at the run's end on the charred frame: the stiffness of the sections the frame was last rebuilt
   on, the strength of the sections left now. The foundations' loads and the governing utilisation must
   agree with the settled run, and the load on the foundations must have moved from the cold frame's (the
   frame is statically indeterminate, so the charring redistributes its forces);
6. the braces' check as columns in the members' table (conductors/tower_<tower>_members.csv): the least of
   F_b A, A pi^2 E / (kl / r)^2 (Eq. 13-17 of the bulletin) and the hardware's capacity;
7. the capacity record: the three footing components (each pole's uplift, compression and overturning
   moment) and one member component per wood member, none for the bolts.

Pure Python (no numpy). Exit status 0 when every check passes.
"""
import argparse
import csv
import math
import sys

G = 9.81            # ERF's gravity
FLAT = 0.004 / 0.00256   # flat-surface over round-surface wind pressure, RUS Bulletin 1724E-200
NOTIONAL = 1.23     # a rectangle's notional char depth over the one-dimensional one (Koenig 2005)
FLOOR_CHECK, FLOOR_FRAME = 0.01, 0.25
BOLT_TORSION = 1.0e-8


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def sub(a, b):
    return [a[i] - b[i] for i in range(3)]


def norm(a):
    return math.sqrt(sum(v * v for v in a))


def rect_torsion(w, d):
    a, b = max(w, d), min(w, d)
    return a * b ** 3 * (1.0 / 3.0 - 0.21 * b / a * (1.0 - b ** 4 / (12.0 * a ** 4)))


class Model:
    """A space frame of Euler-Bernoulli beams, solved by the direct stiffness method."""

    def __init__(self, nodes, fixed):
        self.x = nodes
        self.fixed = set(fixed)
        self.el = []

    def add(self, a, b, E, Gs, A, Iy, Iz, J, w):
        """A beam from node a to b: Iy for bending in the frame's own plane (y-z), Iz out of it; w its weight per length."""
        ex = sub(self.x[b], self.x[a])
        L = norm(ex)
        ex = [v / L for v in ex]
        # local y out of the frame's plane (the frame's x axis), or the frame's y for a member along x
        ey = [1.0, 0.0, 0.0] if abs(ex[0]) < 0.9 else [0.0, 1.0, 0.0]
        ez = cross(ex, ey)
        self.el.append(dict(a=a, b=b, L=L, R=[ex, ey, ez], E=E, G=Gs, A=A, Iy=Iy, Iz=Iz, J=J, w=w))

    @staticmethod
    def local_k(e):
        L, E = e["L"], e["E"]
        k = [[0.0] * 12 for _ in range(12)]

        def put(i, j, v):
            k[i][j] = v
            k[j][i] = v

        ea = E * e["A"] / L
        put(0, 0, ea); put(6, 6, ea); put(0, 6, -ea)
        gj = e["G"] * e["J"] / L
        put(3, 3, gj); put(9, 9, gj); put(3, 9, -gj)
        # bending in the local x-y plane (deflection v, rotation about z)
        c = E * e["Iz"]
        put(1, 1, 12 * c / L ** 3); put(7, 7, 12 * c / L ** 3); put(1, 7, -12 * c / L ** 3)
        put(1, 5, 6 * c / L ** 2); put(1, 11, 6 * c / L ** 2); put(5, 7, -6 * c / L ** 2); put(7, 11, -6 * c / L ** 2)
        put(5, 5, 4 * c / L); put(11, 11, 4 * c / L); put(5, 11, 2 * c / L)
        # bending in the local x-z plane (deflection w, rotation about y)
        c = E * e["Iy"]
        put(2, 2, 12 * c / L ** 3); put(8, 8, 12 * c / L ** 3); put(2, 8, -12 * c / L ** 3)
        put(2, 4, -6 * c / L ** 2); put(2, 10, -6 * c / L ** 2); put(4, 8, 6 * c / L ** 2); put(8, 10, 6 * c / L ** 2)
        put(4, 4, 4 * c / L); put(10, 10, 4 * c / L); put(4, 10, 2 * c / L)
        return k

    @staticmethod
    def weight_loads(e):
        """The local nodal loads equivalent to the member's own weight (fixed-end forces, reversed)."""
        L = e["L"]
        q = [-e["w"] * r[2] for r in e["R"]]   # the load per length along local x, y, z
        f = [0.0] * 12
        f[0] = f[6] = q[0] * L / 2
        f[1] = f[7] = q[1] * L / 2
        f[5], f[11] = q[1] * L ** 2 / 12, -q[1] * L ** 2 / 12
        f[2] = f[8] = q[2] * L / 2
        f[4], f[10] = -q[2] * L ** 2 / 12, q[2] * L ** 2 / 12
        return f

    @staticmethod
    def to_local(e, u):
        R = e["R"]
        return [sum(R[i][c] * u[3 * blk + c] for c in range(3)) for blk in range(4) for i in range(3)]

    @staticmethod
    def to_global(e, f):
        R = e["R"]
        return [sum(R[i][c] * f[3 * blk + i] for i in range(3)) for blk in range(4) for c in range(3)]

    def solve(self, loads):
        """loads: 6 per node. Returns the end forces per element (local, on the element) and the reactions per fixed node."""
        n = 6 * len(self.x)
        K = [[0.0] * n for _ in range(n)]
        F = list(loads)
        for e in self.el:
            k = self.local_k(e)
            R = e["R"]
            dof = [6 * e["a"] + i for i in range(6)] + [6 * e["b"] + i for i in range(6)]
            # T^T k T with T the block-diagonal of four R
            kt = [[sum(k[i][3 * (j // 3) + m] * R[m][j % 3] for m in range(3)) for j in range(12)] for i in range(12)]
            kg = [[sum(R[m][i % 3] * kt[3 * (i // 3) + m][j] for m in range(3)) for j in range(12)] for i in range(12)]
            for i in range(12):
                Ki = K[dof[i]]
                for j in range(12):
                    Ki[dof[j]] += kg[i][j]
            fg = self.to_global(e, self.weight_loads(e))
            for i in range(12):
                F[dof[i]] += fg[i]
        free = [d for d in range(n) if d // 6 not in self.fixed]
        A = [[K[i][j] for j in free] + [F[i]] for i in free]
        m = len(free)
        for c in range(m):
            p = max(range(c, m), key=lambda r: abs(A[r][c]))
            A[c], A[p] = A[p], A[c]
            piv = A[c][c]
            rc = A[c]
            for r in range(c + 1, m):
                f = A[r][c] / piv
                if f != 0.0:
                    rr = A[r]
                    for j in range(c, m + 1):
                        rr[j] -= f * rc[j]
        sol = [0.0] * m
        for c in range(m - 1, -1, -1):
            sol[c] = (A[c][m] - sum(A[c][j] * sol[j] for j in range(c + 1, m))) / A[c][c]
        u = [0.0] * n
        for d, v in zip(free, sol):
            u[d] = v
        forces = []
        for e in self.el:
            ul = self.to_local(e, [u[6 * e["a"] + i] for i in range(6)] + [u[6 * e["b"] + i] for i in range(6)])
            k = self.local_k(e)
            wl = self.weight_loads(e)
            forces.append([sum(k[i][j] * ul[j] for j in range(12)) - wl[i] for i in range(12)])
        react = {}
        for node in self.fixed:
            react[node] = [sum(K[6 * node + d][j] * u[j] for j in range(n)) - F[6 * node + d] for d in range(6)]
        return forces, react, u


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--dir", default=".")
    p.add_argument("--tower", default="S1_t1")
    p.add_argument("--base", type=float, default=0.371094)
    p.add_argument("--top", type=float, default=0.218186)
    p.add_argument("--spacing", type=float, default=3.81)
    p.add_argument("--arm-height", type=float, default=14.478)
    p.add_argument("--arm-length", type=float, default=7.0)
    p.add_argument("--arm-timber", type=float, nargs=2, default=[0.092, 0.238], help="width along the line, vertical depth")
    p.add_argument("--x-brace", type=float, nargs=2, default=[6.0, 9.81])
    p.add_argument("--brace-timber", type=float, nargs=2, default=[0.085725, 0.111125], help="width along the line, depth in the poles' plane")
    p.add_argument("--brace-capacity", type=float, default=88964.0)
    p.add_argument("--peak", type=float, default=0.5)
    p.add_argument("--segments", type=int, default=10)
    p.add_argument("--fb", type=float, default=5.5158e7)
    p.add_argument("--arm-fb", type=float, default=5.1021e7)
    p.add_argument("--modulus", type=float, default=1.3238e10)
    p.add_argument("--density", type=float, default=800.9)
    p.add_argument("--allowables", type=float, nargs=3, default=[5.0e4, 1.5e5, 1.0e5], help="uplift, compression (N), overturning (N m)")
    p.add_argument("--char-rate", type=float, default=1.5, help="mm/min")
    p.add_argument("--onset", type=float, default=20800.0, help="W/m^2")
    p.add_argument("--layer", type=float, default=0.009)
    p.add_argument("--layer-time", type=float, default=600.0)
    p.add_argument("--tol", type=float, default=0.02, help="conductors.thermal.tower_reduction_tolerance")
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
    p.add_argument("--position", type=float, nargs=3, default=[750.0, 500.0, 0.0], help="the base centre")
    p.add_argument("--wind", type=float, nargs=2, default=[15.0, 20.0], help="along the line and across it (m/s)")
    p.add_argument("--rho", type=float, default=1.17)
    a = p.parse_args()
    bad = []

    def close(got, want, rel, what, floor=0.0):
        if not abs(got - want) <= rel * abs(want) + floor:
            bad.append("%s: the run gives %.9g, the calculation %.9g" % (what, got, want))

    # 1. the geometry: nodes and members in the frame's axes (x along the line, y along the cross-arm, z up)
    n, H, s = a.segments, a.arm_height, a.spacing
    dz = H / n
    dia = lambda z: a.base + (a.top - a.base) * min(z, H) / H
    zb, zt = a.x_brace
    zs = [i * dz for i in range(n)] + [H]
    for z in (zb, zt):
        if not any(abs(z - q) < 1e-9 * H for q in zs):
            zs.append(z)
    zs.sort()
    npeak = max(1, int(math.ceil(a.peak / dz - 1e-9))) if a.peak > 0.0 else 0
    bw, bd = a.arm_timber
    xw, xd = a.brace_timber
    e_arm = 0.5 * (a.top + bw)
    nodes, members = [], []   # a member: dict(kind, a, b, and its section)

    def node(x, y, z):
        nodes.append([x, y, z])
        return len(nodes) - 1

    base, top, foot, head = [0, 0], [0, 0], [0, 0], [0, 0]
    for k, y in enumerate((0.5 * s, -0.5 * s)):
        ids = [node(0.0, y, z) for z in zs]
        for i in range(1, len(zs)):
            members.append(dict(kind="round", a=ids[i - 1], b=ids[i], d=dia(0.5 * (zs[i - 1] + zs[i])), dtop=dia(zs[i])))
        base[k], top[k] = ids[0], ids[-1]
        foot[k] = ids[min(range(len(zs)), key=lambda i: abs(zs[i] - zb))]
        head[k] = ids[min(range(len(zs)), key=lambda i: abs(zs[i] - zt))]
        below = top[k]
        for i in range(1, npeak + 1):
            above = node(0.0, y, H + a.peak * i / npeak)
            members.append(dict(kind="round", a=below, b=above, d=a.top, dtop=a.top))
            below = above
    half = 0.5 * a.arm_length
    arm_nodes = [node(e_arm, y, H) for y in (-half, -0.5 * s, 0.0, 0.5 * s, half)]
    for i in range(4):
        members.append(dict(kind="arm", a=arm_nodes[i], b=arm_nodes[i + 1], w=bw, d=bd))
    members.append(dict(kind="bolt", a=top[0], b=arm_nodes[3]))
    members.append(dict(kind="bolt", a=top[1], b=arm_nodes[1]))
    crossing = node(0.0, 0.0, 0.5 * (zb + zt))
    half_diag = 0.5 * math.hypot(s, zt - zb)
    kl = half_diag * (s - dia(0.5 * (zb + zt))) / s
    for k in range(2):
        for end in (foot[k], head[k]):
            members.append(dict(kind="brace", a=end, b=crossing, w=xw, d=xd))
    nm = len(members)
    wood = [m["kind"] != "bolt" for m in members]
    length = lambda m: norm(sub(nodes[m["b"]], nodes[m["a"]]))

    rows = [l.split() for l in open("%s/conductors/frame_%s_members.dat" % (a.dir, a.tower)) if not l.startswith("#")]
    if len(rows) != nm:
        bad.append("%d members in the design file, expected %d" % (len(rows), nm))
    for r, m in zip(rows, members):
        got = [float(v) for v in r[2:9]]
        if m["kind"] == "round":
            want, role = [a.fb, m["d"], m["dtop"], 0.0, 0.0, 0.0, 0.0], "wood"
        elif m["kind"] == "arm":
            want, role = [a.arm_fb, 0.0, 0.0, bw, bd, 0.0, 0.0], "wood"
        elif m["kind"] == "brace":
            want, role = [a.arm_fb, 0.0, 0.0, xw, xd, kl, a.brace_capacity], "wood"
        else:
            want, role = [0.0] * 7, "bolt"
        if r[1] != role or any(abs(g - w) > 1e-6 * max(1.0, abs(w)) for g, w in zip(got, want)):
            bad.append("member %s is %s, expected %s %s" % (r[0], r[1:], role, want))

    # 2. the irradiance and the char depths
    cells = []
    for j in range(int(round(a.extent[1] / a.fire_dx))):
        for i in range(int(round(a.extent[0] / a.fire_dx))):
            x, y = (i + 0.5) * a.fire_dx, (j + 0.5) * a.fire_dx
            if (x - a.centre[0]) ** 2 + (y - a.centre[1]) ** 2 <= a.radius ** 2:
                cells.append((x, y, a.flux * a.fire_dx ** 2))
    rmin2 = a.fire_dx ** 2 / math.pi

    def irradiance(pt, t):
        tot = 0.0
        for (x, y, Q) in cells:
            r = (pt[0] - x, pt[1] - y, pt[2] - a.source_height)
            r2 = sum(v * v for v in r)
            if r2 > a.cutoff ** 2:
                continue
            c = cross(t, r)
            tot += Q * min(1.0, math.sqrt(sum(v * v for v in c) / r2)) / (4.0 * math.pi * max(r2, rmin2))
        return a.chi * tot

    g5 = 0.5 * math.sqrt(0.6)
    gs, gw = (0.5 - g5, 0.5, 0.5 + g5), (5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0)
    E = []
    for m in members:
        pa = [a.position[c] + nodes[m["a"]][c] for c in range(3)]
        pb = [a.position[c] + nodes[m["b"]][c] for c in range(3)]
        L = norm(sub(pb, pa))
        ax = [(pb[c] - pa[c]) / L for c in range(3)]
        E.append(sum(w * irradiance([pa[c] + q * (pb[c] - pa[c]) for c in range(3)], ax) for q, w in zip(gs, gw)))
    chars = [wood[m] and E[m] >= a.onset for m in range(nm)]
    for kind in ("round", "brace"):
        mine = [chars[m] for m in range(nm) if members[m]["kind"] == kind]
        if not any(mine) or all(mine):
            bad.append("the %s members' irradiances must lie on both sides of the onset flux %g" % (kind, a.onset))
    if any(wood[m] and abs(E[m] - a.onset) < 0.03 * a.onset for m in range(nm)):
        bad.append("a member's irradiance is within 3 % of the onset flux: the case would turn on round-off")
    rate = a.char_rate * 1.0e-3 / 60.0

    def depths(time):
        steps = int(round(time / a.dt)) - a.fire_lags
        return [(rate * a.dt * steps, a.dt * steps) if c and steps > 0 else (0.0, 0.0) for c in chars]

    def effective(m, d, x):
        if d <= 0.0:
            return 0.0
        grown = min(1.0, x / a.layer_time) if a.layer_time > 0.0 else 1.0
        return (1.0 if members[m]["kind"] == "round" else NOTIONAL) * d + a.layer * grown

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
    def dims(m):
        return (members[m]["d"],) if members[m]["kind"] == "round" else (members[m]["w"], members[m]["d"])

    summary = [l.split() for l in open(a.dir + "/conductors/wood_char.dat") if not l.startswith("#") and l.split()[1] == a.tower]
    tend = float(summary[-1][0])
    built, rebuilds, built_at = [0.0] * nm, 0, {0: [0.0] * nm}
    for k in range(1, int(round(tend / a.dt)) + 1):
        now = [effective(m, *dx) for m, dx in enumerate(depths(k * a.dt))]
        moved = False
        for m in range(nm):
            if not wood[m]:
                continue
            for x in dims(m):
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
    left = min(max(min(dims(m)) - 2.0 * effective(m, *final[m]), FLOOR_CHECK * min(dims(m))) / min(dims(m)) for m in range(nm) if wood[m])
    close(float(last[6]), left, 1e-6, "the least fraction left of a member's narrowest dimension")
    if int(last[7]) != rebuilds:
        bad.append("the frame was rebuilt %s times, the stiffness rule gives %d" % (last[7], rebuilds))
    if rebuilds < 5:
        bad.append("only %d rebuilds: the frame's reduced sections are not tested" % rebuilds)
    if int(last[8]) != 0 or int(last[9]) != 0:
        bad.append("%s members charred through and %s thin, expected none" % (last[8], last[9]))

    # 4. the wind's drag: (force, point) per drag node, tower axes
    ux, uy = a.wind
    U = math.hypot(ux, uy)
    q = 0.5 * a.rho
    drag = []
    for y in (0.5 * s, -0.5 * s):
        for i in range(n):
            z = (i + 0.5) * dz
            drag.append(([q * dia(z) * dz * U * ux, q * dia(z) * dz * U * uy, 0.0], [0.0, y, z]))
        if a.peak > 0.0:
            # the drag's own cut of the peak: pieces no longer than a shaft segment
            npd = max(1, int(math.ceil(a.peak / dz)))
            for i in range(npd):
                dp = a.peak / npd
                drag.append(([q * a.top * dp * U * ux, q * a.top * dp * U * uy, 0.0], [0.0, y, H + (i + 0.5) * dp]))
    # the cross-arm along y, its whole length beside the poles: only the wind along the line is normal to it
    for (ya, yb, count) in ((-half, -0.5 * s, 2), (-0.5 * s, 0.5 * s, 4), (0.5 * s, half, 2)):
        da = (yb - ya) / count
        for i in range(count):
            drag.append(([q * FLAT * bd * da * abs(ux) * ux, 0.0, 0.0], [e_arm, ya + (i + 0.5) * da, H]))
    # the braces' halves: the wind normal to each diagonal, on the timber's depth
    zc = 0.5 * (zb + zt)
    for side in (1.0, -1.0):
        for z in (zb, zt):
            t = [0.0, -side * 0.5 * s / half_diag, (zc - z) / half_diag]
            along = uy * t[1]
            un = [ux, uy - along * t[1], -along * t[2]]
            c = q * FLAT * xd * half_diag * norm(un)
            drag.append(([c * v for v in un], [0.0, 0.5 * side * 0.5 * s, 0.5 * (z + zc)]))
    Fd = [sum(d[0][c] for d in drag) for c in range(3)]

    tlog = [l.split() for l in open(a.dir + "/conductors/towers.dat")]
    col = {name: i for i, name in enumerate(tlog[0])}
    data = [[float(v) for v in r] for r in tlog[1:]]
    get = lambda r, name: r[col["%s_%s" % (a.tower, name)]]

    def tie(loads, force, point):
        """A force at a point as loads on the two ends of the nearest member: half each, a couple for the moment across their line, the moment along it as moments."""
        best = None
        for m in members:
            pa, pb = nodes[m["a"]], nodes[m["b"]]
            ab = sub(pb, pa)
            t = min(max(sum(sub(point, pa)[c] * ab[c] for c in range(3)) / sum(v * v for v in ab), 0.0), 1.0)
            d2 = sum((point[c] - pa[c] - t * ab[c]) ** 2 for c in range(3))
            if best is None or d2 < best[0]:
                best = (d2, m)
        m = best[1]
        ends = [m["a"], m["b"]]
        near = [norm(sub(point, nodes[i])) for i in ends]
        if min(near) <= 1e-6:
            i = ends[near.index(min(near))]
            for c in range(3):
                loads[6 * i + c] += force[c]
            return
        mid = [0.5 * (nodes[ends[0]][c] + nodes[ends[1]][c]) for c in range(3)]
        ab = sub(nodes[ends[1]], nodes[ends[0]])
        L = norm(ab)
        t = [v / L for v in ab]
        M = cross(sub(point, mid), force)
        Mt = sum(M[c] * t[c] for c in range(3))
        w = [2.0 / L ** 2 * (M[c] - Mt * t[c]) for c in range(3)]
        for i in ends:
            extra = cross(w, sub(nodes[i], mid))
            for c in range(3):
                loads[6 * i + c] += 0.5 * force[c] + extra[c]
                loads[6 * i + 3 + c] += 0.5 * Mt * t[c]

    def solve(row, stiff, check, loaded=True):
        """The frame under the drag and the row's line pull (or, not loaded, under its weight alone), on sections less 2 x stiff[m]; the checks on sections less 2 x check[m]."""
        model = Model(nodes, base)
        Gs = a.modulus / 16.0
        for i, m in enumerate(members):
            wl = 0.0
            if m["kind"] == "round":
                d = max(m["d"] - 2.0 * stiff[i], FLOOR_FRAME * m["d"])
                I = math.pi * d ** 4 / 64.0
                A, Iy, Iz, J = 0.25 * math.pi * d * d, I, I, 2.0 * I
                wl = a.density * 0.25 * math.pi * m["d"] ** 2 * G
            elif m["kind"] == "bolt":
                I = math.pi * a.top ** 4 / 64.0
                A, Iy, Iz, J = 0.25 * math.pi * a.top ** 2, I, I, BOLT_TORSION * 2.0 * I
            else:
                w = max(m["w"] - 2.0 * stiff[i], FLOOR_FRAME * m["w"])
                d = max(m["d"] - 2.0 * stiff[i], FLOOR_FRAME * m["d"])
                # the width lies along the line (out of the frame's plane), the depth in the plane
                A, Iy, Iz, J = w * d, w * d ** 3 / 12.0, d * w ** 3 / 12.0, rect_torsion(w, d)
                wl = a.density * m["w"] * m["d"] * G
            model.add(m["a"], m["b"], a.modulus, Gs, A, Iy, Iz, J, wl)
        loads = [0.0] * (6 * len(nodes))
        line = [get(row, "line_Fx"), get(row, "line_Fy"), get(row, "line_Fz")]
        if loaded:
            for f, pt in drag:
                tie(loads, f, pt)
            tie(loads, line, [e_arm, 0.0, H])   # the line hangs from the cross-arm's centre joint
        forces, react, disp = model.solve(loads)
        # the loads but the weight, about the base centre
        Fh = [Fd[c] + line[c] for c in range(3)]
        Mo = [0.0, 0.0, 0.0]
        for f, pt in drag + [(line, [e_arm, 0.0, H])]:
            mo = cross(pt, f)
            Mo = [Mo[c] + mo[c] for c in range(3)]
        out = dict(shear=math.hypot(Fh[0], Fh[1]), overturning=math.hypot(Mo[0], Mo[1]),
                   poles=[react[base[0]][2], react[base[1]][2]],
                   pole_moment=[math.hypot(react[b][3], react[b][4]) for b in base])
        util, cap = [], []
        for i, m in enumerate(members):
            f = forces[i]
            if m["kind"] == "bolt":
                util.append(0.0)
                cap.append(None)
                continue
            ends = ((-f[0], f[4], f[5]), (f[6], f[10], f[11]))   # axial (tension positive), moments about local y and z
            if m["kind"] == "round":
                u = 0.0
                for (N, My, Mz), d0 in zip(ends, (2.0 * m["d"] - m["dtop"], m["dtop"])):
                    d = max(d0 - 2.0 * check[i], FLOOR_CHECK * d0)
                    u = max(u, (math.hypot(My, Mz) * 32.0 / (math.pi * d ** 3) + abs(N) * 4.0 / (math.pi * d ** 2)) / a.fb)
                dm = max(m["d"] - 2.0 * check[i], FLOOR_CHECK * m["d"])
                cap.append((a.fb * 0.25 * math.pi * dm ** 2,) * 2)
            else:
                w = max(m["w"] - 2.0 * check[i], FLOOR_CHECK * m["w"])
                d = max(m["d"] - 2.0 * check[i], FLOOR_CHECK * m["d"])
                u = max((abs(My) * 6.0 / (w * d * d) + abs(Mz) * 6.0 / (d * w * w) + abs(N) / (w * d)) / a.arm_fb for (N, My, Mz) in ends)
                ct = cc = a.arm_fb * w * d
                if m["kind"] == "brace":
                    pcr = math.pi ** 2 * a.modulus * max(w, d) * min(w, d) ** 3 / 12.0 / kl ** 2
                    cc = min(cc, pcr, a.brace_capacity)
                    ct = min(ct, a.brace_capacity)
                    # the axial force over its capacity and the bending stress over the strength, added
                    u = max((N / ct if N > 0.0 else -N / cc) + (abs(My) * 6.0 / (w * d * d) + abs(Mz) * 6.0 / (d * w * w)) / a.arm_fb
                            for (N, My, Mz) in ends)
                cap.append((ct, cc))
            util.append(u)
        out["util"], out["cap"] = util, cap
        # the cross-arm's centre joint, which the line hangs from
        out["arm"] = [disp[6 * arm_nodes[2] + c] for c in range(2)]
        out["governing"] = max(range(nm), key=lambda i: util[i]) + 1
        return out

    r0 = data[0]
    for c, name in enumerate(("drag_Fx", "drag_Fy")):
        close(get(r0, name), Fd[c], 1e-6, name + " at t = 0")
    if abs(get(r0, "drag_Fz")) > 1e-6 * U * U or abs(Fd[2]) > 1e-9:
        bad.append("the two diagonals' vertical drag must cancel")
    zero = [0.0] * nm
    cold = solve(r0, zero, zero)
    weight = sum((a.density * (0.25 * math.pi * m["d"] ** 2 if m["kind"] == "round" else m["w"] * m["d"]) * length(m) * G)
                 for m in members if m["kind"] != "bolt")
    close(get(r0, "shear"), cold["shear"], 1e-6, "base shear at t = 0")
    close(get(r0, "overturning"), cold["overturning"], 1e-6, "overturning moment at t = 0")
    close(get(r0, "vertical"), weight - get(r0, "line_Fz"), 1e-6, "vertical load at t = 0")
    close(sum(cold["poles"]), weight - get(r0, "line_Fz"), 1e-8, "the calculation's own vertical balance")
    close(get(r0, "max_compression"), max(cold["poles"]), 1e-5, "the more loaded pole's foundation at t = 0")
    close(get(r0, "max_uplift"), max(0.0, -min(cold["poles"])), 1e-5, "the uplift at t = 0", 1e-3)
    if abs(cold["poles"][0] - cold["poles"][1]) < 0.1 * 0.5 * weight:
        bad.append("the two poles carry nearly the same: the wind's couple is hardly tested")
    # the cross-arm's two inner members meet at the line's joint with the same moment: either may govern
    if cold["util"][int(get(r0, "member")) - 1] < (1.0 - 1e-6) * max(cold["util"]):
        bad.append("the governing member at t = 0 is %d, the calculation gives %d" % (int(get(r0, "member")), cold["governing"]))
    close(get(r0, "utilisation"), max(cold["util"]), 1e-5, "the governing utilisation at t = 0")

    # 5. the run's end: a row holds the structure at the start of its step, with the char depths of the step before
    rl = data[-1]
    k = int(round(rl[0] / a.dt))
    now = [effective(m, *dx) for m, dx in enumerate(depths(k * a.dt))]
    hot = solve(rl, built_at[k], now)
    cold_end = solve(rl, zero, now)
    close(get(rl, "max_compression"), max(hot["poles"]), 0.003, "the more loaded pole's foundation at the run's end")
    close(get(rl, "vertical"), weight - get(rl, "line_Fz"), 0.002, "the vertical load at the run's end")
    if hot["util"][int(get(rl, "member")) - 1] < (1.0 - 1e-6) * max(hot["util"]):
        bad.append("the governing member at the run's end is %d, the calculation gives %d" % (int(get(rl, "member")), hot["governing"]))
    close(get(rl, "utilisation"), max(hot["util"]), 0.003, "the governing utilisation at the run's end")
    if not chars[hot["governing"] - 1]:
        bad.append("the governing member at the run's end is not charred, so the charred check tests nothing")
    whole = solve(rl, zero, zero)
    if max(hot["util"]) < 1.15 * whole["util"][hot["governing"] - 1]:
        bad.append("the charring raises the governing member's utilisation by under 15 %: the reduced sections are hardly tested")
    # the frame itself is on its reduced sections: the cross-arm's displacement is that of the frame as last rebuilt,
    # not of the cold frame under the same loads. The log counts it from where the cold frame stood under its weight.
    rest = solve(rl, zero, zero, loaded=False)["arm"]
    for out in (hot, cold_end):
        out["arm"] = [out["arm"][c] - rest[c] for c in range(2)]
    for c, name in enumerate(("arm_dx", "arm_dy")):
        close(get(rl, name), hot["arm"][c], 1e-5, "the cross-arm's displacement %s on the rebuilt frame" % name)
    if hot["arm"][0] < 1.1 * cold_end["arm"][0]:
        bad.append("the rebuilt frame moves %.4f m along the line against %.4f m uncharred: the rebuild is hardly tested"
                   % (hot["arm"][0], cold_end["arm"][0]))

    # 6. the braces as columns, in the table written at the start
    table = list(csv.DictReader(open("%s/conductors/tower_%s_members.csv" % (a.dir, a.tower))))
    if len(table) != nm:
        bad.append("the members' table has %d rows, expected %d" % (len(table), nm))
    rg = min(xw, xd) / math.sqrt(12.0)
    pcr = math.pi ** 2 * a.modulus * xw * xd * (rg / kl) ** 2
    for i, (r, m) in enumerate(zip(table, members)):
        if m["kind"] == "brace":
            close(float(r["KL_r"]), kl / rg, 1e-6, "brace %d's kl / r" % (i + 1))
            close(float(r["compression_capacity"]), min(pcr, a.brace_capacity, a.arm_fb * xw * xd), 1e-6, "brace %d's compression capacity" % (i + 1))
            close(float(r["tension_capacity"]), min(a.brace_capacity, a.arm_fb * xw * xd), 1e-6, "brace %d's tension capacity" % (i + 1))
        if (r["role"] == "bolt") != (m["kind"] == "bolt"):
            bad.append("row %d of the members' table has the role %s" % (i + 1, r["role"]))
    if not pcr < a.arm_fb * xw * xd:
        bad.append("the brace's column load must be under F_b A, or Eq. 13-17 tests nothing")

    # 7. the capacity record
    cap = [r for r in csv.DictReader(open(a.dir + "/conductors/capacities.csv")) if r["component"].startswith(a.tower + "_")]
    for kind, allow in zip(("footing_uplift", "footing_compression", "footing_overturning"), a.allowables):
        rowsk = [r for r in cap if r["kind"] == kind]
        if len(rowsk) != 1:
            bad.append("capacities.csv needs one %s component of the tower" % kind)
            continue
        close(float(rowsk[0]["capacity"]), allow, 1e-9, "the %s capacity" % kind)
        if rowsk[0]["exceeded"] != "0":
            bad.append("%s is under its allowable, but capacities.csv says it was exceeded" % kind)
    # the last demands are those of the last step's end, one step after the last row: the settled values, loosely
    by = {r["kind"]: r for r in cap if r["kind"].startswith("footing")}
    if len(by) == 3:
        close(float(by["footing_compression"]["demand"]), max(hot["poles"]), 0.005, "the last compression demand")
        close(float(by["footing_overturning"]["demand"]), max(hot["pole_moment"]), 0.01, "the last overturning demand, one pole's foundation moment")
        close(float(by["footing_uplift"]["demand"]), max(0.0, -min(hot["poles"])), 0.005, "the last uplift demand", 1.0)
    mem = {r["component"]: r for r in cap if r["kind"] == "member"}
    if len(mem) != sum(wood):
        bad.append("capacities.csv holds %d member components, expected %d (none for the bolts)" % (len(mem), sum(wood)))
    endd = [effective(m, *final[m]) for m in range(nm)]
    endc = solve(rl, built_at[k], endd)["cap"]
    for i in range(nm):
        name = "%s_m%d" % (a.tower, i + 1)
        if not wood[i]:
            if name in mem:
                bad.append("the bolt %d has a capacity component" % (i + 1))
        elif name not in mem:
            bad.append("member %d has no capacity component" % (i + 1))
        else:
            close(float(mem[name]["capacity"]), endc[i][0], 1e-6, "member %d's capacity on the section left" % (i + 1))

    print("irradiance (W/m^2): " + " ".join("%.0f" % e for e in E))
    print("%d of %d wood members char; largest char depth %.2f mm, %d rebuilds" % (sum(chars), sum(wood), 1e3 * dmax, rebuilds))
    print("t = 0: poles %.1f and %.1f N down (run: %.1f at most), governing utilisation %.5f, member %d (run %.5f)"
          % (cold["poles"][0], cold["poles"][1], get(r0, "max_compression"), max(cold["util"]), cold["governing"], get(r0, "utilisation")))
    print("end:   poles %.1f and %.1f N down (run: %.1f at most), foundation moments %.1f and %.1f N m (cold frame %.1f and %.1f), "
          "governing utilisation %.5f, member %d (run %.5f; %.5f on its whole section)"
          % (hot["poles"][0], hot["poles"][1], get(rl, "max_compression"), hot["pole_moment"][0], hot["pole_moment"][1],
             cold_end["pole_moment"][0], cold_end["pole_moment"][1], max(hot["util"]), hot["governing"], get(rl, "utilisation"),
             whole["util"][hot["governing"] - 1]))
    print("       cross-arm %.4f m along the line and %.4f m across (run %.4f and %.4f; cold frame %.4f and %.4f)"
          % (hot["arm"][0], hot["arm"][1], get(rl, "arm_dx"), get(rl, "arm_dy"), cold_end["arm"][0], cold_end["arm"][1]))
    print("brace: kl = %.4f m, kl / r = %.1f, column load %.0f N (F_b A %.0f N, hardware %.0f N)" % (kl, kl / rg, pcr, a.arm_fb * xw * xd, a.brace_capacity))
    for b in bad:
        print("FAIL: " + b)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
