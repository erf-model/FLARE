#!/usr/bin/env python3
"""Checks for the FireStructureIgnition suite. Reads the exposure CSVs, the
logs and the fire plotfiles (standard library only; erf_plotfile.py from
Canonical_RANS is copied beside it by the CTest, or found in the tree);
prints PASS/FAIL per check and exits 1 if any fails.

    python3 check_structure_ignition.py on radiation flame noflame restart
    python3 check_structure_ignition.py old off      # must FAIL on the old path

Checks (see README.md):
  on         A (id 1) ignites from the heat load at its wall; at least one other
             house ignites later; A burns out before the end and its release is
             zero then; while burning its release was positive; the plotfile
             carries the state, the ignition time and the incident flux
  radiation  no spotting, ember criterion off: A ignites by heat, B (id 2)
             ignites by heat later although the front never reached its wall
             band (house-to-house spread by radiation alone), B's band saw a
             positive incident flux before it ignited, C (id 3) stays unignited
  flame      no spotting, no radiation: B ignites by heat from A's flame alone; the
             incident flux in the step-10 plotfile equals the flame recomputed here
             from A's release, footprint and the wind in the plotfile
  noflame    the same deck with flame_contact = false: B stays unignited
  restart    the run restarted from step 20 reproduces the step-40 fire
             plotfile to round-off (1e-9 relative per field; the inflow
             atmosphere of this deck restarts to about 1e-11, with or without
             structure ignition) and the last CSV row of every structure
             exactly
  old        the CSV of the ignition-off run has no state column, so every
             ignition assertion fails: the check must fail on the old path
"""
import csv, glob, math, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "..", "CanonicalTests", "Canonical_RANS"))
import erf_plotfile as pf

results = []
def check(name, ok, detail):
    results.append(bool(ok))
    print(f"  {name:34s} {'PASS' if ok else 'FAIL'}  {detail}")

def rows(v):
    """Rows by structure id, in time order."""
    out = {}
    with open(f"exposure_{v}.csv") as fh:
        for r in csv.DictReader(fh):
            out.setdefault(int(r["structure_id"]), []).append(r)
    return out

def f(r, k):
    return float(r[k])

def has_ignition_columns(by_id):
    r = next(iter(by_id.values()))[0]
    return all(k in r for k in ("state", "t_ignition_s", "cause", "structure_flux_Wm2", "incident_flux_max_Wm2"))

def last_plotfile(v):
    files = sorted(glob.glob(f"plt_fire_{v}_?????"))
    return files[-1] if files else None

def fields(plotfile, names):
    """The k = 0 plane of each named field as a list of columns [i][j]; None when absent."""
    hdr = pf._read_header(plotfile)
    have = [n for n in names if n in hdr["names"]]
    _, data = pf.read_fields(plotfile, have) if have else (hdr, {})
    return {n: ([[col[0] for col in data[n][i]] for i in range(len(data[n]))] if n in have else None)
            for n in names}, hdr

def cells(mask2d, value):
    return [(i, j) for i, col in enumerate(mask2d) for j, v in enumerate(col) if abs(v - value) < 0.5]

def check_ignition_variant(v, need_second_from_radiation):
    print(f"== {v}")
    by_id = rows(v)
    if not has_ignition_columns(by_id):
        check("ignition columns in the CSV", False, "the exposure CSV has no state/cause columns (ignition off)")
        return
    check("ignition columns in the CSV", True, "state, t_ignition_s, cause, structure_flux_Wm2, incident_flux_max_Wm2")
    last = {s: rs[-1] for s, rs in by_id.items()}
    check("three structures", len(last) == 3, f"{len(last)} ids in the CSV")
    a = last.get(1); b = last.get(2); c = last.get(3)
    if a is None or b is None or c is None:
        return
    t_a = f(a, "t_ignition_s")
    check("A ignites from the heat at its wall", a["cause"] == "heat" and t_a > 0.0,
          f"cause={a['cause']} t_ignition={t_a} s heat_load_max={f(a, 'heat_load_max_MJm2'):.3f} MJ/m2")
    others = [(s, f(r, "t_ignition_s"), r["cause"]) for s, r in last.items() if s != 1 and r["state"] != "unignited"]
    later = [o for o in others if o[1] > t_a]
    check("a second structure ignites later", len(later) >= 1,
          ", ".join(f"id {s} at {t} s by {cz}" for s, t, cz in others) or "none")
    check("A burns out before the end", a["state"] == "burned_out" and f(a, "structure_flux_Wm2") == 0.0,
          f"state={a['state']} release now {f(a, 'structure_flux_Wm2'):.0f} W/m2")
    q_mid = max(f(r, "structure_flux_Wm2") for r in by_id[1])
    check("A released heat while burning", q_mid > 0.0, f"largest release in the CSV {q_mid:.0f} W/m2")
    if need_second_from_radiation:
        t_b = f(b, "t_ignition_s")
        check("B ignites by heat", b["cause"] == "heat" and t_b > t_a, f"cause={b['cause']} t_ignition={t_b} s")
        check("the front never reached B's band", f(b, "t_first_s") < 0.0 and f(b, "wall_burned_frac") == 0.0,
              f"t_first={f(b, 't_first_s')} wall_burned_frac={f(b, 'wall_burned_frac')}")
        q_inc = max(f(r, "incident_flux_max_Wm2") for r in by_id[2] if f(r, "time_s") <= t_b)
        check("B saw A's radiation before igniting", q_inc > 0.0, f"largest incident flux on B's band {q_inc:.0f} W/m2")
        check("C stays unignited", c["state"] == "unignited" and f(c, "t_ignition_s") < 0.0,
              f"state={c['state']} heat_load_max={f(c, 'heat_load_max_MJm2'):.3f} MJ/m2")
    pf = last_plotfile(v)
    if pf is None:
        check("fire plotfile", False, "none"); return
    F, _ = fields(pf, ["fire_structure_state", "fire_structure_ignition_time", "fire_structure_rad_flux", "fire_structure_id"])
    ok = all(F[n] is not None for n in F)
    check("plotfile carries the ignition fields", ok, "fire_structure_state, fire_structure_ignition_time, fire_structure_rad_flux")
    if ok:
        sid = F["fire_structure_id"]; st = F["fire_structure_state"]; ti = F["fire_structure_ignition_time"]
        foot_a = cells(sid, 1.0); off = cells(sid, 0.0)
        st_a = sorted(set(st[i][j] for i, j in foot_a)); ti_a = sorted(set(ti[i][j] for i, j in foot_a))
        check("A's footprint holds its state", len(foot_a) > 0 and st_a == [2.0] and len(ti_a) == 1 and abs(ti_a[0] - t_a) < 1e-9,
              f"state {st_a} ignition time {ti_a}")
        check("unignited cells carry the sentinel", all(ti[i][j] == -1.0 and st[i][j] == 0.0 for i, j in off),
              "state 0 and ignition time -1 off the footprints")
    # The incident flux in the step-10 plotfile (t = 5 s, A at its peak) against
    # the point-source sum recomputed here from A's footprint and the release
    # the CSV reports for that step: chi_r q dA / (2 pi max(r^2, (dx/2)^2))
    # over A's cells within the cutoff. Independent of the kernel in the code.
    pf10 = f"plt_fire_{v}_00010"
    if not glob.glob(pf10):
        check("radiation kernel at step 10", False, f"no {pf10}"); return
    G, hdr = fields(pf10, ["fire_structure_rad_flux", "fire_structure_id"])
    dx, dy = hdr["dx"][0], hdr["dx"][1]
    t10 = hdr["time"] - 0.5                     # the release is evaluated at the start of the step
    q_a = [f(r, "structure_flux_Wm2") for r in by_id[1] if abs(f(r, "time_s") - t10) < 1e-6]
    if not q_a:
        check("radiation kernel at step 10", False, f"no CSV row of A at t = {t10} s"); return
    chi, R = 0.3, 60.0                           # inputs_on: rad_fraction, rad_radius_m
    P = chi * q_a[0] * dx * dy
    sid = G["fire_structure_id"]; rad = G["fire_structure_rad_flux"]
    nx, ny = len(sid), len(sid[0])
    # every burning structure's footprint cells radiate (B is burning too by
    # step 10 in the ember variant); the release of each from its CSV row
    sources = []
    for s2 in (1, 2, 3):
        q_s = [f(r, "structure_flux_Wm2") for r in by_id[s2] if abs(f(r, "time_s") - t10) < 1e-6]
        if q_s and q_s[0] > 0.0:
            P2 = chi * q_s[0] * dx * dy
            sources += [((i + 0.5) * dx, (j + 0.5) * dy, P2) for i, j in cells(sid, float(s2))]
    r2_min = 0.25 * dx * dx
    err = 0.0; scale = 0.0
    for i in range(nx):
        for j in range(ny):
            x, y = (i + 0.5) * dx, (j + 0.5) * dy
            e = 0.0
            for sx, sy, P2 in sources:
                r2 = (x - sx) ** 2 + (y - sy) ** 2
                if r2 <= R * R:
                    e += P2 / (2.0 * math.pi * max(r2, r2_min))
            err = max(err, abs(rad[i][j] - e)); scale = max(scale, e)
    check("radiation kernel at step 10", scale > 0.0 and err <= 1e-9 * scale,
          f"A releases {q_a[0]:.0f} W/m2; incident max {scale:.0f} W/m2 recomputed, largest difference {err:.2e} W/m2")

def overlap(a0, a1, b0, b1):
    return max(min(a1, b1) - max(a0, b0), 0.0) / (a1 - a0)

def check_flame(v, on):
    """House B ignites from A's flame alone, and the flame's flux against the
    published formulas written again here (Thomas 1963, equation 12(ii), and
    cos(tilt) = 1 / sqrt(u*)). The wind of this deck is along +x."""
    print(f"== {v}")
    by_id = rows(v)
    a, b, c = (by_id[s][-1] for s in (1, 2, 3))
    t_a, t_b = f(a, "t_ignition_s"), f(b, "t_ignition_s")
    check("A ignites from the heat at its wall", a["cause"] == "heat" and t_a > 0.0, f"t_ignition={t_a} s")
    check("the front never reached B's band", f(b, "t_first_s") < 0.0, f"t_first={f(b, 't_first_s')}")
    check("C stays unignited", c["state"] == "unignited", f"state={c['state']}")
    if not on:
        check("B stays unignited without the flame", b["state"] == "unignited", f"state={b['state']}")
        return
    check("B ignites by heat", b["cause"] == "heat" and t_b > t_a, f"cause={b['cause']} t_ignition={t_b} s")
    p = f"plt_fire_{v}_00010"
    G, hdr = fields(p, ["fire_structure_rad_flux", "fire_structure_id", "fire_wind_ref_u", "fire_wind_ref_v"])
    dx, dy = hdr["dx"][0], hdr["dx"][1]
    sid, got = G["fire_structure_id"], G["fire_structure_rad_flux"]
    q = [f(r, "structure_flux_Wm2") for r in by_id[1] if abs(f(r, "time_s") - (hdr["time"] - 0.5)) < 1e-6][0]
    foot = cells(sid, 1.0)
    # the wind around A: the open ground within two atmospheric cells (four fire cells)
    i0, i1 = min(i for i, _ in foot) - 4, max(i for i, _ in foot) + 4
    j0, j1 = min(j for _, j in foot) - 4, max(j for _, j in foot) + 4
    ring = [(i, j) for i in range(i0, i1 + 1) for j in range(j0, j1 + 1) if sid[i][j] < 0.5]
    u = sum(G["fire_wind_ref_u"][i][j] for i, j in ring) / len(ring)
    w = max(abs(G["fire_wind_ref_v"][i][j]) for i, j in ring)
    D = math.sqrt(len(foot) * dx * dy)
    m = q / 1.5e7
    L = 42.0 * D * (m / (1.2 * math.sqrt(9.81 * D))) ** 0.61
    reach = L * math.sqrt(1.0 - 1.0 / (u / (m * 9.81 * D / 1.2) ** (1.0 / 3.0)))
    x0 = (sum(i for i, _ in foot) / len(foot) + 0.5) * dx
    x1 = (max(i for i, _ in foot) + 1) * dx + reach
    y0, y1 = min(j for _, j in foot) * dy, (max(j for _, j in foot) + 1) * dy
    err = 0.0
    for i in range(len(sid)):
        for j in range(len(sid[0])):
            e = 0.0 if abs(sid[i][j] - 1.0) < 0.5 else \
                5.0e4 * overlap(i * dx, (i + 1) * dx, x0, x1) * overlap(j * dy, (j + 1) * dy, y0, y1)
            err = max(err, abs(got[i][j] - e))
    gap = (min(i for i, _ in cells(sid, 2.0)) * dx) - (x1 - reach)
    check("the flame ends on B", 0.0 < reach - gap < dx, f"reach {reach:.2f} m across a {gap:.1f} m gap")
    check("flame flux at step 10", w < 1e-6 * u and err <= 1e-6 * 5.0e4,
          f"release {q:.0f} W/m2, wind {u:.2f} m/s, flame {L:.2f} m; largest difference {err:.2e} W/m2")
    # the two footprint columns of the CSV against the same plotfile
    load = fields(p, ["fire_heat_load"])[0]["fire_heat_load"]
    row = [r for r in by_id[2] if abs(f(r, "time_s") - (hdr["time"] - 0.5)) < 1e-6][0]
    flux_b = max(got[i][j] for i, j in cells(sid, 2.0))
    load_b = max(load[i][j] for i, j in cells(sid, 2.0)) * 1.0e-6
    check("footprint columns of the CSV", flux_b > 0.0 and load_b > 0.0
          and abs(f(row, "footprint_flux_Wm2") - flux_b) <= 1e-6 * flux_b
          and abs(f(row, "footprint_heat_load_MJm2") - load_b) <= 1e-6 * load_b,
          f"B: flux {flux_b:.0f} W/m2, load {load_b:.4f} MJ/m2")

def check_vegetation():
    """The grass in the lee of A burns with veg_ignition and does not in
    the radiation case, which is the same deck without it; a restart between
    the first heat and the first ignition changes nothing."""
    print("== vegetation")
    names = ["fire_arrival_time", "fire_structure_id", "fire_phi"]
    G, hdr = fields("plt_fire_vegetation_00040", names)
    H, _ = fields("plt_fire_radiation_00040", names)
    R, _ = fields("plt_fire_vegrestart_00040", names)
    sid, at, old = G["fire_structure_id"], G["fire_arrival_time"], H["fire_arrival_time"]
    a = cells(sid, 1.0)
    i1, j0, j1 = max(i for i, _ in a), min(j for _, j in a), max(j for _, j in a)
    lee = [(i1 + 1, j) for j in range(j0, j1 + 1)]
    check("the front alone does not reach the lee of A", all(old[i][j] < 0.0 for i, j in lee),
          f"{len(lee)} cells")
    t = [at[i][j] for i, j in lee]
    check("the grass in the lee of A is ignited", min(t) > 0.5, f"arrival {min(t):.1f} to {max(t):.1f} s")
    # The arrival of each lee cell against the load summed here: the release of
    # A and B from the CSV (a row every second step, the mean in between), the
    # point sources of their footprints, and the limits of inputs_vegetation.
    dx, dy, dt = hdr["dx"][0], hdr["dx"][1], 0.5
    by_id = rows("vegetation"); q = {}
    for s in (1, 2):
        v = {round(f(r, "time_s") / dt): f(r, "structure_flux_Wm2") for r in by_id[s]}
        q[s] = [v[k] if k in v else 0.5 * (v.get(k - 1, 0.0) + v.get(k + 1, 0.0)) for k in range(40)]
    worst = 0.0
    for (i, j), ta in zip(lee, t):
        w = {s: sum(0.3 * dx * dy / (2.0 * math.pi * r2) for m, n in cells(sid, float(s))
                    for r2 in [((i - m) * dx) ** 2 + ((j - n) * dy) ** 2] if r2 <= 60.0 ** 2) for s in (1, 2)}
        load, k = 0.0, 0
        while load < 1.7e5 and k < 40:
            load += max(w[1] * q[1][k] + w[2] * q[2][k] - 1.0e4, 0.0) * dt / (1.0 + 1116.0 / 250.0 * 0.06)
            k += 1
        worst = max(worst, abs(k * dt - ta))
    check("when the load is reached", worst < 0.51, f"largest difference {worst:.1f} s")
    new = [(i, j) for i in range(len(at)) for j in range(len(at[0])) if at[i][j] >= 0.0 > old[i][j]]
    far = max(min(math.hypot(i - m, j - n) for m, n in cells(sid, 1.0) + cells(sid, 2.0)) * dx for i, j in new)
    check("the new fire is around A and B", 0.0 < far < 30.0, f"{len(new)} more cells burned, the farthest {far:.1f} m away")
    check("no structure cell burns", all(sid[i][j] < 0.5 for i, j in new), "arrival time outside the footprints only")
    worst = max(abs(x - y) for n in names for c, d in zip(G[n], R[n]) for x, y in zip(c, d))
    check("identical after a restart before the ignition", worst < 1.0e-9, f"largest difference {worst:.1e}")

def check_restart():
    print("== restart")
    a = last_plotfile("on"); b = last_plotfile("restart")
    if a is None or b is None:
        check("plotfiles present", False, f"on: {a} restart: {b}"); return
    names = sorted(pf._read_header(a)["names"])
    _, da = pf.read_fields(a, names); _, db = pf.read_fields(b, names)
    worst = 0.0; bad = []; exact_bad = []
    # The structure state, ignition times, the radiated flux and the ember
    # counts restart bit for bit. The heat load and the peak intensity
    # integrate the fire's Byram intensity h w0 R, whose wind restarts to
    # about 1e-11 (the atmosphere's own restart round-off), so they are held
    # to the 1e-9 of the other fields (the fire reaches the houses within the
    # 40 steps since the 2026-10 wind limit).
    exact = ["fire_structure_state", "fire_structure_ignition_time", "fire_structure_rad_flux",
             "fire_ember_landings"]
    for n in names:
        xa = [v for col in da[n] for row in col for v in row]
        xb = [v for col in db[n] for row in col for v in row]
        scale = max(max(abs(v) for v in xa), 1.0e-30)
        diff = max(abs(u - v) for u, v in zip(xa, xb))
        rel = diff / scale
        worst = max(worst, rel)
        if rel > 1.0e-9:
            bad.append(f"{n} ({rel:.1e})")
        if n in exact and diff != 0.0:
            exact_bad.append(n)
    check("step-40 plotfile reproduced after restart", not bad,
          f"{len(names)} fields, largest relative difference {worst:.1e}" + (f"; beyond 1e-9: {bad}" if bad else ""))
    # the structure state, the accumulators and the incident flux restart exactly
    check("structure state, radiated flux and ember counts identical after restart", not exact_bad, ", ".join(exact) + (f"; differ: {exact_bad}" if exact_bad else ""))
    ra = rows("on"); rb = rows("restart")
    same = True; detail = []
    for s in sorted(ra):
        la = ra[s][-1]; lb = rb.get(s, [{}])[-1]
        for k in la:
            if la[k] != lb.get(k):
                same = False; detail.append(f"id {s} {k}: {la[k]} vs {lb.get(k)}")
    check("last CSV rows identical after restart", same, "; ".join(detail) if detail else f"{len(ra)} structures")

if __name__ == "__main__":
    args = sys.argv[1:] or ["on", "radiation", "flame", "noflame", "vegetation", "restart"]
    for a in args:
        if a == "on":          check_ignition_variant("on", False)
        elif a == "radiation": check_ignition_variant("radiation", True)
        elif a == "flame":     check_flame("flame", True)
        elif a == "noflame":   check_flame("noflame", False)
        elif a == "vegetation": check_vegetation()
        elif a == "restart":   check_restart()
        elif a == "old":       check_ignition_variant("off", True)
        elif a.startswith("old:"):  # old:<variant>
            check_ignition_variant(a.split(":", 1)[1], True)
        else:
            sys.exit(f"unknown check {a}")
    print("RESULT:", "pass" if all(results) else "FAIL")
    sys.exit(0 if all(results) else 1)
