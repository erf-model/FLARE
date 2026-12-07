#!/usr/bin/env python3
"""Write a deck of the BPA Moro line-load case: the west, east and central twin-Chukar phases of the
John Day-Grizzly line 2 from tower 16/3 over the instrumented tower 16/4 to tower 16/5 (Kadaba 1988,
Figs. 8 and 9; geometry in moro_site.py).

    python3 make_case.py --out run_dir --mode prescribed --direction 263 --speed 19.3
    python3 make_case.py --out run_dir --mode terrain --flow-deck flow/inputs --restart flow/chk03037 \
                         --stop-time 1200

--mode prescribed  The air is at rest and every line node takes a uniform wind of --speed (m/s) from
                   the azimuth --direction (deg) (conductors.prescribed_velocity). Kadaba's analysis
                   hands the outer phases the mean wind at 15.7 m and the central phase the wind at
                   23.8 m (Table 15), so run_check.py and compare.py write one deck per height and
                   take each phase from its own.
--mode terrain     The lines in the wind of an LES over the Moro terrain (V1b): the deck is --flow-deck,
                   a flow-only run with erf.terrain_type = StaticFittedMesh whose terrain file and
                   terrain_moro.json (prepare_terrain.py) sit beside it, restarted from --restart, with
                   the three phases added. Every line node takes the flow's wind; the lines do not act
                   back on the flow. The outer phases' string bottoms stand 18.3 m above the ground at
                   16/4 (Fig. 8), and every other attachment keeps its Fig. 9 elevation relative to them
                   (on the 3DEP ground: 16/3 about 21.6 m and 16/5 about 26 m above their own ground).
                   The extra towers repeat 16/3's or 16/5's height above their own ground. The default
                   is one extra span each way: with two, the line's south end lies in the band that
                   prepare_terrain.py blends towards the periodic x faces on the README's 3200 m
                   domain (and on a 4000 m domain the second span south of 16/5 hangs into a knoll),
                   and towers inside that band are refused. Every span's still-air catenary must
                   clear the terrain by --min-clearance. The run restarts from --restart, a
                   checkpoint of the flow run, and --stop-time must leave compare.py record at least
                   62 s after the checkpoint (60 s left out while the lines settle, 2 s of record). The run is stepped at erf.fixed_dt = --dt and the conductor files
                   are written every step.

Each phase is one line hanging from 3.8 m insulator strings at 16/3, 16/4 and 16/5 and, with
--extra-spans n (default 2), from n - 1 more towers either side, dead-ended n spans beyond 16/3 and
16/5. The string at 16/4 gives the transverse load the BPA load cell and swing indicator measured:
the sideways component of its top segment's tension (moro_loads.read_string, from <phase>_nodes.dat,
written every 1 s). The strings
either side must swing too: with dead ends at 16/3 and 16/5 (--extra-spans 0) the bundle's 85 kN
horizontal tension, pulled out of line by the 16/4 string's swing, carries about 8 % of the load
back to the fixed ends.

What the case takes from elsewhere, and what it assumes:
- the twin bundle is one line with the bundle's drag diameter (2 x 40.7 mm, Kadaba p. 80) and mass
  (2 x 3.1 kg/m); the leeward subconductor's shelter, the bundle's spacers and the 229 mm offset
  between the subconductors are left out;
- the unstretched lengths follow from the horizontal tension a w of the catenary that puts the low
  points where Kadaba's Fig. 9 shows them (conductors.<phase>.stringing_tension);
- the line beyond 16/3 and 16/5 is not in Kadaba's thesis: the extra spans repeat the neighbouring
  span's length, level with 16/3 (north) or 16/5 (south);
- the phases run straight in plan at 6.7 m spacing (Fig. 8); at 16/5 (a horizontal tower) the outer
  phases sit wider, so they hang outward at 16/4 (p. 43), a static load the BPA records remove with
  their zero-wind reference (p. 76) and the straight lines here do not have;
- EA: --EA (default 1.26e8 N for the bundle): the 3.0e7 N the SingleSpanMa2020 case takes for Drake
  (26 strands of 4.4 mm and 7 of 3.5 mm, Ma et al. 2020 Table 3: 462.7 mm^2) scaled by Chukar's area
  (84 strands of 3.7 mm and 19 of 2.2 mm, Kadaba p. 43: 975.4 mm^2), then doubled: not a supplier
  figure;
- the string's mass (--insulator-mass, default 150 kg) and disc diameter (0.254 m, the model's
  default, written to the deck) are not given by Kadaba; the transverse load at the string's top does not depend on its
  mass in a steady wind, its swing does.

Ground (--mode prescribed): flat, with the outer phases' string bottoms at 16/4 48.3 m above it (Fig. 8's 18.3 m plus 30 m),
so every span clears it in still air (the lowest point, in the extra spans south of 16/5, about 25 m up).
The wind is uniform, so the height does not change the load.
"""
import argparse
import json
import math
import os
import shutil
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import moro_site as site  # noqa: E402

PHASES = ("west", "east", "central")
BASE = 30.0                     # m, extra height of the whole line above the flat ground
CHUKAR_EA_DEFAULT = 1.26e8      # N, bundle; see the module docstring
INSULATOR_MASS_DEFAULT = 150.0  # kg, one string; not given by Kadaba


def checkpoint_time(chk):
    """The time of an ERF checkpoint: the first t_new on line 9 of its Header (ERF_Checkpoint.cpp writes
    the title, finest_level, the component counts of the state and the three velocities, istep, dt,
    then t_new)."""
    with open(os.path.join(chk, "Header")) as f:
        lines = f.read().splitlines()
    if len(lines) < 9 or not lines[0].startswith("Checkpoint file for ERF"):
        raise SystemExit("make_case: %s/Header is not an ERF checkpoint header" % chk)
    try:
        return float(lines[8].split()[0])
    except (IndexError, ValueError):
        raise SystemExit("make_case: cannot read the time from line 9 of %s/Header" % chk)


def parse(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--mode", choices=("prescribed", "terrain"), required=True)
    ap.add_argument("--direction", type=float, help="prescribed: azimuth the wind comes from (deg), in [0, 360]")
    ap.add_argument("--speed", type=float, help="prescribed: uniform wind (m/s), in [0, 60]")
    ap.add_argument("--flow-deck", help="terrain: the inputs file of a flow-only run over the Moro terrain "
                    "(make_flow.py); its terrain file and terrain_moro.json must be in the same directory")
    ap.add_argument("--restart", help="terrain: a checkpoint of that flow run to start from (erf.restart); required")
    ap.add_argument("--stop-time", type=float, help="terrain: erf stop_time (s), at least 62 s after the checkpoint's time")
    ap.add_argument("--min-clearance", type=float, default=None,
                    help="terrain: least still-air clearance (m) of every span above the ground, in [0, 30]; default 5")
    ap.add_argument("--cd", type=float, default=1.0, help="drag coefficient of the conductors, in (0, 2]; default 1.0 (the model's)")
    ap.add_argument("--EA", type=float, default=CHUKAR_EA_DEFAULT, help="axial stiffness of the bundle (N), in (0, 1e10)")
    ap.add_argument("--insulator-mass", type=float, default=INSULATOR_MASS_DEFAULT, help="mass of one string (kg), in (0, 1000]")
    ap.add_argument("--air-density", type=float, default=1.225, help="kg/m^3, in (0.5, 1.5]; Kadaba's value is 1.2253")
    ap.add_argument("--extra-spans", type=int, default=None, help="spans beyond 16/3 and beyond 16/5, in [0, 3]; default 2 "
                    "(prescribed) or 1 (terrain: a second span south of 16/5 hangs into the ground)")
    ap.add_argument("--segments", type=int, default=40, help="segments per span, in [2, 400]")
    ap.add_argument("--dt", type=float, default=None, help="time step (s), in (0, 1], dividing 1 s (terrain: dividing "
                    "0.1 s, compare.py record's block); default 0.05 (prescribed) or 0.025 (terrain: erf.fixed_dt, which "
                    "ERF checks against the CFL limit only at the start, so it must hold for the whole record; the N08 "
                    "flow's adaptive step fell to 0.051 s)")
    ap.add_argument("--time", type=float, default=None, help="length of the run (s), a whole number of seconds in [40, 3600]")
    ap.add_argument("--without-fft", action="store_true", help="erf.use_fft = false, for an ERF built without FFT")
    a = ap.parse_args(argv)
    if a.dt is None:
        a.dt = 0.05 if a.mode == "prescribed" else 0.025
    if a.mode == "prescribed" and a.time is None:
        a.time = 120.0
    if a.extra_spans is None:
        a.extra_spans = 2 if a.mode == "prescribed" else 1
    if a.mode == "prescribed":
        if a.direction is None or a.speed is None:
            ap.error("--mode prescribed needs --direction and --speed")
        if a.flow_deck or a.restart or a.stop_time is not None or a.min_clearance is not None:
            ap.error("--flow-deck, --restart, --stop-time and --min-clearance are for --mode terrain")
        if not 0.0 <= a.direction <= 360.0:
            ap.error("--direction must be in [0, 360] deg")
        if not 0.0 <= a.speed <= 60.0:
            ap.error("--speed must be in [0, 60] m/s")
    else:
        if a.direction is not None or a.speed is not None:
            ap.error("--mode terrain takes its wind from the flow: no --direction or --speed")
        if not a.flow_deck or a.stop_time is None or not a.restart:
            ap.error("--mode terrain needs --flow-deck, --restart and --stop-time")
        if not os.path.isfile(a.flow_deck):
            ap.error("--flow-deck %s is not a file" % a.flow_deck)
        if not os.path.isfile(os.path.join(a.restart, "Header")):
            ap.error("--restart %s is not a checkpoint (no Header)" % a.restart)
        t_chk = checkpoint_time(a.restart)
        if a.stop_time < t_chk + 62.0:
            ap.error("--stop-time %g must be at least 62 s after the checkpoint's time %g s (compare.py record leaves"
                     " out the first 60 s)" % (a.stop_time, t_chk))
        if a.time is not None or a.without_fft:
            ap.error("--time and --without-fft are for --mode prescribed (terrain: --stop-time; the FFT choice is the flow deck's)")
        a.time = None
        a.without_fft = None
        if not 0.0 < a.stop_time <= 1.0e5:
            ap.error("--stop-time must be in (0, 1e5] s")
        if a.min_clearance is None:
            a.min_clearance = 5.0
        if not 0.0 <= a.min_clearance <= 30.0:
            ap.error("--min-clearance must be in [0, 30] m")
    if not 0.0 < a.cd <= 2.0:
        ap.error("--cd must be in (0, 2]")
    if not 0.0 < a.EA < 1.0e10:
        ap.error("--EA must be in (0, 1e10) N")
    if not 0.0 < a.insulator_mass <= 1000.0:
        ap.error("--insulator-mass must be in (0, 1000] kg")
    if not 0.5 < a.air_density <= 1.5:
        ap.error("--air-density must be in (0.5, 1.5] kg/m^3")
    if not 0 <= a.extra_spans <= 3:
        ap.error("--extra-spans must be in [0, 3]")
    if not 2 <= a.segments <= 400:
        ap.error("--segments must be in [2, 400]")
    if not 0.0 < a.dt <= 1.0 or abs(1.0 / a.dt - round(1.0 / a.dt)) > 1.0e-9:
        ap.error("--dt must be in (0, 1] s and divide 1 s (the diagnostics are written every 1 s)")
    if a.mode == "terrain" and abs(0.1 / a.dt - round(0.1 / a.dt)) > 1.0e-9:
        ap.error("--dt must divide 0.1 s in --mode terrain (compare.py record averages the loads over 0.1 s blocks)")
    if a.mode == "prescribed" and (not 40.0 <= a.time <= 3600.0 or a.time != math.floor(a.time)):
        ap.error("--time must be a whole number of seconds in [40, 3600] (the nodes are written every 1 s"
                 " and the loads averaged over the last 20 s)")
    return a


def line_keys(d, a, p, pts, y, H, cat):
    """Append the keys of phase p to the deck lines d: pts are (x, z, label) from north to south, z the
    conductor's attachment (the bottom of the string at a tower, the conductor at a dead end)."""
    k = "conductors.%s." % p
    end_a, towers, end_b = pts[0], pts[1:-1], pts[-1]
    d.append(k + "end_a  = %.3f %.3f %.4f      # %s, dead end" % (end_a[0], y, end_a[1], end_a[2]))
    d.append(k + "towers = " + "  ".join("%.3f %.3f %.4f" % (t[0], y, t[1] + site.STRING_LENGTH) for t in towers)
             + "      # string tops: " + ", ".join(t[2] for t in towers))
    d.append(k + "end_b  = %.3f %.3f %.4f      # %s, dead end" % (end_b[0], y, end_b[1], end_b[2]))
    d.append(k + "stringing_tension = %.1f      # a w with a = %.2f m (low points of Kadaba Fig. 9)" % (H, cat))
    d.append(k + "diameter          = %g" % (site.SUBCONDUCTORS * site.SUB_DIAMETER))
    d.append(k + "mass_per_length   = %g" % (site.SUBCONDUCTORS * site.SUB_MASS))
    d.append(k + "axial_stiffness   = %g" % a.EA)
    d.append(k + "drag_coefficient  = %g" % a.cd)
    d.append(k + "segments          = %d" % a.segments)
    d.append(k + "insulator_length  = %g" % site.STRING_LENGTH)
    d.append(k + "insulator_diameter = %g" % site.STRING_DIAMETER)
    d.append(k + "insulator_mass    = %g" % a.insulator_mass)
    d.append(k + "output_root       = conductors/%s" % p)


def main(argv=None):
    a = parse(argv)
    if a.mode == "terrain":
        return main_terrain(a)
    cat = site.solve_catenary_parameter()
    heights = site.attachment_heights(cat)
    mass = site.SUBCONDUCTORS * site.SUB_MASS
    diameter = site.SUBCONDUCTORS * site.SUB_DIAMETER
    H = cat * mass * site.G                     # bundle's horizontal tension in still air
    z_outer = BASE + site.OUTER_BOTTOM          # outer phases' attachment at 16/4

    cell = 50.0
    n = a.extra_spans
    x0 = 150.0 + n * site.SPAN_NORTH                  # 16/3
    lx = cell * math.ceil((x0 + site.SPAN_NORTH + (n + 1) * site.SPAN_SOUTH + 150.0) / cell)
    ly, lz = 8.0 * cell, 4.0 * cell
    nx, ny, nz = int(round(lx / cell)), 8, 8
    y_mid = 0.5 * ly
    y = {"west": y_mid - site.OUTER_OFFSET, "east": y_mid + site.OUTER_OFFSET, "central": y_mid}
    xs = (x0, x0 + site.SPAN_NORTH, x0 + site.SPAN_NORTH + site.SPAN_SOUTH)
    ux, uy = site.wind_vector(a.direction, a.speed)
    steps = int(math.ceil(a.time / a.dt - 1.0e-9))

    d = []
    d.append("# BPA Moro, John Day-Grizzly line 2, towers 16/3, 16/4 (instrumented), 16/5 (Kadaba 1988 Figs. 8, 9).")
    d.append("# Still air; a uniform %g m/s wind from azimuth %g deg (yaw %.1f deg) handed to every node." % (a.speed, a.direction, site.yaw(a.direction)))
    d.append("# Written by Structures/Exec/MoroLineLoads/make_case.py %s" % " ".join(
        ("--%s" % k.replace("_", "-")) if v is True else "--%s %s" % (k.replace("_", "-"), v)
        for k, v in sorted(vars(a).items()) if k != "out" and v is not False and v is not None))
    d.append("max_step  = %d" % steps)
    d.append("stop_time = %g" % (a.time + 1.0))
    d.append("erf.fixed_dt = %g" % a.dt)
    d.append("")
    d.append("geometry.prob_lo     = 0. 0. 0.")
    d.append("geometry.prob_hi     = %g %g %g" % (lx, ly, lz))
    d.append("amr.n_cell           = %d %d %d" % (nx, ny, nz))
    d.append("amr.max_level        = 0")
    d.append("geometry.is_periodic = 1 1 0")
    d.append("zlo.type = \"SlipWall\"")
    d.append("zhi.type = \"SlipWall\"")
    d.append("")
    d.append("# the air is at rest; the lines take conductors.prescribed_velocity")
    d.append("erf.compressibility_type = Anelastic")
    d.append("erf.timestepping_type    = MidPoint")
    d.append("erf.vert_implicit        = true")
    d.append("erf.use_fft        = %s" % ("false" if a.without_fft else "true"))
    d.append("erf.molec_diff_type = \"None\"")
    d.append("erf.les_type        = \"None\"")
    d.append("erf.init_type = \"uniform\"")
    d.append("erf.prob_name = \"ABL\"")
    d.append("prob.rho_0 = 1.0")
    d.append("prob.T_0   = 300.0")
    d.append("prob.U_0   = 0.0")
    d.append("amrex.fpe_trap_invalid = 0      # AMReX's default; the traps are masked while MoorDyn starts and steps the lines")
    d.append("erf.v            = 1")
    d.append("erf.sum_interval = -1")
    d.append("erf.plot_int_1   = -1")
    d.append("erf.check_file   = chk")
    d.append("erf.check_int    = -1")
    d.append("")
    d.append("erf.structures.model = conductors")
    d.append("conductors.lines = %s" % " ".join(PHASES))
    d.append("conductors.air_density       = %g" % a.air_density)
    d.append("conductors.diagnostics_dir   = conductors")
    d.append("conductors.diagnostics_int   = %d" % int(round(1.0 / a.dt)))
    d.append("conductors.node_output_int   = %d    # moro_loads.py reads the 16/4 string's top segment" % int(round(1.0 / a.dt)))
    d.append("conductors.prescribed_velocity = %.6f %.6f 0." % (ux, uy))
    for p in PHASES:
        h = heights[p]
        z = [z_outer + hk for hk in h]
        k = "conductors.%s." % p
        d.append("")
        d.append("# %s phase: twin Chukar as one line (bundle diameter and mass)" % p)
        # conductor points from north to south: n spans north of 16/3, 16/3, 16/4, 16/5, n spans south of 16/5
        pts = [(xs[0] - j * site.SPAN_NORTH, z[0], "north of 16/3") for j in range(n, 0, -1)]
        pts += [(xs[0], z[0], "16/3"), (xs[1], z[1], "16/4"), (xs[2], z[2], "16/5")]
        pts += [(xs[2] + j * site.SPAN_SOUTH, z[2], "south of 16/5") for j in range(1, n + 1)]
        line_keys(d, a, p, pts, y[p], H, cat)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "inputs"), "w") as f:
        f.write("\n".join(d) + "\n")
    with open(os.path.join(a.out, "case.json"), "w") as f:
        # the string at 16/4 is the (n + 1)-th tower of every line (t<n+1> in <phase>_insulators.dat)
        # every option, so that compare.py can tell whether a finished run matches the deck it would write
        meta = {k: v for k, v in vars(a).items() if k != "out" and v is not None}
        meta["tower_16_4"] = n + 1
        json.dump(meta, f, sort_keys=True)
    print("%s: wind %g m/s from %g deg (u %.3f, v %.3f), Cd %g, %d steps" % (a.out, a.speed, a.direction, ux, uy, a.cd, steps))
    return 0


# keys of the flow deck that the terrain deck sets itself
OWN_KEYS = ("max_step", "stop_time", "erf.fixed_dt", "erf.restart", "erf.structures.model")


def deck_value(lines, key):
    """The last value of key in the deck lines (ParmParse keeps the last), without a trailing comment."""
    val = None
    for ln in lines:
        body = ln.split("#", 1)[0].strip()
        if "=" in body and body.split("=", 1)[0].strip() == key:
            val = body.split("=", 1)[1].strip().strip('"')
    return val


class Ground:
    """The terrain of an ERF text terrain file (nx, ny, the x and the y nodes, then z with y running
    fastest, as ERF reads it), interpolated bilinearly as ERF does; z is above geometry.prob_lo[2]."""

    def __init__(self, path):
        v = open(path).read().split()
        nx, ny = int(v[0]), int(v[1])
        self.x = [float(t) for t in v[2:2 + nx]]
        self.y = [float(t) for t in v[2 + nx:2 + nx + ny]]
        self.z = [float(t) for t in v[2 + nx + ny:2 + nx + ny + nx * ny]]
        if len(self.z) != nx * ny:
            raise SystemExit("make_case: %s holds %d heights, not %d x %d" % (path, len(self.z), nx, ny))
        self.nx, self.ny = nx, ny

    def __call__(self, x, y):
        def bracket(nodes, s):
            if not nodes[0] <= s <= nodes[-1]:
                raise SystemExit("make_case: %g lies outside the terrain's nodes [%g, %g]" % (s, nodes[0], nodes[-1]))
            i = min(max(int((s - nodes[0]) / (nodes[1] - nodes[0])), 0), len(nodes) - 2)
            return i, (s - nodes[i]) / (nodes[i + 1] - nodes[i])
        i, fx = bracket(self.x, x)
        j, fy = bracket(self.y, y)
        z = lambda ii, jj: self.z[ii * self.ny + jj]
        return ((1 - fx) * (1 - fy) * z(i, j) + fx * (1 - fy) * z(i + 1, j)
                + (1 - fx) * fy * z(i, j + 1) + fx * fy * z(i + 1, j + 1))


def span_clearance(ground, y, xa, za, xb, zb, cat, n=200):
    """Least height (m) of the still-air catenary of parameter cat from (xa, za) to (xb, zb) (heights
    above prob_lo) over the ground along the line at y, and where it is."""
    L, dz = xb - xa, zb - za
    # the low point's offset from the span's middle for supports dz apart
    xm = 0.5 * L - cat * math.asinh(dz / (2.0 * cat * math.sinh(L / (2.0 * cat))))
    z0 = za - site.catenary_rise(cat, xm)
    best = (1.0e30, xa)
    for i in range(n + 1):
        s = L * i / n
        c = z0 + site.catenary_rise(cat, s - xm) - ground(xa + s, y)
        if c < best[0]:
            best = (c, xa + s)
    return best


def main_terrain(a):
    """--mode terrain: the flow deck with the three phases on towers standing on its terrain."""
    flow = open(a.flow_deck).read().splitlines()
    src = os.path.dirname(os.path.abspath(a.flow_deck))
    tfile = deck_value(flow, "erf.terrain_file_name")
    if tfile is None or deck_value(flow, "erf.terrain_type") != "StaticFittedMesh":
        raise SystemExit("make_case: the flow deck needs erf.terrain_type = StaticFittedMesh and erf.terrain_file_name")
    tpath = os.path.join(src, tfile)
    meta_t = json.load(open(os.path.join(src, "terrain_moro.json")))
    ground = Ground(tpath)
    x16, y16 = meta_t["tower_16_4_xy"]
    lx = float(deck_value(flow, "geometry.prob_hi").split()[0])
    if abs(float(deck_value(flow, "geometry.prob_lo").split()[2])) > 1.0e-9:
        raise SystemExit("make_case: the flow deck's geometry.prob_lo[2] must be 0 (the terrain is above it)")
    if deck_value(flow, "conductors.prescribed_velocity") is not None:
        raise SystemExit("make_case: the flow deck sets conductors.prescribed_velocity")

    cat = site.solve_catenary_parameter()
    heights = site.attachment_heights(cat)
    H = cat * site.SUBCONDUCTORS * site.SUB_MASS * site.G
    n = a.extra_spans
    xs = (x16 - site.SPAN_NORTH, x16, x16 + site.SPAN_SOUTH)
    x_end_n, x_end_s = xs[0] - n * site.SPAN_NORTH, xs[2] + n * site.SPAN_SOUTH
    if x_end_n <= 0.0 or x_end_s >= lx:
        raise SystemExit("make_case: with --extra-spans %d the line runs from x = %.1f to %.1f m, outside the "
                         "domain's [0, %g] m" % (n, x_end_n, x_end_s, lx))
    band = meta_t.get("blend", 0.0)
    if x_end_n < band or x_end_s > lx - band:
        raise SystemExit("make_case: with --extra-spans %d the line runs from x = %.1f to %.1f m, into the %g m bands"
                         " that prepare_terrain.py blends at the x faces (towers must stand in [%g, %g] m)"
                         % (n, x_end_n, x_end_s, band, band, lx - band))
    y = {"west": y16 - site.OUTER_OFFSET, "east": y16 + site.OUTER_OFFSET, "central": y16}
    # the outer phases' string bottoms at 16/4 stand Fig. 8's 18.3 m above the ground there; every other
    # attachment keeps its Fig. 9 elevation relative to them, measured from the ground under its own tower
    z16 = ground(x16, y16) + site.OUTER_BOTTOM

    d = []
    d.append("# BPA Moro over the Deschutes canyon rim: the flow deck %s with the three phases of the" % os.path.abspath(a.flow_deck))
    d.append("# John Day-Grizzly line 2 on towers 16/3, 16/4 (instrumented) and 16/5 standing on its terrain.")
    d.append("# Written by Structures/Exec/MoroLineLoads/make_case.py %s" % " ".join(
        ("--%s" % k.replace("_", "-")) if v is True else "--%s %s" % (k.replace("_", "-"), v)
        for k, v in sorted(vars(a).items()) if k != "out" and v is not False and v is not None))
    d.append("")
    d.append("# ---- the flow deck ----")
    for ln in flow:
        body = ln.split("#", 1)[0]
        key = body.split("=", 1)[0].strip() if "=" in body else ""
        if key in OWN_KEYS or key.startswith("conductors."):
            continue
        d.append(ln)
    d.append("")
    d.append("# ---- the lines (make_case.py --mode terrain) ----")
    d.append("stop_time = %g" % a.stop_time)
    d.append("max_step  = -1")
    d.append("erf.fixed_dt = %g      # the conductor files are written every step: a steady record of the loads" % a.dt)
    if a.restart:
        d.append("erf.restart = %s      # the flow-only spin-up; the lines start afresh on it" % os.path.abspath(a.restart))
    d.append("erf.structures.model = conductors")
    d.append("conductors.lines = %s" % " ".join(PHASES))
    d.append("conductors.air_density       = %g" % a.air_density)
    d.append("conductors.diagnostics_dir   = conductors")
    d.append("conductors.diagnostics_int   = 1")
    d.append("conductors.node_output_int   = 1    # moro_loads.py reads the 16/4 string's top segment")
    d.append("# the wind at the line nodes is sampled from the flow (no conductors.prescribed_velocity); the lines")
    d.append("# do not act back on it (conductors.drag_on_flow = false, the default)")
    report = []
    for p in PHASES:
        rel = heights[p]
        main = [(xs[i], z16 + rel[i] - ground(xs[i], y[p]), lab) for i, lab in enumerate(("16/3", "16/4", "16/5"))]
        # the extra towers repeat 16/3's (north) or 16/5's (south) height above their own ground
        pts = [(xs[0] - j * site.SPAN_NORTH, main[0][1], "north of 16/3") for j in range(n, 0, -1)]
        pts += main
        pts += [(xs[2] + j * site.SPAN_SOUTH, main[2][1], "south of 16/5") for j in range(1, n + 1)]
        pts = [(x, h, lab, ground(x, y[p])) for (x, h, lab) in pts]
        for (xa, ha, la, ga), (xb, hb, lb, gb) in zip(pts[:-1], pts[1:]):
            c, xc = span_clearance(ground, y[p], xa, ga + ha, xb, gb + hb, cat)
            report.append((p, la, lb, c, xc))
        d.append("")
        d.append("# %s phase: twin Chukar as one line; heights above the ground under each point: %s" % (
            p, ", ".join("%s %.1f m" % (q[2], q[1]) for q in pts if not q[2].startswith(("north", "south")))))
        line_keys(d, a, p, [(q[0], q[1], q[2]) for q in pts], y[p], H, cat)

    for p, la, lb, c, xc in report:
        print("  %-8s %-14s - %-14s least still-air clearance %6.1f m at x = %.0f m" % (p, la, lb, c, xc))
    low = [r for r in report if r[3] < a.min_clearance]
    if low:
        p, la, lb, c, xc = min(low, key=lambda r: r[3])
        raise SystemExit("make_case: the %s phase between %s and %s comes within %.1f m of the ground at x = %.0f m "
                         "in still air (--min-clearance %g; fewer --extra-spans keep the line off the ground "
                         "beyond 16/3 and 16/5)" % (p, la, lb, c, xc, a.min_clearance))
    os.makedirs(a.out, exist_ok=True)
    for f in [tfile] + [deck_value(flow, k) for k in ("ylo.inflow_profile_file", "erf.input_sounding_file")]:
        if f:
            f = f.strip('"')
            if os.path.isabs(f) or os.path.dirname(f):
                raise SystemExit("make_case: the flow deck names %s; its files must sit beside it (plain names), "
                                 "as make_flow.py writes them" % f)
            shutil.copy(os.path.join(src, f), os.path.join(a.out, f))
    with open(os.path.join(a.out, "inputs"), "w") as f:
        f.write("\n".join(d) + "\n")
    with open(os.path.join(a.out, "case.json"), "w") as f:
        meta = {k: v for k, v in vars(a).items() if k != "out" and v is not None}
        meta["tower_16_4"] = n + 1
        meta["time"] = a.stop_time          # moro_loads.read_string: the end time the run must reach
        json.dump(meta, f, sort_keys=True)
    print("%s: lines on the terrain of %s, stop_time %g s, fixed dt %g s" % (a.out, tfile, a.stop_time, a.dt))
    return 0


if __name__ == "__main__":
    sys.exit(main())
