#!/usr/bin/env python3
"""Write a deck of the BPA Moro line-load case: the west, east and central twin-Chukar phases of the
John Day-Grizzly line 2 from tower 16/3 over the instrumented tower 16/4 to tower 16/5 (Kadaba 1988,
Figs. 8 and 9; geometry in moro_site.py).

    python3 make_case.py --out run_dir --mode prescribed --direction 263 --speed 19.3

--mode prescribed  The air is at rest and every line node takes a uniform wind of --speed (m/s) from
                   the azimuth --direction (deg) (conductors.prescribed_velocity). Kadaba's analysis
                   hands the outer phases the mean wind at 15.7 m and the central phase the wind at
                   23.8 m (Table 15), so run_check.py and compare.py write one deck per height and
                   take each phase from its own.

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

Ground: flat, with the outer phases' string bottoms at 16/4 48.3 m above it (Fig. 8's 18.3 m plus 30 m),
so every span clears it in still air (the lowest point, in the extra spans south of 16/5, about 25 m up).
The wind is uniform, so the height does not change the load.
"""
import argparse
import json
import math
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import moro_site as site  # noqa: E402

PHASES = ("west", "east", "central")
BASE = 30.0                     # m, extra height of the whole line above the flat ground
CHUKAR_EA_DEFAULT = 1.26e8      # N, bundle; see the module docstring
INSULATOR_MASS_DEFAULT = 150.0  # kg, one string; not given by Kadaba


def parse(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--mode", choices=("prescribed",), required=True)
    ap.add_argument("--direction", type=float, required=True, help="azimuth the wind comes from (deg), in [0, 360]")
    ap.add_argument("--speed", type=float, required=True, help="uniform wind (m/s), in [0, 60]")
    ap.add_argument("--cd", type=float, default=1.0, help="drag coefficient of the conductors, in (0, 2]; default 1.0 (the model's)")
    ap.add_argument("--EA", type=float, default=CHUKAR_EA_DEFAULT, help="axial stiffness of the bundle (N), in (0, 1e10)")
    ap.add_argument("--insulator-mass", type=float, default=INSULATOR_MASS_DEFAULT, help="mass of one string (kg), in (0, 1000]")
    ap.add_argument("--air-density", type=float, default=1.225, help="kg/m^3, in (0.5, 1.5]; Kadaba's value is 1.2253")
    ap.add_argument("--extra-spans", type=int, default=2, help="spans beyond 16/3 and beyond 16/5, in [0, 3]")
    ap.add_argument("--segments", type=int, default=40, help="segments per span, in [2, 400]")
    ap.add_argument("--dt", type=float, default=0.05, help="time step (s), in (0, 1], dividing 1 s")
    ap.add_argument("--time", type=float, default=120.0, help="length of the run (s), a whole number of seconds in [40, 3600]")
    ap.add_argument("--without-fft", action="store_true", help="erf.use_fft = false, for an ERF built without FFT")
    a = ap.parse_args(argv)
    if not 0.0 <= a.direction <= 360.0:
        ap.error("--direction must be in [0, 360] deg")
    if not 0.0 <= a.speed <= 60.0:
        ap.error("--speed must be in [0, 60] m/s")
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
    if not 40.0 <= a.time <= 3600.0 or a.time != math.floor(a.time):
        ap.error("--time must be a whole number of seconds in [40, 3600] (the nodes are written every 1 s"
                 " and the loads averaged over the last 20 s)")
    return a


def main(argv=None):
    a = parse(argv)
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
        for k, v in sorted(vars(a).items()) if k != "out" and v is not False))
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
        end_a, towers, end_b = pts[0], pts[1:-1], pts[-1]
        d.append(k + "end_a  = %.3f %.3f %.4f      # %s, dead end" % (end_a[0], y[p], end_a[1], end_a[2]))
        d.append(k + "towers = " + "  ".join("%.3f %.3f %.4f" % (t[0], y[p], t[1] + site.STRING_LENGTH) for t in towers)
                 + "      # string tops: " + ", ".join(t[2] for t in towers))
        d.append(k + "end_b  = %.3f %.3f %.4f      # %s, dead end" % (end_b[0], y[p], end_b[1], end_b[2]))
        d.append(k + "stringing_tension = %.1f      # a w with a = %.2f m (low points of Kadaba Fig. 9)" % (H, cat))
        d.append(k + "diameter          = %g" % diameter)
        d.append(k + "mass_per_length   = %g" % mass)
        d.append(k + "axial_stiffness   = %g" % a.EA)
        d.append(k + "drag_coefficient  = %g" % a.cd)
        d.append(k + "segments          = %d" % a.segments)
        d.append(k + "insulator_length  = %g" % site.STRING_LENGTH)
        d.append(k + "insulator_diameter = %g" % site.STRING_DIAMETER)
        d.append(k + "insulator_mass    = %g" % a.insulator_mass)
        d.append(k + "output_root       = conductors/%s" % p)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "inputs"), "w") as f:
        f.write("\n".join(d) + "\n")
    with open(os.path.join(a.out, "case.json"), "w") as f:
        # the string at 16/4 is the (n + 1)-th tower of every line (t<n+1> in <phase>_insulators.dat)
        # every option, so that compare.py can tell whether a finished run matches the deck it would write
        meta = {k: v for k, v in vars(a).items() if k != "out"}
        meta["tower_16_4"] = n + 1
        json.dump(meta, f, sort_keys=True)
    print("%s: wind %g m/s from %g deg (u %.3f, v %.3f), Cd %g, %d steps" % (a.out, a.speed, a.direction, ux, uy, a.cd, steps))
    return 0


if __name__ == "__main__":
    sys.exit(main())
