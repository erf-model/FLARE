#!/usr/bin/env python3
"""Write the flow-only deck over the BPA Moro terrain that make_case.py --mode terrain restarts from:
a neutral LES with a power-law wind entering through the west (y-lo) face, perturbation boxes near
that face, the domain periodic along the line (x), and no conductors.

    python3 make_flow.py --out DIR --terrain TERRAIN_DIR --direction 263 --speed 15.9
                         [--alpha 0.14] [--stop-time 1200] [--check-per 300]

TERRAIN_DIR holds terrain_moro.txt and terrain_moro.json from prepare_terrain.py. --speed is the
wind at 34.7 m (Kadaba's anemometer height) above the inflow face; the power law
U (z / 34.7)^alpha holds up to --z-cap and is constant above. The wind at tower 16/4 is faster than
at the inflow (the line stands on the canyon's east rim), so --speed is set by trial to give the
record's speed at 16/4; columns.py reads it. For record N08 (21.4 m/s at 16/4) on the terrain of the
README, 15.9 m/s gives 21.9 m/s over t = 660-1200 s.

Two full-depth columns are logged every step (erf.sample_line_real; read by columns.py): col_t164 at
tower 16/4 and col_apron on the flat apron downstream of the perturbation boxes.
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

Z_REF = 34.7    # m, Kadaba's anemometer on tower 16/4 (Table 3)


def check_range(ap, name, value, lo, hi, lo_open=False):
    if value < lo or value > hi or (lo_open and value == lo):
        ap.error("--%s must be in %s%g, %g], not %g" % (name, "(" if lo_open else "[", lo, hi, value))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--terrain", required=True, help="directory of prepare_terrain.py's terrain_moro.txt and .json")
    ap.add_argument("--direction", type=float, required=True,
                    help="azimuth the wind comes from (deg), in [0, 360); the wind must enter through the west face")
    ap.add_argument("--speed", type=float, required=True, help="wind at 34.7 m above the inflow face (m/s), in (0, 60]")
    ap.add_argument("--alpha", type=float, default=0.14,
                    help="power-law exponent, in [0, 0.5]; default 0.14, Kadaba's average (p. 65; Table 7 gives 0.11 to "
                         "0.18 for N15-N23 and none for N08)")
    ap.add_argument("--z-cap", type=float, default=600.0, help="height above which the wind is constant (m), in (34.7, 2000]")
    ap.add_argument("--z0", type=float, default=0.05, help="roughness length (m), in (0, 1]; default 0.05")
    ap.add_argument("--nz", type=int, default=64, help="cells in z, in [16, 256]")
    ap.add_argument("--dz0", type=float, default=5.0, help="first cell's height (m), in (0, 50]")
    ap.add_argument("--ztop", type=float, default=2000.0, help="domain top above the floor (m), in (1000, 5000]")
    ap.add_argument("--stop-time", type=float, default=1200.0, help="s, in (0, 1e5]")
    ap.add_argument("--check-per", type=float, default=300.0, help="checkpoint interval (s), in (0, 1e5]")
    ap.add_argument("--cfl", type=float, default=0.45, help="in (0, 0.8]")
    ap.add_argument("--blocking-factor", type=int, default=4, help="in {2, 4, 8, 16}")
    ap.add_argument("--box-dims", type=int, nargs=3, default=[4, 4, 12], metavar=("NX", "NY", "NZ"),
                    help="perturbation box size in cells, each in [1, 64]")
    ap.add_argument("--box-layers", type=int, default=2, help="perturbation box layers, in [1, 8]")
    ap.add_argument("--box-offset", type=int, default=1, help="cells between the inflow face and the boxes, in [0, 16]")
    a = ap.parse_args(argv)
    check_range(ap, "direction", a.direction, 0.0, 360.0)
    if a.direction == 360.0:
        ap.error("--direction must be in [0, 360)")
    check_range(ap, "speed", a.speed, 0.0, 60.0, lo_open=True)
    check_range(ap, "alpha", a.alpha, 0.0, 0.5)
    check_range(ap, "z-cap", a.z_cap, Z_REF, 2000.0, lo_open=True)
    check_range(ap, "z0", a.z0, 0.0, 1.0, lo_open=True)
    check_range(ap, "nz", a.nz, 16, 256)
    check_range(ap, "dz0", a.dz0, 0.0, 50.0, lo_open=True)
    check_range(ap, "ztop", a.ztop, 1000.0, 5000.0, lo_open=True)
    check_range(ap, "stop-time", a.stop_time, 0.0, 1.0e5, lo_open=True)
    check_range(ap, "check-per", a.check_per, 0.0, 1.0e5, lo_open=True)
    check_range(ap, "cfl", a.cfl, 0.0, 0.8, lo_open=True)
    if a.blocking_factor not in (2, 4, 8, 16):
        ap.error("--blocking-factor must be 2, 4, 8 or 16")
    for n in a.box_dims:
        check_range(ap, "box-dims", n, 1, 64)
    check_range(ap, "box-layers", a.box_layers, 1, 8)
    check_range(ap, "box-offset", a.box_offset, 0, 16)
    if a.nz * a.dz0 >= a.ztop:
        ap.error("--nz x --dz0 must be below --ztop (the grid is stretched upwards)")

    tfile = os.path.join(a.terrain, "terrain_moro.txt")
    jfile = os.path.join(a.terrain, "terrain_moro.json")
    for f in (tfile, jfile):
        if not os.path.isfile(f):
            ap.error("--terrain: %s not found (prepare_terrain.py writes it)" % f)
    with open(jfile) as f:
        meta = json.load(f)
    if meta.get("x_faces") != "periodic":
        ap.error("--terrain: the x faces must be periodic (prepare_terrain.py --x-faces periodic)")
    lx, ly, dx = meta["length_x"], meta["length_y"], meta["dx"]
    nx, ny = int(round(lx / dx)), int(round(ly / dx))
    for n, name in ((nx, "x"), (ny, "y"), (a.nz, "z")):
        if n % a.blocking_factor:
            ap.error("--blocking-factor %d does not divide the %d cells in %s" % (a.blocking_factor, n, name))

    to = math.radians((a.direction + 180.0) % 360.0)   # the azimuth the wind blows towards
    ex = math.cos(to - math.radians(site.LINE_TOWARD_SOUTH))
    ey = math.cos(to - math.radians(site.LINE_TOWARD_SOUTH - 90.0))
    if ey <= 0.0:
        ap.error("--direction %g: the wind must blow from the west face (y-lo) towards the east" % a.direction)

    def U(z):
        return a.speed * (min(max(z, 0.0), a.z_cap) / Z_REF) ** a.alpha

    os.makedirs(a.out, exist_ok=True)
    shutil.copy(tfile, os.path.join(a.out, "terrain_moro.txt"))
    shutil.copy(jfile, os.path.join(a.out, "terrain_moro.json"))
    zs = [0.0, 1.0, 2.0, 5.0] + [10.0 * k for k in range(1, int(a.ztop / 10.0) + 2)]
    with open(os.path.join(a.out, "inflow_profile.txt"), "w") as f:
        f.write("# z u v T\n")
        for z in zs:
            f.write("%g %.5f %.5f 300.0\n" % (z, U(z) * ex, U(z) * ey))
    with open(os.path.join(a.out, "input_sounding"), "w") as f:
        f.write("1000.0 300.0 0.0\n")
        for z in zs[1:]:
            f.write("%g 300.0 0.0 %.5f %.5f\n" % (z, U(z) * ex, U(z) * ey))

    x16, y16 = meta["tower_16_4_xy"]
    yap = meta.get("inflow_apron", 0.0) + 0.5 * meta.get("inflow_blend", 0.0)   # downstream of the boxes
    d = f"""# Written by Structures/Exec/MoroLineLoads/make_flow.py: flow only over the Moro terrain,
# wind from {a.direction:g} deg, {a.speed:g} m/s at 34.7 m above the inflow face, alpha {a.alpha:g}
max_step  = -1
stop_time = {a.stop_time:g}

geometry.prob_lo     = 0. 0. 0.
geometry.prob_hi     = {lx:g} {ly:g} {a.ztop:g}
amr.n_cell           = {nx} {ny} {a.nz}
amr.max_grid_size    = 64 64 {a.nz}      # boxes keep the full depth (no split in z)
amr.blocking_factor  = {a.blocking_factor}
geometry.is_periodic = 1 0 0
erf.initial_dz       = {a.dz0:g}      # the stretching ratio is solved to close on prob_hi[2]

erf.terrain_type      = StaticFittedMesh
erf.terrain_file_name = "terrain_moro.txt"
erf.terrain_smoothing = 0
erf.wall_dist_type    = terrain_height

erf.compressibility_type   = Anelastic
erf.terrain_poisson_solver = mlmg
erf.timestepping_type      = MidPoint
erf.cfl                    = {a.cfl:g}
erf.diffusive_dt_check     = true

zlo.type = "surface_layer"
erf.most.z0 = {a.z0:g}
erf.most.pot_surf_temp = 300.0
zhi.type = "SlipWall"
ylo.type = "Inflow"
ylo.inflow_profile = "file"
ylo.inflow_profile_file = "inflow_profile.txt"
yhi.type = "Outflow"

erf.init_type = "input_sounding"
erf.input_sounding_file = "input_sounding"
erf.input_sounding_wind_above_ground = true
erf.input_sounding_theta_above_ground = true

erf.perturbation_type = "Source"
erf.perturbation_direction = 0 1 0 0 0 0
erf.perturbation_box_dims = {a.box_dims[0]} {a.box_dims[1]} {a.box_dims[2]}
erf.perturbation_layers = {a.box_layers}
erf.perturbation_offset = {a.box_offset}
erf.perturbation_nondimensional = 0.042
erf.perturbation_T_infinity = 300.0
erf.fix_random_seed = 1

erf.dycore_horiz_adv_type  = "Upwind_5th"
erf.dycore_vert_adv_type   = "Upwind_3rd"
erf.dryscal_horiz_adv_type = "Upwind_5th"
erf.dryscal_vert_adv_type  = "Upwind_3rd"
erf.molec_diff_type = "None"
erf.les_type        = "Deardorff"
erf.use_gravity     = true
erf.use_coriolis    = false
erf.rayleigh_damp_W   = true
erf.rayleigh_dampcoef = 0.2
erf.rayleigh_zdamp    = 400.

erf.sum_interval = 1    # the column logs below are written at this cadence (every step)
erf.v  = 1
amr.v  = 1
amr.max_level = 0
erf.check_file = chk
erf.check_per  = {a.check_per:g}
erf.plot_file_1 = plt
erf.plot_per_1  = 150.0
erf.plot_vars_1 = x_velocity y_velocity z_velocity KE z_phys

# full-depth columns (conserved state, u, v, w, SGS stresses) logged every erf.sum_interval steps:
# tower 16/4, and the flat apron downstream of the perturbation boxes
erf.sample_line_real = {x16:g} {y16:g} 0.  {x16:g} {yap:g} 0.
erf.sample_line_log  = col_t164 col_apron
"""
    with open(os.path.join(a.out, "inputs"), "w") as f:
        f.write(d)
    print("make_flow: wrote %s: %d x %d x %d cells; wind towards (x, y) = (%.3f, %.3f)" % (a.out, nx, ny, a.nz, ex, ey))
    return 0


if __name__ == "__main__":
    sys.exit(main())
