#!/usr/bin/env python3
"""Wind at a column log of make_flow.py's deck (erf.sample_line_real): mean speed, direction and
turbulence intensity at heights above the ground, over a time window, beside the record's values at
34.7 m (Kadaba 1988, Table 3: speed and direction; Table 8: turbulence intensity).

    python3 columns.py RUN_DIR [--log col_t164] [--t0 600] [--t1 1200] [--heights 10 15.7 23.8 34.7]
                       [--record N08] [--distance-constant 4.6] [--fextract path/to/amrex_fextract]

The log row is: time, then each variable over the column bottom to top: the conserved components,
x_velocity, y_velocity, z_velocity and six SGS stresses. The column's cell-centre heights come from
z_phys in the run's first plotfile (amrex_fextract, built with AMReX's Tools/Plotfile; found on the
PATH or given with --fextract).

The statistics are time averages: each sample stands for the time to the next one, so a run with an
adaptive dt is not weighted towards its short steps. Turbulence intensity is the standard deviation
of the horizontal speed over its mean. --distance-constant L (m) first passes the speed through the
first-order response of a propeller anemometer, tau = L / U (Kadaba's propeller-vanes, distance
constant 4.6 m, thesis p. 46); 0 leaves it out.

Directions are azimuths the wind comes from, with the case frame's +x along the line towards 16/5.
"""
import argparse
import glob
import math
import os
import re
import shutil
import subprocess
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import moro_site as site  # noqa: E402

X_AZ = site.LINE_TOWARD_SOUTH
Y_AZ = site.LINE_TOWARD_SOUTH - 90.0
ADVECTED_VARS = 9    # x, y, z velocity and six SGS stresses after the conserved components


def column_heights(fextract, plotfile, x, y, nz):
    """Cell-centre heights (m above the floor) of the column through (x, y), from z_phys."""
    out = subprocess.run([fextract, "-d", "2", "-v", "z_phys", "-s", "/dev/stdout",
                          "-x", repr(x), "-y", repr(y), plotfile],
                         capture_output=True, text=True, check=True).stdout
    rows = [r.split() for r in out.splitlines() if r.strip() and not r.lstrip().startswith(("#", "slicing"))]
    z = np.array([float(r[1]) for r in rows])
    if len(z) != nz:
        raise SystemExit("columns: the z_phys column of %s has %d cells, the deck %d" % (plotfile, len(z), nz))
    return z


def weighted_stats(t, s):
    """Time-weighted mean and standard deviation of samples s at times t (sample and hold)."""
    w = np.diff(t)
    s = s[:-1]
    m = float(np.sum(w * s) / np.sum(w))
    sd = float(math.sqrt(np.sum(w * (s - m) ** 2) / np.sum(w)))
    return m, sd


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run")
    ap.add_argument("--log", default="col_t164", help="one of the deck's erf.sample_line_log names")
    ap.add_argument("--t0", type=float, default=0.0, help="window start (s)")
    ap.add_argument("--t1", type=float, default=1.0e30, help="window end (s)")
    ap.add_argument("--heights", type=float, nargs="+", default=[10.0, 15.7, 23.8, 34.7],
                    help="heights above the ground (m), each in (0, 500]")
    ap.add_argument("--record", default="N08", help="record whose 34.7 m wind is printed beside; default N08")
    ap.add_argument("--distance-constant", type=float, default=4.6, help="m, in [0, 50]; default 4.6")
    ap.add_argument("--fextract", default=None, help="amrex_fextract; default: found on the PATH")
    a = ap.parse_args(argv)
    if not 0.0 <= a.distance_constant <= 50.0:
        ap.error("--distance-constant must be in [0, 50]")
    if not a.t1 > a.t0:
        ap.error("--t1 must be after --t0")
    for h in a.heights:
        if not 0.0 < h <= 500.0:
            ap.error("--heights must each be in (0, 500]")
    fextract = a.fextract or shutil.which("amrex_fextract")
    if not fextract or not os.path.isfile(fextract):
        ap.error("amrex_fextract not found: build AMReX's Tools/Plotfile and pass --fextract")
    records = {r["record"]: r for r in site.read_records()}
    if a.record not in records:
        ap.error("--record %s is not in moro_records.csv" % a.record)
    rec = records[a.record]

    with open(os.path.join(a.run, "inputs")) as f:
        inputs = f.read()
    nz = int(re.search(r"amr.n_cell\s*=\s*\d+\s+\d+\s+(\d+)", inputs).group(1))
    logs = re.search(r"erf.sample_line_log\s*=\s*(.*)", inputs).group(1).split("#")[0].split()
    pts = [float(v) for v in re.search(r"erf.sample_line_real\s*=\s*(.*)", inputs).group(1).split("#")[0].split()]
    if a.log not in logs:
        ap.error("--log %s is not one of the deck's logs %s" % (a.log, " ".join(logs)))
    k = logs.index(a.log)
    x, y = pts[3 * k], pts[3 * k + 1]
    plots = sorted(glob.glob(os.path.join(a.run, "plt[0-9]*")), key=lambda p: int(re.sub(r"\D", "", os.path.basename(p).split(".")[0])))
    plots = [p for p in plots if re.fullmatch(r"plt\d+", os.path.basename(p))]
    if not plots:
        raise SystemExit("columns: no plotfile in %s for the column's heights" % a.run)

    data = np.loadtxt(os.path.join(a.run, a.log), ndmin=2)
    nvar = (data.shape[1] - 1) // nz
    if nvar * nz + 1 != data.shape[1] or nvar <= ADVECTED_VARS:
        raise SystemExit("columns: %d columns is not 1 + n x %d with n > %d" % (data.shape[1], nz, ADVECTED_VARS))
    ncons = nvar - ADVECTED_VARS
    while len(data) > 1 and data[-1, 0] <= data[-2, 0]:   # ERF logs its end time twice after a shortened last step
        data = data[:-1]
    t = data[:, 0]
    sel = (t >= a.t0) & (t <= a.t1)
    t = t[sel]
    if len(t) < 3:
        raise SystemExit("columns: fewer than 3 samples in [%g, %g]" % (a.t0, a.t1))
    if np.any(np.diff(t) <= 0.0):
        raise SystemExit("columns: the times in %s are not increasing in the window (a restart that"
                         " appended over earlier times?)" % a.log)

    def block(v):
        return data[sel, 1 + v * nz: 1 + (v + 1) * nz]
    u, v, w = block(ncons), block(ncons + 1), block(ncons + 2)
    zc = column_heights(fextract, plots[0], x, y, nz)
    ground = zc[0] - 0.5 * (zc[1] - zc[0])     # the bottom node, half the first cell below its centre
    agl = zc - ground

    print("%s at (%.0f, %.0f): %d samples, t = %.1f to %.1f s, ground %.1f m above the floor"
          % (a.log, x, y, len(t), t[0], t[-1], ground))
    print("%8s %8s %8s %8s %8s %8s" % ("z_agl", "U mean", "dir", "TI", "TI filt", "w mean"))
    for h in a.heights:
        ui = np.array([np.interp(h, agl, r) for r in u])
        vi = np.array([np.interp(h, agl, r) for r in v])
        wi = np.array([np.interp(h, agl, r) for r in w])
        s = np.hypot(ui, vi)
        U, sd = weighted_stats(t, s)
        um, vm, wm = (weighted_stats(t, q)[0] for q in (ui, vi, wi))
        east = um * math.sin(math.radians(X_AZ)) + vm * math.sin(math.radians(Y_AZ))
        north = um * math.cos(math.radians(X_AZ)) + vm * math.cos(math.radians(Y_AZ))
        dirn = (math.degrees(math.atan2(east, north)) + 180.0) % 360.0
        tif = float("nan")
        if a.distance_constant > 0.0:
            f = np.empty_like(s)
            f[0] = s[0]
            for i in range(1, len(s)):
                tau = a.distance_constant / max(f[i - 1], 0.5)
                f[i] = f[i - 1] + (s[i] - f[i - 1]) * (1.0 - math.exp(-(t[i] - t[i - 1]) / tau))
            fm, fsd = weighted_stats(t, f)
            tif = fsd / fm
        print("%8.1f %8.2f %8.1f %8.3f %8.3f %8.2f" % (h, U, dirn, sd / U, tif, wm))
    print("%s at 34.7 m (Kadaba Tables 3, 8): %.1f m/s from %.0f deg, turbulence intensity %.2f"
          % (a.record, rec["speed_34p7"], rec["dir_34p7"], rec["ti_34p7"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
