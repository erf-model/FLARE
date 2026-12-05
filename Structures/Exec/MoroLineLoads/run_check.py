#!/usr/bin/env python3
"""Check the steady BPA Moro decks against Kadaba's published geometry and closed-form force balances, and
print the measured loads beside them (used by the CTest MoroLineLoads_Steady).

    python3 run_check.py --exe path/to/flare --out check [--launcher "mpiexec -n 1"] [--without-fft] [--keep]

Three runs of make_case.py --mode prescribed; the loads are those of the 16/4 string's top segment
(moro_loads.read_string):
  still    no wind. The vertical load of every phase must equal the conductor between the low points
           of Kadaba's Fig. 9 (its unstretched arc) plus three quarters of the string
           (moro_loads.expected_vertical) to within 0.1 %, and the transverse load must vanish
           (below 1 N).
  N08      record N08's mean wind at 15.7 m, 19.3 m/s from 263 deg (yaw 1 deg; Kadaba Tables 3, 15).
           The west and east transverse loads must be eastward, as Kadaba's Table 9, and within 0.5 %
           of the closed form (moro_loads.expected_transverse): the drag on half the arcs either side,
           three quarters of the string's, and the pull of the bundle's tension towards the
           neighbouring strings, which swing further.
  N05      record N05's mean wind at 23.8 m, 15.0 m/s from 93 deg (yaw 11 deg). The central phase's load
           must be westward, as Table 9, and within 0.5 % of the closed form with cos^2 of the yaw.
The runs lie within 0.01 % (vertical) and 0.2 % (transverse) of the closed forms.

The run's loads are printed beside Kadaba's Table 9 for information; they are not checked here
(compare.py tabulates all records).
"""
import argparse
import os
import shlex
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import moro_loads as L  # noqa: E402
import moro_site as site  # noqa: E402

AIR = 1.225
INSULATOR_MASS = 150.0
CD = 1.0
CASES = (
    # name, direction (deg), speed (m/s), the phases checked, the record
    ("still", 263.0, 0.0, ("west", "east", "central"), None),
    ("N08", 263.0, 19.3, ("west", "east"), "N08"),
    ("N05", 93.0, 15.0, ("central",), "N05"),
)
VERTICAL_TOL = 0.001
TRANSVERSE_TOL = 0.005


def run_case(a, name, direction, speed):
    run = os.path.join(a.out, name)
    cmd = [sys.executable, "-I", os.path.join(HERE, "make_case.py"), "--out", run, "--mode", "prescribed",
           "--direction", str(direction), "--speed", str(speed), "--cd", str(CD),
           "--insulator-mass", str(INSULATOR_MASS), "--air-density", str(AIR)]
    if a.without_fft:
        cmd.append("--without-fft")
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    launch = shlex.split(a.launcher)
    with open(os.path.join(run, "log"), "w") as log:
        r = subprocess.run(launch + [os.path.abspath(a.exe), "inputs"], cwd=run, stdout=log, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        raise SystemExit("run_check: %s failed (exit %d), see %s/log" % (name, r.returncode, run))
    return run


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--exe", required=True, help="FLARE executable built with ERF_ENABLE_STRUCTURES and MoorDyn-C")
    ap.add_argument("--out", required=True, help="directory for the runs; new, empty, or holding only an earlier check's runs")
    ap.add_argument("--launcher", default="", help='prefix of every run, e.g. "mpiexec -n 1"')
    ap.add_argument("--without-fft", action="store_true", help="erf.use_fft = false, for an ERF built without FFT")
    ap.add_argument("--keep", action="store_true", help="keep the runs after a pass")
    a = ap.parse_args(argv)
    exe = shutil.which(a.exe) or a.exe
    if not os.path.isfile(exe):
        ap.error("--exe: %s is not a file" % a.exe)
    a.exe = os.path.abspath(exe)
    names = [c[0] for c in CASES]

    def own_run(n):
        # a run directory of this check: one of its names, a real directory, with make_case's case.json
        p = os.path.join(a.out, n)
        return n in names and os.path.isdir(p) and not os.path.islink(p) and os.path.isfile(os.path.join(p, "case.json"))
    if os.path.isdir(a.out):
        stray = [n for n in os.listdir(a.out) if not own_run(n)]
        if stray:
            ap.error("--out: %s holds %s besides this check's runs; give a new or empty directory"
                     % (a.out, ", ".join(sorted(stray)[:3])))
        for n in os.listdir(a.out):       # an earlier failed check's runs
            shutil.rmtree(os.path.join(a.out, n))
    os.makedirs(a.out, exist_ok=True)
    records = {r["record"]: r for r in site.read_records()}

    failures = []
    for name, direction, speed, phases, rec in CASES:
        run = run_case(a, name, direction, speed)
        for p in phases:
            s = L.read_string(run, p)
            if speed == 0.0:
                e = L.expected_vertical(p, AIR, INSULATOR_MASS, s["EA"])
                rel = s["vertical"] / e - 1.0
                ok = abs(rel) <= VERTICAL_TOL and abs(s["transverse"]) < 1.0
                print("%-5s %-7s vertical %9.1f N, conductor between the Fig. 9 low points (%.1f m apart) and string %9.1f N (%+.2f %%); transverse %.2f N  %s"
                      % (name, p, s["vertical"], L.weight_span(p), e, 100.0 * rel, s["transverse"], "ok" if ok else "FAIL"))
            else:
                e = L.expected_transverse(speed, direction, CD, AIR, s, p)
                rel = s["transverse"] / e - 1.0
                measured = records[rec][p + "_mean"] * 1000.0
                # the direction is checked against the measured load's, independent of moro_site.wind_vector
                ok = abs(rel) <= TRANSVERSE_TOL and s["transverse"] * measured > 0.0
                print("%-5s %-7s transverse %8.1f N, closed form %8.1f N (%+.2f %%), swing %.2f deg  %s;"
                      " Kadaba Table 9: %8.1f N (run / measured %.2f)"
                      % (name, p, s["transverse"], e, 100.0 * rel, s["swing"], "ok" if ok else "FAIL", measured,
                         s["transverse"] / measured))
            if not ok:
                failures.append("%s %s" % (name, p))
    if failures:
        print("MoroLineLoads: FAILED: " + ", ".join(failures))
        return 1
    print("MoroLineLoads: all checks hold")
    if not a.keep:
        for name in names:
            shutil.rmtree(os.path.join(a.out, name))
        if not os.listdir(a.out):
            os.rmdir(a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
