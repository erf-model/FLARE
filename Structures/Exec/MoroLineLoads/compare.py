#!/usr/bin/env python3
"""Run the steady BPA Moro decks for Kadaba's records and tabulate the transverse loads against his
Table 9 (Kadaba 1988, Texas Tech PhD thesis, hdl.handle.net/2346/10112).

    python3 compare.py run  --exe path/to/flare --out steady [--records cf|all] [--cd 1.0]
                            [--launcher "mpiexec -n 1"] [--without-fft]
    python3 compare.py table --out steady

A run directory already finished (a "done" marker) is kept only if every option of its case.json
matches the deck this call would write; otherwise compare.py stops and names it, so that runs made
with another drag coefficient or air density are never tabulated as this one's.

For every record two decks: the outer phases take the mean wind at 15.7 m and the central phase the
wind at 23.8 m (Table 15), both from the record's direction at 34.7 m (Table 3). `table` writes
steady/results.csv and prints, per record and phase:
- the run's mean transverse load at the 16/4 string's top (last 20 s of 120 s) and Kadaba's mean;
- run / measured;
- cd_match: the conductors' drag coefficient that would give the measured load, with the string's
  drag and the pull towards the neighbouring strings kept as they are,
  Cd (measured - rest) / (run - rest), where rest is the part of the run's load not proportional to Cd
  (moro_loads.expected_transverse with Cd = 0);
- Kadaba's effective force coefficient (Table 10; records with yaw <= 22 deg).
"""
import argparse
import csv
import json
import math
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
import make_case  # noqa: E402

AIR = 1.225
PHASES = ("west", "east", "central")


def decks(records):
    for r in records:
        yield r, "outer", r["v_15p7"]
        yield r, "central", r["v_23p8"]


def deck_args(a, rd, r, speed):
    args = ["--out", rd, "--mode", "prescribed", "--direction", str(r["dir_34p7"]), "--speed", str(speed),
            "--cd", str(a.cd), "--air-density", str(AIR)]
    if a.without_fft:
        args.append("--without-fft")
    return args


def run(a):
    records = site.read_records()
    if a.records == "cf":
        records = site.cf_records(records)
    # Every finished run is checked against this call's options before anything is written, so a
    # refused call leaves compare.json, and the runs it describes, as they were.
    todo = []
    for r, height, speed in decks(records):
        rd = os.path.join(a.out, "%s_%s" % (r["record"], height))
        args = deck_args(a, rd, r, speed)
        if os.path.exists(os.path.join(rd, "done")):
            want = {k: v for k, v in vars(make_case.parse(args)).items() if k != "out"}
            with open(os.path.join(rd, "case.json")) as f:
                have = {k: v for k, v in json.load(f).items() if k != "tower_16_4"}
            if have != want:
                diff = sorted(k for k in set(have) | set(want) if have.get(k) != want.get(k))
                raise SystemExit("compare: %s was run with other options (%s); give another --out" % (rd, ", ".join(diff)))
            continue
        todo.append((r, height, rd, args))
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "compare.json"), "w") as f:
        json.dump({"cd": a.cd, "records": [r["record"] for r in records]}, f)
    launch = shlex.split(a.launcher)
    for r, height, rd, args in todo:
        subprocess.run([sys.executable, "-I", os.path.join(HERE, "make_case.py")] + args, check=True, stdout=subprocess.DEVNULL)
        with open(os.path.join(rd, "log"), "w") as log:
            p = subprocess.run(launch + [os.path.abspath(a.exe), "inputs"], cwd=rd, stdout=log, stderr=subprocess.STDOUT)
        missing = [q for q in PHASES if not os.path.exists(os.path.join(rd, "conductors", q + "_nodes.dat"))]
        if p.returncode != 0 or missing:
            raise SystemExit("compare: %s failed (exit %d), see %s/log" % (rd, p.returncode, rd))
        open(os.path.join(rd, "done"), "w").close()
        print("%s %s done" % (r["record"], height), flush=True)
    return table(a)


def table(a):
    path = os.path.join(a.out, "compare.json")
    if not os.path.exists(path):
        raise SystemExit("compare: %s not found; run `compare.py run` first" % path)
    with open(path) as f:
        meta = json.load(f)
    cd = meta["cd"]
    records = {r["record"]: r for r in site.read_records()}
    rows = []
    for name in meta["records"]:
        r = records[name]
        for p in PHASES:
            height = "central" if p == "central" else "outer"
            speed = r["v_23p8"] if p == "central" else r["v_15p7"]
            rd = os.path.join(a.out, "%s_%s" % (name, height))
            if not os.path.exists(os.path.join(rd, "done")):
                raise SystemExit("compare: %s has not finished (no done marker); rerun `compare.py run` with"
                                 " compare.json's options (Cd %g)" % (rd, cd))
            with open(os.path.join(rd, "case.json")) as f:
                case = json.load(f)
            if case["cd"] != cd or case["air_density"] != AIR:
                raise SystemExit("compare: %s has Cd %g and air density %g, not compare.json's %g and %g"
                                 % (rd, case["cd"], case["air_density"], cd, AIR))
            s = L.read_string(rd, p)
            rest = L.expected_transverse(speed, r["dir_34p7"], 0.0, AIR, s, p)
            closed = L.expected_transverse(speed, r["dir_34p7"], cd, AIR, s, p)
            meas = r[p + "_mean"] * 1000.0
            run_kn = s["transverse"]
            match = cd * (meas - rest) / (run_kn - rest) if abs(run_kn - rest) > 1.0e-9 else float("nan")
            rows.append({"record": name, "phase": p, "yaw_deg": r["yaw"], "wind_mps": speed,
                         "run_N": round(run_kn, 1), "closed_form_N": round(closed, 1), "measured_N": meas,
                         "run_over_measured": round(run_kn / meas, 4), "cd_match": round(match, 4),
                         "kadaba_cf": r["cf_" + p], "swing_deg": round(s["swing"], 3)})
    with open(os.path.join(a.out, "results.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("Cd = %g; run = mean transverse load at the 16/4 string's top (kN); measured = Kadaba Table 9" % cd)
    print("%-4s %4s %5s | %-26s | %-26s | %-26s" % ("rec", "yaw", "U15.7", "west run/meas (cd_match)", "east run/meas (cd_match)", "central run/meas (cd_match)"))
    by = {}
    for x in rows:
        by.setdefault(x["record"], {})[x["phase"]] = x
    for name in meta["records"]:
        r = records[name]
        cells = []
        for p in PHASES:
            x = by[name][p]
            cells.append("%5.2f/%5.2f=%4.2f (%4.2f)" % (x["run_N"] / 1000.0, x["measured_N"] / 1000.0, x["run_over_measured"], x["cd_match"]))
        print("%-4s %4.0f %5.1f | %s | %s | %s" % (name, r["yaw"], r["v_15p7"], cells[0], cells[1], cells[2]))
    for group, sel in (("yaw <= 22 deg", lambda x: x["yaw_deg"] <= site.MAX_YAW_CF), ("yaw > 22 deg", lambda x: x["yaw_deg"] > site.MAX_YAW_CF)):
        for p in PHASES:
            v = [x for x in rows if x["phase"] == p and sel(x) and not math.isnan(x["cd_match"])]
            if not v:
                continue
            m = sum(x["run_over_measured"] for x in v) / len(v)
            c = sum(x["cd_match"] for x in v) / len(v)
            print("%-14s %-7s n=%2d  mean run/measured %.3f  mean cd_match %.3f  (min %.3f, max %.3f)"
                  % (group, p, len(v), m, c, min(x["cd_match"] for x in v), max(x["cd_match"] for x in v)))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--exe", required=True, help="FLARE executable built with ERF_ENABLE_STRUCTURES and MoorDyn-C")
    r.add_argument("--out", required=True, help="directory for the runs, compare.json and results.csv")
    r.add_argument("--records", choices=("cf", "all"), default="all",
                   help="all 21 records, or the 11 with yaw <= 22 deg (Kadaba's Table 10); default all")
    r.add_argument("--cd", type=float, default=1.0, help="drag coefficient of the conductors, in (0, 2]; default 1.0")
    r.add_argument("--launcher", default="", help='prefix of every run, e.g. "mpiexec -n 1"')
    r.add_argument("--without-fft", action="store_true", help="erf.use_fft = false, for an ERF built without FFT")
    t = sub.add_parser("table")
    t.add_argument("--out", required=True, help="the directory of an earlier `run`")
    a = ap.parse_args(argv)
    if a.cmd == "run":
        if not 0.0 < a.cd <= 2.0:
            ap.error("--cd must be in (0, 2]")
        exe = shutil.which(a.exe) or a.exe
        if not os.path.isfile(exe):
            ap.error("--exe: %s is not a file" % a.exe)
        a.exe = os.path.abspath(exe)
        return run(a)
    return table(a)


if __name__ == "__main__":
    sys.exit(main())
