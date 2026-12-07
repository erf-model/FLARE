#!/usr/bin/env python3
"""Run the steady BPA Moro decks for Kadaba's records and tabulate the transverse loads against his
Table 9 (Kadaba 1988, Texas Tech PhD thesis, hdl.handle.net/2346/10112).

    python3 compare.py run  --exe path/to/flare --out steady [--records cf|all] [--cd 1.0]
                            [--launcher "mpiexec -n 1"] [--without-fft]
    python3 compare.py table --out steady
    python3 compare.py record --run lines_n08 [--record N08] [--skip 60]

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
            want = {k: v for k, v in vars(make_case.parse(args)).items() if k != "out" and v is not None}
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


def record_stats(times, load, skip, dt):
    """Mean, RMS (standard deviation about the mean) and peak factors of a load record sampled at a fixed
    step, after the first `skip` seconds, as an analogue of Kadaba's reduction of the field records
    (Kadaba 1988): his records are instantaneous samples at 10 per second (pp. 61-62), stood for here
    by 0.1 s block means of the run's load; the 1 s values are means of 10 consecutive samples at 1 s
    intervals (his description of Figs. 10 and 14), non-overlapping 1 s blocks from the start of the
    window. The peak factor is g = (peak - mean) / RMS (eq. 5.11, p. 128), the peak taken in the
    direction of the mean load, from the 0.1 s samples (pf01) and from the 1 s means (pf1).
    Every step must be the run's fixed dt (erf.fixed_dt), but the last, which ERF shortens to end on
    stop_time; that last sample is dropped."""
    steps = [times[i + 1] - times[i] for i in range(len(times) - 1)]
    if steps and steps[-1] < dt - 1.0e-5:
        times, load, steps = times[:-1], load[:-1], steps[:-1]
    if any(abs(h - dt) > 1.0e-5 for h in steps):   # 10-digit times: 1e-6 s at 1000 s
        raise SystemExit("compare: the load record's steps (%g to %g s) are not the fixed dt %g s"
                         % (min(steps), max(steps), dt))
    t0 = times[0] + skip
    x = [v for tm, v in zip(times, load) if tm >= t0 - 1.0e-9]
    per = int(round(0.1 / dt))
    if per < 1 or abs(per * dt - 0.1) > 1.0e-6:
        raise SystemExit("compare: the run's step %g s does not divide 0.1 s" % dt)
    blocks = [sum(x[i:i + per]) / per for i in range(0, len(x) - per + 1, per)]
    if len(blocks) < 20:
        raise SystemExit("compare: fewer than 2 s of record after the first %g s" % skip)
    seconds = [sum(blocks[i:i + 10]) / 10.0 for i in range(0, len(blocks) - 9, 10)]
    mean = sum(blocks) / len(blocks)
    rms = math.sqrt(sum((v - mean) ** 2 for v in blocks) / len(blocks))
    sgn = 1.0 if mean >= 0.0 else -1.0
    pf = {}
    for key, values in (("pf01", blocks), ("pf1", seconds)):
        peak = max(sgn * v for v in values)
        pf[key] = (peak - sgn * mean) / rms if rms > 0.0 else float("nan")
    return {"mean": mean, "rms": rms, "pf01": pf["pf01"], "pf1": pf["pf1"], "seconds": len(blocks) * 0.1, "dt": dt}


def record(a):
    """Mean, RMS and peak transverse loads of a terrain-mode run against one record's Tables 9 and 23."""
    with open(os.path.join(a.run, "case.json")) as f:
        case = json.load(f)
    if case.get("mode") != "terrain":
        raise SystemExit("compare: %s is not a terrain-mode run (make_case.py --mode terrain)" % a.run)
    records = {r["record"]: r for r in site.read_records()}
    if a.record not in records:
        raise SystemExit("compare: record %s not in moro_records.csv" % a.record)
    r = records[a.record]
    rows = []
    for p in PHASES:
        times, load = L.string_series(a.run, p)
        st = record_stats(times, load, a.skip, case["dt"])
        rows.append({"record": a.record, "phase": p, "seconds": round(st["seconds"], 1),
                     "run_mean_N": round(st["mean"], 1), "measured_mean_N": r[p + "_mean"] * 1000.0,
                     "run_rms_N": round(st["rms"], 1), "measured_rms_N": r[p + "_rms"] * 1000.0,
                     "run_pf01": round(st["pf01"], 3), "measured_pf01": r["pf01_" + p],
                     "run_pf1": round(st["pf1"], 3), "measured_pf1": r["pf1_" + p]})
    with open(os.path.join(a.run, "record_%s.csv" % a.record), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("%s: transverse load at the 16/4 string's top, %g s after the first %g s (run / Kadaba Tables 9, 23;"
          " his records are 720 s)" % (a.record, rows[0]["seconds"], a.skip))
    print("%-8s %-20s %-20s %-16s %-16s" % ("phase", "mean kN", "RMS kN", "pf 0.1 s", "pf 1 s"))
    for x in rows:
        print("%-8s %6.2f / %5.2f = %4.2f %6.2f / %5.2f = %4.2f %5.2f / %5.2f %5.2f / %5.2f"
              % (x["phase"], x["run_mean_N"] / 1000.0, x["measured_mean_N"] / 1000.0,
                 x["run_mean_N"] / x["measured_mean_N"], x["run_rms_N"] / 1000.0, x["measured_rms_N"] / 1000.0,
                 x["run_rms_N"] / x["measured_rms_N"], x["run_pf01"], x["measured_pf01"], x["run_pf1"],
                 x["measured_pf1"]))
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
    rc = sub.add_parser("record")
    rc.add_argument("--run", required=True, help="a finished run of make_case.py --mode terrain")
    rc.add_argument("--record", default="N08", help="the record to compare with; default N08")
    rc.add_argument("--skip", type=float, default=60.0,
                    help="seconds left out at the start, while the lines settle from rest; >= 0, default 60")
    a = ap.parse_args(argv)
    if a.cmd == "record":
        if a.skip < 0.0:
            ap.error("--skip must be >= 0")
        return record(a)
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
