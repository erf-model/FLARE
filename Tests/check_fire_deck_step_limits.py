#!/usr/bin/env python3
"""Check that the fire case decks reach their stop_time before their max_step.

    python3 check_fire_deck_step_limits.py <repo root>
    python3 check_fire_deck_step_limits.py --self-test

A deck that sets both stop_time and max_step ends at whichever comes first.
The time step is known only at run time: ERF takes it from erf.cfl, or lowers
an erf.fixed_dt above the Courant limit unless erf.fixed_dt_cfl_limit = false
(erf-model/ERF#5301). A max_step sized for one step length therefore ends the
run early when the step length changes, and the case README then describes a
time the run never reaches.

Every deck under Exec/CanonicalTests/Fire (FILE = includes followed) must be
one of:

  kept step     erf.fixed_dt with erf.fixed_dt_cfl_limit = false, and
                max_step * fixed_dt >= stop_time
  free step     max_step >= stop_time / MIN_DT, so stop_time ends the run for
                any step down to MIN_DT seconds
  step-limited  the deck says so with a comment holding the words
                "max_step ends this run"

A deck with max_step and no stop_time is not checked. A FILE = include that
does not exist fails. No ERF run and no numpy. Exit 1 lists every deck that is
none of these.
"""
import glob
import os
import re
import sys

MIN_DT = 0.01
MARK = "max_step ends this run"
KEYS = ("stop_time", "max_step", "erf.fixed_dt", "erf.fixed_dt_cfl_limit")


def parse(path, vals, seen):
    """Later lines win, as in ParmParse; FILE = name is read in place."""
    if path in seen:
        return False
    if not os.path.isfile(path):
        vals["missing include"] = path
        return False
    seen.add(path)
    marked = False
    with open(path, errors="ignore") as f:
        for line in f:
            if MARK in line:
                marked = True
            line = line.split("#")[0]
            m = re.match(r"\s*([\w.]+)\s*=\s*(.+?)\s*$", line)
            if not m:
                continue
            key, val = m.group(1), m.group(2).strip('"')
            if key == "FILE":
                marked = parse(os.path.join(os.path.dirname(path), val), vals, seen) or marked
            elif key in KEYS:
                vals[key] = val
    return marked


def verdict(vals, marked):
    """Return (ok, reason) for the resolved values of one deck."""
    if "missing include" in vals:
        return False, "FILE = %s does not exist" % vals["missing include"]
    if "stop_time" not in vals or "max_step" not in vals:
        return True, "no stop_time or no max_step"
    try:
        stop = float(vals["stop_time"])
        steps = float(vals["max_step"])
        dt = float(vals.get("erf.fixed_dt", "0"))
    except ValueError:
        return False, "stop_time, max_step or erf.fixed_dt is not a number"
    if marked:
        return True, "step-limited by its own comment"
    kept = vals.get("erf.fixed_dt_cfl_limit", "true").lower() in ("false", "0")
    if "erf.fixed_dt" in vals and kept:
        if steps * dt >= stop * (1.0 - 1.0e-9):
            return True, "kept step"
        return False, ("max_step * erf.fixed_dt = %g s is below stop_time = %g s"
                       % (steps * dt, stop))
    if steps * MIN_DT >= stop:
        return True, "free step"
    if "erf.fixed_dt" in vals:
        why = "erf.fixed_dt can be lowered (erf.fixed_dt_cfl_limit is not false)"
    else:
        why = "the step comes from erf.cfl"
    return False, ("%s and max_step = %g ends the run before stop_time = %g s "
                   "for steps below %g s" % (why, steps, stop, stop / steps))


def check_tree(root):
    base = os.path.join(root, "Exec", "CanonicalTests", "Fire")
    decks = sorted(p for p in glob.glob(os.path.join(base, "**", "inputs*"), recursive=True)
                   if os.path.isfile(p))
    bad = 0
    counted = 0
    for deck in decks:
        vals = {}
        marked = parse(deck, vals, set())
        ok, why = verdict(vals, marked)
        if "stop_time" in vals and "max_step" in vals:
            counted += 1
        if not ok:
            bad += 1
            print("FAIL %s: %s" % (os.path.relpath(deck, root), why))
    print("%d decks read, %d with stop_time and max_step, %d fail" % (len(decks), counted, bad))
    if counted == 0:
        print("FAIL no deck with stop_time and max_step was found under " + base)
        return 1
    return 1 if bad else 0


def self_test():
    cases = [
        ({"stop_time": "900", "max_step": "6000"}, False, False),
        ({"stop_time": "900", "max_step": "90000"}, False, True),
        ({"stop_time": "900", "max_step": "89999"}, False, False),
        ({"stop_time": "900", "max_step": "1800", "erf.fixed_dt": "0.5"}, False, False),
        ({"stop_time": "900", "max_step": "1800", "erf.fixed_dt": "0.5",
          "erf.fixed_dt_cfl_limit": "true"}, False, False),
        ({"stop_time": "900", "max_step": "1800", "erf.fixed_dt": "0.5",
          "erf.fixed_dt_cfl_limit": "false"}, False, True),
        ({"stop_time": "900", "max_step": "1799", "erf.fixed_dt": "0.5",
          "erf.fixed_dt_cfl_limit": "false"}, False, False),
        ({"stop_time": "900", "max_step": "20"}, True, True),
        ({"max_step": "20"}, False, True),
        ({"stop_time": "900", "max_step": "many"}, False, False),
    ]
    bad = 0
    for vals, marked, want in cases:
        got, why = verdict(vals, marked)
        if got != want:
            bad += 1
            print("SELF-TEST FAIL %s marked=%s: got %s (%s), want %s"
                  % (vals, marked, got, why, want))
    cases.append(({"stop_time": "900", "max_step": "1800", "erf.fixed_dt": "half",
                   "erf.fixed_dt_cfl_limit": "false"}, False, False))
    bad += verdict(cases[-1][0], False)[0]
    # The reader, on decks written here: (files, deck, values wanted, marker wanted).
    import tempfile
    decks = [
        ({"inputs_a": "max_step = 10 # stop_time = 5\nFILE = inputs_base\nstop_time=7\n",
          "inputs_base": "stop_time = 3\nmax_step = 99\n"},
         "inputs_a", {"max_step": "99", "stop_time": "7"}, False),
        ({"inputs_b": "FILE = inputs_base\nmax_step\t=\t20\n",
          "inputs_base": "stop_time = 3  # max_step ends this run\nerf.fixed_dt = \"0.5\"\n"},
         "inputs_b", {"max_step": "20", "stop_time": "3", "erf.fixed_dt": "0.5"}, True),
        ({"inputs_c": "FILE = inputs_gone\nstop_time = 3\nmax_step = 1000\n"},
         "inputs_c", None, False),
    ]
    for files, deck, want, want_mark in decks:
        with tempfile.TemporaryDirectory() as tmp:
            for name, text in files.items():
                with open(os.path.join(tmp, name), "w") as f:
                    f.write(text)
            vals = {}
            marked = parse(os.path.join(tmp, deck), vals, set())
        if want is None:
            good = "missing include" in vals and not verdict(vals, marked)[0]
        else:
            good = vals == want and marked == want_mark
        if not good:
            bad += 1
            print("SELF-TEST FAIL reader on %s: got %s marked=%s" % (deck, vals, marked))
    total = len(cases) + len(decks)
    print("self-test: %d of %d cases as expected" % (total - bad, total))
    return 1 if bad else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(2)
    sys.exit(self_test() if sys.argv[1] == "--self-test" else check_tree(sys.argv[1]))
