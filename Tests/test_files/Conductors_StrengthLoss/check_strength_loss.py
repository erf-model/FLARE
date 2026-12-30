#!/usr/bin/env python3
"""Check the Conductors_StrengthLoss run: the strength a span loses over a fire, and the failure it causes.

Run in the case's directory after the run. Pure Python, no numpy, no code shared with FLARE. From the deck's
numbers and the run's logs it checks that

1. the weakest node of the span is one node for the whole run, so that its logged temperatures are its history;
2. the aluminium's loss in every row of conductors/conductor_strength.dat is the one Morgan's (1979) eq (20b)
   gives with his equivalent-time rule over that history (strength_loss_reference.py), and the span's fraction
   is 1 - f W / 100;
3. the weakest node's temperature is the hottest node's of conductors/conductor_temperature.dat where the two
   logs name the same node, and never above it;
4. the span's largest tension (S1.dat) stays below the rated breaking strength for the whole run, and first
   passes the heated strength, fraction x rated strength, in the step conductors/failures.dat names, with that
   row's demand and capacity;
5. the run is not a cold one: the loss at the end is at least --min-loss per cent.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from strength_loss_reference import conductor, morgan_loss, morgan_time, reduction  # noqa: E402


def deck_values(path):
    """key -> the text of its value, comments removed."""
    values = {}
    with open(path) as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if "=" in line:
                key, value = line.split("=", 1)
                values[key.strip()] = value.strip()
    return values


def rows(path, columns):
    """The data rows of a whitespace-separated log as lists of text, at least `columns` wide."""
    out = []
    with open(path) as f:
        for line in f:
            parts = line.split()
            if not parts or parts[0].startswith("#") or parts[0] == "time":
                continue
            if len(parts) < columns:
                sys.exit("FAIL: %s: a row with %d columns, expected at least %d: %s" % (path, len(parts), columns, line.strip()))
            out.append(parts)
    if not out:
        sys.exit("FAIL: %s holds no rows" % path)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--deck", default="Conductors_StrengthLoss.i")
    ap.add_argument("--dt", type=float, required=True, help="the lines' coupling step (s)")
    ap.add_argument("--min-loss", type=float, default=10.0, help="the least loss of the aluminium at the end (%%)")
    ap.add_argument("--line", default="S1")
    args = ap.parse_args()

    deck = deck_values(args.deck)
    pre = "conductors.%s." % args.line
    if deck.get("conductors.thermal.strength_loss") != "morgan":
        sys.exit("FAIL: the deck does not set conductors.thermal.strength_loss = morgan")
    rbs = float(deck[pre + "rated_breaking_strength"])
    share = float(deck[pre + "aluminum_strength_fraction"])
    strand_mm = 1.0e3 * float(deck[pre + "strand_diameter"])
    rod_mm = 1.0e3 * float(deck.get(pre + "draw_rod_diameter", "9.5e-3"))
    R = reduction(strand_mm, rod_mm)
    diag = deck.get("conductors.diagnostics_dir", ".")

    strength = [r for r in rows(os.path.join(diag, "conductor_strength.dat"), 7) if r[1] == args.line and r[2] == "0"]
    thermal = {r[0]: r for r in rows(os.path.join(diag, "conductor_temperature.dat"), 6) if r[1] == args.line and r[2] == "0"}
    span = rows(args.line + ".dat", 10)
    fail = 0

    # 1. one weakest node, a row every step
    nodes = sorted(set(int(r[5]) for r in strength))
    if len(nodes) != 1:
        sys.exit("FAIL: the weakest node changes during the run (%s): its logged temperatures are not one node's history" % nodes)
    times = [float(r[0]) for r in strength]
    for n, t in enumerate(times):
        if abs(t - (n + 1) * args.dt) > 1e-9 * max(1.0, t):
            sys.exit("FAIL: row %d of conductor_strength.dat is at t = %g s, expected %g s (a row every step of %g s)" % (n, t, (n + 1) * args.dt, args.dt))

    # 2. Morgan's rule over the node's history
    hours = args.dt / 3600.0
    W, worst_W, worst_f = 0.0, 0.0, 0.0
    fraction = []
    for r in strength:
        T = float(r[6])
        before = morgan_time(W, T, R) if W > 0.0 else 0.0
        W = morgan_loss(T, before + hours, R)
        worst_W = max(worst_W, abs(float(r[4]) - W))
        f = conductor("morgan", 1.0 - W / 100.0, share)
        worst_f = max(worst_f, abs(float(r[3]) - f))
        fraction.append(float(r[3]))
    print("weakest node %d; aluminium loss at the end %.4f %% (log %.4f %%), fraction of the rated strength %.6f" %
          (nodes[0], W, float(strength[-1][4]), fraction[-1]))
    print("largest difference of the loss %.2e %%, of the fraction %.2e" % (worst_W, worst_f))
    if worst_W > 1e-5:
        print("FAIL: the logged loss differs from Morgan's rule by %.3e %% (tolerance 1e-5)" % worst_W)
        fail = 1
    if worst_f > 1e-7:
        print("FAIL: the logged fraction differs from 1 - f W / 100 by %.3e (tolerance 1e-7)" % worst_f)
        fail = 1
    if W < args.min_loss:
        print("FAIL: the aluminium lost %.3f %% at the end, less than %.3f %%: the run is too cold to check anything" % (W, args.min_loss))
        fail = 1
    if any(b > a + 1e-12 for a, b in zip(fraction, fraction[1:])):
        print("FAIL: the span's fraction rises during the run")
        fail = 1

    # 3. against the temperature log
    same, T_peak = 0, -1.0e30
    for r in strength:
        th = thermal.get(r[0])
        if th is None:
            sys.exit("FAIL: conductor_temperature.dat has no row at t = %s" % r[0])
        T, T_max = float(r[6]), float(th[4])
        T_peak = max(T_peak, T)
        if T > T_max + 1e-8:
            print("FAIL: t = %s: the weakest node is at %.10g C, above the span's hottest, %.10g C" % (r[0], T, T_max))
            fail = 1
        if int(th[5]) == nodes[0]:
            same += 1
            if abs(T - T_max) > 1e-8:
                print("FAIL: t = %s: node %d is at %.10g C in one log and %.10g C in the other" % (r[0], nodes[0], T, T_max))
                fail = 1
    print("the weakest node is the hottest in %d of %d rows; its highest temperature %.2f C" % (same, len(strength), T_peak))
    if same == 0:
        print("FAIL: the weakest node is never the span's hottest: the two logs are not tied")
        fail = 1

    # 4. the failure
    tension = {r[0]: float(r[9]) for r in span}
    first = None
    peak = 0.0
    for r, f in zip(strength, fraction):
        if r[0] not in tension:
            sys.exit("FAIL: %s.dat has no row at t = %s" % (args.line, r[0]))
        peak = max(peak, tension[r[0]])
        if first is None and tension[r[0]] > f * rbs:
            first = (r[0], tension[r[0]], f * rbs)
    print("largest tension %.2f N against a rated strength of %.2f N" % (peak, rbs))
    if peak >= rbs:
        print("FAIL: the tension reaches the rated strength: the failure would not show the loss")
        fail = 1
    failures = [r for r in rows(os.path.join(diag, "failures.dat"), 6) if r[1] == "conductor"] if os.path.exists(os.path.join(diag, "failures.dat")) else []
    if first is None:
        print("FAIL: the tension never passes the heated strength")
        fail = 1
    elif len(failures) != 1:
        print("FAIL: failures.dat holds %d conductor rows, expected 1" % len(failures))
        fail = 1
    else:
        row = failures[0]
        print("failure at t = %s s: demand %.2f N over %.2f N (failures.dat: t = %s s, %s N over %s N)" % (first[0], first[1], first[2], row[0], row[3], row[4]))
        if abs(float(row[0]) - float(first[0])) > 1e-9:
            print("FAIL: failures.dat names t = %s s, the logs give %s s" % (row[0], first[0]))
            fail = 1
        if abs(float(row[3]) - first[1]) > 1e-6 * first[1]:
            print("FAIL: the failure's demand %s N is not the span's tension %.10g N" % (row[3], first[1]))
            fail = 1
        if abs(float(row[4]) - first[2]) > 1e-6 * first[2]:
            print("FAIL: the failure's capacity %s N is not the heated strength %.10g N" % (row[4], first[2]))
            fail = 1
        if not float(row[4]) < rbs * (1.0 - 1e-3):
            print("FAIL: the failure's capacity is the rated strength")
            fail = 1
    if fail:
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
