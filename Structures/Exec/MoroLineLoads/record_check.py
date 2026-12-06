#!/usr/bin/env python3
"""Check compare.record_stats, the analogue of Kadaba's reduction of the field records (Kadaba 1988,
pp. 61-62: instantaneous samples at 10 per second, stood for by 0.1 s block means; Figs. 10 and 14:
1 s values as means of 10 consecutive samples at 1 s intervals; eq. 5.11, p. 128: peak factor
g = (peak - mean) / RMS), against closed forms (used by the CTest MoroLineLoads_RecordStats; no run
needed).

    python3 record_check.py

The record: a constant load m sampled every dt = 0.025 s for N 0.1 s blocks, with one sample raised by
a. Its 0.1 s block series is m everywhere but one block of m + a/4, so
    mean = m + a / (4 N),  RMS = (a / 4) sqrt(N - 1) / N,
    pf01 = sqrt(N - 1),    pf1 = (N / 10 - 1) / sqrt(N - 1)
(the 1 s peak is the 1 s block that holds the raised one). Without the block averaging pf01 would
be sqrt(4 N - 1). The same record mirrored (m, a < 0) must give the same peak factors: the peak is
taken in the direction of the mean. A leading stretch as long as the skip, holding a much larger
spike, must be left out. The records start off the dt grid (600.0742995 s, a restart time), their
times carry 10 digits, and they end with a short last step whose large load must be dropped.

A second record raises one sample in each of two neighbouring 0.1 s blocks on either side of a 1 s
boundary: blocks of b = a/4 above m, two of N. With mu = 2 b / N and
sigma^2 = (2 (b - mu)^2 + (N - 2) mu^2) / N, pf01 = (b - mu) / sigma, and the 1 s blocks each hold
one raised block: pf1 = (b / 10 - mu) / sigma. A running 1 s mean would hold both, (2 b / 10 - mu) /
sigma, so this record tells the 1 s blocks from a running mean.
"""
import math
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compare as C  # noqa: E402

TOL = 1.0e-9


def spike_record(m, a, blocks, dt=0.025, lead=0.0, lead_spike=0.0, raised=None, t_start=600.0):
    """m everywhere; a added to one sample of each 0.1 s block in `raised` (default: the middle one).
    The times are written to 10 significant digits, as MoorDyn's node files hold them, and a last sample
    0.0007 s after the one before is added (ERF shortens its last step to end on stop_time) with a load
    that must be dropped."""
    per = int(round(0.1 / dt))
    n_lead = int(round(lead / dt))
    n = n_lead + blocks * per
    times = [float("%.10g" % (t_start + i * dt)) for i in range(n)]
    load = [m] * n
    if n_lead:
        load[n_lead // 2] += lead_spike
    for k in (raised if raised is not None else [blocks // 2]):
        load[n_lead + k * per + 1] += a
    times.append(float("%.10g" % (times[-1] + 0.0007)))
    load.append(m + 1000.0 * a)
    return times, load


def check(name, got, want, fails):
    ok = abs(got - want) <= TOL * max(1.0, abs(want))
    print("  %-28s %.12g  closed form %.12g  %s" % (name, got, want, "ok" if ok else "FAIL"))
    if not ok:
        fails.append(name)


def main():
    fails = []
    N = 5400                                   # 540 s of 0.1 s blocks: the record after 60 s of 600 s
    for m, a, lead in ((5000.0, 800.0, 0.0), (-5000.0, -800.0, 0.0), (5000.0, 800.0, 60.0)):
        print("m = %g N, a = %g N, %g s left out before the record" % (m, a, lead))
        times, load = spike_record(m, a, N, lead=lead, lead_spike=50.0 * a, t_start=600.0742995)
        s = C.record_stats(times, load, lead, 0.025)
        check("seconds", s["seconds"], N * 0.1, fails)
        check("mean (N)", s["mean"], m + a / (4.0 * N), fails)
        check("RMS (N)", s["rms"], abs(a) / 4.0 * math.sqrt(N - 1) / N, fails)
        check("peak factor 0.1 s", s["pf01"], math.sqrt(N - 1), fails)
        check("peak factor 1 s", s["pf1"], (N / 10.0 - 1.0) / math.sqrt(N - 1), fails)
    m, a = 5000.0, 800.0
    b = a / 4.0
    edge = 10 * (N // 20)                      # a 1 s boundary in the middle: blocks edge - 1 and edge
    print("m = %g N, a = %g N in 0.1 s blocks %d and %d, either side of a 1 s boundary" % (m, a, edge - 1, edge))
    times, load = spike_record(m, a, N, raised=[edge - 1, edge])
    s = C.record_stats(times, load, 0.0, 0.025)
    mu = 2.0 * b / N
    sigma = math.sqrt((2.0 * (b - mu) ** 2 + (N - 2) * mu ** 2) / N)
    check("mean (N)", s["mean"], m + mu, fails)
    check("RMS (N)", s["rms"], sigma, fails)
    check("peak factor 0.1 s", s["pf01"], (b - mu) / sigma, fails)
    check("peak factor 1 s", s["pf1"], (b / 10.0 - mu) / sigma, fails)
    if fails:
        print("MoroLineLoads record statistics: FAIL (%s)" % ", ".join(fails))
        return 1
    print("MoroLineLoads record statistics: all checks hold")
    return 0


if __name__ == "__main__":
    sys.exit(main())
