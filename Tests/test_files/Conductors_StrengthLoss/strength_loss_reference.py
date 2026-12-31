#!/usr/bin/env python3
"""The strength an aluminium conductor loses by annealing, written out as the two papers print it.

Morgan (1979), eqs (20b) and (21) with his rule for a changing temperature (the time at the new temperature
that gives the loss so far, then the new time added), and Harvey (1972), models 1, 2 and 4 with his steps 1 to
8. Pure Python and no code shared with FLARE: the C++ holds Morgan's rule as a sum of k(T) dt instead, so the
two agree only if both follow the papers. Imported by check_strength_loss.py; run on its own it prints the
values the unit tests pin (Structures/Tests/Unit/ERF_GTestStrengthLoss.cpp).
"""
from math import exp, log

MORGAN = {"1350": (56.0, -8.3, 0.035, 0.285, 9.0), "6201": (60.0, -14.5, 0.060, 0.79, 18.0)}
HARVEY = {"1350": (-0.24, 134.0, 0.001, 0.095), "6201": (-0.52, 176.0, 0.0012, 0.118)}


def reduction(strand_mm, rod_mm=9.5):
    """Morgan's reduction in area in drawing [%]."""
    return 100.0 * (1.0 - (strand_mm / rod_mm) ** 2)


def morgan_loss(T, hours, R=80.0, alloy="1350"):
    """Eq (20b) with eq (21): the loss [%] after `hours` at T [C]."""
    Wa, A3, B3, n1, K13 = MORGAN[alloy]
    return Wa * (1.0 - exp(-exp(A3 + B3 * T + n1 * log(hours) + K13 * log(R / 80.0))))


def morgan_time(W, T, R=80.0, alloy="1350"):
    """The hours at T that give the loss W [%]; infinite once W has reached W_a, the fully annealed wire's loss,
    which eq (20b) approaches but does not reach (morgan_loss() of an infinite time is W_a again)."""
    Wa, A3, B3, n1, K13 = MORGAN[alloy]
    if W >= Wa:
        return float("inf")
    return exp((log(log(1.0 / (1.0 - W / Wa))) - (A3 + B3 * T + K13 * log(R / 80.0))) / n1)


def morgan_history(history, R=80.0, alloy="1350"):
    """The loss [%] after each (T, hours) of a history, by Morgan's equivalent time."""
    W, out = 0.0, []
    for T, hours in history:
        before = morgan_time(W, T, R, alloy) if W > 0.0 else 0.0
        W = morgan_loss(T, before + hours, R, alloy)
        out.append(W)
    return out


def harvey_remaining(T, hours, d_inch, alloy="1350"):
    """Models 1 and 2: the strength remaining [%] after `hours` at T [C], strand diameter in inches."""
    a, b, c, e = HARVEY[alloy]
    n = (c * T - e) * 0.1 / d_inch
    if n <= 0.0 or hours <= 0.0:
        return 100.0
    return min(100.0, min(100.0, a * T + b) * hours ** (-n))


def harvey_time(RS, T, d_inch, alloy="1350"):
    """The hours at T that leave RS [%]; where RS is at or above the first factor, the longest such time."""
    a, b, c, e = HARVEY[alloy]
    n = (c * T - e) * 0.1 / d_inch
    return (RS / min(100.0, a * T + b)) ** (-1.0 / n)


def harvey_history(history, d_inch, alloy="1350", fresh_hour=False):
    """The strength remaining [%] after each (T, hours). fresh_hour: a conductor without loss has spent the
    formula's time without loss (FLARE's choice for steps much shorter than the papers' hours); without it the
    first step starts at t = 0, as in Harvey's examples."""
    RS, out = 100.0, []
    for T, hours in history:
        a, b, c, e = HARVEY[alloy]
        if (c * T - e) <= 0.0:
            out.append(RS)
            continue
        before = harvey_time(RS, T, d_inch, alloy) if (RS < 100.0 or fresh_hour) else 0.0
        RS = min(RS, harvey_remaining(T, before + hours, d_inch, alloy))
        out.append(RS)
    return out


def conductor(model, aluminium_remaining, share):
    """The conductor's fraction left from its aluminium's (both as fractions) and the aluminium's share."""
    if model == "harvey":
        return min(1.0, share * aluminium_remaining + 1.09 * (1.0 - share))
    return share * aluminium_remaining + (1.0 - share)


if __name__ == "__main__":
    appendix = [(50.0, 1.0e5), (70.0, 1.0e4), (100.0, 1.0e3), (120.0, 1.0e3), (150.0, 10.0)]
    print("Morgan appendix, R = 80 %:", ["%.15g" % w for w in morgan_history(appendix)])
    print("Morgan appendix, R = 96 %:", "%.15g" % morgan_history(appendix, 96.0)[-1])
    R = reduction(4.44)
    print("Drake strand 4.44 mm: R = %.15g" % R)
    for T in (150.0, 200.0, 250.0, 300.0, 400.0):
        print("  %g C, 1 min, 6 min, 1 h:" % T, ["%.15g" % morgan_loss(T, h, R) for h in (1.0 / 60.0, 0.1, 1.0)])
    print("  6201, 200 C, 6 min, 1 h, R = 80:", ["%.15g" % morgan_loss(200.0, h, 80.0, "6201") for h in (0.1, 1.0)])
    print("  6201, 200 C, 6 min, R = 90: %.15g" % morgan_loss(200.0, 0.1, 90.0, "6201"))
    fire = [(120.0, 0.05), (180.0, 0.05), (240.0, 0.02), (90.0, 0.5), (210.0, 0.1)]
    print("Morgan, a fire-like history, R = %.6g:" % R, ["%.15g" % w for w in morgan_history(fire, R)])
    print("Harvey 1, 954 SAC:", ["%.15g" % r for r in harvey_history([(100.0, 1000.0), (125.0, 100.0), (140.0, 10.0)], 0.1251)])
    print("Harvey 2, 927.2 AAAC:", ["%.15g" % r for r in harvey_history([(100.0, 1000.0), (125.0, 100.0), (150.0, 10.0)], 0.1583, "6201")])
    acsr = harvey_history([(100.0, 1.0e4), (125.0, 100.0), (150.0, 10.0)], 0.1456)
    print("Harvey 4, 954 45/7 ACSR:", ["%.15g" % r for r in acsr], "conductor %.15g" % (100.0 * conductor("harvey", acsr[-1] / 100.0, 18.3 / 26.9)))
    print("Drake strand from a 12.7 mm rod: R = %.15g" % reduction(4.44, 12.7))
    print("Morgan, 6 min at 220, 180, 260 C:", ["%.15g" % morgan_loss(T, 0.1, R) for T in (220.0, 180.0, 260.0)])
    d = 4.44 / 25.4
    print("with the time without loss counted as spent (FLARE's rule for short steps):")
    print("  Harvey 1:", ["%.15g" % r for r in harvey_history([(100.0, 1000.0), (125.0, 100.0), (140.0, 10.0)], 0.1251, fresh_hour=True)])
    print("  Harvey 2:", ["%.15g" % r for r in harvey_history([(100.0, 1000.0), (125.0, 100.0), (150.0, 10.0)], 0.1583, "6201", fresh_hour=True)])
    acsr = harvey_history([(100.0, 1.0e4), (125.0, 100.0), (150.0, 10.0)], 0.1456, fresh_hour=True)
    print("  Harvey 4:", ["%.15g" % r for r in acsr], "conductor %.15g" % (100.0 * conductor("harvey", acsr[-1] / 100.0, 18.3 / 26.9)))
    print("  4.44 mm, 6 min at 150 C, then 3 min at 170 C:", ["%.15g" % r for r in harvey_history([(150.0, 0.1), (170.0, 0.05)], d, fresh_hour=True)])
    print("  4.44 mm, 6 min at 130 C:", "%.15g" % harvey_history([(130.0, 0.1)], d, fresh_hour=True)[0])
    print("the formula from t = 0, 4.44 mm: 6 min at 150 C %.15g, 30 min at 170 C %.15g" % (harvey_remaining(150.0, 0.1, d), harvey_remaining(170.0, 0.5, d)))
