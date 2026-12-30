#!/usr/bin/env python3
"""
Compare line_rating.dat of a run with line_ratings.solar_model = erf_radiation with that of the same run with
solar_model = clear_sky.

The model scales the clear sky's flux by a clear-sky index, K = min(1, S / (q mu0)): S the shortwave down of ERF's
radiation model at the point, q IEEE Std 738-2012's clear-sky flux on a surface that faces the sun and mu0 the cosine
of the sun's zenith angle. Both runs have the same flow, air and radiation, so their rows differ only by the sun's
flux on the conductor (the last column, E_sun_W_m2) and by the ratings that follow from it.

--mode hazy: the deck's two-stream radiation has a fixed irradiance S0 at the top, an optical depth tau in each
layer and no scattering, so below n layers S = S0 mu0 exp(-n tau / mu0) and K = S0 exp(-n tau / mu0) / q. This
script works out mu0 from IEEE Std 738-2012's eqs 16a and 16b and q from its eqs 18 and 20, in Python and with no
code shared with FLARE. It asks that
  - the rows of the first time are the clear-sky run's, value for value: ERF's radiation call follows the model's
    step, so the model has no fluxes yet and K = 1;
  - in every later row the ratio of the two fluxes lies between K for --layers' largest and smallest number of
    layers above the point, with the sun's altitude taken --altitude-tol degrees either way, and that the largest
    such K is below 0.9;
  - every later rating is above the clear-sky run's: less sun leaves more room for the current.
--mode clear (a haze so thin that S exceeds the clear sky's flux): K = 1, and the two logs are the same file.

usage: compare_erf_radiation.py --deck LineRatings_ErfRadiation.i --clear <dir> --scaled <dir> [--mode hazy|clear]
                                [--tau 0.06] [--layers 10 12]
"""
import argparse
import calendar
import math
import sys
import time

COEFFICIENTS = {"clear": (-42.2391, 63.8044, -1.9220, 3.46921e-2, -3.61118e-4, 1.94318e-6, -4.07608e-9),
                "industrial": (53.1821, 14.2110, 6.6138e-1, -3.1658e-2, 5.4654e-4, -4.3446e-6, 1.3236e-8)}


def deck(path):
    d = {}
    for line in open(path):
        line = line.split("#")[0]
        if "=" in line:
            k, v = line.split("=", 1)
            d[k.strip()] = v.strip().strip('"')
    return d


def altitude(epoch, lat, lon):
    """The sun's altitude [deg]: IEEE Std 738-2012 eqs 16a and 16b."""
    day = time.gmtime(epoch + 240.0 * lon).tm_yday
    dec = math.radians(23.46 * math.sin(math.radians((284 + day) / 365.0 * 360.0)))
    hour = 2.0 * math.pi * ((epoch % 86400.0) / 86400.0) + math.radians(lon) - math.pi
    la = math.radians(lat)
    return math.degrees(math.asin(math.sin(la) * math.sin(dec) + math.cos(la) * math.cos(dec) * math.cos(hour)))


def clear_flux(alt, elevation, air):
    """The flux on a surface that faces the sun [W/m^2]: eq 18 with Table 3, times eq 20."""
    q = max(sum(c * alt ** k for k, c in enumerate(COEFFICIENTS[air])), 0.0)
    return q * (1.0 + 1.148e-4 * elevation - 1.108e-8 * elevation ** 2)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--deck", required=True)
    p.add_argument("--clear", required=True, help="the diagnostics directory of the run with solar_model = clear_sky")
    p.add_argument("--scaled", required=True, help="that of the run with solar_model = erf_radiation")
    p.add_argument("--mode", choices=["hazy", "clear"], default="hazy")
    p.add_argument("--tau", type=float, default=None, help="when the run's command line set erf.radiation.tau_per_layer")
    p.add_argument("--layers", type=int, nargs=2, default=[10, 12], help="the fewest and the most layers above a point")
    p.add_argument("--altitude-tol", type=float, default=0.6, help="deg")
    a = p.parse_args()
    d = deck(a.deck)
    text = [open("%s/line_rating.dat" % x).read() for x in (a.clear, a.scaled)]
    if a.mode == "clear":
        if text[0] != text[1]:
            print("the two logs differ: with an index of 1 they must be the same")
            return 1
        rows = [l.split() for l in text[0].splitlines()]
        if len(rows) < 3 or rows[0][-1] != "E_sun_W_m2" or not all(float(r[-1]) > 0.0 for r in rows[1:]):
            print("the logs hold no rows, or rows without the sun's flux")
            return 1
        print("%d lines, the same in both logs" % len(text[0].splitlines()))
        print("erf radiation: passed")
        return 0
    start = calendar.timegm(time.strptime(d["start_datetime"], "%Y-%m-%d %H:%M:%S"))
    lat, lon = float(d["erf.rad_cons_lat"]), float(d["erf.rad_cons_lon"])
    elevation = float(d["line_ratings.elevation"])
    air = d.get("line_ratings.solar_atmosphere", "clear")
    S0 = float(d["erf.fixed_total_solar_irradiance"])
    tau = a.tau if a.tau is not None else float(d["erf.radiation.tau_per_layer"])
    rows = [[l.split() for l in t.splitlines()] for t in text]
    bad, ratios = [], []
    if rows[0][0] != rows[1][0] or rows[0][0][-1] != "E_sun_W_m2":
        bad.append("the headers differ, or do not end with E_sun_W_m2")
    names = rows[0][0][1:]
    if "rating_A" not in names:
        bad.append("no column rating_A")
    if len(rows[0]) != len(rows[1]) or len(rows[0]) < 3:
        bad.append("%d and %d lines" % (len(rows[0]), len(rows[1])))
    if bad:
        print("\n".join(bad))
        return 1
    rating = names.index("rating_A")
    first = rows[0][1][0]
    later = 0
    for c, s in zip(rows[0][1:], rows[1][1:]):
        if c[0] == first:
            if c != s:
                bad.append("t = %s: the first rows differ; without fluxes the index is 1" % c[0])
            continue
        later += 1
        if c[:rating] != s[:rating]:
            bad.append("t = %s: the rows are not of the same span" % c[0])
            continue
        t = float(c[0])
        alts = [altitude(start + t, lat, lon) + x for x in (-a.altitude_tol, a.altitude_tol)]
        K = [S0 * math.exp(-n * tau / math.sin(math.radians(x))) / clear_flux(x, elevation, air) for n in a.layers for x in alts]
        if max(K) >= 0.9:
            bad.append("t = %s: the haze of tau = %g leaves an index of %.3f, too near 1 to tell from the clear sky" % (c[0], tau, max(K)))
        Ec, Es = float(c[-1]), float(s[-1])
        if not (Ec > 0.0 and min(K) <= Es / Ec <= max(K)):
            bad.append("t = %s, %s: E_sun = %.4f, the clear sky's %.4f: a ratio of %.4f, not in [%.4f, %.4f]" % (
                c[0], " ".join(c[1:3]), Es, Ec, Es / Ec if Ec > 0.0 else float("nan"), min(K), max(K)))
        else:
            ratios.append(Es / Ec)
        if not float(s[rating]) > float(c[rating]):
            bad.append("t = %s, %s: the rating %s A is not above the clear sky's %s A" % (c[0], " ".join(c[1:3]), s[rating], c[rating]))
    if later == 0:
        bad.append("no rows after t = %s: nothing was compared under the haze" % first)
    if bad:
        print("\n".join(bad))
        return 1
    print("%d rows after t = %s; clear-sky index %.4f to %.4f" % (later, first, min(ratios), max(ratios)))
    print("erf radiation: passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
