#!/usr/bin/env python3
"""
Check the sun's flux that the conductor model logs with conductors.thermal.solar_model = erf_radiation.

The model scales IEEE Std 738-2012's clear-sky flux q (on a surface that faces the sun) by a clear-sky index,

    K = min(1, S / (q mu0)),

with S the shortwave down that ERF's radiation model has at the node, on a horizontal surface, and mu0 the cosine
of the sun's zenith angle. The flux normal to the conductor is K q sin(theta), theta the angle between the beam and
the conductor. The deck's two-stream radiation has a fixed irradiance S0 at the top, an optical depth tau in each
layer and no scattering, so below n layers S = S0 mu0 exp(-n tau / mu0), and where K < 1

    K q sin(theta) = S0 exp(-n tau / mu0) sin(theta) :

the clear-sky flux drops out. This script works out mu0 from IEEE Std 738-2012's eqs 16a and 16b, in Python and with
no code shared with FLARE, and asks that the last column (E_sun_W_m2) of every row of conductor_temperature.dat and
conductor_rating.dat lies between that product for the layers above the span's lowest and highest cells, times the
sine for an axis that slopes by 11 degrees (the span's sag gives less) and 1. The sun's altitude is taken 0.6 degrees
either way, more than ERF's declination differs from eq 16b on any day.

The first row of a run and of a restart is the clear sky's (K = 1): ERF's radiation call follows the model's step, so
the model has no fluxes yet. --clear-times gives the times of such rows (the first row's by default); --mode clear
asks that every row is the clear sky's (a haze so thin that K = 1, or solar_model = clear_sky), and that it exceeds the hazy bound, so
a run that never scaled the flux cannot pass as hazy.

usage: check_erf_radiation.py --deck Conductors_ErfRadiation.i [--dir conductors] [--tau 0.03] [--mode hazy|clear]
                              [--clear-times 0.5 3.0]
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
    if alt <= 0.0:
        return 0.0
    q = max(sum(c * alt ** k for k, c in enumerate(COEFFICIENTS[air])), 0.0)
    return q * (1.0 + 1.148e-4 * elevation - 1.108e-8 * elevation ** 2)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--deck", required=True)
    p.add_argument("--dir", default="conductors")
    p.add_argument("--tau", type=float, default=None, help="when the run's command line set erf.radiation.tau_per_layer")
    p.add_argument("--mode", choices=["hazy", "clear"], default="hazy")
    p.add_argument("--clear-times", type=float, nargs="+", default=None, help="the times of the rows that are the clear sky's")
    p.add_argument("--altitude-tol", type=float, default=0.6, help="deg")
    p.add_argument("--line", default="S1")
    a = p.parse_args()
    d = deck(a.deck)
    start = calendar.timegm(time.strptime(d["start_datetime"], "%Y-%m-%d %H:%M:%S"))
    lat, lon = float(d["erf.rad_cons_lat"]), float(d["erf.rad_cons_lon"])
    elevation = float(d["conductors.thermal.elevation"])
    air = d.get("conductors.thermal.solar_atmosphere", "clear")
    S0 = float(d["erf.fixed_total_solar_irradiance"])
    tau = a.tau if a.tau is not None else float(d["erf.radiation.tau_per_layer"])
    nz = int(d["amr.n_cell"].split()[2])
    dz = (float(d["geometry.prob_hi"].split()[2]) - float(d["geometry.prob_lo"].split()[2])) / nz
    k = "conductors.%s." % a.line
    z_top = max(float(d[k + "end_a"].split()[2]), float(d[k + "end_b"].split()[2]))
    # the span hangs below its ends; the model reads a cell's value as the flux at its centre, and a cell holds the
    # flux through its lower face: the layers above the faces of the cells whose centres bracket the span
    k_hi = int(math.floor(z_top / dz - 0.5)) + 1
    n_least, n_most = nz - max(k_hi, 0), nz
    slope = math.cos(math.radians(11.0))

    def hazy_bounds(t):
        alt = altitude(start + t, lat, lon)
        lo = min(S0 * math.exp(-n_most * tau / math.sin(math.radians(x))) for x in (alt - a.altitude_tol, alt + a.altitude_tol))
        hi = max(S0 * math.exp(-n_least * tau / math.sin(math.radians(x))) for x in (alt - a.altitude_tol, alt + a.altitude_tol))
        return lo * slope, hi

    def clear_bounds(t):
        alt = altitude(start + t, lat, lon)
        q = [clear_flux(x, elevation, air) for x in (alt - a.altitude_tol, alt + a.altitude_tol)]
        return min(q) * slope, max(q)

    bad, hazy, clear = [], [], []
    for name in ("conductor_temperature.dat", "conductor_rating.dat"):
        rows = [l.split() for l in open("%s/%s" % (a.dir, name))]
        if rows[0][-1] != "E_sun_W_m2":
            bad.append("%s: the last column is %s, not E_sun_W_m2" % (name, rows[0][-1]))
            continue
        if len(rows) < 4:
            bad.append("%s: fewer than 3 rows" % name)
        clear_times = a.clear_times if a.clear_times is not None else [float(rows[1][0])]
        for x in clear_times:
            if not any(abs(float(r[0]) - x) < 1e-9 for r in rows[1:]):
                bad.append("%s: no row at t = %g, which --clear-times names" % (name, x))
        for r in rows[1:]:
            t, E = float(r[0]), float(r[-1])
            is_clear = a.mode == "clear" or any(abs(t - x) < 1e-9 for x in clear_times)
            lo, hi = clear_bounds(t) if is_clear else hazy_bounds(t)
            (clear if is_clear else hazy).append(E)
            if not (lo <= E <= hi):
                bad.append("%s at t = %s: E_sun = %.4f, not in [%.4f, %.4f] (%s)" % (name, r[0], E, lo, hi,
                                                                                  "the clear sky's" if is_clear else "under the haze"))
            # the two cannot be mistaken for one another: the haze must take a tenth of the clear sky's flux at least
            if hazy_bounds(t)[1] > 0.9 * clear_bounds(t)[0] and a.mode == "hazy":
                bad.append("%s at t = %s: the haze of tau = %g leaves the bounds too close to the clear sky's" % (name, r[0], tau))
    if a.mode == "hazy" and not hazy:
        bad.append("no row besides the clear sky's: nothing was checked under the haze")
    if bad:
        print("\n".join(bad))
        return 1
    alt = altitude(start, lat, lon)
    print("%d clear-sky row(s) %s; %d hazy row(s) %s; the sun is %.2f deg up, the clear sky's flux %.2f W/m^2" % (
        len(clear), ("%.2f to %.2f W/m^2" % (min(clear), max(clear))) if clear else "",
        len(hazy), ("%.2f to %.2f W/m^2" % (min(hazy), max(hazy))) if hazy else "", alt, clear_flux(alt, elevation, air)))
    print("erf radiation: passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
