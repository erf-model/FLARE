#!/usr/bin/env python3
"""
Check the sun's flux that the conductor model logs with conductors.thermal.solar_model = clear_sky.

The deck's span runs east-west and the run starts at the mean solar noon of its longitude, so the sun stands in the
meridian: the beam is across a level east-west axis, and a node whose axis slopes by b receives
sqrt(1 - (sin(Hc) sin(b))^2) of it, with Hc the sun's altitude. The span's sag gives |b| < 11 degrees. This script works
out, with no code shared with FLARE,

  the declination by the day of the year      IEEE Std 738-2012 eq 16b
  the sun's altitude                          eq 16a
  the flux on a surface that faces the sun    eq 18 with Table 3's coefficients
  the elevation factor                        eq 20

and asks that the last column (E_sun_W_m2) of every row of conductor_temperature.dat and conductor_rating.dat lies
between that flux times the factor for a slope of 11 degrees and the flux itself, widened by --tol (the two
declinations differ; 1 W/m^2 by default). With --sun-is down every flux must be 0.

Pure Python. Exit status 0 when every check passes.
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


def beam(epoch, lat, lon, elevation, air):
    """The flux on a surface that faces the sun [W/m^2] and the sun's altitude [deg]."""
    day = time.gmtime(epoch + 240.0 * lon).tm_yday
    dec = math.radians(23.46 * math.sin(math.radians((284 + day) / 365.0 * 360.0)))
    hour = 2.0 * math.pi * ((epoch % 86400.0) / 86400.0) + math.radians(lon) - math.pi
    la = math.radians(lat)
    up = math.sin(la) * math.sin(dec) + math.cos(la) * math.cos(dec) * math.cos(hour)
    alt = math.degrees(math.asin(up))
    if alt <= 0.0:
        return 0.0, alt
    q = max(sum(c * alt ** k for k, c in enumerate(COEFFICIENTS[air])), 0.0)
    return q * (1.0 + 1.148e-4 * elevation - 1.108e-8 * elevation ** 2), alt


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--deck", required=True)
    p.add_argument("--dir", default="conductors")
    p.add_argument("--lon", type=float, default=None, help="when the run's command line set it")
    p.add_argument("--tol", type=float, default=1.0, help="W/m^2")
    p.add_argument("--sun-is", choices=["up", "down"], required=True)
    a = p.parse_args()
    d = deck(a.deck)
    start = calendar.timegm(time.strptime(d["start_datetime"], "%Y-%m-%d %H:%M:%S"))
    lat = float(d["erf.rad_cons_lat"])
    lon = a.lon if a.lon is not None else float(d["erf.rad_cons_lon"])
    elevation = float(d["conductors.thermal.elevation"])
    air = d.get("conductors.thermal.solar_atmosphere", "clear")
    bad, seen = [], []
    for name in ("conductor_temperature.dat", "conductor_rating.dat"):
        rows = [l.split() for l in open("%s/%s" % (a.dir, name))]
        if rows[0][-1] != "E_sun_W_m2":
            bad.append("%s: the last column is %s, not E_sun_W_m2" % (name, rows[0][-1]))
            continue
        if len(rows) < 3:
            bad.append("%s: no rows" % name)
        for r in rows[1:]:
            if len(r) + 1 != len(rows[0]):
                bad.append("%s: a row of %d values under %d names" % (name, len(r), len(rows[0]) - 1))
                continue
            q, alt = beam(start + float(r[0]), lat, lon, elevation, air)
            least = q * math.sqrt(1.0 - (math.sin(math.radians(alt)) * math.sin(math.radians(11.0))) ** 2) if q > 0.0 else 0.0
            E = float(r[-1])
            seen.append(E)
            if not least - a.tol <= E <= q + a.tol:
                bad.append("%s at t = %s: E_sun = %.4f, not in [%.4f, %.4f]" % (name, r[0], E, least, q))
    if a.sun_is == "down" and seen and max(seen) != 0.0:
        bad.append("the sun is down: every flux must be 0, the largest is %g" % max(seen))
    if a.sun_is == "up" and seen and min(seen) < 900.0:
        bad.append("the sun is up at noon: every flux must exceed 900 W/m^2, the smallest is %g" % min(seen))
    if bad:
        print("FAILED\n" + "\n".join(bad[:20]))
        return 1
    q, alt = beam(start, lat, lon, elevation, air)
    print("%d rows; logged flux %.2f to %.2f W/m^2; the flux on a surface that faces the sun is %.2f W/m^2 at an altitude of %.2f deg"
          % (len(seen), min(seen), max(seen), q, alt))
    return 0


if __name__ == "__main__":
    sys.exit(main())
