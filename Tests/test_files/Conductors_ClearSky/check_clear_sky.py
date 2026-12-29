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

The flux must also be in the heat balance, not only in the log. From each row's own air temperature, wind, wind angle
and flux the script works out, with IEEE Std 738-2023's balance written here in Python,

  the rating at the deck's max_operating_temperature     against rating_A of conductor_rating.dat (--rating-tol, A)
  the steady temperature at the deck's current            against T_max_C of the first row of conductor_temperature.dat
                                                          (--temperature-tol, K): a fresh start is the steady state

and, with the sun up, asks that both differ from their values without the sun by at least ten times the tolerance,
so that a balance that left the sun out could not pass.

--branch names the convective loss a run is meant to test (low_reynolds: eq 9; high_reynolds: eq 10; natural: eq 7).
Every rating row must then have that loss the largest by 5 % at least, so that the row cannot pass on another branch.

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


def branches(D, V, phi, T, Ta, elev):
    """IEEE Std 738-2023's three convective losses [W/m]: eqs 9 and 10 (forced, with K_angle of eq 19) and eq 7
    (natural), with the air of eqs 13, 15 and 17 (T > Ta here). The largest is the loss."""
    tf = 0.5 * (T + Ta)
    mu = 1.458e-6 * (tf + 273.0) ** 1.5 / (tf + 383.4)
    rho = (1.293 - 1.525e-4 * elev + 6.379e-9 * elev ** 2) / (1.0 + 0.00367 * tf)
    k = 2.424e-2 + 7.477e-5 * tf - 4.407e-9 * tf ** 2
    ka = 1.194 - math.cos(phi) + 0.194 * math.cos(2 * phi) + 0.368 * math.sin(2 * phi)
    re = D * rho * V / mu
    return {"low_reynolds": ka * k * (T - Ta) * (1.01 + 1.35 * re ** 0.52),
            "high_reynolds": ka * k * (T - Ta) * (0.754 * re ** 0.6),
            "natural": 3.645 * math.sqrt(rho) * D ** 0.75 * (T - Ta) ** 1.25}


def convection(D, V, phi, T, Ta, elev):
    return max(branches(D, V, phi, T, Ta, elev).values())


def loss(w, T, Ta, V, phi, sun):
    """Convection and radiation less the sun's heating [W/m] at a conductor temperature T; the surroundings are the air."""
    rad = 17.8 * w["D"] * w["eps"] * (((T + 273.0) / 100.0) ** 4 - ((Ta + 273.0) / 100.0) ** 4)
    return convection(w["D"], V, phi, T, Ta, w["elev"]) + rad - w["alpha"] * w["D"] * sun


def resistance(w, T):
    return w["R"][0] + (w["R"][1] - w["R"][0]) * (T - w["RT"][0]) / (w["RT"][1] - w["RT"][0])


def rating(w, Ta, V, phi, sun):
    q = loss(w, w["tmax"], Ta, V, phi, sun)
    return math.sqrt(q / resistance(w, w["tmax"])) if q > 0.0 else 0.0


def steady_temperature(w, Ta, V, phi, sun):
    """The temperature at which the current's and the sun's heating equal the losses, by bisection above the air's."""
    lo, hi = Ta + 1e-9, Ta + 400.0
    for _ in range(200):
        T = 0.5 * (lo + hi)
        if w["I"] ** 2 * resistance(w, T) - loss(w, T, Ta, V, phi, sun) > 0.0:
            lo = T
        else:
            hi = T
    return 0.5 * (lo + hi)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--deck", required=True)
    p.add_argument("--dir", default="conductors")
    p.add_argument("--lon", type=float, default=None, help="when the run's command line set it")
    p.add_argument("--tol", type=float, default=1.0, help="W/m^2")
    p.add_argument("--rating-tol", type=float, default=0.1, help="A")
    p.add_argument("--temperature-tol", type=float, default=0.02, help="K")
    p.add_argument("--line", default="S1")
    p.add_argument("--sun-is", choices=["up", "down"], required=True)
    p.add_argument("--branch", choices=["low_reynolds", "high_reynolds", "natural"], default=None,
                   help="the convective loss that must be the largest in every rating row, by 5 % at least")
    a = p.parse_args()
    d = deck(a.deck)
    start = calendar.timegm(time.strptime(d["start_datetime"], "%Y-%m-%d %H:%M:%S"))
    lat = float(d["erf.rad_cons_lat"])
    lon = a.lon if a.lon is not None else float(d["erf.rad_cons_lon"])
    elevation = float(d["conductors.thermal.elevation"])
    air = d.get("conductors.thermal.solar_atmosphere", "clear")
    k = "conductors.%s." % a.line
    w = {"D": float(d[k + "diameter"]), "eps": float(d[k + "emissivity"]), "alpha": float(d[k + "absorptivity"]),
         "I": float(d[k + "current"]), "tmax": float(d[k + "max_operating_temperature"]), "elev": elevation,
         "R": [float(v) for v in d[k + "resistance"].split()], "RT": [float(v) for v in d[k + "resistance_temperatures"].split()]}
    bad, seen = [], []
    least_effect = {}
    worst = {}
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
            # the balance with the row's own air, wind and flux; columns as the headers name them
            Ta, V, phi = float(r[6]), float(r[7]), math.radians(float(r[8]))
            if name == "conductor_rating.dat" and a.branch:
                b = branches(w["D"], V, phi, w["tmax"], Ta, elevation)
                rest = max(v for key, v in b.items() if key != a.branch)
                if b[a.branch] < 1.05 * rest:
                    bad.append("rating at t = %s: the %s loss is %.2f W/m against %.2f for another branch: the run does not test it"
                               % (r[0], a.branch, b[a.branch], rest))
            if name == "conductor_rating.dat":
                got, want, without, tol, what = float(r[4]), rating(w, Ta, V, phi, E), rating(w, Ta, V, phi, 0.0), a.rating_tol, "rating"
            elif r is rows[1]:
                got, want, without, tol, what = (float(r[4]), steady_temperature(w, Ta, V, phi, E),
                                                 steady_temperature(w, Ta, V, phi, 0.0), a.temperature_tol, "T_max")
            else:
                continue
            if abs(got - want) > tol:
                bad.append("%s at t = %s: %s = %.6f, the balance with E_sun = %.2f gives %.6f" % (name, r[0], what, got, E, want))
            least_effect[what] = min(least_effect.get(what, float("inf")), abs(want - without) / tol)
            worst[what] = max(worst.get(what, 0.0), abs(got - want))
    if a.sun_is == "down" and seen and max(seen) != 0.0:
        bad.append("the sun is down: every flux must be 0, the largest is %g" % max(seen))
    if a.sun_is == "up" and seen and min(seen) < 900.0:
        bad.append("the sun is up at noon: every flux must exceed 900 W/m^2, the smallest is %g" % min(seen))
    for what in ("rating", "T_max"):
        if what not in least_effect:
            bad.append("no row to check the %s against the balance" % what)
        elif a.sun_is == "up" and least_effect[what] < 10.0:
            bad.append("the sun moves the %s by only %.1f tolerances: the check could not tell a balance without it" % (what, least_effect[what]))
    if bad:
        print("FAILED\n" + "\n".join(bad[:20]))
        return 1
    q, alt = beam(start, lat, lon, elevation, air)
    print("%d rows; logged flux %.2f to %.2f W/m^2; the flux on a surface that faces the sun is %.2f W/m^2 at an altitude of %.2f deg"
          % (len(seen), min(seen), max(seen), q, alt))
    print("the balance: rating within %.2g A (the sun moves it by %.0f tolerances), T_max within %.2g K (%.0f tolerances)"
          % (worst["rating"], least_effect["rating"], worst["T_max"], least_effect["T_max"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
