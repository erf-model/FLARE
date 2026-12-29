# Conductors_ClearSky

## Purpose

Checks the sun's heating by the date in the conductor model, read from a deck
(`conductors.thermal.solar_model = clear_sky`; theory in `Docs/sphinx_doc/theory/Conductors.rst`, "The sun by date").
A 300 m east-west span hangs in a prescribed crosswind. The run starts at 19:00 UTC on 21 June 2026 at 40° N, 105° W,
the mean solar noon there: the sun stands 73.4° up in the south, across the span, so every node receives nearly all of
the flux of a surface that faces the sun. The case is a test of the code, not a rating study.

## Files

- `Conductors_ClearSky.i`: the flow, the span and the wind of `../Conductors_PrescribedWind`, with the heat balance, a
  rating limit, `start_datetime`, `erf.rad_cons_lat`, `erf.rad_cons_lon`, an elevation of 1500 m and
  `conductors.thermal.solar_model = clear_sky`. 10 steps of 0.5 s.
- `check_clear_sky.py`: the check. Pure Python, and no code shared with FLARE. It works out the sun's altitude from
  IEEE Std 738-2012's eqs 16a and 16b, the flux from its eq 18 with Table 3's coefficients and the elevation factor
  from its eq 20, and bounds the last column (`E_sun_W_m2`) of every row of `conductor_temperature.dat` and
  `conductor_rating.dat`: at most that flux, and at least its part on an axis that slopes by 11° (the span's sag
  gives less). It also works out IEEE Std 738-2023's heat balance from each row's own air temperature, wind and flux,
  and compares the logged rating of every row, and the hottest node's temperature of the first row (a fresh start is
  the steady state), with it. The conductor's properties are Drake's from IEEE Std 738-2023, 4.6, as in the deck.

## Data and acknowledgements

No external data. The formulas and coefficients are those of IEEE Std 738-2012, *IEEE Standard for Calculating the
Current-Temperature Relationship of Bare Overhead Conductors* (IEEE, 2013); the standard itself is not redistributed
here.

## How to run

Build FLARE with MPI, `-DERF_ENABLE_STRUCTURES=ON` and the bundled MoorDyn stub, then

    mpiexec -n 2 flare Conductors_ClearSky.i
    python3 check_clear_sky.py --deck Conductors_ClearSky.i --sun-is up

## Expected results

| Test | Flux on a surface that faces the sun | Logged flux normal to the conductor |
|---|---|---|
| `Conductors_ClearSky` | 1176.9 W/m² (1025.9 W/m² at sea level times 1.147) at an altitude of 73.4° | 1160.1 to 1176.9 W/m² |
| `Conductors_ClearSkyAtNight` (`erf.rad_cons_lon=75`) | 0 (the sun is 26.5° below the horizon) | 0 |

Tolerance: 1 W/m² on both bounds (`--tol`; FLARE takes the declination from ERF's orbital routines, 0.02° from eq 16b
on this date). `--sun-is up` also asks that every flux exceeds 900 W/m², `--sun-is down` that every flux is 0.
The rating must agree with the balance within 0.1 A (`--rating-tol`) and the first row's temperature within 0.02 K
(`--temperature-tol`). With the sun up both must also differ from their values without the sun by at least ten
tolerances, so a balance that left the sun out fails.

## CTest

`Conductors_ClearSky` and `Conductors_ClearSkyAtNight` run on 2 ranks with the MoorDyn stub. The abort tests
`Conductors_Thermal_SolarModelAbort`, `Conductors_Thermal_ClearSkyNeedsDateAbort` and
`Conductors_Thermal_ClearSkyElevationAbort` ask for the message that names the key.
