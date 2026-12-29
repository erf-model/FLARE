# LineRatings_ClearSky

## Purpose

Checks the sun's heating of the conductors by the date (`line_ratings.solar_model = clear_sky`; theory in
`Docs/sphinx_doc/theory/Conductors.rst`, "The sun by date"). The route, the wires, the wind and the air are those of
`../LineRatings_Route`, whose spans run in four directions. The run starts at 13:00 UTC on 21 June 2026 at 40° N,
105° W, which is 06:00 mean solar time there: the sun stands 15° up, north of east, so each span receives a
different part of its beam. The case is a test of the code, not a rating study.

## Files

- `LineRatings_ClearSky.i`: the deck of `../LineRatings_Route` with `start_datetime`, `erf.rad_cons_lat`,
  `erf.rad_cons_lon` and `line_ratings.solar_model = clear_sky`, and without `line_ratings.solar_flux`. `max_step` ends the run.
- `input_sounding`, `route.txt`: copies of those of `../LineRatings_Route`.
- `../LineRatings_Route/check_line_ratings.py`: the check. Pure Python, and no code shared with FLARE. For this case it
  works out the sun's position from IEEE Std 738-2012's eqs 16a and 16b, the clear sky's flux from its eq 18 with
  Table 3's coefficients and eq 20, the part across each point's axis, and every rating with that flux. FLARE takes
  the sun's declination from ERF's orbital routines; on 21 June the two are within 0.1°.

## Data and acknowledgements

No external data. The formulas and coefficients are those of IEEE Std 738-2012, *IEEE Standard for Calculating the
Current-Temperature Relationship of Bare Overhead Conductors* (IEEE, 2013); the standard itself is not redistributed
here. The wires' values are rounded from `Structures/Tools/wire_types`.

## How to run

Build FLARE with MPI and `-DERF_ENABLE_LINE_RATINGS=ON` (or `-DERF_ENABLE_STRUCTURES=ON`), then

    mpiexec -n 2 flare LineRatings_ClearSky.i
    python3 ../LineRatings_Route/check_line_ratings.py --deck LineRatings_ClearSky.i --dt 0.5 --rows 4 --every 3 --sun-tol 1 --u 2 0.02 --v 1 0.01 --sun-is up

The variants and their options are in `Structures/Tests/ERFLineRatingsTests.cmake`.

## Expected results

| Test | Sun's flux normal to the spans' rated points | Largest differences from the check | Lowest spans |
|---|---|---|---|
| `LineRatings_ClearSky` | 203 to 345 W/m² | flux 0.40 W/m², rating 0.021 A | A: 1151.50 A on span 2; B: 1404.34 A on span 0 |
| `LineRatings_ClearSkyIndustrial` (`line_ratings.solar_atmosphere=industrial`) | 116 to 197 W/m² | flux 0.26 W/m², rating 0.013 A | A: 1162.04 A on span 2; B: 1409.95 A on span 0 |
| `LineRatings_ClearSkyAtNight` (`erf.rad_cons_lon=150`) | 0 | flux 0, rating 4.2e-4 A | A: 1175.51 A on span 2; B: 1417.34 A on span 0 |

The flux on a surface that faces the sun is about 609 W/m² (clear) at this hour: 578 W/m² at sea level times 1.055 for the
deck's elevation of 500 m.

Tolerances: flux 1 W/m² (`--sun-tol`; the two declinations differ by 0.02° on this date), ratings 0.1 A with the sun
by date and 5e-3 A without, and the others as in `../LineRatings_Route`. `--sun-is up` also asks that every flux is
positive and that the spans' fluxes differ by more than 5 % of the largest; `--sun-is down` that every flux is 0.

## CTest

`LineRatings_ClearSky`, `LineRatings_ClearSkyIndustrial` and `LineRatings_ClearSkyAtNight` run on 2 ranks. The abort
tests `LineRatings_SolarModelAbort`, `LineRatings_ClearSkyWithFluxAbort`, `LineRatings_AtmosphereNeedsClearSkyAbort`,
`LineRatings_ClearSkyLatitudeAbort` and `LineRatings_ClearSkyAtmosphereAbort` ask for the message that names the key.
