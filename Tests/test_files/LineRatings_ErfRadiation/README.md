# LineRatings_ErfRadiation

## Purpose

Checks the ratings along a route with the sun's flux scaled by ERF's radiation
(`line_ratings.solar_model = erf_radiation`; theory in `Docs/sphinx_doc/theory/Conductors.rst`, "The sun by date",
"ERF's clouds"). The model scales IEEE Std 738-2012's clear-sky flux by a clear-sky index: the shortwave down of ERF's
radiation model at each point over the clear sky's flux on a horizontal surface, at most 1. The route, the wires, the
wind and the air are those of `../LineRatings_ClearSky`. The run starts at 18:00 UTC on 21 June 2026 at 40° N,
105° W, an hour before the mean solar noon there: the sun stands 69° up. ERF's two-stream radiation runs with a grey
haze that does not scatter. The case is a test of the code, not a rating study.

## Files

- `LineRatings_ErfRadiation.i`: the deck of `../LineRatings_ClearSky` at 18:00 UTC with
  `line_ratings.solar_model = erf_radiation`, `erf.radiation_model = TwoStream`, a shortwave optical depth of 0.06 in
  each of the 12 layers and a fixed irradiance of 1361 W/m² at the top. `max_step` ends the run.
- `input_sounding`, `route.txt`: copies of those of `../LineRatings_Route`.
- `compare_erf_radiation.py`: the check. Pure Python, and no code shared with FLARE. It compares `line_rating.dat`
  of the run with that of the same run with `line_ratings.solar_model = clear_sky`; both have the same flow, air and
  radiation. Below `n` layers of optical depth `tau` the two-stream model's shortwave down is
  `S0 mu0 exp(-n tau / mu0)`, so the index is `S0 exp(-n tau / mu0) / q`, with `q` the clear sky's flux from the
  standard's eqs 18 and 20 and `mu0` from its eqs 16a and 16b. The rows of the first time must be the same in both
  logs; in every later row the ratio of the two fluxes must lie between the index for the 12 and the 10 layers above
  the cells the route's points are in, and the rating must be above the clear sky's. With `--mode clear` the two logs
  must be the same file.

## Data and acknowledgements

No external data. The formulas and coefficients are those of IEEE Std 738-2012, *IEEE Standard for Calculating the
Current-Temperature Relationship of Bare Overhead Conductors* (IEEE, 2013); the standard itself is not redistributed
here. The wires' values are rounded from `Structures/Tools/wire_types`.

## How to run

Build FLARE with MPI and `-DERF_ENABLE_LINE_RATINGS=ON` (or `-DERF_ENABLE_STRUCTURES=ON`), then

    mpiexec -n 2 flare LineRatings_ErfRadiation.i line_ratings.diagnostics_dir=scaled
    mpiexec -n 2 flare LineRatings_ErfRadiation.i line_ratings.diagnostics_dir=clear line_ratings.solar_model=clear_sky
    python3 compare_erf_radiation.py --deck LineRatings_ErfRadiation.i --clear clear --scaled scaled

`LineRatings_ErfRadiationThinHaze` adds `erf.radiation.tau_per_layer=0.001` to both runs and `--mode clear` to the
check.

## Expected results

The clear sky's flux on a surface that faces the sun is about 1076 W/m² (1020 W/m² at sea level times 1.055 for 500 m).

| Test | Rows of t = 0 | Later rows: flux ratio (the clear-sky index) | Later rows: rating |
|---|---|---|---|
| `LineRatings_ErfRadiation` | the same in both logs | 0.601 to 0.610, within the bounds of 0.58 to 0.67 | 22.7 to 49.6 A above the clear sky's |
| `LineRatings_ErfRadiationThinHaze` | the same | 1: the two logs are the same file | the same |

The first step takes the clear sky's flux: ERF's radiation call follows the model's step, so the model has no fluxes
yet. Under the haze the flux normal to the rated points is 631 to 653 W/m² at t = 1.5 s, against 1047 to 1075 W/m²
under the clear sky.

Tolerance: the sun's altitude is taken 0.6° either way in the bounds, more than ERF's declination differs from
eq 16b on any day. The check also asks that the largest index of the bounds is below 0.9, so a run that never scaled
the flux fails.

## CTest

`LineRatings_ErfRadiation` and `LineRatings_ErfRadiationThinHaze` run on 2 ranks. The abort test
`LineRatings_ErfRadiationNeedsModelAbort` (`erf.radiation_model=Simple`) asks for the message that names the key.
