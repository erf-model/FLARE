# LineRatings_Route

## Purpose

Checks the ratings along a line route (`erf.structures.model = line_ratings`; theory in
`Docs/sphinx_doc/theory/Conductors.rst`, "Ratings along a route without line motion"). Two lines with four
spans of two wires hang in a wind and an air temperature that are known exactly, so every number the run writes can
be recomputed. The case is a test of the code, not a rating study.

## Files

- `LineRatings_Route.i`: 1500 x 1000 x 300 m, 30 x 20 x 12 cells, periodic sides, 12 steps of 0.5 s, ratings every
  third step.
- `input_sounding`: u = 2 + 0.02 z and v = 1 + 0.01 z (m/s), potential temperature 300 K. With no stress and
  periodic sides the flow keeps these values.
- `route.txt`: line A turns twice and changes its wire; line B crosses the periodic side.
- `ridge.txt`: a 40 m cosine ridge along y, one height per mesh node, for the terrain variants.
- `check_line_ratings.py`: the check. Pure Python, and no code shared with FLARE. It recomputes the spans' points, the
  weather there, the ratings with IEEE Std 738-2023's terms written out in the script, the point that sets each, and
  the lowest span of each line, for every row of `line_rating.dat` and `line_limit.dat`. For `../LineRatings_Fire` it also
  sums the fire's radiation over the fire cells of the deck's heat disc. For `../LineRatings_ClearSky` it works out the sun's
  position from IEEE Std 738-2012's eqs 16a and 16b and the clear sky's flux from its eqs 18 and 20 (options `--solar-model`, `--atmosphere`, `--start`, `--lat`, `--lon`, `--sun-tol`, `--sun-is`).
- `compare_conductor_model.py`: runs beside `../Conductors_FireHeating` and compares the conductor model's ratings
  with those of `line_ratings` on the same span.

## Data and acknowledgements

No external data. The wires' values are rounded from `Structures/Tools/wire_types`.

## How to run

Build FLARE with MPI and `-DERF_ENABLE_LINE_RATINGS=ON` (or `-DERF_ENABLE_STRUCTURES=ON`), then

    mpiexec -n 2 flare LineRatings_Route.i
    python3 check_line_ratings.py --deck LineRatings_Route.i --dt 0.5 --rows 4 --every 3 --u 2 0.02 --v 1 0.01

The variants and their options are in `Structures/Tests/ERFLineRatingsTests.cmake`.

## Expected results

| Test | Largest differences from the check | Lowest spans |
|---|---|---|
| `LineRatings_Route` | rating 4.5e-4 A, air 3.7e-5 K, wind 3.3e-10 m/s, angle 4.2e-9 deg, height 9.1e-8 m | A: 1075.61 A on span 2; B: 1369.01 A on span 0 |
| `LineRatings_MapFactors` (map factors of 1/2) | the same checks and tolerances | the same |
| `LineRatings_Terrain` (terrain-following mesh over the ridge) | rating 5.2e-7 A, air 0.060 K, height 2.9e-5 m | A: 1164.00 A on span 2; B: 1381.10 A on span 0, at 4.5 s |
| `LineRatings_ImmersedTerrain` (immersed ridge) | rating 4.7e-7 A, air 0.063 K, height 3.5e-5 m | A: 1084.09 A on span 2; B: 1292.59 A on span 0, at 4.5 s |

`LineRatings_RanksAndBoxes` asks for the same logs, byte for byte, from 1 rank with one box and 2 ranks with six.
`LineRatings_ConductorModel` asks for the conductor model's ratings on the same span: 895.788 A in both at the first step with the
fire and 1823.965 A without its radiation.

Tolerances: ratings 5e-3 A (the air differs from the formula by 4e-5 K, ERF's discrete hydrostatic balance), wind 1e-6 m/s, angle
1e-4 deg, air 1e-4 K, irradiance 1e-6 relative, positions 1e-6 m. Over the ridge the flow has no closed form: the rating
is checked against the row's own wind and air (1e-3 A), the air against the undisturbed column (0.15 K), and the heights to
8.5e-5 m, because ERF reads a mesh node's terrain height 1e-3 m past the node.
