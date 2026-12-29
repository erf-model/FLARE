# LineRatings_Fire

## Purpose

Checks the fire's part of the ratings along a line route (`erf.structures.model = line_ratings`): a prescribed heat
disc of 2e5 W/m^2 and 40 m radius burns under the middle of line A's first span, in still air that the fire does not
heat (passive coupling). The disc lowers the rating of the spans within the cutoff of 300 m; the column without the
fire's radiation keeps the rating in still air. With `erf.fire.coupling_type = lagged` the same deck has a plume that
moves the air, for the tests that the model leaves the flow unchanged and that a restart continues the ratings.

## Files

- `LineRatings_Fire.i`: the air and the fire of `../Conductors_FireHeating`, with 20 steps of 0.5 s.
- `input_sounding`: still air, potential temperature 300 K, surface pressure 1000 hPa.
- `route.txt`: line A with a bend, and line B, out of the fire's reach.

The check is `../LineRatings_Route/check_line_ratings.py`.

## Data and acknowledgements

No external data.

## How to run

    mpiexec -n 2 flare LineRatings_Fire.i
    python3 ../LineRatings_Route/check_line_ratings.py --deck LineRatings_Fire.i --dt 0.5 --rows 20 --fire-dx 10

## Expected results

| Test | Largest differences from the check | Line A's rating | Without the fire's radiation |
|---|---|---|---|
| `LineRatings_Fire` | rating 1.6e-4 A, air 3.7e-5 K, irradiance 4.5e-6 W/m^2 (of 19229) | 1236.03 A | 1824.16 A |
| `LineRatings_FireOnFinerLevel` (fire on 5 m cells) | rating 1.9e-4 A, air 4.6e-5 K, irradiance 1.2e-6 W/m^2 | 1236.98 A | 1824.16 A |

Line B is out of reach and keeps 1824.17 A. The first row is without the fire: the lines are coupled before the fire's
first step. The limit of 300 C is a test value; at 100 C the disc's radiation alone overheats the conductor and the rating is 0.
`LineRatings_FlowUnchanged` asks for a zero difference between the plume with the model and without it, and
`LineRatings_Restart` for the uninterrupted run's logs from a checkpoint between two output steps.
