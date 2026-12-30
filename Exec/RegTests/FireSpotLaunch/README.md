# FireSpotLaunch

## Purpose

Checks, in whole runs, two parts of the Albini spotting model of the fire
layer:

- `erf.fire.spotting.launch_rate` (brands per metre of fireline per second)
  makes the number of brands follow the fireline length and the elapsed time.
  With `erf.fire.spotting.P_base` alone, a probability per launch cell per
  spotting pass, the number follows the count of cells and of passes, so it
  doubles when the time step or the fire cell is halved.
- A spot fire burns the cell it lands in whatever
  `erf.fire.spotting.spot_radius` is. Until December 2026 a radius that did
  not reach the cell centre stamped nothing, and the landing was still counted
  as a spot fire.

The unit tests `SpotLaunch.*` (`Tests/Unit/Fire/ERF_GTestSpotLaunch.cpp`)
check the formulas on their own: the launch chance, the fireline length of
straight, diagonal and circular fronts, the stamp, and the counts of a pass.
This case checks that the fire layer hands the model the right time per pass
and that the counts reach the log and `fire_stats.csv`.

## Files

| File | Content |
|------|---------|
| `inputs_spot_launch` | The deck: short grass (fuel model 1), uniform 8 m/s wind, 25 m fire cells on 50 m atmospheric cells, a fire growing from a 100 m circle for 100 s, spotting from the one row of front cells on a fixed seed |
| `input_sounding` | Uniform 8 m/s westerly, 300 K |
| `run_spot_launch.sh` | Runs the deck six times and checks the `[FIRE SPOTTING]` lines of the logs and `fire_stats.csv` |

## Data and acknowledgements

No external data set is used. The launch rate is a model input with no
published value built in; the checks compare the brand count with the rate
times the fireline length the model reports, and with the Poisson spread of
such a count.

## How to run

```
MPIRUN="mpirun -np 2" ./run_spot_launch.sh /path/to/flare
```

The executable is `flare`. The six runs take about two minutes together on
two ranks:

| Run | Step [s] | Steps per pass | Launch inputs |
|-----|----------|----------------|---------------|
| `rate` | 0.5 | 1 | `launch_rate = 0.004`, `P_catch = 0` |
| `rate_dt` | 0.25 | 1 | the same |
| `rate_two` | 0.5 | 2 | the same |
| `pbase` | 0.5 | 1 | `P_base = 0.05`, `P_catch = 0` |
| `pbase_dt` | 0.25 | 1 | the same |
| `small` | 0.5 | 1 | `P_base = 0.05`, `spot_radius = 5` (a fifth of the cell) |

`P_catch = 0` keeps the brands from igniting, so the first five runs follow
the same fire and differ only in the launches.

## Expected Results

Measured in December 2026 (double precision, 2 ranks):

| # | Check | Value | Reference |
|---|-------|-------|-----------|
| 1 | Spotting passes of `rate`, `rate_dt`, `rate_two` | 200, 400, 100 | the same |
| 2 | Brands launched, `rate` | 251 | 247.4 = rate x summed fireline length x 0.5 s |
| 3 | Brands launched, `rate_dt` | 263 | 247.3 |
| 4 | Brands launched, `rate_two` | 254 | 247.6 |
| 5 | Fireline length at the first pass, `rate` and `rate_dt` | 561.2 m both | equal, between 500 and 700 m |
| 6 | Brands launched, `pbase_dt` against `pbase` | 675 against 320 | twice |
| 7 | `small`: cells flagged as spot ignitions against landings accepted | 803 against 803 | at least half |

The tolerance of checks 2 to 4 is four standard deviations of a Poisson
count (about 63 brands for 247) plus 5 % for the chance of a second brand from
one cell in one pass; that of check 6 is four standard deviations of the
difference of the two counts, 4 sqrt(6 a) with a the count of the first run.
The checks tell a factor of 2 in the rate, not an error of 25 %. The draws are seeded, so a build gives the same counts
on every run; another compiler or precision can give other counts inside the
tolerance.

The fireline length of check 5 is 11 % below the circle's 628 m: the fire is
four cells in radius, where the summed length of the front cells is 9 to
14 % low. It is 0 to 3 % high for straight fronts and within 2 % for circles
more than 20 cells in radius.

`P_catch = 0` in the rate runs keeps the brands from igniting. With spot
fires the launch set also holds the spot cells, each standing for one cell
length until it grows, so the count then follows the cell size again. A
spot one cell wide (check 7) burns its cell but starts to spread only after
several cell-crossing times; the check counts the cells ignited, not their
growth.

Each check was shown to fail on a one-line change of the code: a launch
chance that ignores the time of a pass fails checks 2 and 3 (487 and 1008
brands); a pass time of one step, not the step times `spotting_interval`,
fails check 4 (137 brands); a landing that stamps only the disc fails check 7
(158 cells for 527 brands).

## CTest

`FireSpotLaunch` runs `run_spot_launch.sh` on the build's test rank count;
the script's exit status is the verdict. It is registered only in MPI builds
that are not Windows. Four abort tests cover the input checks of the launch
rate: `FireSpotLaunchRateRange_abort`, `FireSpotLaunchRateBand_abort`,
`FireSpotLaunchRateBurned_abort` and `FireSpotLaunchRatePBase_abort`.

## References

- Albini, F. A. (1983). Potential spotting distance from wind-driven surface fires. USDA Forest Service Research Paper INT-309.
