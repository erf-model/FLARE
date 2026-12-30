# FireCrownInputs

## Purpose

Checks three inputs of the crown fire model in the fire layer, each against a
number computed from the published equation:

- The Cruz, Alexander and Wakimoto (2005) active crown rate of spread reads
  the fine dead (1-h) fuel moisture, the paper's estimated fine fuel
  moisture. Until December 2026 it read the 10-h moisture.
- The Byram fireline intensity of a crowned cell holds the canopy fuel as
  well as the surface fuel, `(h w0 + h_c w_c) R`. Until December 2026 the
  canopy term was left out.
- With `erf.fire.crown.use_passive_blend`, a surface fire below Van Wagner's
  (1977) critical intensity `I_0` keeps its surface rate. Until December
  2026 the rate was raised by `(I / I_0)^(2/3)` of the way to the crown rate.

The 10 m wind of the Cruz rate is fixed with `erf.fire.crown.wind_10m_kmh`,
so the wind conversion (tested by `FireWindHeights`) plays no part here.

## Files

| File | Content |
|------|---------|
| `inputs_crown` | The deck: timber litter (fuel model 10) under a uniform 8 m/s wind, 1-h moisture 8 %, 10-h moisture 10 %, canopy bulk density 0.2 kg/m³, Cruz rate at a fixed 10 m wind of 30 km/h, one step |
| `input_sounding` | Uniform 8 m/s westerly, 300 K |
| `run_crown_inputs.sh` | Runs the deck ten times with different crown switches and checks the `[FIRE]` lines of the logs |

## Data and acknowledgements

No external data set is used. The reference numbers come from the equations
of Cruz, Alexander and Wakimoto (2005), Van Wagner (1977) and Byram (1959),
evaluated in the script.

## How to run

```
MPIRUN="mpirun -np 1" ./run_crown_inputs.sh /path/to/flare
```

The executable is `flare` (the ERF executable `erf_exec` has no fire engine).
The ten runs take a few seconds each:

| Run | Steps | Switches |
|-----|-------|----------|
| `surface` | 1 | no canopy |
| `crown10` | 1 | canopy base 0.5 m (`I_0` = 59.6 kW/m), depth 10 m |
| `crown5` | 1 | canopy base 0.5 m, depth 5 m |
| `dynamic` | 1 | as `crown10` with `erf.fire.moisture_dynamic = true` |
| `below` | 1 | `use_passive_blend`, canopy base 30 m (`I_0` = 27678 kW/m) |
| `above` | 1 | `use_passive_blend`, canopy base 0.5 m |
| `straight` | 6 | as `crown10` |
| `chk` | 3 | as `crown10`, writes `crown_chk00003` |
| `restart` | 3 to 6 | as `crown10`, restarted from `crown_chk00003` |
| `lapsed` | 3 to 4 | restarted from `crown_chk00003` with `use_passive_blend` and canopy base 30 m: the cells that crowned stay crowned, and their rate returns to the surface rate |

## Expected Results

Measured in December 2026 (double precision, 1 rank):

| # | Check | Value | Reference |
|---|-------|-------|-----------|
| 1 | Rate of the crowned cells, `crown10` | 0.7413011557 m/s | 0.741301155655 m/s = 11.02 × 30^0.9 × 0.2^0.19 × exp(-0.17 × 8) / 60, within 1e-6 |
| 2 | Surface rate, `surface` | 0.2811991275 m/s | below half the crown rate |
| 3 | Rate with dynamic moisture | 0.7413108282 m/s | the same within 0.1 % (measured 1.3e-5; the 10-h class would give 0.71 of it) |
| 4 | Largest intensity, `crown10` minus `crown5` | 13794.1319 kW/m | 13794.1319044 kW/m = 18608 × 0.2 × 5 × 0.741301155655, within 1e-6 |
| 5 | Largest intensity, `crown10`, less the canopy term | 37176.58 kW/m | the surface run's intensity (14102.26 kW/m) times the ratio of the rates, within 1e-6 |
| 6 | Surface intensity over `I_0` of the `below` run | 0.510 | between 0.2 and 0.9, so the old blend would have raised the rate |
| 7 | Rate, `below` | 0.2811991275 m/s | equal to `surface`, digit for digit |
| 8 | Intensity, `below` | 14102.26169 kW/m | equal to `surface`, digit for digit |
| 9 | Rate, `above` | 0.7413011557 m/s | the crown rate, within 1e-6 |
| 10 | `[FIRE]` lines of `straight` | 6 | 6 |
| 11 | Last `[FIRE]` line, `restart` | | equal to the last line of `straight` |
| 12 | Largest intensity at step 6, `straight` | 64764.85 kW/m | above the canopy term of check 4 |
| 13 | Rate, `lapsed` | 0.2801127057 m/s | within 2 % of the surface rate |
| 14 | Largest intensity, `lapsed` | 41636.04096 kW/m | 41636.0409609 kW/m = surface term at this run's rate + 18608 × 0.2 × 10 × 0.741301155655, within 1e-6 |

Check 14 holds the canopy term at the crown rate while the cell's own rate is
the surface rate: the canopy burns at the rate the crown fire travelled.

Each check was shown to fail on a one-line change of the code. Reading the
10-h moisture fails checks 1, 4, 5 and 9 (rate 0.71 of the reference); reading
the 10-h class of the dynamic moisture fails check 3; leaving out the canopy
term fails checks 4 and 5; the former blend fails checks 7 and 8; the cell's
own rate in the canopy term fails check 14.

## CTest

`FireCrownInputs` runs `run_crown_inputs.sh` on 1 rank; the script's exit
status is the verdict. It is registered only in MPI builds that are not
Windows. The unit tests `CrownFire.*` (`Tests/Unit/Fire/ERF_GTestCrownFire.cpp`)
check the three formulas on their own.

## References

- Byram, G. M. (1959). Combustion of forest fuels. In: Forest Fire: Control and Use, pp. 61-89.
- Cruz, M. G., Alexander, M. E. and Wakimoto, R. H. (2005). Development and testing of models for predicting crown fire rate of spread in conifer forest stands. Canadian Journal of Forest Research, 35(7), 1626-1639.
- Van Wagner, C. E. (1977). Conditions for the start and spread of crown fire. Canadian Journal of Forest Research, 7(1), 23-34.
