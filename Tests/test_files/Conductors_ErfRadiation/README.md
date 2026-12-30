# Conductors_ErfRadiation

## Purpose

Checks the sun's heating of a conductor under ERF's radiation
(`conductors.thermal.solar_model = erf_radiation`; theory in `Docs/sphinx_doc/theory/Conductors.rst`, "The sun by
date", "ERF's clouds"). The model scales IEEE Std 738-2012's clear-sky flux by a clear-sky index: the shortwave down
of ERF's radiation model at each node over the clear sky's flux on a horizontal surface, at most 1. The span, the flow
and the wind are those of `../Conductors_ClearSky`. The run starts at 19:00 UTC on 21 December 2026 at 40° N, 105° W,
the mean solar noon there: the sun stands 26.5° up in the south, across the span. ERF's two-stream radiation runs
with a grey haze that does not scatter. The case is a test of the code, not a rating study.

## Files

- `Conductors_ErfRadiation.i`: the deck of `../Conductors_ClearSky` on 21 December with
  `conductors.thermal.solar_model = erf_radiation`, `erf.radiation_model = TwoStream`, a shortwave optical depth of
  0.03 in each of the 12 layers and a fixed irradiance of 1361 W/m² at the top. 10 steps of 0.5 s.
- `check_erf_radiation.py`: the check. Pure Python, and no code shared with FLARE. Below `n` layers of optical depth
  `tau` the two-stream model's shortwave down is `S0 mu0 exp(-n tau / mu0)`, so where the index is below 1 the flux
  normal to the conductor is `S0 exp(-n tau / mu0) sin(theta)`: the clear sky's flux drops out. The script works out
  `mu0` from IEEE Std 738-2012's eqs 16a and 16b and bounds the last column (`E_sun_W_m2`) of every row of
  `conductor_temperature.dat` and `conductor_rating.dat` by that product for the 12 and the 11 layers above the
  cells the span hangs in, times the sine for an axis that slopes by 11° and 1. The rows at `--clear-times` (the
  first row by default) must be the clear sky's instead, from the standard's eqs 18 and 20; with `--mode clear`
  every row must be.

## Data and acknowledgements

No external data. The formulas and coefficients are those of IEEE Std 738-2012, *IEEE Standard for Calculating the
Current-Temperature Relationship of Bare Overhead Conductors* (IEEE, 2013); the standard itself is not redistributed
here.

## How to run

Build FLARE with MPI, `-DERF_ENABLE_STRUCTURES=ON` and the bundled MoorDyn stub, then

    mpiexec -n 2 flare Conductors_ErfRadiation.i
    python3 check_erf_radiation.py --deck Conductors_ErfRadiation.i

The other tests add inputs on the command line and options of the check:

| Test | Added to the run | Added to the check |
|---|---|---|
| `Conductors_ErfRadiationThinHaze` | `erf.radiation.tau_per_layer=0.001` | `--tau 0.001 --mode clear` |
| `Conductors_ErfRadiationRestart` | `max_step=5 erf.check_file=chk erf.check_int=5`, then a second run with `erf.restart=chk00005 erf.check_file=rst/chk` | `--clear-times 0.5 3.0` |

## Expected results

The clear sky's flux on a surface that faces the sun is 907.3 W/m² (790.9 W/m² at sea level times 1.147 for 1500 m).

| Test | Rows | Logged flux normal to the conductor | Bounds |
|---|---|---|---|
| `Conductors_ErfRadiation` | first row (t = 0.5 s) | 907.7 W/m² | the clear sky's, 882 to 916 W/m² |
| | later rows | 615.2 to 635.6 W/m² (an index of 0.68 to 0.70) | 587 to 660 W/m² |
| `Conductors_ErfRadiationThinHaze` | all | 902.9 to 907.7 W/m² | the clear sky's |
| `Conductors_ErfRadiationRestart` | t = 0.5 s and t = 3.0 s (the restart's first step) | 907.7 W/m² | the clear sky's |
| | the others | 615.2 to 635.6 W/m² | 587 to 660 W/m² |

The first step of a run and of a restart takes the clear sky's flux: ERF's radiation call follows the conductor
model's step, so the model has no fluxes yet, and the fluxes are not in ERF's checkpoint. The lowest flux is at the
span's lowest node (12 layers above the cell below it), the highest at the ends.

Tolerance: the sun's altitude is taken 0.6° either way in both bounds, more than ERF's declination differs from
eq 16b on any day. The check also asks that the hazy bound stays below 0.9 of the clear sky's, so a run that never
scaled the flux fails.

With the haze the rating is 2798.97 A at t = 5 s; with the thin haze, where the flux is the clear sky's, it is
2791.89 A.

## CTest

`Conductors_ErfRadiation`, `Conductors_ErfRadiationThinHaze` and `Conductors_ErfRadiationRestart` run on 2 ranks
with the MoorDyn stub. The abort test `Conductors_Thermal_ErfRadiationNeedsModelAbort` asks for the message that
names `erf.radiation_model`. The unit tests `SunOnConductor.TheClearSkyIndexScalesTheFlux` and
`SunOnConductor.TheIndexIsSampledFromErfsFluxes` check the index, its inputs and its sampling exactly.
