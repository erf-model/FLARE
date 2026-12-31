# Conductors_StrengthLoss

## Purpose

Checks the strength a conductor loses when a fire heats it (`conductors.thermal.strength_loss`, theory in
`Docs/sphinx_doc/theory/Conductors.rst`, "Strength lost to heating"). The span, the air and the fire's
layout are those of `Conductors_FireHeating`: a 300 m span of a Drake-like ACSR conductor (28.1 mm,
1.628 kg/m, 1.5 m slack, 600 A) between two points 30 m above flat ground in still air at 300 K, over a
40 m disc of prescribed heat release. The disc releases 2e6 W/m^2 here, ten times as much, so that the
middle of the span passes 250 C within the 100 s of the run. The coupling is passive, so the air stays
at rest and cool.

The aluminium strands (4.44 mm, 46 % of the rated strength) lose strength at every node by Morgan's
(1979) annealing formula. The span's capacity is its rated breaking strength times the fraction its
weakest node has left. The rated strength is a test value, 14.5 kN, a little above the span's tension
(a Drake conductor's is 140 kN). The tension stays below it for the whole run and passes the heated
strength during the run, so the row in `conductors/failures.dat` exists only because of the loss.

## Files

- `Conductors_StrengthLoss.i`: the deck, 1500 x 1000 x 300 m on 30 x 20 x 12 cells, 200 steps of 0.5 s.
- `input_sounding`: still air, potential temperature 300 K, surface pressure 1000 hPa.
- `strength_loss_reference.py`: Morgan's eqs (20b) and (21) and Harvey's (1972) models 1, 2 and 4 as the
  papers print them, each with its rule for a changing temperature (the time at the new temperature that
  gives the loss so far, then the new period). Pure Python, no numpy, and no code shared with FLARE: the
  C++ holds Morgan's rule as a sum of rate times time, so the two agree only if both follow the paper. Run
  on its own it prints the values the unit tests pin (`Structures/Tests/Unit/ERF_GTestStrengthLoss.cpp`).
- `check_strength_loss.py`: the check of this run. It requires that
  1. the span's weakest node is one node for the whole run, so that its logged temperatures are its history;
  2. the aluminium's loss in every row of `conductors/conductor_strength.dat` is Morgan's over that
     history, and the span's fraction is 1 - f W / 100;
  3. the weakest node's temperature is the hottest node's of `conductors/conductor_temperature.dat` where
     the two logs name the same node, and never above it;
  4. the span's largest tension (`S1.dat`) stays below the rated strength, and first passes the heated
     strength in the step `conductors/failures.dat` names, with that row's demand and capacity;
  5. the aluminium has lost at least 10 % at the end, so that the checks cannot pass on a cold line.

## Data and acknowledgements

No external data files. The formulas and constants are those of

- Morgan, V. T. (1979). The loss of tensile strength of hard-drawn conductors by annealing in service.
  *IEEE Transactions on Power Apparatus and Systems*, PAS-98(3), 700-709;
- Harvey, J. R. (1972). Effect of elevated temperature operation on the strength of aluminum conductors.
  *IEEE Transactions on Power Apparatus and Systems*, PAS-91(5), 1769-1772 (also IEEE Std 1283-2013,
  Annex C).

We thank the authors. The papers are not redistributed here; `strength_loss_reference.py` holds only the
equations and constants written out. The conductor's properties are typical of a 795 kcmil 26/7 ACSR
conductor; the resistances, the rated strength and the aluminium's share of it are test values, not a
manufacturer's data.

## How to run

Build FLARE with `-DERF_ENABLE_STRUCTURES=ON -DERF_MOORDYN_USE_STUB=ON -DERF_ENABLE_FIRE=ON`, FFT and
MPI, then

    mpiexec -n 2 erf_exec Conductors_StrengthLoss.i
    python3 check_strength_loss.py --dt 0.5
    python3 strength_loss_reference.py

## Expected results

`check_strength_loss.py` prints, for the run on 2 ranks:

    weakest node 10; aluminium loss at the end 55.0594 % (log 55.0594 %), fraction of the rated strength 0.746727
    largest difference of the loss 1.18e-08 %, of the fraction 7.04e-11
    the weakest node is the hottest in 200 of 200 rows; its highest temperature 340.45 C
    largest tension 13463.92 N against a rated strength of 14500.00 N
    failure at t = 85 s: demand 12194.16 N over 12188.97 N (failures.dat: t = 85 s, 12194.16256 N over 12188.97467 N)
    PASS

| Time (s) | Temperature of the weakest node (C) | Aluminium's loss (%) | Fraction of the rated strength |
|---|---|---|---|
| 20 | 114.5 | 0.08 | 0.9996 |
| 40 | 172.1 | 0.62 | 0.9971 |
| 60 | 229.2 | 4.43 | 0.9796 |
| 75 | 271.5 | 17.04 | 0.9216 |
| 85 (failure) | 299.3 | 34.65 | 0.8406 |
| 100 | 340.4 | 55.06 | 0.7467 |

The span's tension falls from 13.46 kN to 12.01 kN as the heated conductor lengthens, and never reaches the
rated 14.5 kN. The run prints the two notes of the model: the steel core from 200 C (50 s) and the end of
Morgan's data at 250 C (67.5 s). From there the loss is the formula's beyond its data.

Tolerances: loss 1e-5 % (the log carries ten digits of the temperature), fraction 1e-7, the failure's
time exact, its demand and capacity 1e-6 of their values.

## CTest

- `Conductors_StrengthLoss` (2 ranks): the run and `check_strength_loss.py`.
- `Conductors_StrengthLoss_Restart`: restart parity of `conductor_strength.dat`, `conductor_temperature.dat`,
  `failures.dat` and `S1.dat` from a checkpoint at 75 s (loss 17 %) to 95 s, across the failure at 85 s.
- `Conductors_StrengthLoss_*Abort` (on `Conductors_PrescribedWind`): the option without the thermal model,
  an unknown model or alloy, no rated strength, a missing `strand_diameter` or `aluminum_strength_fraction`, and
  values out of range.
- Unit tests `StrengthLoss.*` and `Conductors.AHeatedSpansCapacityIsItsStrengthLeft` pin the papers' worked
  examples (see the theory's "Verification of the strength loss").
