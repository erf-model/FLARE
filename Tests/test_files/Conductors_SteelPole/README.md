# Conductors_SteelPole

## Purpose

Checks a tubular steel pole as a tower type (`conductors.<type>.structure = pole`, theory in
`Docs/sphinx_doc/theory/TowerFrame.rst`, "Tubular steel poles"). One line of two 150 m spans hangs
from a 12-sided pole at (750, 500) between two fixed ends, 30 m above flat ground. The pole's shaft
tapers from 0.9 m across the flats at the ground to 0.4 m at the cross-arm, with a 10 mm wall and a
20 mm inside bend radius; it has a 2 m peak and a round 6 m cross-arm (250 x 8 mm). ERF generates
its frame: 10 shaft segments, each with the section at its mid-height, on one fixed foundation;
16 nodes, 15 members, 5.33 t, first natural frequency 0.86 Hz. The steel's yield strength is
448 MPa (65 ksi).

A prescribed wind of 25 m/s, 53 degrees from the line (`conductors.prescribed_velocity = 15 20 0`),
loads the pole and the line from t = 0. FLARE's fire engine releases a prescribed 1.6e6 W/m^2 over a
20 m disc beside the pole (`erf.fire.prescribed_heat.*`; nothing else burns), and the coupling is
passive, so each member's steel temperature follows its EN 1993-1-2 heat balance alone
(`conductors.thermal.towers = true`). The base segment passes 400 C, where the steel's yield
strength starts to fall, and the frame is rebuilt as the steel softens. The foundation's allowable
overturning moment (1.2e5 N m) is set under the wind's moment, so the capacity record must show it
exceeded from the first step.

## Files

- `Conductors_SteelPole.i`: the deck, 1500 x 1000 x 300 m on 30 x 20 x 12 cells, 150 steps of 2 s,
  fire cells of 10 m (grid ratio 5).
- `input_sounding`: still air, potential temperature 300 K, surface pressure 1000 hPa (the wind on
  the structures is the prescribed one).
- `check_steel_pole.py`: the check of the loads and the strengths. Pure Python, no numpy, and no
  code shared with ERF. From the deck's numbers it recomputes:
  1. the members' sections (`conductors/frame_S1_t1_members.dat`): each shaft segment's diameter at
     its mid-height, the peak, and the round cross-arm;
  2. at t = 0, the drag on the shaft, the peak and the cross-arm (the wind normal to each member; a
     12-sided shaft and a round tube have the shape factor 1.0), the base shear, the overturning
     moment and the vertical load on the one foundation, which is the pole's weight less the line's
     vertical pull, to 1e-6;
  3. at t = 0, the base segment's utilisation, sqrt((M c / I + N / A)^2 + 3 tau_v^2) / F_a, with the thin-walled 12-sided
     section of ASCE/SEI 48-19 Appendix B and F_a of its eqs (5.2-8) and (5.2-9), to 1e-6;
  4. over the last 40 s, the same foundation loads under the wind and the line's pull (means, to
     1 %; the vertical load to 0.2 %) and the base segment's utilisation with the steel's yield
     strength and modulus at its temperature (EN 1993-1-2 Table 3.1), to 1 %;
  5. the capacity record (`conductors/capacities.csv`): one `footing_overturning` component against
     the allowable, exceeded in the first step, and one `member` component per member with capacity
     Fy A at the member's last temperature, to 1e-6; the base segment's demand, its utilisation times
     Fy A, to 3 % (the pole still sways a little after each rebuild).

  The base segment must pass 400 C, so the heated check cannot pass on cold steel.
- `../Conductors_TowerFireHeating/check_tower_heating.py`: the check of the heating, shared with
  that case. It recomputes every member's temperature and the frame's rebuilds from the fire cells,
  here with each tube's area k (Do - t) t, exchange perimeter k Do and intercepted width k Do / pi, where
  k = n tan(pi/n) for n sides and pi for a round tube. Every member must match to 1e-3 K at every step.

## Data and acknowledgements

No data files are downloaded or redistributed. The numbers the check pins come from three documents:

- ASCE/SEI 48-19, *Design of Steel Transmission Pole Structures*, American Society of Civil
  Engineers, 2020, ISBN 978-0-7844-1507-8: the permitted stresses of Section 5.2 and the section
  properties of Appendix B. The standard is copyrighted and is not redistributed here; the code and
  this check cite its equations by number. With thanks to ASCE and the standard's committee.
- RUS Bulletin 1724E-204, *Guide Specifications for Steel Single Pole and H-Frame Structures*, U.S.
  Department of Agriculture, Rural Utilities Service: the wind shape factors of pole cross-sections.
  RUS Bulletin 1724E-205, *Design Guide: Embedment Depths for Concrete and Steel Poles*: the worked
  example whose groundline shear and moment the unit tests reproduce
  (`Structures/Tests/Unit/ERF_GTestPole.cpp`). Both are public documents of the U.S. Government; with
  thanks to the Rural Utilities Service.
- EN 1993-1-2's reduction factors and heating method, as the open-access JRC report of Vassart et
  al. (2014), EUR 26698 EN, doi:10.2788/85432, reproduces them (with thanks to the JRC and the authors).

The pole's dimensions are generic and are not those of a built structure.

## How to run

Build FLARE with `-DERF_ENABLE_STRUCTURES=ON -DERF_MOORDYN_USE_STUB=ON -DERF_ENABLE_FIRE=ON`, FFT and
MPI, then

    mpiexec -n 2 erf_exec Conductors_SteelPole.i
    python3 check_steel_pole.py
    python3 ../Conductors_TowerFireHeating/check_tower_heating.py --dt 2 --fire-lags 1 --fire-dx 10 --flux 1.6e6 --min-rebuilds 5

## Expected results

| Quantity | t = 0 | Last 40 s (mean) |
|---|---|---|
| Drag on the pole, along / across the line | 4637.6 / 5937.8 N | the same |
| Line's pull on the cross-arm, across the line / down | 0 / 2982 N | 1199 / 2942 N |
| Base shear | 7534.2 N | 8506.8 N |
| Overturning moment | 105848 N m | 135503 N m |
| Vertical load on the foundation | 55265 N | 55267 N |
| Base segment's temperature | 26.8 C | 474.5 C at 298 s |
| Base segment's utilisation | 0.04466 | 0.06345 |

The pole weighs 5329.6 kg (52.3 kN). The wind's moment alone is 105.8 kN m; the line's pull adds
30 kN m once the spans have blown out. The overturning moment passes its allowable of 120 kN m at
0.4 s. The base segment (0.875 m across the flats, w/t = 21.8) is compact at every temperature the run
reaches, so its permitted stress stays the yield strength, which falls to 0.83 of its cold value at
477 C; its utilisation rises by the inverse of that factor and with the overturning moment, which
grows from 106 to 136 kN m as the spans blow out. The hottest member is the base segment, at
476.6 C after 300 s; the frame is rebuilt 24 times. The members' temperatures agree with the independent
calculation to 1e-4 K.

The utilisations are small because the pole is sized like a transmission pole and carries one
conductor; the case tests the checks, not a design.

## CTest

- `Conductors_SteelPole`: the run and the two checks (labels `regression;conductors;fire`).
- `Conductors_SteelPole_Restart`: restart parity from a checkpoint at 270 s, after the frame has been
  rebuilt hot; the towers' logs and the member temperatures must continue to 10 digits.
- `Conductors_SteelPole_Release`: 4 steps with `conductors.tower_failure = release`; the pole, over
  its allowable overturning moment, lets go of its line (`check_steel_pole.py --release`).
- `Conductors_SteelPole_*Abort` (15 tests): an unknown `structure`; `solidity`, `allowable_uplift`,
  `frame_panels` or `diagonal_wind_factor` given for a pole; a `pole_wall` of zero or too thin;
  4 segments for this taper;
  `pole_sides` of 6; 16 sides without a `drag_coefficient`; a bend radius above 4 t; `arm_tube`
  with one value; a negative `allowable_overturning`; and `pole_wall` or `allowable_overturning`
  on a lattice type.
- Unit tests: `PoleChecks.*`, `PoleFrame.*`, `PoleTower.*`, `PoleThermal.*`, `PoleCapacity.*` and
  `TowerType.APolesKeysAreChecked` in `Structures/Tests/Unit/ERF_GTestPole.cpp`.
