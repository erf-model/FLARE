# Conductors_WoodPole

## Purpose

Checks a wood pole as a tower type (`conductors.<type>.structure = wood_pole`, theory in
`Docs/sphinx_doc/theory/TowerFrame.rst`, "Wood poles"): its frame, its strength check, and the
section a fire chars away. One line of two 100 m spans hangs from a wood pole at (750, 500) between
two fixed ends, 14.478 m above flat ground. The pole is the Douglas fir, 55 ft, class 1 pole of RUS
Bulletin 1724E-200 Appendix F, 47.5 ft above the ground: 371.1 mm (14.61 in) at the groundline and
218.2 mm (8.59 in) at the cross-arm, with a 0.5 m peak and a 3 m timber cross-arm of 92 x 238 mm.
ERF generates its frame: 10 shaft segments, each with the solid round section at its mid-height, on
one fixed foundation; 16 nodes, 15 members, 876 kg, first natural frequency 0.99 Hz. The shaft's
bending strength is 55.2 MPa (8000 psi) and the cross-arm's 51.0 MPa (7400 psi).

A prescribed wind of 25 m/s, 53 degrees from the line (`conductors.prescribed_velocity = 15 20 0`),
loads the pole and the line from t = 0. FLARE's fire engine releases a prescribed 1.6e5 W/m^2 over a
20 m disc beside the pole (`erf.fire.prescribed_heat.*`; nothing else burns), and the coupling is
passive. With `conductors.thermal.towers = true` every member whose fire irradiance is at least
`char_onset_flux` (23 kW/m^2) chars at `char_rate` (1.5 mm/min). The irradiance is over the onset
on the five lowest shaft segments and under it on the other ten members, so the case tests both
sides of the onset. The zero-strength layer (7 mm) builds up over 600 s and is still growing when
the run ends. The rate, the onset flux and the build-up time are not the defaults, so that the
check shows each one is read; the layer is the default, and `Conductors_WoodHFrame` gives another.

## Files

- `Conductors_WoodPole.i`: the deck, 1500 x 1000 x 300 m on 30 x 20 x 12 cells, 150 steps of 2 s,
  fire cells of 10 m (grid ratio 5).
- `input_sounding`: still air, potential temperature 300 K, surface pressure 1000 hPa (the wind on
  the structures is the prescribed one).
- `check_wood_pole.py`: the check. Pure Python, no numpy, and no code shared with ERF. From the
  deck's numbers it recomputes:
  1. the members' sections (`conductors/frame_S1_t1_members.dat`): each shaft segment's diameter at
     its mid-height and at its upper end, the peak, and the timber cross-arm with its own strength;
  2. every member's fire irradiance (the three-point Gauss mean of the point-source sum over the
     fire's cells; the largest is compared with the run's to 1e-6, the others through the onset)
     and, from it, every member's char depth at every logged step, to 1e-9 m
     (`conductors/tower_S1_t1_member_char.dat`). At least one member must char and one must not,
     and no irradiance may lie within 5 % of the onset;
  3. the summary (`conductors/wood_char.dat`): the largest char depth and its member, the longest
     exposure, the largest irradiance (to 1e-6), the least fraction of a dimension left, the
     number of times the frame was rebuilt, which must equal the count the stiffness rule gives,
     and no member charred through or under the least width of the one-dimensional rate;
  4. at t = 0, the drag on the round shaft and on the flat timber cross-arm (coefficient 1.5625 on
     its depth), the base shear, the overturning moment and the vertical load, to 1e-6;
  5. the shaft's governing utilisation, (M / S + N / A) / F_b over the two ends of every segment:
     at t = 0 on the whole sections, to 1e-6, and over the last 40 s on the sections less the char
     depth and the zero-strength layer, to 0.2 %. The vertical load must stay the pole's weight
     less the line's pull, to 0.2 %, since a charred member keeps its mass. The forces of this
     pole do not depend on its stiffness, so the script also checks the frame itself: the
     cross-arm's deflection across the line over the last 40 s is that of the stepped cantilever
     on the sections of the last rebuild (the integral of M (H - z) / (E I)), to 1 %, and at least
     15 % over the uncharred pole's;
  6. the capacity record (`conductors/capacities.csv`): one `footing_overturning` component, not
     exceeded, and one `member` component per member with capacity F_b A on the section left, to
     1e-6; the governing member's demand, its utilisation times that, to 3 %.

## Data and acknowledgements

No data files are downloaded or redistributed. The numbers come from these documents:

- RUS Bulletin 1724E-200, *Design Manual for High Voltage Transmission Lines*, U.S. Department of
  Agriculture, Rural Utilities Service, 2015: the moment capacity M_A = F_b S (under Eq. 13-1), the
  designated strengths and moduli (Tables 13-1 and 13-2), the pole's dimensions and its moment
  capacities of 124.6 and 204.2 ft-kips (Appendix F), which the unit tests reproduce, and the wind
  pressures on round and flat surfaces. A public document of the U.S. Government; with thanks to
  the Rural Utilities Service.
- König, J. (2005), Structural fire design according to Eurocode 5: design rules and their
  background, *Fire and Materials* 29, 147-163, doi:10.1002/fam.873: the reduced cross-section
  method, the notional char depth ratio of 1.23, the zero-strength layer and the least width for
  the one-dimensional rate. The paper is copyrighted and is not redistributed here.
- Frangi, A., Just, A., Hakkarainen, J., Schmid, J. and Werther, N. (2023), Eurocode 5 revision:
  fire design of timber structures, INTER meeting 56, paper 56-16-01,
  doi:10.3929/ethz-b-000649537: a zero-strength layer constant in time, 10 mm for members in
  bending and 14 mm as the general value for linear members (`zero_strength_layer = 0.010` with
  `zero_strength_time = 0`; the model's defaults are the 7 mm over 20 min of EN 1995-1-2, 2004).
  Not redistributed here.
- Schmid, J. and Frangi, A. (2021), *Open Engineering* 11, 435-452, doi:10.1515/eng-2021-0043
  (CC BY 4.0), and Machado, J. S., Cordeiro, E., Knapic, S., Morgado, T. and Dias, A. M. P. G.
  (2025), *Fire* 8(1), 3, doi:10.3390/fire8010003 (CC BY 4.0): the measured range of char rates
  and of char depths on poles, which is why the rate and the onset flux are inputs.

With thanks to these authors. The char rate, the onset flux and the fire of this case are chosen to
test the code; they are not measured values for a wildfire.

## How to run

Build FLARE with `-DERF_ENABLE_STRUCTURES=ON -DERF_MOORDYN_USE_STUB=ON -DERF_ENABLE_FIRE=ON`, FFT and
MPI, then

    mpiexec -n 2 flare Conductors_WoodPole.i
    python3 check_wood_pole.py

## Expected results

| Quantity | t = 0 | Last 40 s (mean) |
|---|---|---|
| Drag on the pole, along / across the line | 1095.9 / 1279.7 N | the same |
| Line's pull on the cross-arm, across the line / down | 0 / 1890 N | 762 / 1871 N |
| Base shear | 1684.8 N | 2208.9 N |
| Overturning moment | 12196 N m | 21446 N m |
| Vertical load on the foundation | 10481 N | 10449 N |
| Largest char depth | 0 | 7.45 mm at 300 s |
| Governing utilisation (base segment) | 0.04583 | 0.09388 |

Member irradiances (W/m^2), shaft segments from the ground up, then the peak and the four cross-arm
members: 37508, 38949, 36663, 31764, 26105, 20966, 16794, 13560, 11081, 9169, 8113, 11128, 10936,
11317, 11481. The five lowest segments are over the onset of 23000 W/m^2 and char from the second
step (the fire's sources reach the structures one step after the fire starts): 149 steps of 2 s at
1.5 mm/min give 7.45 mm. With 3.5 mm of the zero-strength layer built up by then, the base segment
has lost 10.9 mm from its surface and keeps 0.94 of its diameter and 0.83 of its section modulus;
the fifth segment, the narrowest one that chars, keeps 0.928 of its diameter. The frame is rebuilt
14 times.

The utilisation doubles over the run for two reasons: the overturning moment grows from 12.2 to
21.4 kN m as the spans blow out, and the charred section carries it on 0.83 of its section modulus
(0.844 on average over the last 40 s, while the layer is still building up).
The calculation and the run both give 0.09388 for the last 40 s. A rebuild keeps this pole's
member forces, so the pole does not sway from it; the line's tension follows each rebuild by a
step of 0.8 %. The pole weighs 875.8 kg and
keeps that mass as it chars.

The utilisations are small because the pole carries one conductor on short spans; the case tests
the checks, not a design. The pole's groundline capacity is 277 kN m (204.2 ft-kips).

## CTest

- `Conductors_WoodPole`: the run and the check (labels `regression;conductors;fire`).
- `Conductors_WoodPole_Restart`: restart parity from a checkpoint at 270 s, after the frame has been
  rebuilt on reduced sections; the char logs, the towers' log and the capacity record must continue
  to 10 digits.
- `Conductors_WoodSteelPoles` and `Conductors_WoodSteelPoles_Restart` (their own folder): the same
  pole beside a steel pole in the same fire, checked by this script with `--steel-tower S2_t1`.
- `Conductors_WoodPole_RestartUncharredAbort`: a restart with `conductors.thermal.towers = false`
  from that checkpoint stops, naming the key.
- `Conductors_WoodPole_*Abort` (15 tests): `yield_strength` or `solidity` given for a wood pole; a
  `wood_strength`, `wood_modulus` or `wood_density` that is not positive; a negative
  `wood_shear_modulus` or `arm_strength`; `arm_timber` with one value; 2 segments for this taper;
  `char_rate`, `char_onset_flux`, `zero_strength_layer` or `zero_strength_time` out of range; no
  `char_onset_flux` with the charring on; and `char_rate` on a steel pole.
- Unit tests: `WoodChecks.*`, `WoodPoleFrame.*`, `WoodPoleTower.*`, `WoodChar.*` and
  `TowerType.AWoodPolesKeysAreChecked` in `Structures/Tests/Unit/ERF_GTestWoodPole.cpp`.
