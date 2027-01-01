# Conductors_WoodHFrame

## Purpose

Checks a wood H-frame as a tower type (`conductors.<type>.structure = wood_h_frame`, theory in
`Docs/sphinx_doc/theory/TowerFrame.rst`, "Wood H-frames"): two wood poles under one cross-arm with
an X-brace, each pole on its own foundation, in a wind and beside a fire. One line of two 100 m
spans hangs from the middle of the cross-arm at (750, 500) between two fixed ends, 14.478 m above
flat ground. Each pole is the Douglas fir, 55 ft, class 1 pole of RUS Bulletin 1724E-200
Appendix F, as in `Conductors_WoodPole`: 371.1 mm at the groundline, 218.2 mm at the cross-arm,
with a 0.5 m peak. The poles stand 3.81 m (12.5 ft) apart under a 7 m timber cross-arm of
92 x 238 mm. The X-brace is the 115 kV brace of the bulletin's Table 13-3, 85.7 x 111.1 mm
(3-3/8 x 4-3/8 in), at 45 degrees from 6.0 m to 9.81 m, with the bulletin's 88964 N (20,000 lb) as
its hardware's capacity. ERF generates the frame: 34 nodes, 36 members (26 pole members, 4 of the
cross-arm, 2 bolts, 4 of the brace), 1851 kg, first natural frequency 0.96 Hz.

A prescribed wind of 25 m/s, 53 degrees from the line (`conductors.prescribed_velocity = 15 20 0`),
loads the structure and the line from t = 0. FLARE's fire engine releases a prescribed
1.6e5 W/m^2 over a 20 m disc beside the structure (`erf.fire.prescribed_heat.*`; nothing else
burns), and the coupling is passive. With `conductors.thermal.towers = true` every wood member
whose fire irradiance is at least `char_onset_flux` (20.8 kW/m^2) chars at `char_rate`
(1.5 mm/min). The six lowest members of each pole and two of the four brace members are over the
onset; the other members are under it, and the bolts do not char. The zero-strength layer (9 mm)
builds up over 600 s. The char keys are not the defaults, so that the check shows each one is read.

The coupling step of 2 s does not resolve the frame's first frequency, so the structure's response
is quasi-static. The test builds use the bundled MoorDyn stub for the line.

## Files

- `Conductors_WoodHFrame.i`: the deck, 1500 x 1000 x 300 m on 30 x 20 x 12 cells, 150 steps of
  2 s, fire cells of 10 m (grid ratio 5).
- `input_sounding`: still air, potential temperature 300 K, surface pressure 1000 hPa (the wind on
  the structures is the prescribed one).
- `check_wood_h_frame.py`: the check. Pure Python, no numpy, and no code shared with ERF. It
  builds its own model of the frame from the deck's numbers (Euler-Bernoulli beams solved by the
  direct stiffness method) and recomputes:
  1. the members (`conductors/frame_S1_t1_members.dat`): the poles' segments, cut also where the
     brace meets them, the cross-arm, the two bolts, and the brace's members with their unbraced
     length (2.4907 m, half the diagonal between the poles' faces) and their hardware's capacity;
  2. every member's fire irradiance and every wood member's char depth at every logged step, to
     1e-9 m (`conductors/tower_S1_t1_member_char.dat`). Pole members and brace members must lie
     on both sides of the onset, and no irradiance within 3 % of it;
  3. the summary (`conductors/wood_char.dat`), with the number of times the frame was rebuilt,
     which must equal the count the stiffness rule gives;
  4. at t = 0, the drag on the two shafts, the cross-arm and the braces, the base shear, the
     overturning moment and the vertical load, to 1e-6; each pole's foundation load and the
     governing utilisation from the script's own solution of the frame, to 1e-5;
  5. at the run's end, on the charred frame (the stiffness of the sections the frame was last
     rebuilt on, the strength of the sections left now): the more loaded pole's foundation load
     and the governing utilisation, to 0.3 %, and the cross-arm's displacement along and across
     the line, to 1e-5 (counted, as the log counts it, from where the uncharred frame stood under
     its weight). The displacement must be at least 10 % over the uncharred frame's under
     the same loads, and the governing member's utilisation at least 15 % over its value on the
     whole section, so that the reduced sections are tested;
  6. the braces as columns (`conductors/tower_S1_t1_members.csv`): kl / r, and the compression and
     tension capacities, the least of F_b A, the column load of Eq. 13-17 and the hardware's
     capacity, to 1e-6. The column load must be under F_b A. A brace's utilisation in items 4 and
     5 is its axial force over that capacity plus its bending stress over F_b;
  7. the capacity record (`conductors/capacities.csv`): the three footing components (uplift,
     compression and overturning, each for the more loaded pole), none exceeded, with the last
     demands within 0.5 to 1 % of the script's; one `member` component per wood member, to 1e-6,
     with the capacity F_b A on the section left (a brace's: the lesser of that and the
     hardware's capacity), and none for the bolts.

## Data and acknowledgements

No data files are downloaded or redistributed. The numbers come from these documents:

- RUS Bulletin 1724E-200, *Design Manual for High Voltage Transmission Lines*, U.S. Department of
  Agriculture, Rural Utilities Service, 2015: the pole's dimensions and strength (Appendix F,
  Tables 13-1 and 13-2), the H-frame's assumed behaviour with a point of zero moment at the
  cross-arm (the text with Figure 13-12), the brace's column load (Eq. 13-17), the brace's
  dimensions, the poles' spacing and the unbraced length (Table 13-3, which the unit tests
  reproduce), and the 20,000 lb recommended as a crossbrace's ultimate load. A public document of
  the U.S. Government; with thanks to the Rural Utilities Service.
- König, J. (2005), Structural fire design according to Eurocode 5: design rules and their
  background, *Fire and Materials* 29, 147-163, doi:10.1002/fam.873: the reduced cross-section
  method, the notional char depth ratio of 1.23 and the zero-strength layer. The paper is
  copyrighted and is not redistributed here.
- The other sources of the charring model are listed in `../Conductors_WoodPole/README.md`.

With thanks to these authors. The char rate, the onset flux and the fire of this case are chosen
to test the code; they are not measured values for a wildfire.

## How to run

Build FLARE with `-DERF_ENABLE_STRUCTURES=ON -DERF_MOORDYN_USE_STUB=ON -DERF_ENABLE_FIRE=ON`, FFT
and MPI, then

    mpiexec -n 2 flare Conductors_WoodHFrame.i
    python3 check_wood_h_frame.py

## Expected results

| Quantity | t = 0 | t = 298 s |
|---|---|---|
| Drag on the structure, along / across the line | 2600.6 / 2785.0 N | the same |
| Line's pull on the cross-arm, across the line / down | 0 / 1890 N | 764 / 1870 N |
| Base shear | 3810.4 N | 4397.9 N |
| Overturning moment of the loads about the base centre | 28499 N m | 36840 N m |
| Vertical load on the two foundations | 20051 N | 20032 N |
| Load on the lee pole's / the other pole's foundation | 12702 / 7349 N | 14863 / 5169 N |
| Largest uplift | 0 | 0 |
| Largest char depth | 0 | 7.45 mm at 300 s |
| Cross-arm's displacement along / across the line | 0 | 97.7 / 15.3 mm |
| Governing utilisation | 0.04855 (a brace) | 0.16116 (the same brace, charred) |

The wind across the line loads the lee pole and unloads the other through the X-brace: the two
poles' loads differ by 5.35 kN at t = 0 and by 9.69 kN at the end, when the spans have blown out.
That is a couple of 10.2 and 18.5 kN m across the poles' 3.81 m. Neither pole is in uplift. Each
pole's foundation moment is about 12 kN m at the end, mostly from the loads along the line, which
the brace does not carry.

Fifteen of the 34 wood members char. The brace members on the fire's side take 22.2 and
23.1 kW/m^2 and char; the other two take 19.2 and 16.7 kW/m^2 and do not. After 149 steps at
1.5 mm/min a charred brace has lost 1.23 x 7.45 mm of char and 4.5 mm of zero-strength layer from
each face. It keeps 58.5 x 83.9 mm of its 85.7 x 111.1 mm, and its utilisation rises from 0.065
on the whole section, under the end's loads, to 0.161. The frame is rebuilt 62 times. The
cross-arm moves 97.7 mm along the line, against 75.1 mm for the uncharred frame under the same
loads.

The brace's column load on the whole section is 122.9 kN (kl / r = 100.6), under F_b A = 486 kN
and over the hardware's 89.0 kN, which is therefore the brace's capacity at the start.

The utilisations are small because the structure carries one conductor on short spans; the case
tests the checks, not a design.

## CTest

- `Conductors_WoodHFrame`: the run and the check (labels `regression;conductors;fire`).
- `Conductors_WoodHFrame_Restart`: restart parity from a checkpoint at 270 s, after the frame has
  been rebuilt on reduced sections; the char logs, the towers' log and the capacity record must
  continue to 10 digits.
- `Conductors_WoodHFrame_RestartSpacingAbort` and `Conductors_WoodHFrame_RestartBraceAbort`: a
  restart from that checkpoint with another `pole_spacing` or `brace_timber` stops, since the
  saved motion belongs to another frame.
- `Conductors_WoodHFrame_*Abort` (13 more tests): `pole_spacing` under `base_width`; `arm_length`
  under `pole_spacing + top_width`; `x_brace` with one value, with the head under the foot, with
  the head above the cross-arm, or 9 mm from a segment's end; `brace_timber` with a zero depth;
  a negative `brace_capacity` or `allowable_uplift`; `leg_spacing` given for an H-frame; and
  `pole_spacing`, `brace_capacity` or `allowable_uplift` given for a single wood pole.
- Unit tests: `WoodHFrame.*` (with the brace's sum of its axial and bending ratios against
  closed-form values), `WoodHFrameTower.*`, `TowerType.AnHFramesKeysAreChecked` and
  `WoodChar.AnHFramesBoltsDoNotCharAndTheLogCountsWhatIsThroughAndThin` in
  `Structures/Tests/Unit/ERF_GTestWoodHFrame.cpp`. They cover what the case does not: the three
  rows of Table 13-3, a frame without a brace, uplift on a foundation, and members charred
  through.
