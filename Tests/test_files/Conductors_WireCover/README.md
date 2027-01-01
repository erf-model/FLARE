# Conductors_WireCover

## Purpose

Checks a covered conductor (tree wire) over a fire: `conductors.<line>.cover_thickness`, theory in
`Docs/sphinx_doc/theory/Conductors.rst`, "Covered conductors". The span, the air and the fire's layout are those of
`Conductors_FireHeating`: 300 m between two points 30 m above flat ground in still air at 300 K, over a 40 m disc of
prescribed heat release. The line S1 is a 1/0 ACSR wire with a 4.2 mm cover (18.5 mm over the cover) that carries 200 A.
The line B1 is the same wire without the cover, 5 m beside it. The coupling is passive, so the air stays at rest and cool.

The fire irradiates the middle of the span within the range of the published cone calorimeter tests. The surface of the
cover on the side toward the fire passes `cover_damage_temperature` during the run while the metal under it is far cooler.

## Files

- `Conductors_WireCover.i`: the deck, 1500 x 1000 x 300 m on 30 x 20 x 12 cells, 120 steps of 0.5 s.
- `input_sounding`: still air, potential temperature 300 K, surface pressure 1000 hPa.
- `check_wire_cover.py`: solves the metal and the cover again at the hottest node, explicit in time, with 50 rings and the
  IEEE Std 738-2023 losses written out. Standard library only, and no code shared with FLARE. It requires that
  1. the covered line has one row per step in `conductors/conductor_cover.dat`, and the bare line none;
  2. the node's irradiance is zero in the first step (the lines see the fire of the step before), then steady and between 25 and 80 kW/m^2;
  3. at 5, 10, 20, 40 and 60 s the facing surface is within 3 K, the mean surface within 2 K and the metal within 1 K;
  4. the damage starts at the first row whose surface is at the limit, never heals, reaches some of the nodes only, and spreads between 40 s and 60 s;
  5. the covered metal is cooler than the bare wire, and below half the damage temperature.

## Data and acknowledgements

No data files are needed or redistributed. The inputs and the unit tests use values from

- Exponent, Inc. (2022). *Effectiveness and Implementation Considerations of Covered Conductors: Testing and Analysis*,
  for Southern California Edison, Pacific Gas and Electric and San Diego Gas & Electric: the covers' layers and diameters
  (Tables 2 and 3) and the times to ignition (Table 22);
- Girshin, S., et al. (2016). Thermal Rating of Overhead Insulation-Covered Conductors in the Steady-State Regime.
  *MATEC Web of Conferences* 70, 10006, doi:10.1051/matecconf/20167010006 (CC BY 4.0): the worked example of section 4.2;
- Hendrix (Marmon Utility LLC), *Tree Wire Ampacity Charts*: the ratings of four wires;
- Prysmian, *Tree Wire* and *TransPowr* catalogs (US): cover thicknesses and resistances.

We thank the authors, the three utilities and the manufacturers. The report and the catalogs are under copyright and are not
redistributed here; the tests hold only the numbers they compare with.

The cover's conductivity (0.29 W/(m K)), density times specific heat (2.116 MJ/(m^3 K)), absorptivity and emissivity (0.9) are
typical values for polyethylene, not measurements of a product. `cover_damage_temperature` = 460 C is the surface temperature
the model gives, with these properties, at the measured times to ignition on average (463 C, standard deviation 30 C). It is a
middle value for this test, not a cautious limit: see "Damage of the cover" in the theory.

The resistance at 75 C follows from the one at 25 C with aluminium's temperature coefficient (0.00403 per K). A catalog's AC value at
75 C is higher for a 6/1 ACSR wire, whose steel core adds losses; the line through the two then turns negative below about -120 C, which
the input check refuses.

## How to run

Build FLARE with `-DERF_ENABLE_STRUCTURES=ON -DERF_MOORDYN_USE_STUB=ON -DERF_ENABLE_FIRE=ON`, FFT and MPI, then

    mpiexec -n 2 erf_exec Conductors_WireCover.i
    python3 check_wire_cover.py

## Expected results

`check_wire_cover.py` prints PASS for every check. On 2 ranks, with the independent solution in parentheses (node 10, 76 kW/m^2):

| Time (s) | Fire-facing surface (C) | Mean surface (C) | Metal (C) | Damaged nodes |
|---|---|---|---|---|
| 5 | 255.8 (258.0) | 121.3 (122.0) | 65.1 (65.1) | 0 |
| 10 | 339.0 (340.6) | 150.1 (150.6) | 65.3 (65.2) | 0 |
| 20 | 438.6 (439.8) | 188.6 (189.0) | 68.4 (68.2) | 0 |
| 40 | 540.8 (541.7) | 238.6 (238.9) | 86.6 (86.4) | 3 |
| 60 | 589.8 (590.4) | 273.0 (273.2) | 113.7 (113.6) | 5 |

The cover first reaches 460 C at 23.5 s, when the metal has warmed by 5.5 C. The bare wire beside it is at 202 C at 60 s.

## CTest

- `Conductors_WireCover` (2 ranks): the run and `check_wire_cover.py`.
- `Conductors_WireCover_Restart`: restart parity of `conductor_cover.dat`, `conductor_temperature.dat` and `S1.dat` from 40 s to 60 s.
- `Conductors_WireCover_*Abort` (on `Conductors_PrescribedWind`): a cover without the thermal model, without its conductivity or heat
  capacity, and values out of range.
- Unit tests `WireCover.*`: the published ignition times, ratings and worked example, the heat kept over a step, and the limits.
