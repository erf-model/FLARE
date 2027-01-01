# Conductors_WoodSteelPoles: a wood pole and a steel pole in the same fire

## Purpose

`conductors.thermal.towers = true` acts on every tower that bends as a frame: the fire heats a steel
tower's members and chars a wood pole's. This case has both in one run. It tests that each tower goes
to its own model, that the wood pole's results are those of the wood pole alone
(`Conductors_WoodPole`), and that a restart continues both.

## Files

| File | Content |
|---|---|
| `Conductors_WoodSteelPoles.i` | the deck of `Conductors_WoodPole` with a second line, 40 m further from the fire, on the tubular steel pole of `Conductors_SteelPole` |
| `input_sounding` | the neutral sounding of `Conductors_WoodPole` |
| `README.md` | this file |

The check is `../Conductors_WoodPole/check_wood_pole.py` with `--steel-tower S2_t1`.

## Data and acknowledgements

No data files are downloaded or redistributed. The wood pole and its sources are those of
`Conductors_WoodPole` (RUS Bulletin 1724E-200; König 2005; Frangi et al. 2023), and the steel pole is
that of `Conductors_SteelPole` (ASCE/SEI 48-19; RUS Bulletins 1724E-204 and 1724E-205). See the two
cases' READMEs for the full references. With thanks to the USDA Rural Utilities Service, to ASCE and to
these authors.

## How to run

```bash
mpiexec -n 2 ./flare Conductors_WoodSteelPoles.i
```

```bash
python3 ../Conductors_WoodPole/check_wood_pole.py --steel-tower S2_t1
```

## Expected Results

The wood pole `S1_t1` gives every number of `Conductors_WoodPole`: five of its fifteen members char to
7.45 mm, its frame is rebuilt 14 times and its governing utilisation goes from 0.04583 to 0.09388. The
fire is prescribed, so the second line does not change it.

The steel pole `S2_t1` stands 30 m from the fire's centre. Its hottest member takes 6.9 kW/m^2 and
warms from the air's 26.8 C to 38.5 C in 300 s, which is under the temperature at which steel loses strength, so its
frame is not rebuilt.

`wood_char.dat` and `tower_S1_t1_member_char.dat` hold the wood pole only; `tower_temperature.dat` and
`tower_S2_t1_member_temperature.dat` hold the steel pole only.

## CTest

| Test | What it checks |
|---|---|
| `Conductors_WoodSteelPoles` | the run and `check_wood_pole.py --steel-tower S2_t1` |
| `Conductors_WoodSteelPoles_Restart` | a restart at step 135 continues to step 150 with the char, temperature, tower and capacity logs equal to 10 digits |
