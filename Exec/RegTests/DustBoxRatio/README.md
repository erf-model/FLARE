# DustBoxRatio

## Purpose

Checks that the dust module gives the same answer when the atmosphere boxes
have x,y lengths that `erf.dust.grid_ratio` does not divide.

Until December 2026 the dust module stopped such a run at start-up
(`[DUST] Box sizes not divisible by grid_ratio`). The rule was not needed: each
dust box is its atmosphere box refined by the ratio C, so it is whole dust cells
for any box length, it sits on the same rank, and dust cell i lies in atmosphere
cell i / C of that box.

The fire module keeps its own rule (every box length must divide by
`erf.fire.grid_ratio`), so this case runs the dust module without the fire.

## Files

- `inputs`: 20 x 20 x 30 atmosphere cells of 100 m x 100 m x 20 m, periodic in x
  and y, a uniform 8.5 m/s wind, 40 steps of 0.5 s, the dust module with three
  size bins, one site and one receptor.
- `input_sounding`: the wind and temperature of the deck.
- `dust_suppression.asc`: a 4 x 4 suppression raster with 16 different values.
- `dust_road_schedule.csv`: one haul road across the domain.
- `dust_blast_schedule.csv`: two blasts whose discs cross box edges.
- `run_dustboxratio.sh`: runs the deck six times (below) and the checks.
- `check_dustboxratio.py`: the field and CSV checks. It reads plotfiles with
  `erf_plotfile.py` from ERF's `Exec/Tools` (CTest copies it into the test
  directory; copy it by hand otherwise). It needs no numpy.

## Data

None. The case uses no external data.

## How to run

```bash
[MPIRUN="mpirun -np 2"] [FCOMPARE=/path/to/amrex_fcompare] sh run_dustboxratio.sh /path/to/flare
```

## Expected Results

For `erf.dust.grid_ratio` = 4 and then 5, the deck runs on one rank with one
20 x 20 box, and on two ranks with `amr.max_grid_size_x/_y = 8`, which gives
nine boxes of 7, 7 and 6 cells a side.

1. The split run has nine boxes, and neither 6 nor 7 divides by the ratio.
2. The dust plotfiles of the two runs at step 40 agree in every field
   (`amrex_fcompare`, relative tolerance 1e-12).
3. The dust fields are not trivial: emission flux, suppression, surface
   concentration and deposition each take more than one value over the grid.
4. Every dust CSV and `.dat` file of the one-box run exists in the split run
   with the same rows and the same numbers (relative tolerance 1e-12).
5. A restart of the split run from its checkpoint at step 20 ends with the dust
   plotfile of the uninterrupted split run (relative tolerance 1e-14; measured
   identical).

Measured in December 2026 (double precision): the CSV files are identical, and
the plotfiles differ by at most 2.6e-14 (relative, emission flux). The
atmosphere itself is not bit-identical between the two box layouts, and the
friction velocity the dust module reads differs by 6e-15.

Not exercised: the terrain slope and terrain wind of the dust module (the deck
is flat), dust particles, and the fire coupling. With the fire on,
the fire module's own box rule stops a run with such boxes. (`erf.fire.region`,
which lifts that rule, cannot be combined with the dust module: the run stops
at start-up.)

## CTest

`DustBoxRatio` (MPI builds in double precision, not Windows), two ranks. It replaces
`DustBoxRatio_abort`, which required the run to stop.
