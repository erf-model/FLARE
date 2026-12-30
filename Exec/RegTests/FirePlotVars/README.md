# FirePlotVars

## Purpose

Checks `erf.fire.plot_vars`, the list of fields the fire plotfile holds. By
default the plotfile holds every field of the run's options (20 base fields
plus the blocks of the enabled models). With `erf.fire.plot_vars` it holds the
named fields only, in the order given.

## Files

- `inputs`: the FarsiteDefault deck (short grass, 10 m fire cells, a 30 m
  ignition disc, one-way coupling), 40 steps, one fire plotfile at step 40.
- `input_sounding`: the sounding of that deck.
- `run_plotvars.sh`: runs the deck four times (below) and calls the checker.
- `check_plotvars.py`: compares the plotfile written with `plot_vars` with the
  full one. It reads plotfiles with `erf_plotfile.py` from ERF's `Exec/Tools`
  (CTest copies it into the test directory; copy it by hand otherwise).

## Data

None. The case uses no external data.

## How to run

```bash
[MPIRUN="mpirun -np 2"] sh run_plotvars.sh /path/to/flare
```

## Expected Results

1. The deck as it is writes every field (22 here: the 20 base fields and the two live-fuel moistures).
2. With `erf.fire.plot_vars = fire_arrival_time fire_phi` the plotfile holds
   those two fields in that order (not the order of the full plotfile), and
   every value equals the full plotfile's field of the same name.
   `FireMetadata.json` gives 2 fields.
3. `erf.fire.plot_vars = fire_phi fire_crown_active` stops the run at start-up,
   before the first step: this deck has no crown fire, so that field is not in
   its plotfile. The message lists the fields the run can write.
4. `erf.fire.plot_vars = fire_phi fire_phi` stops the run: a name is given twice.

The script prints one PASS or FAIL line per check and `ALL PASS` at the end.

## CTest

`FirePlotVars` (two ranks), in `Tests/CTestList.cmake`.
