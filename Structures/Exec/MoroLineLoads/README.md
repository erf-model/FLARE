# Line loads at the BPA Moro test site

## Purpose

The transverse load on a suspension string of a 500 kV line, measured in the field, against the
conductor model. Bonneville Power Administration (BPA) instrumented tower 16/4 of the John
Day-Grizzly line 2 near Moro, Oregon, with load cells and swing indicators on the strings of its three
phases and an anemometer at 34.7 m. These are full-scale field measurements on the energized line:
BPA took 23 twelve-minute records from December 1981 to May
1982, two of them in zero wind (N04, and N14, the reference the others are zeroed with). Kadaba (1988)
reduced the other 21 to mean and RMS loads (his Table 9), peak factors (Table 23) and effective force
coefficients (Table 10). This case puts the line into FLARE with the published geometry and asks:

1. **Force balance.** With the tower geometry and spans of Kadaba's Figs. 8 and 9, does the run
   carry the conductor's weight and drag to the 16/4 string as a closed-form force balance says?
   (`run_check.py`, CTest)
2. **Mean load.** With the mean wind of each record handed to the line, how does the run's mean
   transverse load compare with Table 9, and what drag coefficient would match it? (`compare.py`)
3. **Loads in the flow over the terrain (proof of concept).** With the lines standing on the site's
   terrain in an ERF LES of record N08's wind, how do the mean, RMS and peak loads at 16/4 compare
   with Tables 9 and 23? (`make_flow.py`, `make_case.py --mode terrain`, `compare.py record`)

In questions 1 and 2 the wind is uniform along the line (`conductors.prescribed_velocity`), as in
Kadaba's own analysis: the outer phases take the record's mean wind at 15.7 m and the central phase
the wind at 23.8 m (his Table 15). In question 3 every line node takes the wind of the LES; the
lines do not act back on the flow. It is one record on a coarse grid (50 m), a first look rather than
a validation (see Not covered below).

| Item | Value | Source |
|---|---|---|
| Spans | 251.5 m north to 16/3, 449.6 m south to 16/5 | Kadaba Fig. 9 |
| Low points | 134.4 m north of 16/4 (all phases); 241.4 m (outer) and 267.3 m (central) south | Kadaba Fig. 9 |
| Conductor | twin Chukar, 40.7 mm and 3.1 kg/m each subconductor | Kadaba p. 43 |
| Tower 16/4 | strings 3.8 m; outer bottoms 18.3 m up, 6.7 m either side; central 8.4 m higher | Kadaba Fig. 8 |
| Line direction | 8 degrees west of north; Table 10's yaw is the angle between the wind's direction and the normal to the line, 262 or 82 degrees, for every record | Kadaba p. 41, Table 10 |
| Horizontal tension | 42.35 kN per subconductor, the catenary that puts the low points where Fig. 9 shows them | ours, from Fig. 9 (Kadaba p. 81 gives 45 kN) |
| Heights of 16/3 and 16/5 | from the same catenary | ours, from Fig. 9 |
| Bundle | one line, diameter 2 x 40.7 mm, as Kadaba's analysis (p. 80); no shelter of the leeward subconductor | Kadaba p. 80 |
| Drag coefficient | 1.0 by default (`--cd`) | Chukar wind-tunnel data lie near 0.8 to 0.85 at these Reynolds numbers (EPRI TR-106278, Fig. 3-3, read by eye); the same report's Example 1 (Sec. 5.2) takes 0.93 as Chukar's actual coefficient |
| Air density | 1.225 kg/m³ (`--air-density`) | **assumed**, sea level; Kadaba uses 1.2253 (p. 80). The site is 686 m up (USGS 3DEP), where at the standard atmosphere's pressure there (93 kPa) air of 0 to 10 °C is 3 to 6 % less dense: cd_match below scales as 1/density and would rise by 3 to 7 % |
| Axial stiffness EA | 1.26e8 N for the bundle | the 3.0e7 N that `SingleSpanMa2020` takes for Drake (462.7 mm², Ma et al. 2020 Table 3) scaled by Chukar's 975.4 mm² (84 x 3.7 mm and 19 x 2.2 mm, Kadaba p. 43), doubled; **not a supplier figure** |
| String mass, disc diameter, drag coefficient | 150 kg, 0.254 m, 1.0 | **assumed**; Kadaba gives none of them (the diameter and drag coefficient are the model's defaults) |
| Line beyond 16/3 and 16/5 | 2 more spans each way, straight, repeating the neighbouring span | **assumed**; Kadaba shows only 16/3 to 16/5 |

## Files

- `moro_records.csv`: the 21 records with wind: date and time, the wind at 34.7 m (Table 3: direction and
  speed; Table 8: turbulence intensity), the yaw (Table 10), the mean winds at 15.7 and 23.8 m
  (Table 15), the mean and RMS transverse loads of the three phases (Table 9), the effective force
  coefficients (Table 10) and the peak factors (Table 23). Typed from the thesis and checked against
  the page images.
- `moro_site.py`: the geometry above, the catenary that gives the heights of 16/3 and 16/5, and the
  wind direction in the case's frame. `python3 moro_site.py` prints the catenary and checks the yaw
  of every record.
- `make_case.py`: writes a deck. `--mode prescribed`: the three phases, each one line from 2 spans
  north of 16/3 to 2 spans south of 16/5 over suspension strings, in still air with the record's wind
  handed to every node. `--mode terrain`: the same phases (1 extra span each way) on towers standing
  on the terrain, added to a restart of a flow-only run; the conductor files are written every step.
- `prepare_terrain.py`: builds the ERF terrain file (`StaticFittedMesh`) of the site from USGS 3DEP
  elevations: the case frame along the line, the Deschutes canyon to the west, x faces matched so x
  can be periodic, a flat inflow apron, optional Gaussian smoothing.
- `make_flow.py`: writes the flow-only deck over that terrain: anelastic LES, power-law wind through
  the west face with perturbation boxes, column logs at 16/4 and on the apron.
- `columns.py`: time-weighted mean speed, direction and turbulence intensity at heights above the
  ground from a column log, beside the record's values at 34.7 m (Tables 3 and 8).
- `moro_loads.py`: reads the 16/4 string's top segment from a run (`<phase>_nodes.dat`, last 20 s
  of 120 s), and the closed forms the runs are checked against.
- `run_check.py`: the force-balance check (below). Used by the CTest.
- `compare.py`: runs two decks per record (outer and central heights) and tabulates the transverse
  loads against Table 9 (`results.csv`); `compare.py record` reduces a terrain-mode run's load
  record as Kadaba reduced the field records (0.1 s blocks, eq. 5.11 peak factors) against Tables 9
  and 23 (`record_<record>.csv`).
- `record_check.py`: checks that reduction against closed forms. Used by the CTest.

## Data and acknowledgements

The field data are BPA's Moro mechanical test program, reduced and published by R. Kadaba and
K. C. Mehta:

- Kadaba, R. R. (1988). *Response of electrical transmission line conductors to extreme wind using
  field data.* PhD dissertation, Texas Tech University. hdl.handle.net/2346/10112
- Mehta, K. C. and Kadaba, R. (1990). Field data analysis of electrical conductor response to
  winds. *Journal of Wind Engineering and Industrial Aerodynamics* 36, 329-338.
  doi:10.1016/0167-6105(90)90317-6

We thank Bonneville Power Administration for the field program and Dr. Kadaba and Prof. Mehta for
tables detailed enough to repeat the analysis. `moro_records.csv` holds the values of Kadaba's
tables needed here, typed from the thesis, with the table each column comes from: published
measured values, quoted with credit for this comparison. The thesis is available from the Texas
Tech University repository at the handle above and is not redistributed.

The Chukar wind-tunnel drag coefficients quoted above are from EPRI TR-106278, *Assessment of Wind
Loads on Power Lines: Methodology and Applications*, final report, June 1997 (J.A. Jones Power
Delivery, principal investigator L. Shan), Fig. 3-3 (Alcoa data), read by eye, and Example 1
(Sec. 5.2). The report is available from EPRI and is not redistributed.

The site's height, 686 m at tower 16/4, and the terrain of `--mode terrain` are from the U.S.
Geological Survey's 3D Elevation Program (3DEP), fetched by `prepare_terrain.py` from the
3DEPElevation ImageServer at 10 m and cached outside the repository. We thank the USGS for the
data, which are in the public domain; no elevation data are redistributed.

Tower 16/4 was located on OpenStreetMap's way of the John Day - Grizzly No. 2 line (45.4794 N,
120.8135 W: the node whose spans, 449.6 m and 249.2 m, and bearing match Fig. 9 and p. 41), © OpenStreetMap
contributors, ODbL. Only that position and the line's turn south of 16/5 are quoted; no
OpenStreetMap data are redistributed.

## How to run

Build FLARE with `ERF_ENABLE_STRUCTURES` and the real MoorDyn-C (the stub has no dynamics). The
force-balance check (about 1 min on one rank):

```bash
python3 run_check.py --exe path/to/flare --out check --launcher "mpiexec -n 1"
```

All 21 records (42 decks, about 70 min on one rank):

```bash
python3 compare.py run --exe path/to/flare --out steady --launcher "mpiexec -n 1"
python3 compare.py table --out steady
```

Add `--without-fft` for an ERF built without FFT. `compare.py run --cd 0.8 --out steady_cd08`
repeats it with another drag coefficient; a finished run made with other options is never reused
(compare.py stops and names it).

The loads in the flow over the terrain, record N08 (needs numpy, rasterio, pyproj and scipy for the
terrain, numpy and AMReX's `amrex_fextract` for the wind; about 1.5 h for the flow and 2.5 h for the
record on 4 ranks of an Apple M-series laptop):

```bash
python3 prepare_terrain.py --out terrain --cache dem --dx 50 --length-x 3200 --length-y 6200 \
        --west 4700 --inflow-apron 500 --inflow-blend 700 --smooth 100
python3 make_flow.py --out flow --terrain terrain --direction 263 --speed 15.9
(cd flow && mpiexec -n 4 path/to/flare inputs)
python3 columns.py flow --t0 660 --t1 1200 --fextract path/to/amrex_fextract
python3 make_case.py --out lines --mode terrain --flow-deck flow/inputs --restart flow/chk03037 \
        --stop-time 1200
(cd lines && mpiexec -n 4 path/to/flare inputs)
python3 compare.py record --run lines --record N08
```

`chk03037` is the flow's checkpoint at t = 600 s on this machine; take the one whose `Header` time is
near 600 s. `--speed 15.9` is the inflow speed found by trial for N08's 21.4 m/s at 16/4 on this
terrain (21.4 m/s at the inflow gave 28.8 m/s at 16/4); it gives 21.9 m/s at 34.7 m over the
record's window, t = 660 to 1200 s. `compare.py record` leaves out the first 60 s after the restart
(`--skip`), and `columns.py --t0 660` takes the same window.

## Expected results

MoorDyn-C 2.7.1 on one rank, 40 segments per span, EA 1.26e8 N, December 5, 2026. The loads are
those of the 16/4 string's top segment averaged over the last 20 s of 120 s.

### Force balance

| Run | Phase | Run (N) | Closed form (N) | Difference |
|---|---|---|---|---|
| still air, vertical | west, east | 24 007.3 | 24 006.1 | +0.00 % |
| still air, vertical | central | 25 607.3 | 25 605.1 | +0.01 % |
| N08 (19.3 m/s, yaw 1 deg), transverse | west, east | 6 714.5 | 6 721.4 | -0.10 % |
| N05 (15.0 m/s, yaw 11 deg), transverse | central | -3 956.9 | -3 949.0 | +0.20 % |

The vertical closed form is the weight of the conductor between the low points of Fig. 9, on its
unstretched arc as MoorDyn applies it (0.38 % and 0.46 % longer than the horizontal distances of
375.8 m and 401.7 m), plus three quarters of the string, both less the displaced air's weight:
MoorDyn reports a string end's tension from its top segment, which leaves out the top node's share.
The transverse closed form takes the drag on half the arc of each span either side, three quarters
of the string's drag (MoorDyn's normal drag on the run's string), and the pull of the bundle's
horizontal tension where the neighbouring strings swing further than 16/4's (they carry other wind
and weight spans; about 1 % of the load). Half the arcs is slightly short of the span that carries
the drag to 16/4 on these inclined spans, the arc weighted by the distance from the far tower:
351.9 m against 351.7 m for the outer phases (0.05 %) and 352.2 m against 351.8 m for the central
phase (0.11 %), about half of N05's +0.20 %.

The load is read from the top segment's direction, as the field's swing indicators in the top
linkage measured it. The string sags under its own weight, so its chord (FLARE's
`t<k>_across_deg`) swings further than its top segment; the chord with the top segment's tension
would read 0.7 % high for N08 and depend on the string's mass.

The spans beyond 16/3 and 16/5 matter. With dead ends at 16/3 and 16/5 (`--extra-spans 0`) the N08
load is 6 153 N against 6 715 N: the string's swing pulls the bundle's 85 kN out of line, and the
fixed ends take back about 8 % of the load (the closed form, with no swing at the dead ends, gives
6 181 N). With the default two spans each way the strings either side of 16/4 swing freely.

### Mean load against the field (Cd = 1)

Run over measured, mean of the records in each group (`results.csv` has every record):

| Records | West | East | Central |
|---|---|---|---|
| yaw <= 22 deg (11) | 1.42 | 1.50 | 1.53 |
| yaw > 22 deg (10) | 1.20 | 1.20 | 1.28 |

With Cd = 1, the model's default, the runs carry 1.4 to 1.5 times the measured mean load for winds
within 22 degrees of normal; the scatter between records is large (standard deviation 0.18 to 0.19).
The Chukar wind-tunnel value of 0.8 to 0.85 would bring that down to roughly 1.2 to 1.3. The closed
form follows every run within -0.44 % to +0.33 % at yaws up to 22 degrees and within -1.35 % at the
largest yaws, partly because the closed form takes the conductor's drag on the wind normal to the
line in plan where MoorDyn takes it normal to each sloping segment.

**The drag coefficient that matches the field.** `cd_match` is the conductors' drag coefficient that
gives the measured mean load with the string's drag and the pull of the neighbouring spans kept as in
the run. Kadaba's effective force coefficient (Table 10) is defined differently: it takes the whole
measured load as the conductor's, on the full wind speed V (his values are reproduced from Table 9
with V, not V cos(yaw)), over his effective span, the horizontal distance between the low points
(376 m and 402 m). On the run's basis, divided by cos^2 of the yaw and scaled to the wind span the drag
acts on here (351.7 m, half the arcs either side):

| Records with yaw <= 22 deg (11) | West | East | Central |
|---|---|---|---|
| cd_match (mean, range) | 0.71 (0.55-0.89) | 0.67 (0.56-0.88) | 0.65 (0.53-0.81) |
| Kadaba's Cf, Table 10 (mean) | 0.65 | 0.61 | 0.56 |
| Kadaba's Cf on the run's basis (mean) | 0.73 | 0.69 | 0.67 |
| cd_match less Kadaba's on the run's basis, every record | -0.017 to -0.027 | -0.016 to -0.027 | -0.017 to -0.033 |
| Kadaba's Cf recomputed from Table 9, on the run's basis (mean) | 0.74 | 0.70 | 0.69 |
| cd_match less that, every record | -0.028 to -0.036 | -0.028 to -0.036 | -0.035 to -0.043 |

Table 10 prints coefficients 0.7 to 2.4 % (1.6 % on average) below those his definition gives from
the loads of Table 9 and the winds of Table 15, with his air density, spans and diameter; its two
decimals account for most of the spread, not for the mean. Against
the values recomputed from Table 9, cd_match lies 0.03 to 0.04 below Kadaba's coefficient on the
same basis, record by record, about the share of the string's drag and the neighbours' pull in the
load, which his coefficient counts as the conductor's (against Table 10's printed values, 0.02 to
0.03). Two smaller effects, of opposite sign, are left in cd_match: it treats the pull and the
string's drag as fixed while the drag coefficient changes, and it subtracts three quarters of the
string's drag where the field load cell carried all of it. A quasi-static model of the line puts
each at up to about 0.008 (lowering and raising cd_match), so its precision is about 0.01.

**Yaw.** Run over measured falls with the yaw: 1.55 (yaw up to 10 deg, 12 phase records), 1.44 (10 to
22 deg, 21), 1.25 (22 to 35 deg, 18), 1.19 (35 to 53 deg, 12). The trend is clear over the 21 records,
but the three phases of a record are not independent (4, 7, 6 and 4 records in the four groups), the
yaw goes with the direction (of the 10 records with yaw above 22 deg, 9 are south-west winds of 209 to
237 deg, across the canyon; N09 is from 53 deg) and with the turbulence intensity at 34.7 m (Table 8;
correlation 0.48 over the 21 records). The model's conductor drag falls as cos^2 of the yaw. A
field load that falls more slowly has several possible causes these runs cannot tell apart: the
wind direction fluctuates about its mean (Kadaba's Table 5 gives RMS fluctuations near 10 deg for
many records; at an RMS of 10 deg, the mean of cos^2 is about 3 % lower at yaw 0 and 2 % higher
at yaw 53 deg than cos^2 of the mean), the effective wind on the line differs from the anemometer's
more for some directions than for others, or the force on a yawed conductor does not follow cos^2. Kadaba leaves the records with yaw above 22 deg out of his
coefficients.

### Loads in the flow over the terrain (N08, proof of concept)

The recipe of How to run, MoorDyn-C 2.7.1 on 4 ranks, December 6, 2026: 64 x 124 x 64 cells, 50 m
horizontally and 5 m at the ground; the record is the 540 s after the first 60 s of the restart at
600 s. The wind at 16/4 over the same window (`columns.py --t0 660`):

| Height | Speed (m/s) | N08 | Direction | Turbulence intensity |
|---|---|---|---|---|
| 15.7 m | 20.0 | 19.3 (Table 15) | 268 deg | 0.135 |
| 23.8 m | 21.3 | 20.4 (Table 15) | 269 deg | 0.124 |
| 34.7 m | 21.9 | 21.4 (Table 3) | 269 deg (263, Table 3) | 0.112 (0.14, Table 8) |

The ratios that do not depend on the drag coefficient, run against Kadaba's Tables 9 and 23:

| Phase | RMS / mean, Cd 1 | Cd 0.7 | measured | peak factor 0.1 s, Cd 1 | Cd 0.7 | measured | peak factor 1 s, Cd 1 | Cd 0.7 | measured |
|---|---|---|---|---|---|---|---|---|---|
| West | 0.154 | 0.155 | 0.148 | 2.17 | 2.22 | 3.48 | 2.14 | 2.19 | 2.74 |
| East | 0.153 | 0.154 | 0.157 | 2.18 | 2.25 | 3.42 | 2.17 | 2.24 | 2.72 |
| Central | 0.144 | 0.146 | 0.144 | 1.91 | 1.96 | 3.59 | 1.90 | 1.95 | 2.52 |

RMS over mean matches the field within 4 % on every phase. The peak factors are about 40 % below the
measured ones for the 0.1 s peaks and about 20 % below for the 1 s peaks (see Not covered). Both
ratios change little with the drag coefficient; the peak factors rise by about 0.05 at Cd 0.7, as
less aerodynamic damping would give.

The mean and RMS loads, run over measured:

| Phase | mean, Cd 1 | mean, Cd 0.7 | RMS, Cd 1 | RMS, Cd 0.7 |
|---|---|---|---|---|
| West | 7.19 / 5.14 kN = 1.40 | 5.08 / 5.14 kN = 0.99 | 1.46 | 1.04 |
| East | 6.93 / 4.83 kN = 1.43 | 4.90 / 4.83 kN = 1.01 | 1.40 | 0.99 |
| Central | 7.93 / 5.47 kN = 1.45 | 5.62 / 5.47 kN = 1.03 | 1.45 | 1.04 |

The mean load scales with the drag coefficient (Cd 0.7 gives 0.707 times the load of Cd 1). The
bundle's drag coefficient was not measured, so the mean load is not a test of the flow: Cd 1 is the
model's default, and 0.7 lies just below the cd_match of N08 in the uniform wind (0.71 to 0.76), so
its match is fitted, not predicted. At the same drag coefficient (Cd 1) the terrain run carries
1.07 (west), 1.03 (east) and 1.05 (central) times the load of the uniform-wind run of N08 above; the
LES wind at 16/4 is 4 % faster than the record's at 15.7 and 23.8 m, which accounts for most of it
(speed squared 1.075 and 1.086).

## Not covered

- **The flow over the site** is one record (N08) on one coarse grid: 50 m horizontally, 5 m at the
  ground, the terrain smoothed with a 100 m Gaussian to keep the slopes on the canyon walls below
  about 41 degrees (the 10 m DEM reaches 59). It is a first look, not a validation: no grid study, a
  9-minute record against Kadaba's 12, and the turbulence at 34.7 m is about 20 % below the measured
  intensity (0.11 against 0.14). The grid filters the small eddies, and the inflow carries only the
  perturbation boxes' turbulence. The anemometer filter (`columns.py --distance-constant`, tau about
  0.2 s at 21 m/s) acts on time scales the 50 m grid does not resolve and does not explain the gap.
  The peak factors may also come out low: the grid lowers the rate of the load's fluctuations and
  leaves out their non-Gaussian part, and the 9-minute record lowers the expected Gaussian peak
  factor by about 2.5 % against 12 minutes. Finer
  grids, a turbulent inflow and the other records are for later PRs.
- **The wind direction at 16/4** is 268.7 degrees in the LES against N08's 263 at the anemometer:
  the inflow comes from 263 degrees and the terrain turns it. The transverse drag scales as the
  square of the sine of the angle between the wind and the line, which is 1.3 % lower at 268.7
  degrees than at 263. The inflow direction was not tuned by trial as its speed was.
- **The lines do not act back on the flow** in `--mode terrain` (one-way coupling).
- **The bundle** is one line without the leeward subconductor's shelter.
- **EA and the string's mass** are assumed. In a steady wind they change the string's swing but
  hardly the transverse load at its top.
- **The line beyond 16/3 and 16/5** runs straight here; the real line turns about 32 degrees 521 m
  south of 16/5 (OpenStreetMap).
- **The static outward hang** of the outer phases at 16/4, which BPA's zero-wind reference (N14)
  removes from the records, is absent from the straight lines here.

## CTest

`MoroLineLoads_RecordStats` (labels `unit`, `conductors`; Python only, no run, registered whenever
`ERF_ENABLE_STRUCTURES` is on and Python 3 is found) runs `record_check.py` and passes when it prints
`MoroLineLoads record statistics: all checks hold`. It reduces a constant load with one raised
sample (eastward, westward, and with a leading stretch left out) and one with two raised samples
either side of a 1 s boundary, and checks the mean, RMS and both peak factors against their closed
forms to 1e-9. The records start off the dt grid, carry 10-digit times as MoorDyn writes them and
end with a short last step, as a restart that ERF ends on `stop_time` does. It fails, as it should,
when the 0.1 s block averaging is removed, when the 1 s blocks are 9 samples instead of 10, when
the 1 s values are running means instead of blocks, when the peak is taken eastward whatever the
mean load's direction, and when the leading stretch is kept; without the drop of the short last
step the reduction stops on the uneven step.

`MoroLineLoads_Steady` (labels `regression`, `conductors`; MoorDyn-C only) runs `run_check.py` on one
rank (with `--without-fft` when `ERF_ENABLE_FFT` is off) and passes when it prints
`MoroLineLoads: all checks hold`; the runs are removed after a pass. The vertical loads must lie
within 0.1 % of the closed form with a transverse load below 1 N, and the transverse loads within
0.5 % of the closed form, eastward or westward as Kadaba's measured loads (checked against Table 9's
sign, not against the case's own wind direction). It takes about 70 s.

**The check fails when it should.** One-line changes to `make_case.py`:

| Change | What the check reports |
|---|---|
| Bundle diameter one subconductor's (40.7 mm) | N08 -48.65 %, N05 -48.36 %: FAILED |
| Drag coefficient in the deck 1 % high | N08 +0.87 %, N05 +1.17 %: FAILED |
| Wind normal to the line whatever the direction (yaw ignored) | N05 +3.71 % (N08, yaw 1 deg, passes): FAILED |
| Wind reversed in the deck | loads westward for N08 and eastward for N05, against Table 9's signs: FAILED |

The dead ends of `--extra-spans 0` are not a fault the check should catch: their closed form, the
neighbours' offsets taken as 0, matches the run to -0.46 % (N08) and +0.09 % (N05).
