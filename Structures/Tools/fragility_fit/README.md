# Fragility fit

## Purpose

`fragility_fit.py` fits wind fragility curves to the table an ensemble of conductor runs gathers
(`demand_table_all.csv` of `Structures/Tools/fragility_ensemble`). For every component, and for
every group and every type of components named in the plan, it estimates the median wind speed and the
dispersion of the lognormal fragility function

    P(exceedance | V = x) = Phi(ln(x / theta) / beta)

by maximum likelihood on the members' outcomes: the multiple stripes analysis of Baker (2015).
It is Python with the standard library only, reads one CSV file and runs no model. See
"Fragility curves from an ensemble" in `Docs/sphinx_doc/theory/Conductors.rst` for the
equations.

## Files

- `fragility_fit.py`: the tool.
- `tests/test_fragility_fit.py`: the tests, with two stored demand tables (`tests/ensemble.csv`,
  `tests/two_stripes.csv`); the tables of the type tests are written out in the test file.
- `FragilityFitTests.cmake`: the CTest registrations, included by `Tests/CTestList.cmake`.

## Data and acknowledgements

No data set is redistributed; the tests' tables are synthetic. The method and the numbers the
tests are pinned to come from these publications, whose authors are thanked:

- Baker, J. W. (2015). Efficient analytical fragility function fitting using dynamic structural
  analysis. *Earthquake Spectra* 31(1), 579–599. doi:10.1193/021113EQS025M. The fit (its Eqs. 1
  and 8 to 11), the procedure for the spread of the estimates, and the printed standard
  deviations the tests reproduce. Read through the institution's library access; the author
  also posts the paper and a code supplement (https://purl.stanford.edu/sw589ts9300), which was
  not used.
- Panteli, M., Pickering, C., Wilkinson, S., Dawson, R., and Mancarella, P. (2017). Power system
  resilience to extreme weather: fragility modeling, probabilistic impact assessment, and
  adaptation measures. *IEEE Transactions on Power Systems* 32(5), 3747–3757.
  doi:10.1109/TPWRS.2016.2641463 (Creative Commons Attribution 3.0). The series rule for a group
  of components (its Eq. 4).
- Liu, C., and Yan, Z. (2022). Fragility analysis of wind-induced collapse of a transmission tower
  considering corrosion. *Buildings* 12, 1500. doi:10.3390/buildings12101500 (open access, CC BY
  4.0). Cited for an example of a capacity distribution: steel yield strength, lognormal,
  coefficient of variation 0.07, the standard strength being the 0.05 quantile (its Table 2).
- Mazaheri, P., and Alipour, A. (2025). Fragility functions for weather events to enhance
  resiliency of transmission lines: from experiments to statistics. *Electrical Transmission and
  Substation Structures 2025*, 443–451, ASCE. Cited for the distributions it uses for conductor
  and insulator strength (lognormal, coefficient of variation 0.1; the ratio of mean to nominal is
  not stated). Read from a copy the user supplied.
- Zhu, C., Yang, Q., Huang, G., Zhang, X., and Wang, D. (2024). Fragility analysis and wind
  directionality-based failure probability evaluation of transmission tower under strong winds.
  *Journal of Wind Engineering and Industrial Aerodynamics* 246, 105668.
  doi:10.1016/j.jweia.2024.105668. Cited for an example of a capacity distribution (steel yield
  strength, lognormal, coefficient of variation 0.07, its Table 3) and for the treatment of
  directions this tool does not do. Read through the institution's library access.

## The plan

A JSON object. Paths are relative to the plan file.

| Key | Default | Range | Effect |
| --- | --- | --- | --- |
| `demand_table` | none (required) | a readable `demand_table_all.csv` | the gathered table: one row per member and component |
| `output_dir` | `fragility` | a directory name | where the two output tables go |
| `intensity` | `max_speed` | `max_speed`, `peak_speed` or `stripe` | the wind a member contributes for a component: the largest averaged wind its point recorded, the wind at the component's peak demand, or the member's nominal stripe |
| `by_direction` | `false` | `true` or `false` | one curve per nominal direction instead of one over all directions |
| `capacity` | `{}` (nominal capacities) | `{kind: {"cov": [0.001, 1], "mean_factor": [0.1, 10]}}`; kinds `conductor`, `insulator`, `hardware`, `footing_uplift`, `footing_compression`, `member`, `footing_overturning` (a pole's foundation, in N m); `mean_factor` is 1 when left out | the kind's capacity is lognormal with mean `mean_factor` x nominal and coefficient of variation `cov`; a member's outcome is then the probability that the capacity lies below its peak demand |
| `groups` | `{}` | `{name: {"components": regular expression, "kinds": [..]}}`, at least one of the two; a name that is no component's, holds no comma or line break and has no space at either end; the group must match a component | a curve for the group: a member exceeds when any of the group's components does; the expression is searched in the name (`^L1` for names that start with L1; `S1` also finds S10 and S11, `S1$` does not), every member must hold every component of the group, and the curve is fitted against the nominal stripe whatever `intensity` is |
| `types` | `{}` | `{name: {"components": regular expression, "kinds": [..]}}`, at least one of the two; a name that is no component's and no group's, holds no comma or line break and has no space at either end; the type must match a component, and components of one kind only; a component may be in one type only | a curve for the type: every component of the type, in every member, is one observation at its own wind (`intensity`), so the curve is the chance that one component of the type exceeds (see below) |
| `resamples` | 1000 | integer in [0, 100000] | simulated sets for the spread of the estimates; 0 leaves the spread out; the spread is given only for curves whose outcomes are all 0 or 1 (no capacity distribution) |
| `seed` | 1 | integer in [0, 2147483647] | makes the simulated sets repeatable; each curve has its own sequence from the seed and its name |
| `confidence` | 0.9 | [0.5, 1) | probability of the central interval reported for theta and beta |
| `damage_states` | none (no damage-state curves) | `{"table": path, "states": [..], "cascade_towers": N}`; `table` a `damage_table_all.csv` relative to the plan; `states` some of `DS1`, `DS2`, `DS3`, `DS4`, each once; `cascade_towers` an integer in [2, 100000], given with `DS4` and only then | one curve per listed damage state of the line network, fitted against the nominal stripe (see below) |

There are no default capacity statistics: `cov` and `mean_factor` are the user's, with their
source. None of the publications above gives measured statistics of conductor, insulator,
hardware or footing capacity against a rated value. A key out of its range stops the tool with a message that names it (return code 2), and
so does a table that lacks a column, has a short row, holds a value that is not a number, a wind
that is not positive, an unknown kind, one member's component twice, or a member whose rows
disagree in stripe, direction or seed. A row without a peak ratio (a component the run never
recorded) is left out and counted in a note; so is a member without the chosen wind, by name
(for a type, the observation, as member/component).

### Types

`types` gives a wire type or a tower type a name and the components that carry it, for example

    "types": {"drake_span": {"components": "^L[12]_S", "kinds": ["conductor"]},
              "finch_span": {"components": "^L3_S", "kinds": ["conductor"]}}

Each type gets one curve, of kind `type`, with the spans of both lines L1 and L2 pooled in the
first. An observation is one component of one member, with the wind recorded at that component
and its own outcome; `members` in the output counts the observations. The curve follows
`intensity`, `by_direction` and `capacity` as a component's curve does.

A type differs from a group. A group has one observation per member, which exceeds when any of
its components does, so its curve is that of the whole set and moves to lower winds as the set
grows. A type's curve is that of one component. Two spans can have no fit each (one separated,
one whose outcomes do not rise with the wind) while their type has one.

A type holds components of one kind: a wire type its `conductor` spans, and a tower type one of
`member`, `footing_uplift`, `footing_compression` or `footing_overturning` per type name. A
pole's `member` rows hold its utilisation times the yield force against the yield force. The kinds have different
capacities and demands, and one curve through two of them would describe neither. A regular
expression for the spans of a line often matches the hardware at their ends too (`S1` and
`S1_end_a`), so give `kinds` with it.

The tool stops when a type matches no component, when it matches components of more than one
kind, when its name is a component's, a group's or a listed damage state's, and when a component
matches two types. A member need not hold every component of a type. For each type the tool
prints the kind, the number of components pooled and the first five of their names.

The curve assumes that the pooled components share one curve against their recorded wind. When
they differ (span length, height, terrain), the type's curve is an average over them: its
dispersion is larger than each component's, and both parameters depend on the mix of components
and on where the stripes lie ("When the components differ" in the theory page has an example).

The spread (`resamples`) of a type's curve is not reliable. The components of one member see the
same wind field, so a type's observations are not independent, while the spread simulates them
as independent and is then too narrow: about right for one component per member, up to 1.4
times too narrow for two (the factor is sqrt(1 + (k - 1) r) for k components whose outcomes have
correlation r), and 3 to 4 times too narrow for 20 strongly dependent ones in a simulation (theory page, Limits).
Components that differ from one another act the other way. The tool prints a note for every type
curve with more observations than members and a spread. A type takes its components from one
demand table.

The spread refits the curve `resamples` times over all the type's observations. With a recorded
wind (`max_speed`, `peak_speed`) every observation has its own wind, so the time grows with the
number of observations times `resamples`; for a type of many thousand observations lower
`resamples` or use `intensity` = `stripe`.

### Damage states

`damage_states` reads the per-member damage summary of the ensemble driver
(`damage_table_all.csv`) and fits a curve for each listed state:

| State | A member reaches it when | Read from |
| --- | --- | --- |
| `DS1` first exceedance | some component's peak ratio is above 1 (`max_peak_ratio` > 1) | the demand table |
| `DS2` conductor down | a line is released (`lines_released` >= 1) | `breaks.dat` (`conductors.failure_break`) |
| `DS3` tower lost | a tower fails (`towers_lost` >= 1) | `tower_failures.dat` (`conductors.tower_failure = release`) |
| `DS4` cascade | at least `cascade_towers` towers fail (`towers_lost` >= N) | `tower_failures.dat` |

The states are cumulative: the curve of DS*k* is the probability of reaching level *k* or higher.
A member's level is the highest of the four states it reaches, read from every record its run
wrote (a log the run did not write is a state not reached; DS4 counts only with
`cascade_towers`, and it implies DS3). It counts as exceeding every listed state up to its level,
so a listed state's curve does not depend on which other states are listed. A tower that fails releases its spans, so DS3 implies DS2 in the runs. A member that
reaches a state without a lower one is named in a note and counted in every state up to its
highest. Every member must hold the record a listed state needs; a member whose run did
not write the log stops the tool with the state, the log and the members named. The curves have
the kind `damage_state`, are fitted against the member's nominal stripe whatever `intensity`
is, and follow `by_direction`. The damage table must hold the same members as the demand table,
with the same stripe, direction and seed; a table from another ensemble stops the tool. With few
members the higher states are often `separated` or `no_exceedance`. A state's name may not be the name of a component, group or type.

DS4's N has no default. It is the user's choice: no source available to this tool gives a number
of towers that defines a cascade, and the tool prints the N it used. The states are the runs' own
outcomes at the capacities of the runs' decks, so `capacity` applies only to the component,
group and type curves, and the tool says so. Each state is fitted on its own and the curves are not
forced to keep their order: two lognormal curves with different dispersions always cross at some
wind, often outside the stripes, and inside the stripes' range they can cross when the members
are few. The tool prints a note when two listed states next to each other, both fitted, cross
inside the stripes, or when the higher state's median lies below the lower one's.

The tool reads the driver's `members_status.csv` beside the damage table and names, in a note,
every member that is not in the tables (a run that failed or did not run). The states are fitted
without them, and a run that aborted in a cascade would be missing from the states it reached, so
rerun them or account for them. Without the file the tool notes that it could not check.

## How to run

    python3 fragility_fit.py --plan plan.json

with, for example,

    {
     "demand_table": "ensemble/demand_table_all.csv",
     "capacity": {"member": {"cov": 0.07}},
     "groups": {"line_L1": {"components": "^L1"}, "towers": {"kinds": ["member", "footing_uplift", "footing_compression"]}}
    }

## Outputs

In `output_dir`:

- `fragility_curves.csv`: one row per component, per group and per type (per direction with
  `by_direction`): `curve`, `kind` (`group` for a group, `type` for a type, `damage_state` for a damage state), `direction`, `intensity` (the wind the
  curve was fitted against), `members` (for a type, its observations), `exceedances`
  (the sum of the outcomes), `status`, `theta` (m/s), `beta`, the interval `theta_low`,
  `theta_high`, `beta_low`, `beta_high`, the standard deviations `theta_sd`, `beta_sd`,
  `resamples_used`, `bracket_low`, `bracket_high`, `log_likelihood`, `resamples_separated` and
  `spread_note` (`dependent_observations` for a type whose observations outnumber its members: its
  spread takes them as independent and is too narrow, see Types; empty otherwise).

The spread comes from sets simulated from the fitted curve. A simulated set that separates has
its likelihood's supremum at beta -> 0 with no single theta, so it counts as beta = 0 in
`beta_low` and `beta_high` and is left out of theta's interval; sets with no exceedance or all
exceeding are left out of both. `theta_sd` and `beta_sd` are over the sets that fitted
(`resamples_used`); `resamples_separated` counts the separated ones. With few members per stripe
most sets can separate and `beta_low` is then 0. The bounds carry a sampling error of about the
standard deviation over the square root of `resamples_used`, so two curves with the same outcomes
can show bounds that differ by that much.
- `fragility_points.csv`: one row per curve and stripe, for a plot: `members` (for a type, its observations), `mean_intensity`,
  `exceedances`, `fraction` and the `fitted` probability at the mean intensity.

`status` is `fitted`, or the reason there is no fit:

| Status | Meaning |
| --- | --- |
| `no_exceedance` | the outcomes add up to less than 1e-6 exceedances; `bracket_low` is the largest wind of the data |
| `all_exceed` | all but less than 1e-6 members exceed; `bracket_high` is the smallest wind of the data |
| `separated` | no wind with a member that does not exceed lies above a wind with one that does, so the likelihood has no maximum; `bracket_low` is the largest wind at which no member exceeds, `bracket_high` the smallest at which all do |
| `one_intensity` | all members recorded one wind speed |
| `not_increasing` | the best curve does not rise with the wind |
| `flat` | the best curve rises by less than 0.05 over the winds of the data |
| `not_converged` | the search did not settle |
| `no_intensity` | no member recorded the chosen wind |

The brackets say where the data change; they are not bounds on the median.

`separated` is the expected result for a nominal capacity in a set of RANS runs without gust
seeds: every member of a stripe has the same flow, so the demand crosses the capacity once. A
dispersion needs gust seeds, a capacity distribution or resolved turbulence.

## Expected results

One ensemble was run with the ensemble driver and fitted (2026-11-10, by hand): nine stripes
from 13 to 20 m/s on `Tests/test_files/Conductors_TwoLevel` (one 300 m span across a sheared
crosswind, MoorDyn stub, 2 ranks), with the rated breaking strength 13890.45 N and the hardware
rated load 13892 N of the `Conductors_Intensity_TwoLevel` test. The span's peak tension rises
from 13 653 N at 13 m/s to 14 491 N at 20 m/s, a peak ratio of 0.983 to 1.043: the weight of the
conductor carries most of the tension.

With nominal capacities (`{"demand_table": "ensemble/demand_table_all.csv"}`) every curve is
`separated`: no member exceeds up to 15.50 m/s and all do from 16.00 m/s on, for the span and for
both dead ends. This is the RANS result described above. A table from a run with
`conductors.thermal.strength_loss` already holds the heated capacity as the nominal capacity of
its conductor rows, not the rated breaking strength.

With a lognormal capacity of the conductor, `"capacity": {"conductor": {"cov": 0.1}}` (the
coefficient of variation Mazaheri and Alipour 2025 use; a mean equal to the nominal value is an
assumption made for this example), the span's curve is fitted:

| Curve | Status | theta (m/s) | beta |
| --- | --- | --- | --- |
| `S1` (conductor, recorded wind) | fitted | 15.00 | 0.748 |
| `S1_end_a`, `S1_end_b` (hardware, nominal) | separated, 15.50 to 16.00 m/s | | |

The members' outcomes are 0.451 at 13 m/s, 0.506 at 15.5 m/s and 0.682 at 20 m/s, and the fitted
curve gives 0.424, 0.518 and 0.650 there. The dispersion is large because the tension, and with
it the probability, changes little over these wind speeds; no spread is reported for a curve
fitted to probabilities.


## CTest

`FragilityFit_Published`, `FragilityFit_ByHand`, `FragilityFit_Table`, `FragilityFit_Refused`,
`FragilityFit_DamageStates` and `FragilityFit_Types` (labels `unit`, `conductors`, `fragility`) run
`tests/test_fragility_fit.py`; they need Python 3 and run no ERF executable. The damage states
from ERF runs are tested by `CascadeStripes_DamageStates` (`Structures/Exec/CascadeStripes/README.md`).

    python3 tests/test_fragility_fit.py
