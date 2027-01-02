.. role:: cpp(code)
  :language: c++

.. _sec:WUIStructureIgnition:

Structure Ignition and House-to-House Spread
============================================

With :cpp:`erf.fire.structures.ignition.enable` the structures of the exposure
diagnostics (:ref:`sec:FireOutput`) stop being passive targets. Each one
carries a state, unignited, burning or burned out; it ignites from the
accumulators the exposure diagnostics already keep, and once burning it is a
heat source, an ember source and a radiator that loads the accumulators of
the structures around it. House-to-house spread therefore needs no rule of
its own: it is the same exposure path with a burning house at the other end.
The option needs :cpp:`erf.fire.exposure.enable` (and so
:cpp:`erf.fire.structures.enable`); the ember source additionally needs
:cpp:`erf.fire.spotting.enable`. Everything is off by default and a deck
without the option runs exactly as before.

Ignition rule
-------------

At the end of every fire step each unignited structure is tested against
three criteria on its *wall band* (the burnable cells within
:cpp:`erf.fire.exposure.ring` fire cells of its footprint) and its footprint:

1. **Heat load.** The largest accumulated heat load :math:`\int (Q + q_r)\,dt`
   in the band reaches :cpp:`erf.fire.structures.ignition.heat_load_J_m2`,
   where :math:`Q` is the fire's own release at the ground there and
   :math:`q_r` the incident flux of burning structures described below
   (their radiation and, with ``flame_contact``, their flames; the footprint
   then counts beside the band).
2. **Embers.** The number of brands that landed on the footprint reaches
   :cpp:`erf.fire.structures.ignition.ember_count`.
3. **Intensity.** The largest fireline intensity in the band has spent
   :cpp:`erf.fire.structures.ignition.residence_s` above
   :cpp:`erf.fire.structures.ignition.intensity_kW_m`. The time above the
   threshold accumulates over the run and is not reset when the intensity
   drops, so an intermittent exposure counts in full.

The first criterion met, in that order, is the recorded cause. A threshold
that is zero or negative turns its criterion off; at least one must be on.
The ignition time is the end of the step, the convention of the arrival time.

The thresholds are **placeholders to be calibrated**, not measured constants:

- ``heat_load_J_m2 = 6.0e6``: 20 kW/m² held for five minutes. Cohen (2004)
  estimates the piloted ignition of a wood wall from two criteria, a minimum
  incident flux (13.1 kW/m²) and a minimum exposure in flux and duration; a
  heat-load criterion folds flux and time into one number and has no minimum
  flux.
- ``ember_count = 50`` brands on the footprint: no source. SWUIFT
  (Masoudvaziri et al. 2021) ignites a structure cell when enough firebrand
  mass lands close together in one step (24 g within a 10 cm circle), where
  earlier models drew the ignition at random for each landed brand.
- ``intensity_kW_m = 1000`` for ``residence_s = 60``: a fireline intensity of
  1 MW/m corresponds to a Byram flame length of about 3.5 m, a wall height;
  the minute is a guess.

Heat release of a burning structure
-----------------------------------

A burning structure releases heat on every cell of its footprint following
a heat-release curve per unit floor area: a t-squared growth
:math:`q = q_{peak} (\tau / t_g)^2` from the ignition time to
:cpp:`erf.fire.structures.ignition.growth_time_s`, a plateau at
:cpp:`erf.fire.structures.ignition.peak_flux_W_m2`, and a linear decay to zero
that releases the share :math:`f_d` = :cpp:`erf.fire.structures.ignition.decay_fraction`
of :cpp:`erf.fire.structures.ignition.fuel_load_J_m2`, :math:`L`. The growth
phase releases :math:`q_{peak} t_g / 3` and the plateau the rest,
:math:`(1 - f_d) L - q_{peak} t_g / 3`, so the run stops at start-up if the
growth alone exceeds :math:`(1 - f_d) L`. The decay lasts
:math:`2 f_d L / q_{peak}`. When the curve ends the structure is burned out.

The four values are **placeholders**, not taken from a source: 100 kW/m² for
the peak, 500 MJ/m² for the load, 300 s to the peak and a decay that releases
half the load (a burn of 2 hours 8 minutes). Set them for the structures of
the case. With :math:`f_d = 0` the release stops at the end of the plateau.

The release is the curve's value at the start of each fire step, held over the
step. Over a whole burn the errors of the growth and of the decay cancel to
second order in the step, but a decay shorter than a few steps (or none,
:math:`f_d = 0`) ends within a step, and the energy released then depends on
where the end falls: up to a few per cent of the load when the whole curve
lasts only some tens of steps.

Until November 2026 the decay's share was fixed rather than an input, and the
four values had other defaults; a deck that relied on them, or that set the
peak, the load and the growth time alone, now burns differently and may stop
at start-up if its growth phase releases more than half the load.

The release is added to ``fire_heat_flux`` on the footprint cells, so it goes
to the atmosphere through the coupling of :ref:`sec:FireCoupling` like the
fire's own heat, with two consequences worth knowing. With
:cpp:`erf.fire.heat_open_fraction` the heat is placed above the roof of the
columns the footprint blocks; without it the legacy profile starts at the
ground inside the blocked column. And the full release is injected, radiant
fraction included, as it is for burning fuel (the radiative fraction of the
fire's release, backlog row 4, is future work); the radiant fraction below is
used for the exposure of the neighbours only, not subtracted from the
injection.

Radiation onto the neighbours
-----------------------------

Every footprint cell of a burning structure is a ground-level point source of
radiant power :math:`P = \chi_r\, q\, \Delta x\, \Delta y`, with
:math:`\chi_r` = :cpp:`erf.fire.structures.ignition.rad_fraction`. The
incident flux on a fire cell at horizontal distance :math:`r` is

.. math::

   q_r = \sum_{\text{sources}} \frac{P}{2 \pi \max(r^2, (\Delta x / 2)^2)}

over the sources within :cpp:`erf.fire.structures.ignition.rad_radius_m`
(the hemisphere above the ground; the floor keeps a source's own cell
finite). It is written to ``fire_structure_rad_flux`` and added to the
heat-load accumulator of every cell, which is how a burning house loads the
wall bands of the houses around it. The radiant fraction default, 0.3, is a
placeholder; the cutoff of 100 m is numerical. The point source is the simplest
form: a view-factor model of a flame front facing the wall, as Cohen (2004)
used for a crown-fire flame 20 m high and 50 m wide, would be the next step, and
the flux is evaluated at the ground
rather than on a vertical wall. Nothing blocks the radiation, so a house
shadows nothing.

Flame contact
-------------

With :cpp:`erf.fire.structures.ignition.flame_contact` a burning structure also
carries a flame that leans with the wind and heats the cells it covers. Its
length :math:`L` is the still-air fit of Thomas (1963, equation 12(ii)) to wood
crib fires,

.. math::

   \frac{L}{D} = 42 \left[ \frac{m''}{\rho_a \sqrt{g D}} \right]^{0.61},
   \qquad m'' = \frac{q}{\Delta H_c},

where :math:`D` is the side of the square with the area of the footprint,
:math:`m''` the mass flux of volatiles, :math:`q` the release of the burn curve
now, :math:`\Delta H_c` = :cpp:`erf.fire.structures.ignition.flame_dHc_J_kg` the
heat of combustion, :math:`\rho_a` = 1.2 kg/m³ the density of air and
:math:`g` = 9.81 m/s². Its tilt :math:`\theta` from the vertical is the
American Gas Association rule (FERC 2013, equation 7), with the air density in
place of the vapour density,

.. math::

   \cos\theta = u_*^{-1/2} \quad (u_* > 1), \qquad
   u_* = \frac{U}{(m'' g D / \rho_a)^{1/3}},

upright for :math:`u_* \le 1` (below about 1.4 m/s for a 20 m house at
250 kW/m²), so a flame in light wind covers nothing. :math:`U` is the speed of
the wind at the height the fire samples it, :cpp:`erf.fire.wind_ref_ht` (6.096 m
with ``use_per_fuel_wind_ht``), before the wind adjustment factor, so the reach
depends on that input. It is averaged over the open
ground within two atmospheric cells of the footprint's bounding box. The
footprint itself is left out because air inside an immersed-forcing building is
nearly at rest; the wake behind the house is part of the mean. The flame covers
the ground that has the footprint within :math:`L \sin\theta` straight upwind
of it. The covered share of a cell receives
:cpp:`erf.fire.structures.ignition.flame_flux_W_m2`, so the reach is not rounded
to whole cells and the flux changes continuously with the wind speed and the
release. The share is read at 4 by 4 points of the cell: exact for walls and a
wind along the grid, otherwise within about 0.1 of the cell.

The flame flux stands for all the heat inside the flame: on the covered share of
a cell it replaces the radiation of the section above, unless that is larger,
and the two are not added. Where flames overlap the largest share counts. The
incident flux that results is written to
``fire_structure_rad_flux`` and enters the heat load, so a flame ignites a
structure through the heat-load criterion. With the option on, that criterion
also reads the heat load on the footprint itself: a structure in a cleared yard
has no burnable cell around it, and its wall band is empty. The radiation of
other structures counts on the footprint too, so such a structure can also
ignite from radiation alone, which it cannot with the option off. The exposure
CSV gains two columns, ``footprint_heat_load_MJm2`` and ``footprint_flux_Wm2``,
the largest on the footprint (after ignition they include the structure's own
release and radiation); its other columns stay those of the band.

The heat of combustion default, 15 MJ/kg, is the 2500 cal/g (10.5 MJ/kg) that
Thomas (1963) takes for wood after the radiation loss, divided by one minus the
default radiant fraction of 0.3. The flame flux default, 50 kW/m², is a
**placeholder**.

As a plausibility check: the mean flames of burning sheds (7.3 m by 3.6 m) in a
wind of 12 m/s measured 7.8 m and 8.2 m from the centre of the shed, at 15.0° and
18.2° above the ground (Hedayati et al. 2026), which puts their tips 7.5 m and
7.8 m from the centre along the ground. The release was not reported. With an
assumed 250 kW/m² the formulas give a flame 4.8 m long from the downwind edge,
with its axis 15.6° above the ground and its tip 8.3 m from the centre along the
ground; 150 kW/m² gives 7.1 m and 500 kW/m² 10.6 m. The tip is lower than
measured: seen from the centre it stands 9° above the ground.

Vegetation ignited by a burning structure
-----------------------------------------

With :cpp:`erf.fire.structures.ignition.veg_ignition` the incident flux
:math:`q` of the burning structures (their radiation and, with
``flame_contact``, their flames) also ignites the vegetation it falls on. Litter
under a constant flux ignites after a time :math:`t` with :math:`1/t` linear in
:math:`q` (Mindykowski et al. 2011, figures 3b and 5), so
:math:`(q - q_{min})\, t` is a constant of the fuel. For a flux that changes in
time a cell ignites when

.. math::

   \int \frac{\max(q - q_{min},\, 0)}{1 + \frac{1116}{250} M}\, dt \ge E,

where :math:`q_{min}` is :cpp:`erf.fire.structures.ignition.veg_flux_W_m2`,
:math:`E` is :cpp:`erf.fire.structures.ignition.veg_heat_J_m2` and :math:`M` the
moisture of the 1-hour fuel as a fraction (the field of the moisture model when
``moisture_dynamic`` is on). The denominator is the ratio of the heats of
preignition of wet and dry fuel of Rothermel (1972), :math:`250 + 1116 M` BTU/lb.

The cell then joins the fire as a disc of half a cell, with the end of the step as
its arrival time. On the level-set path the cells around it take their distance to
it over three cells and at least 8 m, as at an ignition by temperature; without
that the artificial viscosity puts out a cell lit far ahead of the front. Only a burnable cell with fuel that has not burned
ignites. The load is written to the checkpoint.

The defaults are for dry maritime pine needles. From the paper's dimensionless
fit :math:`\tau/t = 0.438\, q/q_{cr} - 0.395`, its equation 6 for
:math:`\tau` and the measured :math:`q_{cr}`, with an ambient temperature of
293 K and the depths of their Table 2 (for the 2 % bed the 3 cm of their sample
holder, as in the paper):

=================================  ===================  ======================  =====================
Dry fuel                           :math:`q_{cr}`       :math:`q_{min}`         :math:`E`
=================================  ===================  ======================  =====================
Pine needles, 2 % solid (default)  15.0 kW/m²           13.5 kW/m²              0.44 MJ/m²
Pine needles, 4 % solid            13.75 kW/m²          12.4 kW/m²              0.48 MJ/m²
Pine needles, 8 % solid            12.5 kW/m²           11.3 kW/m²              0.46 MJ/m²
Kermes oak leaves, 2.3 % solid     17.5 kW/m²           15.8 kW/m²              0.38 MJ/m²
Shredded grass                     not measured         10 kW/m² (assumed)      0.09 to 0.19 MJ/m²
=================================  ===================  ======================  =====================

The grass values come from the ignition times of Dlugogorski et al. (2014), 15.1
to 18.9 s at 20 kW/m² and 2.5 to 3.3 s at 45 kW/m², with the minimum flux
assumed. Pitts (2007) found no glowing of two grasses below about 10 kW/m²
without a pilot.

Embers from a burning structure
-------------------------------

With spotting on, the footprint cells of a burning structure are launch
sites of the Albini model (:ref:`sec:FireSpottingCrown`) with the equivalent
fireline intensity :math:`I = q\, \Delta x` (the release per unit length
across one fire cell of the footprint), so the lofting height follows the
curve: on 5 m cells a release of :math:`q` W/m² is an intensity of
:math:`5 q` W/m. Table 4 of Albini
(1983) has no structure fit, so a burning structure uses the fit of
:cpp:`erf.fire.spotting.thermal_fuel_model`, never the code of the cell under
its footprint (often a cleared or non-burnable code); spotting with structure
ignition therefore needs that input at start-up.
The launch probability and the trajectory are the fire's. A brand that lands
on burnable fuel ignites a spot fire; one that lands on a footprint counts in
that structure's ember accumulator and can ignite it by the ember criterion.

State, output and restart
-------------------------

The burn curve is not part of the state: a restart builds it again from the
deck's four inputs, and the flames from the ``flame_*`` inputs, which must
therefore be those of the run being restarted
(a shorter curve can end a house's burn at the restart's first step). A restart
may turn ``flame_contact`` on. The heat load on the footprints then counts from
the start of the run, with the radiation received before, so a structure past the
threshold ignites at the first step; give such a restart a new
:cpp:`erf.fire.exposure.file`, because its rows have two columns more than the
header of the old one. ``veg_ignition`` may also be turned on; its heat load
counts from the restart only.

The state lives on the fire grid as a four-component field on the footprint
cells: the state code (0 unignited, 1 burning, 2 burned out), the ignition
time (-1 until ignited), the time above the intensity threshold and the cause
code (0 none, 1 heat, 2 ember, 3 intensity). The fire plotfile gains
``fire_structure_state``, ``fire_structure_ignition_time`` and
``fire_structure_rad_flux``; the checkpoint carries the field as
``FireStructureState`` and a restart rebuilds the per-structure state from
it. The exposure CSV gains five columns, only when the option is on so that
positional readers of the plain CSV keep working: ``state``,
``t_ignition_s``, ``cause``, ``structure_flux_Wm2`` (the release now) and
``incident_flux_max_Wm2`` (the largest incident flux in the band). A
line ``[FIRE STRUCTURE] structure n ignited at t= cause=`` is printed at each
ignition with the accumulator values that fired it, and one at burnout; the
exposure summary line adds the burning and burned-out counts.

Verification
------------

``Exec/RegTests/FireStructureIgnition`` lights a grass fire against the wall
of house A, with house B 20 m downwind and house C 90 m further, and runs
40 steps of 0.5 s with the old path (ignition off), the new path with the
heat and ember criteria, a radiation-only variant (no spotting, ember
criterion off) and a restart from step 20. Its thresholds and curve are
scaled to the 20 s run and are not the defaults above. The checks: A ignites
from the heat load at its wall at 0.5 s; a second house ignites later (B at
2 s and C at 12 s by heat in the ember variant; B at 8 s by heat in the
radiation variant, where the front never reaches its band and C stays
unignited); A releases its peak (a test value of 200 kW/m²) while burning and
burns out before the end with zero release after; the plotfile state agrees with the CSV; the incident
flux in the step-10 plotfile equals the point-source sum recomputed from A's
footprint in the checker; the restart reproduces the last CSV rows; and the
same checker run on the old path fails, since that CSV has no state column.
``FireStructureIgnition_on`` is the CTest smoke test and
``FireStructureIgnition`` (MPI builds) runs the script;
``FireStructureIgnition_no_exposure_abort``,
``FireStructureIgnition_curve_abort``, ``FireStructureIgnition_decay_abort`` and
the three ``FireStructureIgnition_flame_*_abort`` prove the start-up checks. The
script also runs B's ignition by A's flame alone (no radiation, no embers) and
the same deck without the flame, where B must not ignite, and compares the
flame's flux with the formulas written again in the checker. A last variant runs
the radiation deck with ``veg_ignition``: the grass in the lee of A ignites when the
load recomputed from the releases in the CSV says so, and a restart between the
first heat and the first ignition changes nothing. The four
``FireStructureIgnition_veg_*_abort`` tests cover its inputs. The
``ignition`` variant of :ref:`sec:WUIValidation` runs the curve's placeholder
defaults on the subdivision.

The unit tests (``Tests/Unit/Fire/ERF_GTestStructureIgnition.cpp``) check the
shape and the energy budget of the burn curve (its integral is the fuel load
to 1e-6), the split the decay fraction sets, the rejected inputs, the point-source kernel and the precedence and
switches of the ignition rule. ``ERF_GTestVegetationIgnition.cpp`` checks the
vegetation's load against the measured ignition times, its rule on a grid, and that
a cell lit 500 m ahead of the front keeps burning and spreads.

Limitations
-----------

- The thresholds and the burn curve's four values are placeholders.
  Calibration against an observed event is open.
- Radiation is a ground point source without shadowing or a view factor; the
  target is the ground cell, not a wall, and the radiant fraction is not
  removed from the heat injected into the atmosphere.
- The flame is a mean flame on the ground plane: no flicker, no height, and
  nothing blocks it. Like the radiation, it does not cross a periodic boundary.
- The flame length is extrapolated. Thomas's data start at
  :math:`m'' / (\rho_a \sqrt{g D})` of about 0.0075; a 20 m house at 250 kW/m² is
  at 0.0010. In large wood fires he found flames shorter than the fit, so the
  reach of a large house may be too long, and the square root of the area is a
  rough size for a long terrace, a shape the fit does not cover. His fit for
  flames in wind (equation 25) starts at about the same mass flux and gives
  about a third of the length for the sheds above, so the still-air fit is used.
- The side :math:`D` comes from the fire cells of the footprint. A 20 m house that
  covers 30 m of them has a flame a third longer than one of 20 m.
- A cell covered in part takes longer to reach the heat-load threshold, so the
  ignition time near the tip of a flame depends on the cell size.
- The ember source is the surface-fire spotting model with an equivalent
  intensity; no distribution of brand sizes or fall speeds (backlog row 10).
- The per-structure reductions run on the host every step over the wall bands,
  as the exposure CSV does; with thousands of structures on a large fire grid
  they cost as much as the spotting model's host copy.
- The moisture factor comes from a spread model, not from ignition tests. The
  ignition times of poplar slabs (McAllister et al. 2011) rise by 20 to 38 % at
  8 % moisture, where the factor is 1.36, and by 36 to 72 % at 18.5 %, where it
  is 1.83.
- The ignition data are for a pilot flame 1 cm above the bed and a flux normal to
  it. The model has no pilot and no angle of incidence for flat litter, and both
  make it ignite early.
- The flux is the value at the cell centre, and a flame counts by the share of the
  cell it covers, so the ignition depends on the cell size. Beside a 10 m house with
  the default curve the radiation is 29, 20, 9 and 5 kW/m² on cells of 1, 2, 5 and
  10 m, and only the first two are above the default minimum. A footprint of fewer
  than 3 by 3 cells stays below it on any grid; the run warns at start-up. A cell less
  than 27 % covered by a 50 kW/m² flame does not ignite either.
- Fuel above its moisture of extinction still ignites, later, as it does under an
  ember; its fire then does not spread.
- The vegetation does not cool: a load stays when the flux falls below the
  minimum. Flux from burning vegetation does not count, since the spread model
  holds it. An ignited cell starts a new fire of one cell, so the time it takes
  to grow depends on the cell size.
- A structure's own state does not change the fuel around it: its footprint
  stays non-burnable and its fuel zero, so its release is not a fuel budget.

References
----------

- Cohen, J. D. (2004). Relating flame radiation to home ignition using modeling and experimental crown fires. Canadian Journal of Forest Research, 34, 1616-1626. doi:10.1139/x04-049
- Masoudvaziri, N., Szasdi Bardales, F., Keskin, O. K., Sarreshtehdari, A., Sun, K., Elhami-Khorasani, N. (2021). Streamlined wildland-urban interface fire tracing (SWUIFT): Modeling wildfire spread in communities. Environmental Modelling & Software, 143, 105097. doi:10.1016/j.envsoft.2021.105097
- Thomas, P. H. (1963). The size of flames from natural fires. Symposium (International) on Combustion, 9, 844-859. doi:10.1016/S0082-0784(63)80091-0
- Mindykowski, P., Fuentes, A., Consalvi, J. L., Porterie, B. (2011). Piloted ignition of wildland fuels. Fire Safety Journal, 46, 34-40. doi:10.1016/j.firesaf.2010.09.003
- Dlugogorski, B. Z., Hirunpraditkoon, S., Kennedy, E. M. (2014). Ignition temperature and surface emissivity of heterogeneous loosely packed materials from pyrometric measurements. Fire Safety Science, 11, 262-275. doi:10.3801/IAFSS.FSS.11-262
- Pitts, W. M. (2007). Ignition of cellulosic fuels by heated and radiative surfaces. NIST Technical Note 1481.
- McAllister, S., Finney, M., Cohen, J. (2011). Critical mass flux for flaming ignition of wood as a function of external radiant heat flux and moisture content. 7th US National Technical Meeting of the Combustion Institute, Atlanta.
- FERC (2013). Report on liquefied natural gas fires, Docket AD13-4, equation 7 (the tilt correlation of the American Gas Association).
- Hedayati, F., Gorham, D., Monroy, X., Marandi, M., Sluder, E., Gollner, M., Cui, W., Merhi, A. (2026). Wind-driven building-to-building fire spread: experimental results and probabilistic modeling. Fire Technology, 62, 32. doi:10.1007/s10694-025-01854-3
- Albini, F. A. (1983). Potential spotting distance from wind-driven surface fires. USDA Forest Service Research Paper INT-309. https://firedoc.nist.gov/article/zXczXYQBWEcjUZEYBfF9
