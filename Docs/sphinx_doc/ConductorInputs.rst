.. _sec:ConductorInputs:

Conductor lines (MoorDyn lines)
===============================

Overhead conductors, shield wires and their insulator strings, their motion
in the wind computed by MoorDyn-C; see :ref:`sec:Conductors` for the model
and :doc:`CouplingToMoorDyn` for building FLARE with MoorDyn. The lines are
FLARE's structure model on ERF's structure coupling (:ref:`sec:StructureCoupling`):
build with ``-DERF_ENABLE_STRUCTURES=ON`` (CMake only) and select them with
``erf.structures.model = conductors``; a build without them stops on that
line, naming the models it has. ``amrex.fpe_trap_invalid``,
``amrex.fpe_trap_zero`` and ``amrex.fpe_trap_overflow`` may be on: they are
masked while MoorDyn initialises and steps the lines, whose initial-condition
solver overflows an intermediate value it then discards
(:doc:`CouplingToMoorDyn`), and apply to the rest of the run. Every Real input of a line, a transformer, a
tower type or the shared settings must be finite: a NaN or an infinity stops
the run, naming the key. Lines are named in ``conductors.lines``
(each entry names a whole line, a single span or a section); each has its own
``conductors.<line>.*`` block and is either a single span between two
dead-ends or, with ``towers``, a section of spans over suspension towers.
Transformers, named in ``conductors.transformers`` with blocks
``conductors.<transformer>.*``, are boxes on the terrain the lines end on;
tower types, named in ``conductors.tower_types`` with blocks
``conductors.<type>.*``, make a line's towers lattice towers loaded by the
wind, which bend under their loads when the type has a ``frequency`` or a frame
(``frame_file`` or ``frame_panels``), or with ``structure = pole`` tubular steel
poles, with ``structure = concrete_pole`` prestressed concrete poles and with
``structure = wood_pole`` wood poles on one foundation, or with
``structure = wood_h_frame`` two wood poles under one cross-arm, which always
bend as a frame.

``Structures/Tools/wire_types`` writes the diameter, mass, strength, heat capacity and
resistance of common ACSR, AAC, AAAC and ACSS conductors as a line's inputs. It also
writes the axial stiffness of ACSR and the thermal expansion of ACSR and AAC; for the
other types these must be set.

+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| Parameter                                                 | Definition                                               | Acceptable Values    | Default                  |
+===========================================================+==========================================================+======================+==========================+
| **conductors.lines**                                      | names of the conductor lines; the feature is off when    | Strings              | none                     |
|                                                           | absent. conductors.spans is not an input: a run that     |                      |                          |
|                                                           | gives it stops, naming conductors.lines                  |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.end_a**                               | first dead-end attachment (m): x, y in ERF coordinates;  | 3 Reals inside the   | must be set              |
|                                                           | the point stands z less geometry.prob_lo[2] above the    | domain               |                          |
|                                                           | terrain surface at (x, y) (with prob_lo[2] = 0, z is its |                      |                          |
|                                                           | height above the terrain; on a flat mesh, its absolute   |                      |                          |
|                                                           | height)                                                  |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.end_b**                               | last dead-end attachment, as end_a                       | 3 Reals inside the   | must be set              |
|                                                           |                                                          | domain               |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.towers**                              | the suspension points between the ends, in order from    | 3 Reals per tower    | none (a single span)     |
|                                                           | end_a, three Reals each as end_a; the line is then a     | inside the domain;   |                          |
|                                                           | section of one span more than the towers                 | with insulator       |                          |
|                                                           |                                                          | strings, the         |                          |
|                                                           |                                                          | attachment points    |                          |
|                                                           |                                                          | either side of a     |                          |
|                                                           |                                                          | tower not at the     |                          |
|                                                           |                                                          | same x, y            |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.length**                              | unstretched length of each span (m), one per span; the   | Reals > the chord of | must be set, or          |
|                                                           | slack above the chord between the points the conductor   | each span between    | stringing_tension        |
|                                                           | hangs from (the attachments, or the bottoms of the       | those points on the  |                          |
|                                                           | insulator strings at the towers), placed on the terrain, | terrain              |                          |
|                                                           | sets the sag                                             |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.stringing_tension**                   | instead of length: the horizontal tension every span     | Real > 0             | none                     |
|                                                           | carries in still air (N); each span's length is set from |                      |                          |
|                                                           | its chord on the terrain, between the bottoms of the     |                      |                          |
|                                                           | strings at the towers                                    |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.diameter**                            | conductor diameter (m)                                   | Real > 0             | must be set              |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.mass_per_length**                     | mass per unstretched metre (kg/m), as MoorDyn takes it   | Real > air_density * | must be set              |
|                                                           |                                                          | pi * diameter^2 / 4  |                          |
|                                                           |                                                          | (the air the         |                          |
|                                                           |                                                          | conductor displaces) |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.axial_stiffness**                     | axial stiffness EA (N)                                   | Real > 0             | must be set              |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.drag_coefficient**                    | drag coefficient normal to the line, on the diameter (-) | Real >= 0            | 1.0                      |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.damping_ratio**                       | internal damping of the line (and its insulator strings) | Real in (0, 1]       | 0.5                      |
|                                                           | as a fraction of critical (-)                            |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.segments**                            | segments per span (count; nodes per span = segments + 1) | Integer >= 2         | 20                       |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.insulator_length**                    | length of the suspension insulator string the conductor  | Real >= 0, its       | 0                        |
|                                                           | hangs from at each tower (m); 0: the conductor is        | bottom above the     |                          |
|                                                           | clamped to the towers                                    | ground under each    |                          |
|                                                           |                                                          | tower; needs towers  |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.insulator_mass**                      | mass of one insulator string (kg)                        | Real > 0; refused    | must be set with         |
|                                                           |                                                          | when                 | insulator_length         |
|                                                           |                                                          | insulator_length is  |                          |
|                                                           |                                                          | 0                    |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.insulator_diameter**                  | disc diameter of the insulator strings, which the wind   | Real > 0; refused    | 0.254                    |
|                                                           | acts on (m)                                              | when                 |                          |
|                                                           |                                                          | insulator_length is  |                          |
|                                                           |                                                          | 0                    |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.rated_breaking_strength**             | the conductor's rated breaking strength (N), checked     | Real > 0             | none: not checked        |
|                                                           | against the largest tension of every span after every    |                      |                          |
|                                                           | coupling step (capacities.csv, failures.dat)             |                      |                          |
|                                                           | With thermal.strength_loss the strength of the new       |                      |                          |
|                                                           | conductor: a span is checked against what its heating    |                      |                          |
|                                                           | has left of it                                           |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.insulator_rated_load**                | the rated mechanical load (specified mechanical load, or | Real > 0; needs      | none: not checked        |
|                                                           | the M&E rating of one unit) of each insulator string     | towers and           |                          |
|                                                           | (N), checked against the tension at the string's top     | insulator_length > 0 |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.hardware_rated_load**                 | the rated load of the attachment hardware (N), checked   | Real > 0             | none: not checked        |
|                                                           | against the magnitude of the line's pull at each dead    |                      |                          |
|                                                           | end and each tower                                       |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.absorptivity**                        | the conductor surface's absorptivity of the sun's and    | Real in [0, 1];      | none                     |
|                                                           | the fire's radiation (IEEE 738)                          | needed with          |                          |
|                                                           |                                                          | thermal_model =      |                          |
|                                                           |                                                          | ieee738              |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.emissivity**                          | the conductor surface's emissivity (IEEE 738)            | Real in [0, 1];      | none                     |
|                                                           |                                                          | needed with          |                          |
|                                                           |                                                          | thermal_model =      |                          |
|                                                           |                                                          | ieee738              |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.heat_capacity**                       | the conductor's heat capacity per unit length, m c_p,    | Real > 0; needed     | none                     |
|                                                           | summed over its materials (J/(m K))                      | with thermal_model = |                          |
|                                                           |                                                          | ieee738              |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.thermal_expansion**                   | the conductor's thermal expansion coefficient (1/K);     | Real in [0, 1e-4];   | none                     |
|                                                           | each span's unstretched length follows its mean          | needed with          |                          |
|                                                           | temperature                                              | thermal_model =      |                          |
|                                                           |                                                          | ieee738              |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.current**                             | the current the conductor carries (A), for its Joule     | Real in [0, 1e5]     | 0                        |
|                                                           | heating                                                  |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.resistance**                          | the conductor's AC resistance at the two                 | two Reals > 0,       | none                     |
|                                                           | resistance_temperatures (ohm/m); linear between and      | staying positive     |                          |
|                                                           | beyond them; not used without a current or a             | from -150 to 3000 C; |                          |
|                                                           | max_operating_temperature                                | needed with a        |                          |
|                                                           |                                                          | current or an        |                          |
|                                                           |                                                          | operating limit      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.resistance_temperatures**             | the temperatures of the two resistance values (C); for   | two increasing Reals | 25 75                    |
|                                                           | conductors heated or rated past 100 C give 25 200 (IEEE  | in [-50, 500]        |                          |
|                                                           | Std 738-2023, 4.4.6)                                     |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.max_operating_temperature**           | the conductor temperature the line's spans are rated for | Real in [0, 300];    | none: not rated          |
|                                                           | (C): the current that holds the conductor there in the   | needs thermal_model  |                          |
|                                                           | weather at each node, the lowest per span, with the      | = ieee738 and        |                          |
|                                                           | fire's radiation and without it (conductor_rating.dat).  | resistance           |                          |
|                                                           | The utility's operating limit, not the temperature at    |                      |                          |
|                                                           | which the conductor is damaged; it changes nothing in    |                      |                          |
|                                                           | the run                                                  |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.cover_thickness**                     | the thickness of the polymer cover of a covered          | Real >= 1e-5, below  | none: a bare conductor   |
|                                                           | conductor (tree wire), all its layers together (m). The  | half the diameter;   |                          |
|                                                           | heat is then conducted through the cover                 | needs thermal_model  |                          |
|                                                           | (conductor_cover.dat; theory: Covered conductors);       | = ieee738            |                          |
|                                                           | diameter is over the cover, absorptivity and emissivity  |                      |                          |
|                                                           | are the cover's, heat_capacity and resistance the        |                      |                          |
|                                                           | metal's                                                  |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.cover_conductivity**                  | the cover's thermal conductivity (W/(m K))               | Real in [0.01, 10];  | none                     |
|                                                           |                                                          | needed with          |                          |
|                                                           |                                                          | cover_thickness      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.cover_heat_capacity**                 | the cover's density times its specific heat (J/(m^3 K))  | Real in [1e5, 1e7];  | none                     |
|                                                           |                                                          | needed with          |                          |
|                                                           |                                                          | cover_thickness      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.cover_damage_temperature**            | the cover counts as damaged at a node once its surface   | Real in [50, 1000]   | none: no damage reported |
|                                                           | on the side toward the fire reaches this (C); the log    |                      |                          |
|                                                           | holds the number of damaged nodes and the first time. It |                      |                          |
|                                                           | changes nothing else in the run                          |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.cover_cells**                         | the rings the cover is split into. In a fire the         | Integer in [4, 200]  | 20                       |
|                                                           | absorbed flux times cover_thickness / (2 cover_cells     |                      |                          |
|                                                           | cover_conductivity) should stay below a few tens of K;   |                      |                          |
|                                                           | few rings suit ratings and steady states only            |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.strand_diameter**                     | the diameter of one aluminium strand (m), for the        | Real in [0.001,      | none                     |
|                                                           | strength the conductor loses to heating (theory:         | 0.006]; needed with  |                          |
|                                                           | Strength lost to heating)                                | thermal.strength_los |                          |
|                                                           |                                                          | s on a line with a r |                          |
|                                                           |                                                          | ated_breaking_streng |                          |
|                                                           |                                                          | th                   |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.aluminum_strength_fraction**          | the aluminium strands' share of the rated breaking       | Real in [0, 1];      | none                     |
|                                                           | strength: 1 for a conductor without a steel core, less   | needed as            |                          |
|                                                           | for ACSR (the steel core keeps its strength); 0 leaves   | strand_diameter      |                          |
|                                                           | the line out of the model, at its rated strength (a      |                      |                          |
|                                                           | steel wire; ACSS, whose aluminium is annealed already    |                      |                          |
|                                                           | and whose catalog strength holds that); its other        |                      |                          |
|                                                           | strength-loss keys are then not used                     |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.strand_alloy**                        | the aluminium strands' alloy: 1350 (EC grade, hard       | 1350 or 6201         | 1350                     |
|                                                           | drawn) or 6201; selects the constants of the strength-   |                      |                          |
|                                                           | loss model                                               |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.draw_rod_diameter**                   | the diameter of the rod the strands were drawn from (m), | Real in [0.005,      | 0.0095                   |
|                                                           | for Morgan's reduction in area 100 [1 - (strand /        | 0.02]; the reduction |                          |
|                                                           | rod)^2]; 12.7 mm rod is often used above 3.5 mm strands, | in area in [70, 99]  |                          |
|                                                           | and a run that takes the default for one says so. Not    | %                    |                          |
|                                                           | used with strength_loss = harvey                         |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.tower_type**                          | the suspension towers of the line are towers of this     | one of the tower     | none                     |
|                                                           | type, loaded by the wind on their members and by the     | types; needs towers  |                          |
|                                                           | line: lattice towers on four footings or, with structure |                      |                          |
|                                                           | = pole, concrete_pole or wood_pole, tubular steel,       |                      |                          |
|                                                           | prestressed concrete or wood poles on one foundation, or |                      |                          |
|                                                           | with structure = wood_h_frame two wood poles under one   |                      |                          |
|                                                           | cross-arm (towers.dat); none: the towers are points      |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.share_towers**                        | the line hangs from the towers of this line (which has   | a line of            | none: its own towers     |
|                                                           | the tower_type), each at its own towers point on them: a | conductors.lines     |                          |
|                                                           | circuit's phases across the cross-arm and its shield     | with a tower_type    |                          |
|                                                           | wire on the peak; the points stand above the tower's     | and as many towers   |                          |
|                                                           | base                                                     | that shares no other |                          |
|                                                           |                                                          | line's towers; no    |                          |
|                                                           |                                                          | tower_type of its    |                          |
|                                                           |                                                          | own                  |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.gust_with**                           | with gust_type = random the line takes this line's       | a line of            | none: its own, or those  |
|                                                           | random gusts, span by span, so that the conductors of a  | conductors.lines     | of the line whose towers |
|                                                           | circuit on separate lines move together                  | with as many spans   | it shares                |
|                                                           |                                                          | that takes no other  |                          |
|                                                           |                                                          | line's gusts; needs  |                          |
|                                                           |                                                          | gust_type = random;  |                          |
|                                                           |                                                          | not with             |                          |
|                                                           |                                                          | share_towers         |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.epsilon**                             | width of the Gaussian that spreads the drag of this      | Real > 0             | conductors.epsilon       |
|                                                           | line's nodes, its insulator strings' included, in cells  |                      |                          |
|                                                           | (dx); the towers it hangs from take their type's; given  |                      |                          |
|                                                           | without drag_on_flow it stops the run, and with          |                      |                          |
|                                                           | drag_on_flow = false given it is ignored with a warning  |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<line>.output_root**                         | prefix of the line's diagnostics files:                  | String, different    | <diagnostics_dir>/<line> |
|                                                           | <output_root>.dat for a single span,                     | for every line; no   |                          |
|                                                           | <output_root>_span<k>.dat per span of a section (k from  | log of the line may  |                          |
|                                                           | 1 at end_a), <output_root>_insulators.dat,               | take the name of a   |                          |
|                                                           | <output_root>_nodes.dat and the matching _stats.csv      | log the run writes   |                          |
|                                                           | files                                                    | in diagnostics_dir,  |                          |
|                                                           |                                                          | nor its statistics   |                          |
|                                                           |                                                          | the name or file of  |                          |
|                                                           |                                                          | the run's own        |                          |
|                                                           |                                                          | (towers,             |                          |
|                                                           |                                                          | transformers, pairs  |                          |
|                                                           |                                                          | of lines)            |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.diagnostics_dir**                            | directory of the MoorDyn input files                     | String               | conductors               |
|                                                           | (<line>.moordyn.txt), ground.dat, total_load.dat,        |                      |                          |
|                                                           | separation.dat, transformers.dat, towers.dat,            |                      |                          |
|                                                           | coupling.dat, asce74.csv, gusts.csv, gust_series.dat,    |                      |                          |
|                                                           | conductor_temperature.dat, conductor_rating.dat,         |                      |                          |
|                                                           | conductor_strength.dat, conductor_cover.dat,             |                      |                          |
|                                                           | the generated frames (frame_<tower>.dat), the frame      |                      |                          |
|                                                           | towers' logs (tower_<tower>_frame.dat,                   |                      |                          |
|                                                           | tower_<tower>_members.csv), the statistics of pairs,     |                      |                          |
|                                                           | transformers and towers, and the lines' default          |                      |                          |
|                                                           | output_root                                              |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.diagnostics_int**                            | write a diagnostics row every this many steps of the     | Integer >= 1         | 1                        |
|                                                           | anchor level (steps), and at the first step              |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.anchor_level**                               | the level the lines are stepped with (-1:                | -1 .. amr.max_level  | -1                       |
|                                                           | amr.max_level); it must exist from the start and for the | (a level that exists)|                          |
|                                                           | whole run, or the run stops                              |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.air_density**                                | the fluid density MoorDyn applies the drag with (kg/m^3) | Real > 0             | 1.225                    |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.substeps**                                   | MoorDyn calls per ERF step for lines on fixed supports,  | Integer >= 1         | 1                        |
|                                                           | the wind held over the step; lines on moving towers take |                      |                          |
|                                                           | at least this many coupling steps (count)                |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.moordyn_dt**                                 | an upper bound on MoorDyn's internal step (s); 0: no     | Real >= 0            | 0                        |
|                                                           | bound beyond moordyn_cfl                                 |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.moordyn_cfl**                                | the Courant factor (-) that sets MoorDyn's internal      | Real in (0, 0.15]    | 0.1                      |
|                                                           | step; larger values make the line integration diverge or |                      |                          |
|                                                           | give a wrong sag                                         |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.moordyn_log_level**                          | MoorDyn's verbosity: 0 debug, 1 messages, 2 warnings, 3  | 0 .. 3               | 2                        |
|                                                           | errors only                                              |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.surface_offset**                             | MoorDyn's free surface sits this far above ERF's z = 0   | Real >               | 10000                    |
|                                                           | and its flat bottom this far below (m): the free surface | geometry.prob_hi[2], |                          |
|                                                           | must be above the domain top and the bottom below the    | with -surface_offset |                          |
|                                                           | domain bottom                                            | <                    |                          |
|                                                           |                                                          | geometry.prob_lo[2]  |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.prescribed_velocity**                        | a uniform wind at every line node and every tower drag   | 3 finite Reals       | none (the flow is        |
|                                                           | node (m/s) instead of the flow's, for testing            |                      | sampled at the nodes)    |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.stats_start**                                | time (s) from which the running statistics start: of     | Real >= 0            | 0                        |
|                                                           | every span (<output_root>_stats.csv, or                  |                      |                          |
|                                                           | <output_root>_span<k>_stats.csv in a section: mean, rms, |                      |                          |
|                                                           | minimum, maximum of the swing, mid-span offset, end and  |                      |                          |
|                                                           | maximum tensions, minimum clearance and the y component  |                      |                          |
|                                                           | of the air's drag), of the insulator strings, of the     |                      |                          |
|                                                           | closest approach of every pair of lines, of the          |                      |                          |
|                                                           | transformers' loads and clearances and of the towers'    |                      |                          |
|                                                           | loads. The conductors' times, here, in gust_event_time   |                      |                          |
|                                                           | and in their logs, are ERF's elapsed time since the run  |                      |                          |
|                                                           | began, which a restart continues (erf.start_time is not  |                      |                          |
|                                                           | added)                                                   |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.node_output_int**                            | write every node of every line (position, clearance,     | Integer >= 0         | 0                        |
|                                                           | tension, wind, drag) to <output_root>_nodes.dat, and     |                      |                          |
|                                                           | every frame tower's node displacements and member        |                      |                          |
|                                                           | utilisations to diagnostics_dir/tower_<tower>_frame.dat, |                      |                          |
|                                                           | every this many steps (steps); 0: never                  |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.drag_on_flow**                               | put the air's drag on the lines and the towers,          | Boolean; no finer    | false                    |
|                                                           | reversed, back into the flow as a momentum source on the | level may cover the  |                          |
|                                                           | anchor level (and allow the plot variables conductor_fx, | drag's support (the  |                          |
|                                                           | conductor_fy, conductor_fz)                              | run stops)           |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.epsilon**                                    | width of the Gaussian that spreads the drag onto the     | Real > 0             | 2.0                      |
|                                                           | momentum sources, in cells (dx), for every line and      |                      |                          |
|                                                           | tower type that sets no epsilon of its own (a warning    |                      |                          |
|                                                           | when every line and the type of every line's towers set  |                      |                          |
|                                                           | their own); given without drag_on_flow it stops the run, |                      |                          |
|                                                           | and with drag_on_flow = false given it is ignored with a |                      |                          |
|                                                           | warning                                                  |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.flashover_distance**                         | two lines whose conductors come closer than this are     | Real > 0             | 1.0                      |
|                                                           | flagged as clashing in separation.dat, and a conductor   |                      |                          |
|                                                           | this close to a transformer in transformers.dat (m)      |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.failure_stop**                               | stop the run (an abort naming the component) at the      | true or false; true  | false                    |
|                                                           | first coupling step where a component's demand exceeds   | needs a capacity: a  |                          |
|                                                           | its capacity, after failures.dat and capacities.csv are  | line's rated_breakin |                          |
|                                                           | written; exceedances restored from a checkpoint do not   | g_strength,          |                          |
|                                                           | stop it                                                  | insulator_rated_load |                          |
|                                                           |                                                          | or                   |                          |
|                                                           |                                                          | hardware_rated_load, |                          |
|                                                           |                                                          | a tower type's       |                          |
|                                                           |                                                          | allowables, or a     |                          |
|                                                           |                                                          | frame's member       |                          |
|                                                           |                                                          | design data          |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.failure_break**                              | a line's component that exceeds its capacity lets go of  | true or false; true  | false                    |
|                                                           | the line at the end of that step and the run goes on: a  | needs                |                          |
|                                                           | conductor's span at its end with the higher tension, an  | ground_contact =     |                          |
|                                                           | insulator string at its cross-arm, the hardware at a     | true and a line's    |                          |
|                                                           | dead end or a tower (breaks.dat; theory: Release of a    | rated_breaking_stren |                          |
|                                                           | line at a capacity exceedance)                           | gth,                 |                          |
|                                                           |                                                          | insulator_rated_load |                          |
|                                                           |                                                          | or                   |                          |
|                                                           |                                                          | hardware_rated_load  |                          |
|                                                           |                                                          | (or, with            |                          |
|                                                           |                                                          | tower_failure =      |                          |
|                                                           |                                                          | release, a tower's   |                          |
|                                                           |                                                          | capacity); not with  |                          |
|                                                           |                                                          | failure_stop         |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.capacity_check_start**                       | the time from which the components' demands are checked  | Real >= 0 (s); above | 0                        |
|                                                           | against their capacities (s): a check stamped earlier is | 0 needs a capacity   |                          |
|                                                           | not made, so nothing is recorded, exceeded, released or  | to check             |                          |
|                                                           | failed before it (theory: When the checks start)         |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.capacity_check_interval**                    | the longest time between two checks of the components'   | Real in [0, 3600]    | 0                        |
|                                                           | demands against their capacities (s). 0: once per step   | (s); above 0 needs a |                          |
|                                                           | of the lines' level. Above 0 the lines advance in pieces | capacity to check    |                          |
|                                                           | no longer than this within the step and are checked      |                      |                          |
|                                                           | after each, so that a load peak shorter than the step is |                      |                          |
|                                                           | seen (theory: Checks inside a step)                      |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.tower_failure**                              | release: a tower whose footing or member exceeds its     | none or release;     | none                     |
|                                                           | capacity lets go of every line on it at the end of that  | release needs        |                          |
|                                                           | step (a string leaves the cross-arm, a clamped line      | failure_break = true |                          |
|                                                           | leaves the tower on both sides); the tower stays and     | and a tower's        |                          |
|                                                           | carries no line (tower_failures.dat, breaks.dat; theory: | capacity             |                          |
|                                                           | Tower failure)                                           | (allowable_uplift, a |                          |
|                                                           |                                                          | llowable_compression |                          |
|                                                           |                                                          | , a pole's allowable |                          |
|                                                           |                                                          | _overturning, or     |                          |
|                                                           |                                                          | member design data)  |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.intensity_measure**                          | wind: beside every component checked against a capacity, | none or wind; wind   | none                     |
|                                                           | keep the wind at intensity_height above the ground where | needs a capacity (as |                          |
|                                                           | it stands (a span's middle, an attachment, a tower's     | failure_stop)        |                          |
|                                                           | base), averaged over intensity_averaging_time: at the    |                      |                          |
|                                                           | component's peak demand-to-capacity ratio, at its first  |                      |                          |
|                                                           | exceedance, and the run's largest (demand_table.csv,     |                      |                          |
|                                                           | intensity.csv; theory: Wind intensity beside the peak    |                      |                          |
|                                                           | demand)                                                  |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.intensity_height**                           | the height above the ground the wind is taken at (m)     | Real in (0, 500];    | 10.0                     |
|                                                           |                                                          | needs                |                          |
|                                                           |                                                          | intensity_measure =  |                          |
|                                                           |                                                          | wind                 |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.intensity_averaging_time**                   | the time the wind is averaged over (s); 0 keeps the last | Real in [0, 600];    | 3.0                      |
|                                                           | sample                                                   | needs                |                          |
|                                                           |                                                          | intensity_measure =  |                          |
|                                                           |                                                          | wind                 |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.thermal_model**                              | the conductors' temperature: ieee738 steps every span    | none or ieee738      | none                     |
|                                                           | node's IEEE 738 heat balance with the fire's radiation   |                      |                          |
|                                                           | and the air around it, and lengthens each span with its  |                      |                          |
|                                                           | mean temperature (conductor_temperature.dat; theory:     |                      |                          |
|                                                           | Conductor temperature under a fire)                      |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.thermal.radiative_fraction**                 | the fraction of the fire's heat release it radiates,     | Real in (0, 1];      | none                     |
|                                                           | chi_r                                                    | needed when the run  |                          |
|                                                           |                                                          | has a fire           |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.thermal.source_height**                      | the height above the terrain of the point sources that   | Real in [0, 1000]    | 0                        |
|                                                           | stand for the burning fire cells (m)                     |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.thermal.cutoff_radius**                      | sources farther than this from a node are left out of    | Real in [0, 1e6]; >  | 0                        |
|                                                           | its irradiance (m); only burning cells within it of the  | 0 needed when the    |                          |
|                                                           | lines are gathered every step                            | run has a fire       |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.thermal.elevation**                          | the lines' elevation above sea level (m), for the air's  | Real in [-500,       | 0                        |
|                                                           | density and, with solar_model = clear_sky or             | 9000]; in [-500,     |                          |
|                                                           | erf_radiation, the sun's flux                            | 4000] with           |                          |
|                                                           |                                                          | solar_model =        |                          |
|                                                           |                                                          | clear_sky or         |                          |
|                                                           |                                                          | erf_radiation        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.thermal.solar_flux**                         | the sun's flux normal to the conductors, at every node   | Real in [0, 1500]    | 0                        |
|                                                           | and time (W/m^2), with solar_model = constant. It cannot |                      |                          |
|                                                           | be set with solar_model = clear_sky or erf_radiation     |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.thermal.solar_model**                        | constant: solar_flux as it is. clear_sky: at each node,  | constant, clear_sky  | constant                 |
|                                                           | IEEE Std 738-2012's flux for the sun's altitude, the     | or erf_radiation     |                          |
|                                                           | atmosphere of solar_atmosphere and the lines'            |                      |                          |
|                                                           | **elevation**, times the sine of the angle between the   |                      |                          |
|                                                           | sun's beam and the conductor; 0 while the sun is below   |                      |                          |
|                                                           | the horizon. The sun follows the date and time; it needs |                      |                          |
|                                                           | **start_datetime** (UTC), **erf.rad_cons_lat** and       |                      |                          |
|                                                           | **erf.rad_cons_lon** (degrees, east positive), an        |                      |                          |
|                                                           | **elevation** in [-500, 4000] m, and takes x as east and |                      |                          |
|                                                           | y as north. erf_radiation: the clear_sky flux times a    |                      |                          |
|                                                           | clear-sky index, the shortwave down of ERF's radiation   |                      |                          |
|                                                           | model at the node over the clear sky's flux on a         |                      |                          |
|                                                           | horizontal surface, at most 1, so ERF's clouds dim the   |                      |                          |
|                                                           | beam. It needs all that clear_sky needs and              |                      |                          |
|                                                           | **erf.radiation_model** = TwoStream or RRTMGP; the index |                      |                          |
|                                                           | is 1 on the first step of a run and of a restart. With   |                      |                          |
|                                                           | either the logs end with the column E_sun_W_m2. A        |                      |                          |
|                                                           | restart keeps the model and **start_datetime**: with     |                      |                          |
|                                                           | another the run stops                                    |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.thermal.solar_atmosphere**                   | the air's clarity for the clear sky's flux, as IEEE Std  | clear or industrial  | clear                    |
|                                                           | 738-2012 Table 3 names it; only with solar_model =       |                      |                          |
|                                                           | clear_sky or erf_radiation                               |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.thermal.surroundings_rate**                  | the fastest the surroundings the conductors and the      | Real in [0, 3600]    | 5                        |
|                                                           | heated tower members radiate to follow the air           |                      |                          |
|                                                           | temperature at each node or member (K/h). They start at  |                      |                          |
|                                                           | the first step's air temperature. 0 keeps that           |                      |                          |
|                                                           | temperature for the whole run                            |                      |                          |
|                                                           | (FLARE's answers before the key existed). A warning is   |                      |                          |
|                                                           | printed when the first step's air differs by more than   |                      |                          |
|                                                           | 20 K between the nodes of all lines, or between the      |                      |                          |
|                                                           | heated members of all towers (one starts in a plume)     |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.thermal.reference_temperature**              | the temperature at which the spans have their input      | Real in [-50, 300]   | none: each span's mean   |
|                                                           | unstretched lengths (C), a stringing temperature say.    |                      | steady temperature at    |
|                                                           | The lines start at their input lengths: the first step   |                      | the first step (it       |
|                                                           | changes them, at once; see capacity_check_start. A       |                      | starts at its input      |
|                                                           | restart must give the same value or none                 |                      | length)                  |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.thermal.strength_loss**                      | the strength the conductors' aluminium loses by          | none, morgan or      | none                     |
|                                                           | annealing: none keeps every span's                       | harvey; not none     |                          |
|                                                           | rated_breaking_strength; morgan (Morgan 1979,            | needs thermal_model  |                          |
|                                                           | untensioned wires, bounded by the fully annealed         | = ieee738 and a line |                          |
|                                                           | strength) or harvey (Harvey 1972; IEEE Std 1283-2013     | with a rated_breakin |                          |
|                                                           | Annex C; tested at 100 to 175 C) lowers each span's      | g_strength           |                          |
|                                                           | capacity to the rated strength times the fraction its    |                      |                          |
|                                                           | weakest node has left (conductor_strength.dat; theory:   |                      |                          |
|                                                           | Strength lost to heating). A restart must keep the model |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.thermal.towers**                             | the towers under the fire. Every member of every steel   | Boolean; needs       | false                    |
|                                                           | tower that bends as a frame follows EN 1993-1-2's heat   | thermal_model =      |                          |
|                                                           | balance of unprotected steel, and the frame is rebuilt   | ieee738, a frame     |                          |
|                                                           | as the steel softens (tower_temperature.dat; theory:     | tower, no            |                          |
|                                                           | Tower steel temperature under a fire). Every member of   | steel_temperature    |                          |
|                                                           | every wood pole and wood H-frame chars at its type's     | other than 20, and   |                          |
|                                                           | char_rate while its irradiance is at least               | char_onset_flux on   |                          |
|                                                           | char_onset_flux, and the frame is rebuilt on the         | every wood pole's    |                          |
|                                                           | sections left (wood_char.dat; theory: Wood poles, Wood   | type                 |                          |
|                                                           | H-frames). A concrete pole's shaft members heat through  |                      |                          |
|                                                           | their walls and can spall, and its steel cross-arm is    |                      |                          |
|                                                           | heated as steel (concrete_heat.dat; theory: Concrete     |                      |                          |
|                                                           | poles)                                                   |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.thermal.tower_emissivity**                   | the steel's emissivity, also its absorptivity of the     | Real in (0, 1]       | 0.7                      |
|                                                           | fire's radiation                                         |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.thermal.tower_convection**                   | the convection coefficient between the members and the   | Real in [0, 200]     | 25                       |
|                                                           | air (W/(m^2 K)); a concrete pole's too                   |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.thermal.tower_reduction_tolerance**          | rebuild a tower's frame when any member's k_y or k_E (EN | Real in (0, 0.2]     | 0.01                     |
|                                                           | 1993-1-2 Table 3.1) has moved by more than this fraction |                      |                          |
|                                                           | of the larger of its two values from the frame's; a wood |                      |                          |
|                                                           | pole's, when a member's bending stiffness has moved by   |                      |                          |
|                                                           | more than this fraction of the frame's. A concrete       |                      |                          |
|                                                           | pole's frame is rebuilt when a member spalls, whatever   |                      |                          |
|                                                           | this is                                                  |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.ground_contact**                             | the terrain holds the lines up: each line's MoorDyn      | true or false;       | false                    |
|                                                           | system takes the anchor level's terrain under it, raised | MoorDyn's internal   |                          |
|                                                           | by the conductor's radius, as its seafloor               | step must pass the   |                          |
|                                                           | (<line>.seafloor.txt), with critical contact damping;    | contact's stability  |                          |
|                                                           | each span's first touch of the ground and the most nodes | check                |                          |
|                                                           | on it go to ground_contact.csv                           |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.asce74_wind**                                | the 3-second gust at 10 m over open country of an ASCE   | Real >= 0            | 0: no check              |
|                                                           | 74 design check (m/s): every span's quasi-static wind    |                      |                          |
|                                                           | load, swing, blowout and tension under it are written to |                      |                          |
|                                                           | diagnostics_dir/asce74.csv at start-up (see the ASCE 74  |                      |                          |
|                                                           | design check of the conductor theory)                    |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.asce74_exposure**                            | ASCE 74's terrain exposure of that check: B (suburban or | B or C; needs        | C                        |
|                                                           | wooded) or C (open country)                              | asce74_wind          |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.asce74_wire_height**                         | the wire height of that check: effective, the mean of    | effective or         | effective                |
|                                                           | the span's attachment heights above the ground less a    | attachment; needs    |                          |
|                                                           | third of its still-air sag (vertical), or attachment,    | asce74_wind          |                          |
|                                                           | the mean alone                                           |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.asce74_inclined_spans**                      | the check's swing about an inclined chord against the    | Boolean; needs       | true                     |
|                                                           | weight's part normal to it, W cos(beta), and the upper   | asce74_wind          |                          |
|                                                           | end's tension (false: the level span's swing, sag and    |                      |                          |
|                                                           | tension under the whole weight W; the effective height's |                      |                          |
|                                                           | still-air sag is the inclined chord's either way)        |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.gust_type**                                  | none; factor: every span's gust factor and peak wind     | none, factor, event  | none                     |
|                                                           | load from the mean wind and the k-equation RANS's k      | or random; not with  |                          |
|                                                           | along it, written to diagnostics_dir/gusts.csv; event:   | prescribed_velocity; |                          |
|                                                           | also one travelling 1 - cos gust, random: also a random  | every span needs a   |                          |
|                                                           | gust per span and tower, added to the wind the lines and | horizontal extent;   |                          |
|                                                           | towers take and written to                               | event and random not |                          |
|                                                           | diagnostics_dir/gust_series.dat (see Gusts from the RANS | with drag_on_flow    |                          |
|                                                           | turbulence in the conductor theory). Every type but none |                      |                          |
|                                                           | needs erf.rans_type = kEqn on the anchor level and the   |                      |                          |
|                                                           | flow's wind                                              |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.gust_sigma_factor**                          | c in sigma_u = c sqrt(k)                                 | Real > 0; needs a    | 2.5 erf.Cmu0 (1.39)      |
|                                                           |                                                          | gust_type            |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.gust_peak_factor**                           | g in the gust factor 1 + 2 g I_n sqrt(B), the point gust | Real > 0; needs a    | 2.7 (ASCE 74)            |
|                                                           | U + g sigma_u and the event's amplitude g sigma_u        | gust_type            |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.gust_span_length_scale**                     | L_s in the spans' B = 1/(1 + 0.8 L/L_s), L the span's    | Real > 0; needs a    | 67.056 (220 ft)          |
|                                                           | chord, and the towers' B_t = 1/(1 + 0.375 h/L_s) (m);    | gust_type            |                          |
|                                                           | the default is ASCE 74's for asce74_exposure when it is  |                      |                          |
|                                                           | given, else exposure C's (51.816 for B)                  |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.gust_event_time**                            | when the event's front crosses gust_event_origin (s,     | Real; needs and is   | must be set              |
|                                                           | ERF's time since the run began, as stats_start)          | needed by gust_type  |                          |
|                                                           |                                                          | = event              |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.gust_event_speed**                           | how fast the event's front moves (m/s)                   | Real > 0; needs and  | must be set              |
|                                                           |                                                          | is needed by         |                          |
|                                                           |                                                          | gust_type = event    |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.gust_event_direction**                       | the way the front moves, degrees counterclockwise from   | Real; needs          | 0                        |
|                                                           | +x                                                       | gust_type = event    |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.gust_event_origin**                          | a point x y the front crosses at gust_event_time (m)     | 2 Reals; needs       | the domain's centre      |
|                                                           |                                                          | gust_type = event    |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.gust_event_duration**                        | how long the event lasts at a point (s); the default is  | Real > 0; needs      | 10.5                     |
|                                                           | the duration of IEC 61400-1's extreme operating gust,    | gust_type = event    |                          |
|                                                           | not its shape or amplitude                               |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.gust_seed**                                  | picks the random gusts' series                           | Integer >= 0; needs  | 1                        |
|                                                           |                                                          | gust_type = random   |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.gust_integral_length**                       | the random gusts' integral length L_u (m); their time    | Real > 0; needs      | 8.1 Lambda_1 of IEC      |
|                                                           | scale is L_u / U                                         | gust_type = random   | 61400-1 at each span's   |
|                                                           |                                                          |                      | and tower's height       |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.tower_types**                                | names of the tower types the lines' towers can be        | Strings (not the     | none                     |
|                                                           | (lattice towers, tubular steel poles with structure =    | name of a line or    |                          |
|                                                           | pole, prestressed concrete poles with structure =        | transformer)         |                          |
|                                                           | concrete_pole, wood poles with structure = wood_pole, or |                      |                          |
|                                                           | wood H-frames with structure = wood_h_frame), each with  |                      |                          |
|                                                           | its own block; needs conductors.lines                    |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.structure**                           | what the tower is. lattice: a four-legged lattice tower. | lattice, pole,       | lattice                  |
|                                                           | pole: a tubular steel pole on one foundation, which      | concrete_pole,       |                          |
|                                                           | bends as a frame ERF generates from base_width,          | wood_pole or         |                          |
|                                                           | top_width, pole_wall, pole_sides, arm_tube, arm_length,  | wood_h_frame         |                          |
|                                                           | peak and segments; its members are checked in bending by |                      |                          |
|                                                           | ASCE/SEI 48-19 (theory: Tubular steel poles).            |                      |                          |
|                                                           | concrete_pole: a hollow round prestressed concrete pole  |                      |                          |
|                                                           | with a round steel cross-arm on one foundation, whose    |                      |                          |
|                                                           | frame ERF generates from base_width, top_width,          |                      |                          |
|                                                           | concrete_wall, arm_tube, arm_length, peak, segments and  |                      |                          |
|                                                           | the concrete_* and strand_* keys; its members are        |                      |                          |
|                                                           | checked on their ultimate moment, and a fire heats and   |                      |                          |
|                                                           | can spall them with conductors.thermal.towers (theory:   |                      |                          |
|                                                           | Concrete poles). wood_pole: a solid round wood pole with |                      |                          |
|                                                           | a rectangular timber cross-arm on one foundation, whose  |                      |                          |
|                                                           | frame ERF generates from base_width, top_width,          |                      |                          |
|                                                           | arm_timber, arm_length, peak, segments and the wood_*    |                      |                          |
|                                                           | keys; its members are checked on their bending strength, |                      |                          |
|                                                           | and a fire chars them with conductors.thermal.towers     |                      |                          |
|                                                           | (theory: Wood poles). wood_h_frame: two such wood poles  |                      |                          |
|                                                           | pole_spacing apart under one timber cross-arm bolted     |                      |                          |
|                                                           | beside their tops, each on its own foundation, with an   |                      |                          |
|                                                           | optional X-brace between them (x_brace, brace_timber,    |                      |                          |
|                                                           | brace_capacity; theory: Wood H-frames); it takes the     |                      |                          |
|                                                           | wood pole's keys, and allowable_uplift and               |                      |                          |
|                                                           | allowable_compression for each pole's foundation. A pole |                      |                          |
|                                                           | of any kind takes none of solidity, arm_depth,           |                      |                          |
|                                                           | leg_spacing, allowable_uplift, allowable_compression,    |                      |                          |
|                                                           | frequency, weight, the foundation stiffnesses,           |                      |                          |
|                                                           | frame_file, member_file, frame_panels, leg_angle,        |                      |                          |
|                                                           | brace_angle, bracing, angle_principal_axes,              |                      |                          |
|                                                           | diagonal_wind_factor or arm_outside_shaft = false; a     |                      |                          |
|                                                           | concrete pole also none of pole_wall, pole_sides,        |                      |                          |
|                                                           | pole_bend_radius and steel_temperature; a wood pole or   |                      |                          |
|                                                           | H-frame also none of pole_wall, pole_sides,              |                      |                          |
|                                                           | pole_bend_radius, arm_tube, yield_strength or            |                      |                          |
|                                                           | steel_temperature                                        |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.base_width**                          | the tower body's width at the ground (m); a pole's       | Real > 0             | must be set              |
|                                                           | outside diameter there, across the flats of a polygon    |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.top_width**                           | its width at the cross-arm (m), the body tapering        | Real in (0,          | must be set              |
|                                                           | linearly between; a pole's outside diameter there, which | base_width]          |                          |
|                                                           | its peak keeps                                           |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.solidity**                            | the members' area over the outline of a face, of the     | Real in (0, 1); not  | must be set (lattice)    |
|                                                           | body and the cross-arm (-)                               | with structure =     |                          |
|                                                           |                                                          | pole                 |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.arm_length**                          | the cross-arm's length across the line, centred on the   | Real > 0; with       | must be set              |
|                                                           | body (m)                                                 | arm_outside_shaft >  |                          |
|                                                           |                                                          | the body's width at  |                          |
|                                                           |                                                          | the middle of the    |                          |
|                                                           |                                                          | arm's face (at least |                          |
|                                                           |                                                          | top_width); a pole's |                          |
|                                                           |                                                          | > top_width; an      |                          |
|                                                           |                                                          | H-frame's >          |                          |
|                                                           |                                                          | pole_spacing +       |                          |
|                                                           |                                                          | top_width            |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.arm_depth**                           | the depth of the cross-arm's face at the body (m); it    | Real >= 0 (0:        | top_width                |
|                                                           | tapers linearly to 0 at the tips                         | top_width); with     |                          |
|                                                           |                                                          | arm_outside_shaft    |                          |
|                                                           |                                                          | under twice the      |                          |
|                                                           |                                                          | cross-arm's height;  |                          |
|                                                           |                                                          | not with structure = |                          |
|                                                           |                                                          | pole                 |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.peak**                                | the body above the cross-arm, at the top width (m)       | Real >= 0            | 0                        |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.drag_coefficient**                    | the force coefficient on the members' area (-); 0: 4     | Real >= 0; > 0 is    | 0                        |
|                                                           | phi^2 - 5.9 phi + 4 from the solidity phi (square        | needed with          |                          |
|                                                           | lattice tower). On a pole's shaft, on its diameter; 0:   | pole_sides = 16      |                          |
|                                                           | the shape factor of pole_sides (round and 12 sides 1.0,  |                      |                          |
|                                                           | 8 sides 1.4; RUS Bulletin 1724E-204)                     |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.segments**                            | drag nodes along the body up to the cross-arm (count);   | Integer >= 1; a      | 10                       |
|                                                           | of a pole also the shaft's beam elements, each with the  | pole's in [1, 200]   |                          |
|                                                           | section at its mid-height. An H-frame's two poles are    | and at least         |                          |
|                                                           | cut also where the X-brace meets them                    | (base_width -        |                          |
|                                                           |                                                          | top_width) / (0.3    |                          |
|                                                           |                                                          | top_width)           |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.diagonal_wind_factor**                | the body's and the peak's drag times 1 + g sin^2(2       | Boolean              | true                     |
|                                                           | theta), theta the wind's angle from a face's normal and  |                      |                          |
|                                                           | g = min(0.75 solidity, 0.2): ASCE 7's factor along a     |                      |                          |
|                                                           | diagonal (false: none)                                   |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.arm_outside_shaft**                   | the cross-arm's drag nodes on its two parts outside the  | Boolean; true needs  | true                     |
|                                                           | body, from the body's half width at the middle of the    | arm_length > the     |                          |
|                                                           | face's depth at the body (arm_depth, or top_width when   | body's width there   |                          |
|                                                           | that is 0, below the cross-arm) to the tips, each at the | (> top_width)        |                          |
|                                                           | centroid of its piece of the tapering face (false, the   |                      |                          |
|                                                           | earlier layout: along its whole length at the cross-arm's|                      |                          |
|                                                           | height, the face's depth all along)                      |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.weight**                              | the tower's own weight on its foundation (N)             | Real >= 0            | 0                        |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.leg_spacing**                         | the spacing of the four legs' footings, a square (m)     | Real >= 0 (0:        | base_width               |
|                                                           |                                                          | base_width); not     |                          |
|                                                           |                                                          | with frame_file or   |                          |
|                                                           |                                                          | frame_panels         |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.allowable_uplift**                    | a footing's pull-out capacity (N); of an H-frame, each   | Real >= 0 (0: not    | 0                        |
|                                                           | pole's foundation: flagged in towers.dat above it, and   | checked); not given  |                          |
|                                                           | the capacity of each tower's footing uplift after every  | with structure =     |                          |
|                                                           | coupling step (capacities.csv, failures.dat; a capacity  | pole, concrete_pole  |                          |
|                                                           | for failure_stop and tower_failure)                      | or wood_pole         |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.allowable_compression**               | a footing's bearing capacity (N); of an H-frame, each    | Real >= 0 (0: not    | 0                        |
|                                                           | pole's foundation: flagged above it, and the capacity of | checked); not given  |                          |
|                                                           | each tower's footing compression after every coupling    | with structure =     |                          |
|                                                           | step (capacities.csv, failures.dat; a capacity for       | pole, concrete_pole  |                          |
|                                                           | failure_stop and tower_failure)                          | or wood_pole         |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.frequency**                           | the tower's first bending frequency on a rigid           | Real >= 0; > 0 needs | 0                        |
|                                                           | foundation (Hz): the tower sways in that mode under its  | weight > 0; not with |                          |
|                                                           | loads and MoorDyn moves its cross-arm as a coupled       | frame_file or        |                          |
|                                                           | point; 0 without a frame: the tower stands still and its | frame_panels         |                          |
|                                                           | attachments are fixed MoorDyn points                     |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.damping_ratio**                       | the structural damping ratio (-, fraction of critical):  | Real in [0, 1); > 0  | 0.02                     |
|                                                           | of the one mode with frequency; with frame_file,         | with frame_file,     |                          |
|                                                           | frame_panels or a structure other than lattice (a steel  | frame_panels or a    |                          |
|                                                           | pole, a concrete pole, a wood pole or a wood H-frame),   | structure other than |                          |
|                                                           | the frame's Rayleigh damping at its first natural        | lattice; needs one   |                          |
|                                                           | frequency and at ten times it. On a tower that stands    | of them or frequency |                          |
|                                                           | still it stops the run, or with frequency = 0 given is   |                      |                          |
|                                                           | ignored with a warning                                   |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.foundation_rotational_stiffness**     | the footing's resistance to tilting (N m/rad); on a      | Real >= 0 (0:        | 0                        |
|                                                           | tower that stands still as damping_ratio                 | rigid); > 0 needs    |                          |
|                                                           |                                                          | frequency            |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.foundation_lateral_stiffness**        | the footing's resistance to sliding (N/m); on a tower    | Real >= 0 (0:        | 0                        |
|                                                           | that stands still as damping_ratio                       | rigid); > 0 needs    |                          |
|                                                           |                                                          | frequency            |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.frame_file**                          | a SubDyn input file of the tower's frame in tower-local  | File name; not with  | none                     |
|                                                           | axes (origin at the base centre, x along the line, y     | frame_panels,        |                          |
|                                                           | along the cross-arm, z up; see the lattice tower frame   | frequency, weight or |                          |
|                                                           | model): the tower bends as that frame, which gives its   | the foundation       |                          |
|                                                           | stiffness, mass and footing loads; MoorDyn moves its     | stiffnesses          |                          |
|                                                           | cross-arm as a coupled point. Its four supports stand at |                      |                          |
|                                                           | z = 0, one per quadrant, its one interface joint is the  |                      |                          |
|                                                           | cross-arm's centre at the tower's cross-arm height       |                      |                          |
|                                                           | (within half the arm's face depth), every drag node and  |                      |                          |
|                                                           | line attachment of the tower lies within base_width of a |                      |                          |
|                                                           | frame node, and it has at most 6000 free degrees of      |                      |                          |
|                                                           | freedom                                                  |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.member_file**                         | the design data of every member of frame_file's frame    | File name; needs     | none: no checks          |
|                                                           | (role, yield strength, angle, net area, end conditions;  | frame_file           |                          |
|                                                           | see the lattice tower frame model): each member is       |                      |                          |
|                                                           | checked against its strength (ASCE 10-15) every step     |                      |                          |
|                                                           | and, as a capacity, after every coupling step            |                      |                          |
|                                                           | (capacities.csv, failures.dat; a capacity for            |                      |                          |
|                                                           | failure_stop and tower_failure)                          |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.frame_panels**                        | generate the tower's frame from this type's dimensions,  | Integer in [0, 200], | 0: none                  |
|                                                           | with this many panels of the shaft below the cross-arm:  | and a frame of at    |                          |
|                                                           | a lattice of equal-leg angles (see the lattice tower     | most 6000 free       |                          |
|                                                           | frame model), one per type and cross-arm height, written | degrees of freedom   |                          |
|                                                           | to diagnostics_dir/frame_<tower>.dat as a SubDyn file;   | (about 120 panels    |                          |
|                                                           | its members are checked                                  | with crossed         |                          |
|                                                           |                                                          | bracing); not with   |                          |
|                                                           |                                                          | frame_file,          |                          |
|                                                           |                                                          | frequency, weight or |                          |
|                                                           |                                                          | the foundation       |                          |
|                                                           |                                                          | stiffnesses          |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.leg_angle**                           | the leg width and thickness (m) of the equal-leg angle   | 2 Reals, 0 <         | must be set with         |
|                                                           | of the generated frame's legs and cross-arm chords       | thickness < width;   | frame_panels             |
|                                                           |                                                          | needs frame_panels   |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.brace_angle**                         | the same for every other member of the generated frame   | 2 Reals, 0 <         | must be set with         |
|                                                           |                                                          | thickness < width;   | frame_panels             |
|                                                           |                                                          | needs frame_panels   |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.bracing**                             | the generated frame's face bracing: crossed (two         | crossed or single;   | crossed                  |
|                                                           | diagonals per panel face, bolted where they cross) or    | needs frame_panels   |                          |
|                                                           | single (one diagonal, alternating from panel to panel)   |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.yield_strength**                      | the yield strength of the generated frame's or pole's    | Real >= 0 (0:        | 3.45e8                   |
|                                                           | steel, or of a concrete pole's cross-arm (Pa)            | 3.45e8); needs       |                          |
|                                                           |                                                          | frame_panels or      |                          |
|                                                           |                                                          | structure = pole or  |                          |
|                                                           |                                                          | concrete_pole        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.angle_principal_axes**                | turn each generated angle (MSpin) so that its axis of    | Boolean; only with   | true                     |
|                                                           | symmetry, its major principal axis, lies as on a tower:  | frame_panels         |                          |
|                                                           | a leg's or a cross-arm chord's towards its corner, a     |                      |                          |
|                                                           | face member's at 45 degrees to its face (false: every    |                      |                          |
|                                                           | MSpin 0)                                                 |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.steel_temperature**                   | the steel's temperature (C): it lowers the frame's       | Real in (-273.15,    | 20                       |
|                                                           | stiffness and its members' yield strength by EN 1993-1-2 | 1200); not 20 needs  |                          |
|                                                           | Table 3.1                                                | frame_file,          |                          |
|                                                           |                                                          | frame_panels or      |                          |
|                                                           |                                                          | structure = pole; a  |                          |
|                                                           |                                                          | restart cannot       |                          |
|                                                           |                                                          | change it; not with  |                          |
|                                                           |                                                          | thermal.towers       |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.pole_wall**                           | the wall thickness of a pole's shaft (m), the same from  | Real > 0, under a    | must be set (pole)       |
|                                                           | the ground to the top                                    | quarter of           |                          |
|                                                           |                                                          | top_width, and thick |                          |
|                                                           |                                                          | enough for ASCE/SEI  |                          |
|                                                           |                                                          | 48-19's equations at |                          |
|                                                           |                                                          | 20 C: (w/t)          |                          |
|                                                           |                                                          | sqrt(Fy/E) <= 2.06   |                          |
|                                                           |                                                          | (8 sides), 2.20 (12) |                          |
|                                                           |                                                          | or 2.42 (16), w the  |                          |
|                                                           |                                                          | flat width; D/t <=   |                          |
|                                                           |                                                          | 0.414 E/Fy for a     |                          |
|                                                           |                                                          | round shaft; needs   |                          |
|                                                           |                                                          | structure = pole     |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.pole_sides**                          | the shaft's cross-section: 0 a round tube, 8, 12 or 16 a | 0, 8, 12 or 16;      | 0                        |
|                                                           | regular polygon. It sets the section's properties        | needs structure =    |                          |
|                                                           | (ASCE/SEI 48-19 Appendix B), its permitted compressive   | pole                 |                          |
|                                                           | stress (eqs 5.2-6 to 5.2-16) and its wind shape factor   |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.pole_bend_radius**                    | the inside bend radius at a polygonal shaft's corners    | Real in [0, 4        | 0                        |
|                                                           | (m): the flat width is tan(pi/n) (D - 2 t - 2 BR), so 0  | pole_wall]; 0 for a  |                          |
|                                                           | (sharp corners) gives the widest flat and the lowest     | round shaft; needs   |                          |
|                                                           | permitted stress                                         | structure = pole     |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.arm_tube**                            | a steel or concrete pole's steel cross-arm: a round      | 2 Reals > 0:         | must be set (pole)       |
|                                                           | tube's outside diameter and wall thickness (m). It runs  | diameter <=          |                          |
|                                                           | arm_length from tip to tip through the shaft at the      | top_width, wall      |                          |
|                                                           | cross-arm's height and carries drag on its parts outside | under a quarter of   |                          |
|                                                           | the shaft (shape factor 1.0)                             | the diameter, D/t <= |                          |
|                                                           |                                                          | 0.414 E/Fy; needs    |                          |
|                                                           |                                                          | structure = pole or  |                          |
|                                                           |                                                          | concrete_pole        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.allowable_overturning**               | the overturning moment a pole's one foundation can hold  | Real >= 0 (0: not    | 0                        |
|                                                           | (N m); of an H-frame, the moment at the base of each     | checked); needs      |                          |
|                                                           | pole, the larger of the two being the demand: flagged in | structure = pole,    |                          |
|                                                           | towers.dat above it, and the capacity of the tower's     | concrete_pole,       |                          |
|                                                           | footing_overturning component after every coupling step  | wood_pole or         |                          |
|                                                           | (capacities.csv, failures.dat; a capacity for            | wood_h_frame         |                          |
|                                                           | failure_stop and tower_failure)                          |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.wood_strength**                       | a wood pole's or H-frame's bending strength, the modulus | Real > 0; needs      | must be set (wood pole,  |
|                                                           | of rupture of its species (Pa); a member's utilisation   | structure =          | H-frame)                 |
|                                                           | is its largest bending and axial stress over it (RUS     | wood_pole or         |                          |
|                                                           | Bulletin 1724E-200 Table 13-1: 5.52e7 Pa, 8000 psi, for  | wood_h_frame         |                          |
|                                                           | Douglas fir and southern yellow pine)                    |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.wood_modulus**                        | the wood's modulus of elasticity along the grain (Pa;    | Real > 0; needs      | must be set (wood pole,  |
|                                                           | the same table: 1.32e10 Pa, 1920 ksi, for Douglas fir)   | structure =          | H-frame)                 |
|                                                           |                                                          | wood_pole or         |                          |
|                                                           |                                                          | wood_h_frame         |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.wood_shear_modulus**                  | the wood's shear modulus (Pa), in the members' torsion;  | Real >= 0; needs     | 0 (wood_modulus / 16)    |
|                                                           | 0: wood_modulus / 16, an assumed ratio for softwood      | structure =          |                          |
|                                                           |                                                          | wood_pole or         |                          |
|                                                           |                                                          | wood_h_frame         |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.wood_density**                        | the wood's density with its treatment (kg/m^3), for the  | Real > 0; needs      | must be set (wood pole,  |
|                                                           | pole's weight and inertia (the bulletin's pole weights   | structure =          | H-frame)                 |
|                                                           | use 800 kg/m^3, 50 lb/ft^3, for Douglas fir)             | wood_pole or         |                          |
|                                                           |                                                          | wood_h_frame         |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.arm_timber**                          | a wood pole's cross-arm: a solid rectangular timber's    | 2 Reals > 0; needs   | must be set (wood pole,  |
|                                                           | horizontal width, along the line, and its vertical depth | structure =          | H-frame)                 |
|                                                           | (m). It runs arm_length from tip to tip through the      | wood_pole or         |                          |
|                                                           | shaft at the cross-arm's height and carries drag on its  | wood_h_frame         |                          |
|                                                           | depth outside the shaft; an H-frame's runs beside its    |                      |                          |
|                                                           | two poles, bolted to each, and carries drag on its whole |                      |                          |
|                                                           | length, with the flat-surface coefficient 1.5625 (0.004  |                      |                          |
|                                                           | / 0.00256, RUS Bulletin 1724E-200)                       |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.arm_strength**                        | the cross-arm's bending strength (Pa), and that of an    | Real >= 0; needs     | 0 (wood_strength)        |
|                                                           | H-frame's X-brace; 0: wood_strength                      | structure =          |                          |
|                                                           |                                                          | wood_pole or         |                          |
|                                                           |                                                          | wood_h_frame         |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.pole_spacing**                        | an H-frame's two poles, axis to axis (m). The poles      | Real > base_width;   | must be set (H-frame)    |
|                                                           | stand at half of it on either side of the tower's        | needs structure =    |                          |
|                                                           | position, across the line (RUS Bulletin 1724E-200 Table  | wood_h_frame         |                          |
|                                                           | 13-3: 3.81 m, 12.5 ft, for 115 kV structures)            |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.x_brace**                             | the heights above the base of the X-brace's foot and     | none, or 2 Reals:    | none                     |
|                                                           | head on the poles (m). Two timbers cross between the     | foot > 0, head at    |                          |
|                                                           | poles, each from one pole's foot joint to the other's    | least 0.05 above the |                          |
|                                                           | head joint, fixed to each other where they cross. None:  | foot and below the   |                          |
|                                                           | the poles are tied by the cross-arm alone                | cross-arm, each on   |                          |
|                                                           |                                                          | the end of a shaft   |                          |
|                                                           |                                                          | segment or at least  |                          |
|                                                           |                                                          | 0.05 m from it;      |                          |
|                                                           |                                                          | needs structure =    |                          |
|                                                           |                                                          | wood_h_frame         |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.brace_timber**                        | an X-brace timber's width along the line and its depth   | 2 Reals > 0; needs   | must be set with x_brace |
|                                                           | in the poles' plane (m). A brace is checked on its       | x_brace              |                          |
|                                                           | bending and axial stress against arm_strength, and in    |                      |                          |
|                                                           | compression as a column on its lesser radius of gyration |                      |                          |
|                                                           | over half the diagonal between the poles' faces (the     |                      |                          |
|                                                           | bulletin's Eq. 13-17; Table 13-3: 0.0857 by 0.1111 m,    |                      |                          |
|                                                           | 3-3/8 by 4-3/8 in, for 115 kV)                           |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.brace_capacity**                      | the tension or compression a brace's hardware holds (N), | Real in [0, 1e7];    | 88964                    |
|                                                           | an upper bound on a brace's axial capacity; 0: not       | needs x_brace        |                          |
|                                                           | checked. The default is the 20,000 lb the bulletin       |                      |                          |
|                                                           | recommends as a crossbrace's ultimate load               |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.char_rate**                           | the one-dimensional char rate of a wood pole's members   | Real in (0, 3];      | 0.65                     |
|                                                           | (mm/min) while the fire's irradiance on a member is at   | needs structure =    |                          |
|                                                           | least char_onset_flux. The default is the rate of        | wood_pole or         |                          |
|                                                           | softwood under the standard fire (EN 1995-1-2); measured | wood_h_frame         |                          |
|                                                           | rates run from 0 to 2.3 mm/min with the heat flux and    |                      |                          |
|                                                           | the gas speed (theory: Wood poles). Used with            |                      |                          |
|                                                           | conductors.thermal.towers                                |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.char_onset_flux**                     | the fire irradiance on a member from which it chars      | 0 (not given), or    | 0: must be set with      |
|                                                           | (W/m^2); below it the char depth stays. Must be given    | Real in [1000,       | thermal.towers           |
|                                                           | with conductors.thermal.towers = true; without it the    | 200000]; needs       |                          |
|                                                           | key is not used                                          | structure =          |                          |
|                                                           |                                                          | wood_pole or         |                          |
|                                                           |                                                          | wood_h_frame         |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.zero_strength_layer**                 | the depth of heated wood under the char that is counted  | Real in [0, 0.05];   | 0.007                    |
|                                                           | without strength (m), added to the char depth in the     | needs structure =    |                          |
|                                                           | members' checks and in the frame's sections. The         | wood_pole or         |                          |
|                                                           | defaults, 0.007 m built up over zero_strength_time =     | wood_h_frame         |                          |
|                                                           | 1200 s, are the rule of EN 1995-1-2 (2004); 0.010 with   |                      |                          |
|                                                           | zero_strength_time = 0 is the constant layer of its      |                      |                          |
|                                                           | revision for members in bending                          |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.zero_strength_time**                  | the exposure over which the zero-strength layer grows    | Real in [0, 7200];   | 1200                     |
|                                                           | linearly to its depth (s); 0: the whole layer as soon as | needs structure =    |                          |
|                                                           | a member has charred, a step in the frame's stiffness    | wood_pole or         |                          |
|                                                           |                                                          | wood_h_frame         |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.concrete_strength**                   | a concrete pole's 28-day compressive strength f'c (Pa;   | Real in [2e7,        | must be set              |
|                                                           | spun poles have 5.5e7 or more, 8000 psi)                 | 1.5e8]; needs        |                          |
|                                                           |                                                          | structure =          |                          |
|                                                           |                                                          | concrete_pole        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.concrete_modulus**                    | the concrete's modulus of elasticity (Pa), for the       | Real in [1e10,       | must be set              |
|                                                           | frame's stiffness and the strands' strain                | 1e11]; needs         |                          |
|                                                           |                                                          | structure =          |                          |
|                                                           |                                                          | concrete_pole        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.concrete_density**                    | the density of the concrete with its reinforcement       | Real in [1500,       | 2400                     |
|                                                           | (kg/m^3)                                                 | 3500]; needs         |                          |
|                                                           |                                                          | structure =          |                          |
|                                                           |                                                          | concrete_pole        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.concrete_wall**                       | the wall thickness of the hollow shaft at the ground and | 1 or 2 Reals > 0,    | must be set              |
|                                                           | at the cross-arm (m), linear between them; one value is  | each under half the  |                          |
|                                                           | both                                                     | diameter there;      |                          |
|                                                           |                                                          | needs structure =    |                          |
|                                                           |                                                          | concrete_pole        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.strand_count**                        | the prestressing strands, equally spaced around the wall | Integer in [4, 200]; | must be set              |
|                                                           | and all of the same length                               | needs structure =    |                          |
|                                                           |                                                          | concrete_pole        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.strand_area**                         | one strand's steel area (m^2; 9.87e-5 for a half-inch    | Real in [1e-6,       | must be set              |
|                                                           | strand)                                                  | 1e-3]; needs         |                          |
|                                                           |                                                          | structure =          |                          |
|                                                           |                                                          | concrete_pole        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.strand_strength**                     | the strands' breaking stress f_pu (Pa; 1.862e9 for 270   | Real in [1e9,        | must be set              |
|                                                           | ksi strand)                                              | 2.5e9]; needs        |                          |
|                                                           |                                                          | structure =          |                          |
|                                                           |                                                          | concrete_pole        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.strand_prestress**                    | the strands' effective stress after all losses (Pa)      | Real > 0, at most    | must be set              |
|                                                           |                                                          | 0.8 strand_strength; |                          |
|                                                           |                                                          | needs structure =    |                          |
|                                                           |                                                          | concrete_pole        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.strand_depth**                        | from the shaft's outer face to the strands' centres (m): | Real > 0, under the  | must be set              |
|                                                           | the concrete cover plus half a strand                    | thinnest wall; needs |                          |
|                                                           |                                                          | structure =          |                          |
|                                                           |                                                          | concrete_pole        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.concrete_emissivity**                 | the emissivity of the concrete's surface, also its       | Real in (0, 1];      | 0.8                      |
|                                                           | absorptivity of the fire's radiation (NIST TN 1681:      | needs structure =    |                          |
|                                                           | 0.8). Used with conductors.thermal.towers                | concrete_pole        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.concrete_cells**                      | the rings each shaft member's wall is split into for its | Integer in [10,      | 40                       |
|                                                           | temperatures. Used with conductors.thermal.towers; a     | 200]; needs          |                          |
|                                                           | restart must keep it                                     | structure =          |                          |
|                                                           |                                                          | concrete_pole        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.spall_depth**                         | the depth of concrete that falls off a member, all       | Real in [0, 0.8      | 0                        |
|                                                           | around and once, when its outer face first reaches       | times the thinnest   |                          |
|                                                           | spall_temperature (m); 0: nothing spalls. No source      | wall]; needs         |                          |
|                                                           | gives it for a pole under a wildfire: vary it. Used with | structure =          |                          |
|                                                           | conductors.thermal.towers; a restart must keep it        | concrete_pole        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.spall_temperature**                   | the temperature of the outer face at which spall_depth   | Real in [100, 1000]; | must be set with         |
|                                                           | falls off (C). The 220 to 280 C that NIST TN 1681        | needed with          | spall_depth              |
|                                                           | reports are at the depth that spalls; the face gets      | spall_depth > 0 and  |                          |
|                                                           | there much sooner                                        | refused without it   |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<type>.epsilon**                             | width of the Gaussian that spreads the drag of this      | Real > 0             | conductors.epsilon       |
|                                                           | type's towers' drag nodes, in cells (dx); given without  |                      |                          |
|                                                           | drag_on_flow it stops the run, and with drag_on_flow =   |                      |                          |
|                                                           | false given it is ignored with a warning                 |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.transformers**                               | names of the transformers the lines end on: every line   | Strings, each the    | none                     |
|                                                           | end whose x, y lies on a transformer's footprint is      | name of no line or   |                          |
|                                                           | dead-ended on it; needs conductors.lines                 | tower type; at least |                          |
|                                                           |                                                          | one line end on each |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<transformer>.position**                     | the centre of the transformer's footprint (m); the box   | 2 Reals inside the   | must be set              |
|                                                           | stands on the terrain under it                           | domain               |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<transformer>.size**                         | the box's length along x, width along y and height (m);  | 3 Reals > 0          | must be set              |
|                                                           | the line ends on it must be above its top                |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<transformer>.allowable_force**              | the horizontal pull of the lines the transformer may     | Real >= 0 (0: not    | 0                        |
|                                                           | take (N); flagged in transformers.dat above it           | checked)             |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **conductors.<transformer>.allowable_moment**             | the overturning moment about the centre of its base it   | Real >= 0 (0: not    | 0                        |
|                                                           | may take (N m); flagged above it                         | checked)             |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+

.. _sec:LineRatingInputs:

Line ratings along a route
==========================

``erf.structures.model = line_ratings`` writes the current that each span of any
number of lines may carry in the run's weather and beside its fire, without
modelling the lines' motion (theory: :ref:`sec:LineRatings`). It puts nothing into
the flow and needs no MoorDyn: build with ``-DERF_ENABLE_LINE_RATINGS=ON`` (CMake
only), or with ``-DERF_ENABLE_STRUCTURES=ON``, which includes it. A run has one
structure model, so a run with ``conductors`` takes its ratings from that model
(``conductors.<line>.max_operating_temperature``).

``<wire>`` below is a wire's name in the route file; every wire a span uses needs its keys.

+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| Parameter                                                 | Definition                                               | Acceptable Values    | Default                  |
+===========================================================+==========================================================+======================+==========================+
| **line_ratings.route_file**                               | the file that lists the lines' supports (see below)      | String               | must be set              |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.span_shape**                               | sag: a parabola between the supports, from the wire's    | sag, fixed_height    | sag                      |
|                                                           | weight and tension; fixed_height: height_above_ground    |                      |                          |
|                                                           | everywhere                                               |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.height_above_ground**                      | height of every point above the ground (m); the route    | Real in [0.1, 1000]; | none: needed with        |
|                                                           | file's heights are then not used                         | needs span_shape =   | fixed_height             |
|                                                           |                                                          | fixed_height         |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.point_spacing**                            | longest distance between the points of a span (m), over  | Real in [0.1, 10000] | 25                       |
|                                                           | the ground; a span has at least 3 points, its ends       |                      |                          |
|                                                           | included                                                 |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.output_int**                               | steps of the anchor level between ratings; the first     | Integer >= 1         | 1                        |
|                                                           | step is always rated                                     |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.anchor_level**                             | the level whose flow is sampled; its grids must cover    | -1 (amr.max_level)   | -1                       |
|                                                           | the whole route                                          | or 0 to              |                          |
|                                                           |                                                          | amr.max_level        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.diagnostics_dir**                          | directory of line_rating.dat and line_limit.dat          | String               | line_ratings             |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.solar_flux**                               | the sun's flux normal to the conductor (W/m^2), with     | Real in [0, 1500]    | 0                        |
|                                                           | solar_model = constant. It cannot be set with            |                      |                          |
|                                                           | solar_model = clear_sky or erf_radiation                 |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.solar_model**                              | constant, clear_sky or erf_radiation, as                 | constant, clear_sky  | constant                 |
|                                                           | **conductors.thermal.solar_model**, with the elevation   | or erf_radiation     |                          |
|                                                           | below in [-500, 4000] m; with clear_sky and              |                      |                          |
|                                                           | erf_radiation line_rating.dat ends with the column       |                      |                          |
|                                                           | E_sun_W_m2. A restart keeps the model and                |                      |                          |
|                                                           | **start_datetime**: with another the run stops           |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.solar_atmosphere**                         | clear or industrial, as                                  | clear or industrial  | clear                    |
|                                                           | **conductors.thermal.solar_atmosphere**; only with       |                      |                          |
|                                                           | solar_model = clear_sky or erf_radiation                 |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.elevation**                                | the lines' elevation above sea level (m), for the air's  | Real in [-500,       | 0                        |
|                                                           | density in the forced convection and, with solar_model = | 9000]; in [-500,     |                          |
|                                                           | clear_sky or erf_radiation, the sun's flux               | 4000] with           |                          |
|                                                           |                                                          | solar_model =        |                          |
|                                                           |                                                          | clear_sky or         |                          |
|                                                           |                                                          | erf_radiation        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.radiative_fraction**                       | the fraction of the fire's heat release that it radiates | Real in (0, 1]       | none: needed when the    |
|                                                           |                                                          |                      | run has a fire           |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.cutoff_radius**                            | burning cells farther than this from a point do not      | Real in [0, 1e6]; >  | 0: must be set when the  |
|                                                           | radiate to it (m)                                        | 0 when the run has a | run has a fire           |
|                                                           |                                                          | fire                 |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.source_height**                            | height of the fire's point sources above the ground (m)  | Real in [0, 1000]    | 0                        |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.<wire>.diameter**                          | the conductor's diameter (m)                             | Real in [0.001, 1]   | must be set              |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.<wire>.max_operating_temperature**         | the conductor temperature the spans are rated for (C)    | Real in [0, 300]     | must be set              |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.<wire>.absorptivity**                      | absorptivity of the sun's and the fire's radiation       | Real in [0, 1]       | must be set              |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.<wire>.emissivity**                        | emissivity                                               | Real in [0, 1]       | must be set              |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.<wire>.resistance**                        | AC resistance at the two resistance_temperatures         | 2 Reals in [1e-9,    | must be set              |
|                                                           | (ohm/m), linear through them                             | 1], positive at the  |                          |
|                                                           |                                                          | rated temperature    |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.<wire>.resistance_temperatures**           | the temperatures of the two resistances (C)              | 2 increasing Reals   | must be set              |
|                                                           |                                                          | in [-50, 500]        |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.<wire>.cover_thickness**                   | the thickness of the wire's polymer cover (m), as        | Real >= 1e-5, below  | none: a bare wire        |
|                                                           | conductors.<line>.cover_thickness: diameter is then over | half the diameter    |                          |
|                                                           | the cover and the rating holds the metal at              |                      |                          |
|                                                           | max_operating_temperature. cover_heat_capacity,          |                      |                          |
|                                                           | cover_damage_temperature and cover_cells are not used: a |                      |                          |
|                                                           | rating is a steady state                                 |                      |                          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.<wire>.cover_conductivity**                | the cover's thermal conductivity (W/(m K))               | Real in [0.01, 10]   | must be set with         |
|                                                           |                                                          |                      | cover_thickness          |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.<wire>.mass_per_length**                   | mass per unit length (kg/m), for the sag                 | Real in [0.001, 100] | must be set with         |
|                                                           |                                                          |                      | span_shape = sag         |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+
| **line_ratings.<wire>.horizontal_tension**                | the horizontal part of the tension (N), for the sag      | Real in [1, 1e6]     | must be set with         |
|                                                           |                                                          |                      | span_shape = sag         |
+-----------------------------------------------------------+----------------------------------------------------------+----------------------+--------------------------+

The route file has one row per support: the line, the wire, x and y in the domain's
coordinates (m), and the height of the conductor above the ground there (m),
separated by blanks or commas. ``#`` starts a comment::

   # line     wire      x      y     height
   north      drake     1200   3400  32.0
   north      drake     1510   3425  30.5
   north      cardinal  1820   3450  32.0
   north      -         2140   3500  31.0
   feeder,drake,900,100,14
   feeder,drake,980,160,14

* A line's rows stand together, in order along the line. Support k and the next hold span k (from 0).
* The wire of a row is that of the span that starts there. The last row of a line starts none: give ``-`` or repeat
  the wire before it.
* Names are letters, digits, ``_`` and ``-``.
* A row that does not fit stops the run, which names the file and the row.
* A span whose sag reaches the ground, or that leaves the domain, stops the run at start-up. Periodic sides are not
  checked: a line may cross them.

``Structures/Tools/wire_types`` writes a wire's keys for 29 common conductors (``--ratings``).
``Structures/Exec/inputs_line_ratings_master_reference`` lists every key in the form of an inputs file.
