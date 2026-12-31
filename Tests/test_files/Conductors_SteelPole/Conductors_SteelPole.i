# A tubular steel pole in a steady wind, heated by a fire beside it (conductors.<type>.structure = pole,
# with conductors.thermal.towers = true). One line of two 150 m spans hangs from a 12-sided pole at
# (750, 500) between two fixed ends over flat ground; a prescribed 25 m/s wind, 53 degrees from the line,
# loads the pole and the line. The pole's shaft tapers from 0.9 m at the ground to 0.4 m
# at its cross-arm 30 m up, with a 10 mm wall, a 2 m peak and a 6 m round cross-arm; ERF generates its
# frame (10 shaft segments, each with the section at its mid-height) on one fixed foundation.
# FLARE's fire engine releases a prescribed 1.6e6 W/m^2 over a 20 m disc beside the pole from t = 0; nothing
# else burns and the coupling is passive, so each member's steel temperature follows its EN 1993-1-2 heat
# balance alone, and the frame is rebuilt as the steel softens.
#
# check_tower_heating.py (Conductors_TowerFireHeating) recomputes every member's temperature from the tube
# sections the run wrote; check_steel_pole.py recomputes the foundation's loads, the members' sections,
# their ASCE/SEI 48-19 permitted stresses at their temperatures and the base segment's utilisation
# (README.md).

max_step = 150
stop_time = 300.0
erf.fixed_dt = 2.0
erf.fixed_dt_cfl_limit = false   # keep erf.fixed_dt: the checks and golds assume it (erf-model/ERF#5301)

geometry.prob_lo     = 0.    0.    0.
geometry.prob_hi     = 1500. 1000. 300.
amr.n_cell           = 30    20    12
amr.max_grid_size    = 10       # box lengths divide by the fire grid ratio
amr.max_grid_size_z  = 64       # the fire module forbids a decomposition in z
amr.blocking_factor  = 2
geometry.is_periodic = 1 1 0
zlo.type = "surface_layer"      # the fire module needs the surface layer at the ground
zhi.type = "SlipWall"
erf.most.z0 = 0.1
erf.most.surf_temp = 300.0

amr.max_level = 0

erf.molec_diff_type = "ConstantAlpha"   # the surface layer needs a diffusive closure; all zero
erf.dynamic_viscosity = 0.0
erf.alpha_T = 0.0
erf.alpha_C = 0.0
erf.les_type = "None"

erf.init_type = "input_sounding"
erf.input_sounding_file = "input_sounding"   # still air, theta 300 K; surface pressure in hPa
erf.prob_name = "ABL"
erf.use_gravity = true

erf.sum_interval = -1
erf.check_int    = -1
erf.plot_int_1   = -1
erf.v = 0
amr.v = 0

# the fire: a prescribed heat disc beside the pole and nothing burning
erf.fire.enable = true
erf.fire.grid_ratio = 5                 # 10 m fire cells on level 0
erf.fire.anchor_level = 0
erf.fire.propagation_method = "levelset"
erf.fire.ros_model = "rothermel"
erf.fire.fuel_model_id = 1
erf.fire.moisture_1hr = 0.08
erf.fire.moisture_10hr = 0.08
erf.fire.moisture_100hr = 0.10
erf.fire.moisture_dynamic = false
erf.fire.use_waf = false
erf.fire.use_terrain_wind = false
erf.fire.ignition_r = 0.0               # nothing burns: all the heat is the prescribed disc
erf.fire.coupling_type = "passive"      # the air keeps its temperature
erf.fire.prescribed_heat.flux = 1.6e6
erf.fire.prescribed_heat.center = 755.0 510.0
erf.fire.prescribed_heat.radius = 20.0
erf.fire.write_fire_stats_csv = false
erf.fire.plot_int = -1

# the line and its pole
erf.structures.model           = conductors
conductors.lines               = S1
conductors.tower_types         = pole
conductors.S1.end_a            = 600. 500. 30.
conductors.S1.towers           = 750. 500. 30.
conductors.S1.end_b            = 900. 500. 30.
conductors.S1.stringing_tension = 20000
conductors.S1.diameter         = 0.0281
conductors.S1.mass_per_length  = 1.628
conductors.S1.axial_stiffness  = 3.0e7
conductors.S1.tower_type       = pole
conductors.S1.insulator_length = 2.5
conductors.S1.insulator_mass   = 60.
conductors.S1.segments         = 10
conductors.S1.output_root      = S1
conductors.diagnostics_dir     = conductors
conductors.air_density         = 1.17
conductors.drag_on_flow        = false

conductors.pole.structure      = pole
conductors.pole.base_width     = 0.9      # m: the shaft's outside diameter across the flats at the ground
conductors.pole.top_width      = 0.4      # m: and at the cross-arm
conductors.pole.pole_wall      = 0.010    # m
conductors.pole.pole_sides     = 12
conductors.pole.pole_bend_radius = 0.02   # m: the inside bend radius at the corners
conductors.pole.arm_length     = 6
conductors.pole.arm_tube       = 0.25 0.008   # m: the round cross-arm's outside diameter and wall
conductors.pole.peak           = 2
conductors.pole.segments       = 10
conductors.pole.yield_strength = 4.48e8   # Pa: 65 ksi
conductors.pole.damping_ratio  = 0.3      # the wind starts at once: the pole settles within the run
conductors.pole.allowable_overturning = 1.2e5   # N m: under the wind's moment, so the foundation is over its allowable

# the wind on the pole and the line: a steady 25 m/s, 53 degrees from the line, in place of the sampled flow
conductors.prescribed_velocity = 15. 20. 0.

# the conductors' temperature (needed for the towers'), as Conductors_FireHeating
conductors.thermal_model              = ieee738
conductors.thermal.radiative_fraction = 0.3
conductors.thermal.cutoff_radius      = 300.0
conductors.thermal.source_height      = 2.0
conductors.S1.absorptivity            = 0.5
conductors.S1.emissivity              = 0.5
conductors.S1.heat_capacity           = 1310.0
conductors.S1.thermal_expansion       = 1.93e-5
conductors.S1.current                 = 600.0
conductors.S1.resistance              = 7.283e-5 8.688e-5
conductors.S1.resistance_temperatures = 25.0 75.0

# the tower's steel temperature
conductors.thermal.towers                    = true
# not the defaults (0.7, 25, 0.01), so that the check shows each key is read
conductors.thermal.tower_emissivity          = 0.6
conductors.thermal.tower_convection          = 20.0    # W/(m^2 K)
conductors.thermal.tower_reduction_tolerance = 0.02
