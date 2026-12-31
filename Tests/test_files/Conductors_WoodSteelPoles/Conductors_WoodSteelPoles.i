# Conductors_WoodSteelPoles: the deck of Conductors_WoodPole (described below) with a second line on a tubular
# steel pole, so that one fire chars a wood pole and heats a steel one in the same run. See README.md.
#
# A wood pole in a steady wind, charred by a fire beside it (conductors.<type>.structure = wood_pole, with
# conductors.thermal.towers = true). One line of two 100 m spans hangs from a wood pole at (750, 500)
# between two fixed ends over flat ground; a prescribed 25 m/s wind, 53 degrees from the line, loads the
# pole and the line. The pole is the Douglas fir, 55 ft, class 1 pole of RUS Bulletin 1724E-200 Appendix F:
# 14.61 in at the groundline, 8.59 in at its cross-arm 47.5 ft up, with a 0.5 m peak and a 3 m timber
# cross-arm; ERF generates its frame (10 shaft segments, each with the section at its mid-height) on one
# fixed foundation. FLARE's fire engine releases a prescribed 1.6e5 W/m^2 over a 20 m disc beside the pole
# from t = 0; nothing else burns and the coupling is passive. Every member whose fire irradiance is at
# least char_onset_flux chars at char_rate; the members' strength checks take the section left, and the
# frame is rebuilt on the reduced sections.
#
# check_wood_pole.py recomputes every member's irradiance and char depth, the sections left, the
# foundation's loads and the governing utilisation, cold and charred, from the deck's numbers (README.md).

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
erf.fire.prescribed_heat.flux = 1.6e5
erf.fire.prescribed_heat.center = 755.0 510.0
erf.fire.prescribed_heat.radius = 20.0
erf.fire.write_fire_stats_csv = false
erf.fire.plot_int = -1

# the line and its pole
erf.structures.model           = conductors
conductors.lines               = S1 S2
conductors.tower_types         = wood pole
conductors.S1.end_a            = 650. 500. 14.478
conductors.S1.towers           = 750. 500. 14.478
conductors.S1.end_b            = 850. 500. 14.478
conductors.S1.stringing_tension = 20000
conductors.S1.diameter         = 0.0281
conductors.S1.mass_per_length  = 1.628
conductors.S1.axial_stiffness  = 3.0e7
conductors.S1.tower_type       = wood
conductors.S1.insulator_length = 1.5
conductors.S1.insulator_mass   = 30.
conductors.S1.segments         = 10
conductors.S1.output_root      = S1
conductors.diagnostics_dir     = conductors
conductors.air_density         = 1.17
conductors.drag_on_flow        = false

# RUS Bulletin 1724E-200: Douglas fir (Table 13-1: 1920 ksi, modulus of rupture 8000 psi; 50 lb/ft^3), a 55 ft
# class 1 pole (Appendix F), 47.5 ft above the ground
conductors.wood.structure      = wood_pole
conductors.wood.base_width     = 0.371094   # m: 14.61 in, the shaft's diameter at the groundline
conductors.wood.top_width      = 0.218186   # m: 8.59 in, at the cross-arm
conductors.wood.arm_length     = 3
conductors.wood.arm_timber     = 0.092 0.238   # m: the cross-arm's horizontal width and vertical depth
conductors.wood.peak           = 0.5
conductors.wood.segments       = 10
conductors.wood.wood_strength  = 5.5158e7   # Pa: 8000 psi
conductors.wood.arm_strength   = 5.1021e7   # Pa: 7400 psi, a Douglas fir crossarm (Table 13-2)
conductors.wood.wood_modulus   = 1.3238e10  # Pa: 1920 ksi
conductors.wood.wood_density   = 800.9      # kg/m^3: 50 lb/ft^3
conductors.wood.damping_ratio  = 0.3        # the wind starts at once: the pole settles within the run
conductors.wood.allowable_overturning = 2.0e5   # N m: over the wind's moment
# the charring: the rate and the build-up time are not the defaults (0.65 mm/min, 0.007 m over 1200 s), so that the
# check shows they are read; Conductors_WoodHFrame gives a layer that is not the default
conductors.wood.char_rate           = 1.5      # mm/min
conductors.wood.char_onset_flux     = 23000.0  # W/m^2: the five lowest segments char, the others do not
conductors.wood.zero_strength_layer = 0.007    # m
conductors.wood.zero_strength_time  = 600.0    # s: still building up at the run's end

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

# the wood pole's charring
conductors.thermal.towers                    = true
conductors.thermal.tower_reduction_tolerance = 0.02

# --- the second line, 40 m further from the fire, on a tubular steel pole (as Conductors_SteelPole) ---
# With conductors.thermal.towers = true the fire heats this pole's steel while it chars the wood pole.
conductors.S2.end_a            = 650. 540. 20.
conductors.S2.towers           = 750. 540. 20.
conductors.S2.end_b            = 850. 540. 20.
conductors.S2.stringing_tension = 20000
conductors.S2.diameter         = 0.0281
conductors.S2.mass_per_length  = 1.628
conductors.S2.axial_stiffness  = 3.0e7
conductors.S2.tower_type       = pole
conductors.S2.insulator_length = 1.5
conductors.S2.insulator_mass   = 30.
conductors.S2.segments         = 10
conductors.S2.output_root      = S2
conductors.S2.absorptivity            = 0.5
conductors.S2.emissivity              = 0.5
conductors.S2.heat_capacity           = 1310.0
conductors.S2.thermal_expansion       = 1.93e-5
conductors.S2.current                 = 600.0
conductors.S2.resistance              = 7.283e-5 8.688e-5
conductors.S2.resistance_temperatures = 25.0 75.0

conductors.pole.structure      = pole
conductors.pole.base_width     = 0.9
conductors.pole.top_width      = 0.4
conductors.pole.pole_wall      = 0.010
conductors.pole.pole_sides     = 12
conductors.pole.pole_bend_radius = 0.02
conductors.pole.arm_length     = 6
conductors.pole.arm_tube       = 0.25 0.008
conductors.pole.peak           = 2
conductors.pole.segments       = 10
conductors.pole.yield_strength = 4.48e8
conductors.pole.damping_ratio  = 0.3
conductors.pole.allowable_overturning = 1.0e6
