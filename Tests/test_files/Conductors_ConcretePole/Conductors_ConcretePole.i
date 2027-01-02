# A prestressed concrete pole in a steady wind, heated by a fire beside it until the cover of its lower part spalls
# (conductors.<type>.structure = concrete_pole, with conductors.thermal.towers = true). One line of two 100 m spans
# hangs from the pole at (750, 500) between two fixed ends over flat ground; a prescribed 25 m/s wind, 53 degrees
# from the line, loads the pole and the line. The pole is the one of Example 1 in Appendix G of the PCI guide for
# prestressed concrete poles (PCI Journal 42(6), 1997): 27.2 in outside and a 3.45 in wall at the groundline, 11.2 in
# and 2.5 in at 74 ft, where the cross-arm is put here, f'c = 9000 psi and sixteen half-inch 270 ksi strands. FLARE's
# fire engine releases a prescribed 2.4e5 W/m^2 over a 20 m disc beside the pole from t = 0; nothing else burns and
# the coupling is passive. Every shaft member has its own temperature profile through the wall; where the outer
# face reaches spall_temperature the cover falls off, and the frame is rebuilt.
#
# check_concrete_pole.py recomputes the irradiance, the walls' temperatures, which members spall, the ultimate
# moments, the foundation's loads and the governing utilisation, cold and heated, from the deck's numbers (README.md).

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
erf.fire.prescribed_heat.flux = 2.4e5
erf.fire.prescribed_heat.center = 755.0 510.0
erf.fire.prescribed_heat.radius = 20.0
erf.fire.write_fire_stats_csv = false
erf.fire.plot_int = -1

# the line and its pole
erf.structures.model           = conductors
conductors.lines               = S1
conductors.tower_types         = spun
conductors.S1.end_a            = 650. 500. 22.555
conductors.S1.towers           = 750. 500. 22.555
conductors.S1.end_b            = 850. 500. 22.555
conductors.S1.stringing_tension = 20000
conductors.S1.diameter         = 0.0281
conductors.S1.mass_per_length  = 1.628
conductors.S1.axial_stiffness  = 3.0e7
conductors.S1.tower_type       = spun
conductors.S1.insulator_length = 1.5
conductors.S1.insulator_mass   = 30.
conductors.S1.segments         = 10
conductors.S1.output_root      = S1
conductors.diagnostics_dir     = conductors
conductors.air_density         = 1.17
conductors.drag_on_flow        = false

# the PCI guide's Example 1. It gives neither the strands' depth nor the concrete's modulus: both are chosen here
conductors.spun.structure      = concrete_pole
conductors.spun.base_width     = 0.69088    # m: 27.2 in, the shaft's outside diameter at the groundline
conductors.spun.top_width      = 0.28448    # m: 11.2 in, at the cross-arm, 74 ft up
conductors.spun.concrete_wall  = 0.08763 0.0635   # m: 3.45 and 2.5 in, at the groundline and at the cross-arm
conductors.spun.arm_length     = 3
conductors.spun.arm_tube       = 0.2 0.006  # m: the steel cross-arm's diameter and wall
conductors.spun.yield_strength = 3.45e8     # Pa: the cross-arm's steel
conductors.spun.peak           = 0.5
conductors.spun.segments       = 10
conductors.spun.concrete_strength = 6.2053e7   # Pa: 9000 psi
conductors.spun.concrete_modulus  = 3.73e10    # Pa
conductors.spun.concrete_density  = 2450.      # kg/m^3 (not the default, 2400)
conductors.spun.strand_count      = 16
conductors.spun.strand_area       = 9.8709e-5  # m^2: 0.153 in^2
conductors.spun.strand_strength   = 1.8616e9   # Pa: 270 ksi
conductors.spun.strand_prestress  = 6.4315e8   # Pa: 14,272 lb a strand
conductors.spun.strand_depth      = 0.03048    # m: 1.2 in from the outer face to the strands' centres
conductors.spun.damping_ratio  = 0.3        # the wind starts at once: the pole settles within the run
conductors.spun.allowable_overturning = 1.0e6   # N m: over the wind's moment
# the heating: inputs chosen for the test, none of them a default
conductors.spun.concrete_emissivity = 0.85
conductors.spun.concrete_cells      = 48
conductors.spun.spall_depth         = 0.025    # m
conductors.spun.spall_temperature   = 250.0    # C: the outer face's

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

# the heating of the pole
conductors.thermal.towers           = true
conductors.thermal.tower_convection = 30.0     # W/(m^2 K): the cross-arm's and the concrete's (not the default, 25)
