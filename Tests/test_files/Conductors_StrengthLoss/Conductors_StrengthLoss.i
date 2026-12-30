# A conductor span that loses strength as a fire below it heats it (conductors.thermal.strength_loss = morgan).
# The span, the air and the fire's layout are those of Conductors_FireHeating: a 300 m span of a Drake-like ACSR
# conductor (28.1 mm, 1.628 kg/m, 1.5 m slack, 600 A) between two points 30 m above flat ground in still air at
# 300 K, over a 40 m disc of prescribed heat release. The disc releases 2.0e6 W/m^2 here, ten times as much, so
# that the conductor's middle passes 250 C within the run; the coupling is passive, so the air stays at rest and
# cool. The aluminium strands (4.44 mm, 46 % of the rated strength) lose strength by Morgan's (1979) annealing
# formula at every node, and the span's capacity is its rated breaking strength times the fraction its weakest
# node has left. The rated strength is a test value, 14.5 kN, a little above the span's tension: the tension never
# reaches it, but passes the heated strength during the run (failures.dat). check_strength_loss.py recomputes
# the loss from the weakest node's logged temperatures with the paper's equivalent-time rule, and the time, the
# demand and the capacity of the failure (README.md).

max_step = 200
stop_time = 100.0
erf.fixed_dt = 0.5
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

# the fire: a prescribed heat disc and nothing burning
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
erf.fire.prescribed_heat.flux = 2.0e6
erf.fire.prescribed_heat.center = 750.0 500.0
erf.fire.prescribed_heat.radius = 40.0
erf.fire.write_fire_stats_csv = false
erf.fire.plot_int = -1

# the span
erf.structures.model           = conductors
conductors.lines               = S1
conductors.S1.end_a            = 600. 500. 30.
conductors.S1.end_b            = 900. 500. 30.
conductors.S1.length           = 301.5
conductors.S1.diameter         = 0.0281
conductors.S1.mass_per_length  = 1.628
conductors.S1.axial_stiffness  = 3.0e7
conductors.S1.output_root      = S1
conductors.diagnostics_dir     = conductors
conductors.node_output_int     = 1
conductors.air_density         = 1.17
conductors.drag_on_flow        = false

# its temperature
conductors.thermal_model              = ieee738
conductors.thermal.radiative_fraction = 0.3
conductors.thermal.cutoff_radius      = 300.0       # m: every burning cell of the disc is well within it
conductors.thermal.source_height      = 2.0
conductors.S1.absorptivity            = 0.5
conductors.S1.emissivity              = 0.5
conductors.S1.heat_capacity           = 1310.0      # J/(m K): aluminium 1.116 kg/m x 955 + steel 0.512 kg/m x 476
conductors.S1.thermal_expansion       = 1.93e-5     # 1/K
conductors.S1.current                 = 600.0       # A
conductors.S1.resistance              = 7.283e-5 8.688e-5   # ohm/m at 25 and 75 C
conductors.S1.resistance_temperatures = 25.0 75.0

# its strength
conductors.thermal.strength_loss           = morgan
conductors.S1.rated_breaking_strength      = 1.45e4  # N: a test value just above the span's tension (Drake: 1.4e5 N)
conductors.S1.strand_diameter              = 4.44e-3 # m: one aluminium strand of a 26/7 Drake
conductors.S1.aluminum_strength_fraction   = 0.46    # the 26 aluminium strands' share of the rated strength
