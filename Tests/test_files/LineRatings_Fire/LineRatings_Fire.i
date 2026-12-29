# The ratings along a line route (erf.structures.model = line_ratings) beside a fire. The air and the fire are those of
# Conductors_FireHeating: still, isentropic air over flat ground, and a prescribed 2e5 W/m^2 over a 40 m disc under
# the middle of line A's first span. The coupling is passive, so the air keeps its temperature and only the fire's
# radiation changes the ratings. The fire's fields reach the model one step after the fire's first step: the first row
# is without a fire. LineRatings_Route's check_line_ratings.py recomputes every row (README.md there).

max_step = 20
stop_time = 100.0
erf.fixed_dt = 0.5
erf.fixed_dt_cfl_limit = false   # keep erf.fixed_dt: the checker assumes it (erf-model/ERF#5301)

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
erf.fire.coupling_type = "passive"      # the air keeps its temperature; "lagged" on the command line heats it
erf.fire.prescribed_heat.flux = 2.0e5
erf.fire.prescribed_heat.center = 750.0 500.0
erf.fire.prescribed_heat.radius = 40.0
erf.fire.write_fire_stats_csv = false
erf.fire.plot_int = -1

# the lines
erf.structures.model             = line_ratings
line_ratings.route_file          = route.txt
line_ratings.point_spacing       = 30.0
line_ratings.radiative_fraction  = 0.3
line_ratings.cutoff_radius       = 300.0       # m
line_ratings.source_height       = 2.0
line_ratings.drake.diameter                  = 0.0281
line_ratings.drake.mass_per_length           = 1.628
line_ratings.drake.horizontal_tension        = 30000.0     # N
line_ratings.drake.absorptivity              = 0.5
line_ratings.drake.emissivity                = 0.5
line_ratings.drake.resistance                = 7.283e-5 8.688e-5
line_ratings.drake.resistance_temperatures   = 25.0 75.0
line_ratings.drake.max_operating_temperature = 300.0       # C: at 100 C the disc alone overheats the conductor
