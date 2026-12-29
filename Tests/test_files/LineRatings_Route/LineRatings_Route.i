# The ratings along a line route (erf.structures.model = line_ratings) in a wind that is known exactly.
# Two lines of a route file, five spans in all, hang in a sheared, oblique wind over flat ground: u = 2 + 0.02 z,
# v = 1 + 0.01 z (m/s) and theta = 300 K everywhere, with no stress and periodic sides, so the wind and the
# temperature stay as they are set. check_line_ratings.py recomputes every row of line_ratings/line_rating.dat and
# line_ratings/line_limit.dat from these profiles, the route file and its own IEEE 738-2023 terms (README.md).
#
# The command line changes the boxes, the ranks, the map factors and the terrain (CTest variants).

max_step = 12
stop_time = 100.0
erf.fixed_dt = 0.5
erf.fixed_dt_cfl_limit = false   # keep erf.fixed_dt: the checker assumes it (erf-model/ERF#5301)

geometry.prob_lo     = 0.    0.    0.
geometry.prob_hi     = 1500. 1000. 300.
amr.n_cell           = 30    20    12
amr.max_grid_size    = 10
amr.max_grid_size_z  = 64
amr.blocking_factor  = 2
geometry.is_periodic = 1 1 0
zlo.type = "SlipWall"
zhi.type = "SlipWall"
amr.max_level = 0

erf.molec_diff_type = "None"
erf.les_type = "None"
erf.init_type = "input_sounding"
erf.input_sounding_file = "input_sounding"
erf.prob_name = "ABL"
erf.use_gravity = true

erf.sum_interval = -1
erf.check_int    = -1
erf.plot_int_1   = -1
erf.v = 0
amr.v = 0

erf.fire.enable = false

erf.structures.model         = line_ratings
line_ratings.route_file      = route.txt
line_ratings.point_spacing   = 30.0
line_ratings.output_int      = 3
line_ratings.elevation       = 500.0      # m above sea level, for the density in the forced convection
line_ratings.solar_flux      = 900.0      # W/m^2

# ACSR/Drake and ACSR/Cardinal (Structures/Tools/wire_types), rounded
line_ratings.drake.diameter                     = 0.0281
line_ratings.drake.mass_per_length              = 1.628
line_ratings.drake.horizontal_tension           = 30000.0     # N
line_ratings.drake.absorptivity                 = 0.5
line_ratings.drake.emissivity                   = 0.5
line_ratings.drake.resistance                   = 7.283e-5 8.688e-5
line_ratings.drake.resistance_temperatures      = 25.0 75.0
line_ratings.drake.max_operating_temperature    = 100.0

line_ratings.cardinal.diameter                  = 0.0304
line_ratings.cardinal.mass_per_length           = 1.829
line_ratings.cardinal.horizontal_tension        = 36000.0
line_ratings.cardinal.absorptivity              = 0.6
line_ratings.cardinal.emissivity                = 0.7
line_ratings.cardinal.resistance                = 6.1e-5 7.3e-5
line_ratings.cardinal.resistance_temperatures   = 25.0 75.0
line_ratings.cardinal.max_operating_temperature = 75.0
