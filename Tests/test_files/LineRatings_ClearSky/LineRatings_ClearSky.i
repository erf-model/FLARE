# The ratings along a line route (erf.structures.model = line_ratings) with the clear sky's sun by the date
# (line_ratings.solar_model = clear_sky). The route, the wires and the wind are those of ../LineRatings_Route: five spans
# that run in four directions, in u = 2 + 0.02 z, v = 1 + 0.01 z (m/s) and theta = 300 K. The run starts at 13:00 UTC
# on 21 June 2026 at 40 N, 105 W, which is 06:00 mean solar time there: the sun stands 15 degrees up, north of east,
# so each span receives a different part of its beam. ../LineRatings_Route/check_line_ratings.py recomputes the flux
# on every span from its own sun position and IEEE Std 738-2012's clear-sky fit, and every rating with it (README.md).
#
# The command line moves the longitude to put the run in the night (CTest variant).

max_step = 12
start_datetime = "2026-06-21 13:00:00"   # UTC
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
line_ratings.elevation       = 500.0      # m above sea level, for the density in the forced convection and the sun
line_ratings.solar_model     = clear_sky  # IEEE 738's flux for the sun's altitude, its part across each span; 0 at night
erf.rad_cons_lat             = 40.0       # degrees north
erf.rad_cons_lon             = -105.0     # degrees east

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
