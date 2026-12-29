# A 300 m east-west conductor span 30 m above flat ground, with the conductor heat balance and the clear sky's sun by
# the date (conductors.thermal_model = ieee738, conductors.thermal.solar_model = clear_sky). The flow, the span and the
# prescribed 15 m/s crosswind are those of ../Conductors_PrescribedWind. The run starts at 19:00 UTC on 21 June 2026 at
# 40 N, 105 W, the mean solar noon there: the sun stands 73.4 degrees up in the south, across the span, so every node
# receives nearly all of IEEE Std 738-2012's flux for that altitude at the lines' elevation of 1500 m.
# check_clear_sky.py recomputes that flux and bounds the logged one (README.md).
#
# The command line moves the longitude to put the run in the night, or sets a light or no wind (CTest variants).

max_step = 10
start_datetime = "2026-06-21 19:00:00"   # UTC
erf.fixed_dt = 0.5          # 10 m/s on 50 m cells: Courant 0.1

geometry.prob_lo     = 0.    0.    0.
geometry.prob_hi     = 1500. 1000. 300.
amr.n_cell           = 30    20    12
amr.max_level        = 0
geometry.is_periodic = 0 1 0
xlo.type     = "Inflow"
xlo.velocity = 10.0 0. 0.
xhi.type     = "Outflow"
zlo.type = "SlipWall"
zhi.type = "SlipWall"

erf.anelastic = 1
erf.vert_implicit = true
erf.anelastic_type = MidPoint   # the anelastic MidPoint scheme, as in the decks over hills
erf.use_fft   = true
erf.molec_diff_type = "None"
erf.les_type        = "None"

erf.init_type = "uniform"
erf.prob_name = "ABL"
prob.rho_0 = 1.0
prob.T_0   = 300.0
prob.U_0   = 10.0

erf.sum_interval = -1
erf.check_int    = -1
erf.plot_file_1  = plt
erf.plot_int_1   = -1
erf.plot_vars_1  = density x_velocity y_velocity z_velocity theta
erf.structures.model    = conductors   # FLARE's conductor model (Structures/Conductors)

conductors.lines               = S1
conductors.S1.end_a            = 300. 500. 30.
conductors.S1.end_b            = 600. 500. 30.
conductors.S1.length           = 301.5
conductors.S1.diameter         = 0.0281
conductors.S1.mass_per_length  = 1.628
conductors.S1.axial_stiffness  = 3.0e7
conductors.S1.output_root      = S1
conductors.diagnostics_dir     = conductors
conductors.air_density         = 1.0
conductors.prescribed_velocity = 0. 15. 0.

conductors.thermal_model             = ieee738
conductors.thermal.solar_model       = clear_sky   # IEEE 738's flux for the sun's altitude, its part across each node
conductors.thermal.elevation         = 1500.0      # m above sea level
erf.rad_cons_lat = 40.0     # degrees; with start_datetime they place the sun
erf.rad_cons_lon = -105.0
conductors.S1.absorptivity           = 0.5
conductors.S1.emissivity             = 0.5
conductors.S1.heat_capacity          = 1310.0      # J/(m K)
conductors.S1.thermal_expansion      = 1.93e-5     # 1/K
conductors.S1.current                = 800.0       # A
conductors.S1.resistance             = 7.283e-5 8.688e-5   # ohm/m at the two temperatures below
conductors.S1.resistance_temperatures = 25.0 75.0  # C
conductors.S1.max_operating_temperature = 100.0    # C: the span is rated (conductor_rating.dat)
