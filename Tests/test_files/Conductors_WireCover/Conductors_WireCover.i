# A covered conductor (tree wire) over a fire: conductors.<line>.cover_thickness.
# A 300 m span of 1/0 ACSR with a 15 kV cover (18.5 mm over the cover, 4.2 mm of cross-linked polyethylene, 200 A)
# between two points 30 m above flat ground in still air at 300 K, over a 40 m disc of prescribed heat release. The
# span, the air and the fire's layout are those of Conductors_FireHeating; the disc releases 5.5e5 W/m^2. The coupling
# is passive, so the air stays at rest and cool. The cover's fire-facing surface passes cover_damage_temperature
# within the run at the nodes near the disc, while the metal is still far cooler. check_wire_cover.py solves
# the cover's heat conduction again at the hottest node, with another scheme and no shared code (README.md).

max_step = 120
stop_time = 60.0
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
erf.fire.prescribed_heat.flux = 5.5e5
erf.fire.prescribed_heat.center = 750.0 500.0
erf.fire.prescribed_heat.radius = 40.0
erf.fire.write_fire_stats_csv = false
erf.fire.plot_int = -1

# the span: a second line of the bare wire beside it
erf.structures.model           = conductors
conductors.lines               = S1 B1
conductors.S1.end_a            = 600. 500. 30.
conductors.S1.end_b            = 900. 500. 30.
conductors.S1.length           = 301.5
conductors.S1.diameter         = 0.0185      # m: over the cover
conductors.S1.mass_per_length  = 0.400       # kg/m: with the cover
conductors.S1.axial_stiffness  = 5.0e6
conductors.S1.output_root      = S1
conductors.B1.end_a            = 600. 505. 30.
conductors.B1.end_b            = 900. 505. 30.
conductors.B1.length           = 301.5
conductors.B1.diameter         = 0.0101      # m: the bare wire
conductors.B1.mass_per_length  = 0.216
conductors.B1.axial_stiffness  = 5.0e6
conductors.B1.output_root      = B1
conductors.diagnostics_dir     = conductors
conductors.node_output_int     = 1
conductors.air_density         = 1.17
conductors.drag_on_flow        = false

# their temperature
conductors.thermal_model              = ieee738
conductors.thermal.radiative_fraction = 0.3
conductors.thermal.cutoff_radius      = 300.0       # m: every burning cell of the disc is well within it
conductors.thermal.source_height      = 2.0
conductors.S1.absorptivity            = 0.9         # the cover's
conductors.S1.emissivity              = 0.9         # the cover's
conductors.S1.heat_capacity           = 173.6       # J/(m K), the metal's: aluminium 0.1475 kg/m x 955 + steel 0.0689 kg/m x 476
conductors.S1.thermal_expansion       = 1.9e-5      # 1/K, the metal's
conductors.S1.current                 = 200.0       # A
conductors.S1.resistance              = 5.348e-4 6.426e-4   # ohm/m at 25 and 75 C: 1/0 ACSR, rising as aluminium does (README.md)
conductors.S1.cover_thickness          = 4.2e-3     # m: the three layers together
conductors.S1.cover_conductivity       = 0.29       # W/(m K)
conductors.S1.cover_heat_capacity      = 2.116e6    # J/(m^3 K): 920 kg/m^3 x 2300 J/(kg K)
conductors.S1.cover_damage_temperature = 460.0      # C: the fire-facing surface at the measured times to ignition
conductors.B1.absorptivity            = 0.5
conductors.B1.emissivity              = 0.5
conductors.B1.heat_capacity           = 173.6
conductors.B1.thermal_expansion       = 1.9e-5
conductors.B1.current                 = 200.0
conductors.B1.resistance              = 5.348e-4 6.426e-4
