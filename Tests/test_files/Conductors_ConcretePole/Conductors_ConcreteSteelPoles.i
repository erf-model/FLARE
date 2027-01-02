# The deck of Conductors_ConcretePole with a second line, 40 m further from the fire, on the tubular steel pole of
# Conductors_SteelPole: one fire heats both poles in one run, and the concrete pole must not notice the steel one.
FILE = Conductors_ConcretePole.i

conductors.lines               = S1 S2
conductors.tower_types         = spun pole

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
