# Conductors_ConcretePole

## Purpose

Checks a prestressed concrete pole as a tower type (`conductors.<type>.structure = concrete_pole`,
theory in `Docs/sphinx_doc/theory/TowerFrame.rst`, "Concrete poles"): its frame, its strength check,
the heating of its wall by a fire, the spalling of its cover and the strength left. One line of two
100 m spans hangs from the pole at (750, 500) between two fixed ends, 22.555 m (74 ft) above flat
ground. The pole is the one of Example 1 in Appendix G of the PCI guide: 690.9 mm (27.2 in) outside
with a wall of 87.6 mm at the groundline, 284.5 mm (11.2 in) with 63.5 mm at the cross-arm, concrete
of 62 MPa (9000 psi) and sixteen half-inch 270 ksi strands stressed to 643 MPa. The guide gives
neither the strands' depth nor the concrete's modulus: 30.5 mm (1.2 in) and 37.3 GPa are chosen here,
as are the density, the 0.5 m peak and the 3 m steel cross-arm. ERF generates the frame: 16 nodes, 15 members,
5679 kg, first natural frequency 1.04 Hz.

A prescribed wind of 25 m/s, 53 degrees from the line, loads the pole and the line from t = 0.
FLARE's fire engine releases a prescribed 2.4e5 W/m^2 over a 20 m disc beside the pole (nothing else
burns), and the coupling is passive. The irradiance is 57 kW/m^2 on the lowest shaft member and
5 kW/m^2 on the highest. With `spall_temperature` = 250 C and `spall_depth` = 25 mm the three lowest
members spall and the other eight do not. These two values are inputs chosen for the test, not a
prediction (NIST TN 1681's 220 to 280 C are temperatures at the depth that spalls, which the outer face
reaches much sooner). The emissivity, the number of cells, the density and the convection coefficient are not
the defaults, so that the check shows each is read.

## Files

- `Conductors_ConcretePole.i`: the deck, 1500 x 1000 x 300 m on 30 x 20 x 12 cells, 150 steps of 2 s,
  fire cells of 10 m (grid ratio 5).
- `Conductors_ConcreteSteelPoles.i`: the same deck with a second line on a tubular steel pole.
- `input_sounding`: still air, potential temperature 300 K, surface pressure 1000 hPa (the wind on
  the structures is the prescribed one).
- `check_concrete_pole.py`: the check. Pure Python, no numpy, and no code shared with ERF. It
  recomputes the cold ultimate moments by thin strips, the cracking moments, the irradiance, every wall's temperatures by an
  explicit scheme with steps of 0.1 s, the spalling, the ultimate moments left, the foundation's loads,
  the governing utilisation cold and heated, the deflection of the frame on its spalled sections and the
  capacity record. The script's header lists the steps.

## Data and acknowledgements

No data files are downloaded or redistributed. The numbers come from these documents:

- ASCE-PCI Committee on Concrete Poles (1997), Guide for the Design of Prestressed Concrete Poles,
  *PCI Journal* 42(6), 94-134: the pole's sections, strands and prestress and the strength method.
  Copyrighted; not redistributed here. With thanks to PCI and the committee.
- Phan, L. T., McAllister, T. P., Gross, J. L. and Hurley, M. J., editors (2010), *Best Practice
  Guidelines for Structural Fire Resistance Design of Concrete and Steel Buildings*, NIST Technical
  Note 1681: the thermal properties of concrete (after Lie 1992), the strength of hot high-strength
  concrete and of hot prestressing steel (Figure 4.15, after ACI 216.1-07), and the range of spalling
  temperatures and depths. A public document of the U.S. Government; with thanks to NIST and the editors.
- Myers, J. J. and Bailey, W. L. (2009), Residual properties of seven-wire low relaxation prestressing tendon
  subjected to extreme temperatures, *PCI/NBC*: the strands' strength after cooling (their Eq. 1, after MacLean
  2007, and the mean losses of their tests). Copyrighted; not redistributed here. With thanks to the authors.

## How to run

    mpiexec -n 2 <flare executable> Conductors_ConcretePole.i
    python3 check_concrete_pole.py

## Expected Results

The script prints the irradiances, the strands' peak temperatures, the fraction of each ultimate moment left and
the utilisations, and exits with 0:

- strand peak temperatures of 231, 224 and 156 C on the three spalled members and under 54 C on the others
  (the run within 2 % of the rise, plus 0.1 C);
- ultimate moments left of 0.78, 0.76 and 0.74 of the cold ones on the spalled members and of 0.94 to
  0.99 on the others (within 0.01);
- a governing utilisation of 0.0661 at t = 0 and 0.112 over the last 40 s, in member 1 (within 0.2 % and 1.5 %);
- a deflection of the cross-arm across the line of 0.062 m at the end (within 1 %).

The fire burns to the end of the run, so the strands do not cool here. Their strength after cooling is covered by the
unit tests `ConcreteHeat.TheStrandsRecoverInPart`, `ConcreteHeat.ASlimPoleDoesNotFailByCooling` and
`ConcreteHeat.AShorterFireCanLeaveAWeakerPole`.

## CTest

| Test | What it runs |
|---|---|
| `Conductors_ConcretePole` | the run on 2 ranks and `check_concrete_pole.py` |
| `Conductors_ConcretePole_Restart` | a restart at step 135 gives the logs and plotfile of the straight run |
| `Conductors_ConcreteSteelPoles` | with a steel pole's line beside it, 40 steps give the concrete pole's logs of the pole alone |
| `Conductors_ConcretePole_RestartUnheatedAbort` | a restart without the heating from a spalled pole stops |
| `Conductors_ConcretePole_RestartCellsAbort` | a restart with another number of rings stops |
| `Conductors_ConcretePole_RestartMismatchAbort` | a restart from a checkpoint whose frame has spalled and whose wall has not stops |
| `Conductors_ConcretePole_UnusedKeysNamed` | keys the run does not use are named |
| `Conductors_ConcretePole_*Abort` | each key out of range, and keys on the wrong structure, stop the run |
