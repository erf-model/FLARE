#!/usr/bin/env python3
"""The ratings of line_ratings against the conductor model's on the same span (CTest LineRatings_ConductorModel).

Conductors_FireHeating's deck has one 300 m span over a fire. `write` reads the sag the conductor model hangs it at
(S1.dat, with the bundled MoorDyn stub's parabola) and writes route.txt and route.i, the same deck with line_ratings,
the tension that gives that sag and as many points as the line has nodes. `check` compares the two logs. The
conductor model stamps a row with the end of the step whose start it rated, line_ratings with that start.

The span is the same at the first step only: the conductor then heats and sags (by 1 mm in the first 2 s), and its
surroundings follow its node's air (conductors.thermal.surroundings_rate), which here hardly changes. The nodes are equally spaced along the conductor and the
points along the ground (by up to 0.05 m apart), hence the tolerances: 0.02 A without the fire's radiation, 0.2 % with it.
"""
import sys


def rows(path):
    return [r.split() for r in open(path) if not r.startswith(("#", "time"))]


def write():
    sag = float(rows("S1.dat")[0][4])
    nodes = 1 + max(int(r[1]) for r in rows("S1_nodes.dat"))
    deck = [r for r in open("Conductors_FireHeating.i") if not r.startswith(("conductors.", "erf.structures.model"))]
    deck += ["erf.structures.model = line_ratings\n", "line_ratings.route_file = route.txt\n",
             "line_ratings.point_spacing = %.12g\n" % (300.0 / (nodes - 1)), "line_ratings.radiative_fraction = 0.3\n",
             "line_ratings.cutoff_radius = 300.0\n", "line_ratings.source_height = 2.0\n"]
    wire = {"diameter": 0.0281, "mass_per_length": 1.628, "horizontal_tension": 1.628 * 9.81 * 300.0 ** 2 / (8.0 * sag),
            "absorptivity": 0.5, "emissivity": 0.5, "resistance": "7.283e-5 8.688e-5", "resistance_temperatures": "25.0 75.0",
            "max_operating_temperature": 300.0}
    deck += ["line_ratings.drake.%s = %s\n" % kv for kv in wire.items()]
    open("route.i", "w").writelines(deck)
    open("route.txt", "w").write("S1 drake 600 500 30\nS1 - 900 500 30\n")
    return 0


def check():
    a, b = rows("conductors/conductor_rating.dat"), rows("line_ratings/line_rating.dat")
    header = [open(f).readline() for f in ("conductors/conductor_rating.dat", "line_ratings/line_rating.dat")]
    bad = []
    if header[0] != header[1]:
        bad.append("the logs' columns differ")
    if len(a) != 4 or len(b) != 4:
        bad.append("%d and %d rows, not 4" % (len(a), len(b)))
    for n, (p, q) in enumerate(zip(a, b)):
        print("step %d: %s A and %s A; without the fire's radiation %s A and %s A" % (n, p[4], q[4], p[10], q[10]))
        if p[1:4] != q[1:4] or abs(float(p[0]) - 0.5 - float(q[0])) > 1e-9:
            bad.append("step %d: the rows are of different spans or times" % n)
        if abs(float(p[4]) - float(q[4])) > (2e-3 * float(p[4]) if n else 0.02):
            bad.append("step %d: the ratings differ" % n)
        if abs(float(p[10]) - float(q[10])) > 0.02:
            bad.append("step %d: the ratings without the fire's radiation differ" % n)
        if n and not float(q[4]) < 0.9 * float(q[10]):
            bad.append("step %d: the fire's radiation does not lower the rating" % n)
    for m in bad:
        print("FAIL:", m)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit({"write": write, "check": check}[sys.argv[1]]())
