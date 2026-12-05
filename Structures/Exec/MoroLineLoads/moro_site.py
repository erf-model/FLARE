#!/usr/bin/env python3
"""Geometry and records of the BPA Moro field test (Kadaba 1988, Texas Tech PhD thesis,
hdl.handle.net/2346/10112; Mehta and Kadaba 1990, J. Wind Eng. Ind. Aerodyn. 36, 329-338,
doi:10.1016/0167-6105(90)90317-6), shared by make_case.py, run_check.py and compare.py.

Instrumented tower 16/4 of the 500 kV John Day-Grizzly line 2 (Kadaba ch. III, Figs. 8 and 9):
- spans 251.5 m north to tower 16/3 (delta, like 16/4) and 449.6 m south to tower 16/5
  (horizontal configuration) (Fig. 9);
- three twin Chukar conductors, 40.7 mm, 3.1 kg/m each subconductor (p. 43);
- the west and east conductors hang 6.7 m either side of the tower axis on 3.8 m strings, their
  bottom 18.3 m above the ground; the central conductor hangs 8.4 m higher (Fig. 8);
- the low points lie 134.4 m north of 16/4 for every phase and 241.4 m (west, east) and 267.3 m
  (central) south of it (Fig. 9, "effective half span lengths");
- the line runs about 8 degrees west of true north (p. 41), so the normal to it points to azimuth
  262 / 82 degrees; Kadaba's yaw angles (Table 10) are |wind direction - 262| for every record.

Heights of the other attachments. Kadaba gives no elevations of towers 16/3 and 16/5. They follow
from the low points of Fig. 9: for a catenary of parameter a = H / w, a support x_h from the low
point stands a (cosh(x_h / a) - 1) above it. The central phase, 8.4 m higher at 16/4 and level with
the outer phases at 16/5, then puts its low point 267.3 m south of 16/4 only for a = 1392.6 m
(solve_catenary_parameter). The heights of 16/3 then follow from the north low point, 134.4 m for
every phase. Kadaba's horizontal tension, 45 kN per subconductor at 60 F (p. 81), gives a = 1480 m,
6 % more, with which Fig. 9's low points would lie at 242.4 m and 270.0 m. Of his sags of 6.3 m and
21.0 m (p. 87), the drawing's a reproduces the south one (20.97 m below 16/4) and misses the north
one by 3 % (6.49 m); a = 1480 m gives 6.11 m and 19.7 m at the same low points. The drawing's a
is used here, as it puts the low points where Fig. 9 shows them. It is sensitive to the
figure's rounding: 0.05 m on 267.3 m, 241.4 m or 8.4 m moves it by 3 m, 3 m or 8 m.
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))

G = 9.81
# conductor (Kadaba p. 43)
SUB_DIAMETER = 0.0407          # m, one Chukar subconductor
SUB_MASS = 3.1                 # kg/m, one subconductor
SUBCONDUCTORS = 2              # twin bundle
# spans and low points (Kadaba Fig. 9)
SPAN_NORTH = 251.5             # m, 16/3 to 16/4
SPAN_SOUTH = 449.6             # m, 16/4 to 16/5
LOW_NORTH = 134.4              # m, 16/4 to the north low point, every phase
LOW_SOUTH_OUTER = 241.4        # m, 16/4 to the south low point, west and east
LOW_SOUTH_CENTRAL = 267.3      # m, 16/4 to the south low point, central
# tower 16/4 (Kadaba Fig. 8)
STRING_LENGTH = 3.8            # m
STRING_DIAMETER = 0.254        # m, disc diameter the wind acts on; not given by Kadaba (the model's default)
OUTER_BOTTOM = 18.3            # m, bottom of the west/east strings above the ground at 16/4 (22.1 - 3.8)
CENTRAL_ABOVE = 8.4            # m, central phase above the outer phases at 16/4 and 16/3
OUTER_OFFSET = 6.7             # m, west and east either side of the tower axis
# the line and the wind (Kadaba p. 41, Table 10)
LINE_TOWARD_SOUTH = 172.0      # azimuth (deg) of the line from 16/3 towards 16/5 (8 deg west of north, reversed)
NORMAL_FROM = 262.0            # azimuth (deg) a wind normal to the line comes from (Table 10's yaw = |dir - 262|)
# effective heights and spans of Kadaba's analysis (Table 14; p. 81)
EFFECTIVE_HEIGHT = {"outer": 15.7, "central": 23.8}
EFFECTIVE_SPAN = {"outer": 376.0, "central": 402.0}
KADABA_DIAMETER = 2.0 * SUB_DIAMETER   # p. 80: "d = 2 times the diameter" for the twin bundle
KADABA_AIR_DENSITY = 12.02e-3 / G * 1000.0   # kg/m^3, his 12.02e-3 kN/m^3 (p. 80) over g: 1.2253
MAX_YAW_CF = 22.0              # Kadaba computes Cf only for yaw <= 22 deg (p. 81, after Potter 1981)


def catenary_rise(a, x):
    """Height (m) of a point x (m) from the low point of a catenary of parameter a (m)."""
    return a * (math.cosh(x / a) - 1.0)


def solve_catenary_parameter():
    """a (m) that puts the central phase's south low point 267.3 m from 16/4 when it stands 8.4 m
    above the outer phases at 16/4 and level with them at 16/5 (bisection)."""
    def miss(a):
        outer = catenary_rise(a, LOW_SOUTH_OUTER) - catenary_rise(a, SPAN_SOUTH - LOW_SOUTH_OUTER)
        central = catenary_rise(a, LOW_SOUTH_CENTRAL) - catenary_rise(a, SPAN_SOUTH - LOW_SOUTH_CENTRAL)
        return central - outer - CENTRAL_ABOVE
    lo, hi = 300.0, 5000.0
    if miss(lo) * miss(hi) > 0.0:
        raise ValueError("solve_catenary_parameter: no root in [300, 5000] m")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if miss(lo) * miss(mid) <= 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def attachment_heights(a):
    """Conductor attachment heights (m) relative to the outer phases' attachment at 16/4:
    {phase: (16/3, 16/4, 16/5)}."""
    north = catenary_rise(a, LOW_NORTH) - catenary_rise(a, SPAN_NORTH - LOW_NORTH)          # 16/4 above 16/3
    south = catenary_rise(a, LOW_SOUTH_OUTER) - catenary_rise(a, SPAN_SOUTH - LOW_SOUTH_OUTER)  # 16/4 above 16/5
    outer = (-north, 0.0, -south)
    central = (CENTRAL_ABOVE - north, CENTRAL_ABOVE, -south)
    return {"west": outer, "east": outer, "central": central}


def wind_vector(direction_from, speed):
    """(u_x, u_y) of a wind of speed (m/s) from the azimuth direction_from (deg) in the case's frame:
    +x along the line from 16/3 towards 16/5 (azimuth 172 deg), +y to its left looking down (azimuth
    82 deg, east-north-east), so a load along +y is Kadaba's positive (eastward) load."""
    toward = math.radians(direction_from + 180.0 - LINE_TOWARD_SOUTH)
    return speed * math.cos(toward), -speed * math.sin(toward)


def yaw(direction_from):
    """Angle (deg) between the wind and the normal to the line, in [0, 90]."""
    d = abs(((direction_from - NORMAL_FROM + 180.0) % 360.0) - 180.0)
    return min(d, 180.0 - d)


def read_records(path=None):
    """The records of moro_records.csv as a list of dicts with floats where the field is numeric."""
    path = path or os.path.join(HERE, "moro_records.csv")
    with open(path) as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    out = []
    for r in rows:
        d = {}
        for k, v in r.items():
            if k in ("record", "date", "time"):
                d[k] = v
            else:
                d[k] = float(v) if v.strip() else None
        out.append(d)
    return out


def cf_records(records):
    """The records for which Kadaba gives effective force coefficients (yaw <= 22 deg, Table 10)."""
    return [r for r in records if r["yaw"] is not None and r["yaw"] <= MAX_YAW_CF]


if __name__ == "__main__":
    a = solve_catenary_parameter()
    print("catenary parameter a = %.2f m (H = %.0f N per subconductor; Kadaba's 45 kN gives a = %.1f m)"
          % (a, a * SUB_MASS * G, 45000.0 / (SUB_MASS * G)))
    print("sags below the 16/4 attachment: north %.2f m, south %.2f m"
          % (catenary_rise(a, LOW_NORTH), catenary_rise(a, LOW_SOUTH_OUTER)))
    for p, h in attachment_heights(a).items():
        print("%-8s 16/3 %+.2f m  16/4 %+.2f m  16/5 %+.2f m" % (p, h[0], h[1], h[2]))
    for r in read_records():
        assert abs(yaw(r["dir_34p7"]) - r["yaw"]) < 0.5, r["record"]
    print("yaw = |dir - 262| holds for all %d records" % len(read_records()))
