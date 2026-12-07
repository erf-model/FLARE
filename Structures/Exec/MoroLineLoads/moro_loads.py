#!/usr/bin/env python3
"""Read the string at tower 16/4 from a run of make_case.py, and the closed forms the runs are checked
against. Shared by run_check.py and compare.py.

The transverse load is what the BPA load cell and swing indicators measured in the string's top
linkage (Kadaba 1988, pp. 46-47; eq. 4.7, p. 75: the axial load times the cosine of the longitudinal
swing times the sine of the transverse swing), that is, the sideways component of the force the
string pulls the tower with. The run gives it from the string's top segment: the tension of that
segment (MoorDyn-C 2.7.1 Line::getNodeTen returns an end node's segment tension, as
<phase>_nodes.dat writes it) along the segment's direction from the top node to the middle one. The
segment's tension leaves out the top node's share, a quarter of the string's weight and drag with
the model's two string segments; the closed forms below take that into account. The string's chord
(FLARE's t<k>_across_deg) swings further than its top segment, the string sagging under its own
weight, and would overstate the load by 0.6 % to 0.8 %.
"""
import json
import math
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import moro_site as site  # noqa: E402

STRING_SEGMENTS = 2            # LineInputs::insulator_segments (Structures/Conductors/ERF_ConductorInputs.H)
STRING_DRAG_COEFFICIENT = 1.0  # LineInputs::insulator_drag_coefficient (same file)
STRING_DIAMETER = site.STRING_DIAMETER   # m, written to the deck by make_case.py


def _read_strings(run, phase):
    """The string nodes of `phase` (<phase>_nodes.dat) by time: (case, by_time, first_string, towers, path),
    by_time[t][node] = (x, y, z, tension). The run must have reached the end time of its deck."""
    with open(os.path.join(run, "case.json")) as f:
        case = json.load(f)
    spans = 2 * case["extra_spans"] + 2
    towers = spans - 1
    per = STRING_SEGMENTS + 1                    # nodes per string, top first
    first_string = spans * (case["segments"] + 1)   # span nodes come first, then the strings
    last_node = first_string + per * towers - 1
    path = os.path.join(run, "conductors", phase + "_nodes.dat")
    by_time = {}
    with open(path) as f:
        head = f.readline().split()
        ic, inode, ix, iy, iz, iT = (head.index(k) for k in ("time", "node", "x", "y", "z", "tension"))
        for line in f:
            r = line.split()
            if not r:
                continue
            node = int(r[inode])
            if node > last_node:
                raise SystemExit("moro_loads: %s has node %d, but a line of %d spans of %d segments with %d-segment"
                                 " strings has nodes 0 to %d; the deck does not match case.json or STRING_SEGMENTS"
                                 % (path, node, spans, case["segments"], STRING_SEGMENTS, last_node))
            if node >= first_string:
                by_time.setdefault(float(r[ic]), {})[node] = (float(r[ix]), float(r[iy]), float(r[iz]), float(r[iT]))
    if not by_time:
        raise SystemExit("moro_loads: %s has no string nodes" % path)
    t_end = max(by_time)
    if t_end < case["time"] - case["dt"] - 1.0e-9:
        raise SystemExit("moro_loads: %s ends at %g s, before the deck's %g s" % (path, t_end, case["time"]))
    return case, by_time, first_string, towers, path


def _top_segment(top, below):
    """Transverse (N, positive east) and vertical (N) components of the top segment's tension."""
    seg = [below[i] - top[i] for i in range(3)]
    ls = math.sqrt(sum(c * c for c in seg))
    return top[3] * seg[1] / ls, -top[3] * seg[2] / ls


def string_series(run, phase):
    """Time series of the 16/4 string of `phase`: (times, transverse), the transverse component (N,
    positive east) of the top segment's tension at every written step, in time order."""
    case, by_time, first_string, _, path = _read_strings(run, phase)
    b = first_string + (STRING_SEGMENTS + 1) * (case["tower_16_4"] - 1)
    times = sorted(by_time)
    tr = []
    for tm in times:
        nodes = by_time[tm]
        if b not in nodes or b + 1 not in nodes:
            raise SystemExit("moro_loads: %s lacks the 16/4 string's top nodes at t = %g" % (path, tm))
        tr.append(_top_segment(nodes[b], nodes[b + 1])[0])
    return times, tr


def read_string(run, phase, last=20.0):
    """Means over the last `last` seconds of the 16/4 string of `phase` (<phase>_nodes.dat): dict with
    transverse (N, positive east) and vertical (N), the components of the top segment's tension; the
    string's chord as unit vector `chord` (x along the line, y east, z up, from the top down) and
    swing (deg, from the vertical); and the sideways offsets (m, positive east) of the bottoms of the
    strings at 16/4, 16/3 and 16/5 from their tops (0 at a dead end, where the conductor is fixed).
    The run must have reached the end time of its deck, and the window must start after t = 0."""
    case, by_time, first_string, towers, path = _read_strings(run, phase)
    t = case["tower_16_4"]                      # 16/4 is the line's t-th tower (1-based)
    per = STRING_SEGMENTS + 1
    t_end = max(by_time)
    if t_end - last <= 0.0:
        raise SystemExit("moro_loads: %s is shorter (%g s) than the %g s window" % (path, t_end, last))
    times = [tm for tm in by_time if tm >= t_end - last - 1.0e-9]
    n = float(len(times))

    def string(k, tm):
        # top node, the node below it (end of the top segment) and bottom node of the string at
        # tower k (1-based), or None past the dead ends
        if not 1 <= k <= towers:
            return None
        b = first_string + per * (k - 1)
        nodes = by_time[tm]
        if not all(b + i in nodes for i in range(per)):
            raise SystemExit("moro_loads: %s lacks the nodes of string %d at t = %g" % (path, k, tm))
        return nodes[b], nodes[b + 1], nodes[b + per - 1]
    tr = ve = ten = 0.0
    chord = [0.0, 0.0, 0.0]
    off = {k: 0.0 for k in (t - 1, t, t + 1)}
    for tm in times:
        top, below, bot = string(t, tm)
        dtr, dve = _top_segment(top, below)
        tr += dtr
        ve += dve
        ten += top[3]
        c = [bot[i] - top[i] for i in range(3)]
        lc = math.sqrt(sum(v * v for v in c))
        for i in range(3):
            chord[i] += c[i] / lc
        for k in off:
            sk = string(k, tm)
            if sk is not None:
                off[k] += sk[2][1] - sk[0][1]
    chord = [v / n for v in chord]
    swing = math.degrees(math.atan2(math.hypot(chord[0], chord[1]), -chord[2]))
    return {"transverse": tr / n, "vertical": ve / n, "tension": ten / n, "chord": chord, "swing": swing,
            "samples": len(times), "t_end": t_end, "EA": case["EA"],
            "offset": off[t] / n, "offset_north": off[t - 1] / n, "offset_south": off[t + 1] / n}


def conductor_weight_per_length(air_density):
    """Bundle weight per length less the displaced air's (N/m), as the model applies it."""
    d = site.SUBCONDUCTORS * site.SUB_DIAMETER
    return (site.SUBCONDUCTORS * site.SUB_MASS - air_density * math.pi * d * d / 4.0) * site.G


def weight_span(phase):
    """Horizontal distance (m) between the low points either side of 16/4 (Kadaba Fig. 9)."""
    south = site.LOW_SOUTH_CENTRAL if phase == "central" else site.LOW_SOUTH_OUTER
    return site.LOW_NORTH + south


def weight_arc(phase, EA):
    """Unstretched length (m) of conductor between the low points either side of 16/4: the
    catenary's arc (a = 1392.6 m) over 1 + H / EA, the strain at the low points. MoorDyn puts the
    weight on the unstretched length; the arc is 0.38 % (outer) and 0.46 % (central) longer than
    the horizontal distance."""
    a = site.solve_catenary_parameter()
    south = site.LOW_SOUTH_CENTRAL if phase == "central" else site.LOW_SOUTH_OUTER
    arc = a * (math.sinh(site.LOW_NORTH / a) + math.sinh(south / a))
    return arc / (1.0 + bundle_horizontal_tension() / EA)


def wind_arc(phase):
    """Half the arc lengths (m) of the spans either side of 16/4 in still air (the catenary of
    moro_site, a = 1392.6 m): the drag acts on the arc, 0.36 % longer than the chords for the outer
    phases."""
    a = site.solve_catenary_parameter()
    south = site.LOW_SOUTH_CENTRAL if phase == "central" else site.LOW_SOUTH_OUTER
    arc_n = a * (math.sinh(site.LOW_NORTH / a) + math.sinh((site.SPAN_NORTH - site.LOW_NORTH) / a))
    arc_s = a * (math.sinh(south / a) + math.sinh((site.SPAN_SOUTH - south) / a))
    return 0.5 * (arc_n + arc_s)


def bundle_horizontal_tension():
    """The bundle's horizontal tension in still air (N), a w with a from moro_site."""
    return site.solve_catenary_parameter() * site.SUBCONDUCTORS * site.SUB_MASS * site.G


def expected_vertical(phase, air_density, insulator_mass, EA):
    """Still-air vertical load at the string's top segment (N): the conductor between the low points
    (weight_arc) plus three quarters of the string (the top node's quarter is not in the segment's
    tension), both less the displaced air's weight, as MoorDyn applies it."""
    string = (insulator_mass - air_density * math.pi * STRING_DIAMETER ** 2 / 4.0 * site.STRING_LENGTH) * site.G
    top_share = 1.0 / (2.0 * STRING_SEGMENTS)
    return conductor_weight_per_length(air_density) * weight_arc(phase, EA) + (1.0 - top_share) * string


def string_drag(speed, direction, air_density, chord):
    """Sideways (y, positive east) drag (N) of the whole string, MoorDyn's normal drag
    0.5 rho Cd D L |u_n| u_n on the wind's component u_n normal to the string's chord."""
    ux, uy = site.wind_vector(direction, speed)
    u = (ux, uy, 0.0)
    along = sum(u[i] * chord[i] for i in range(3))
    un = [u[i] - along * chord[i] for i in range(3)]
    mag = math.sqrt(sum(v * v for v in un))
    return 0.5 * air_density * STRING_DRAG_COEFFICIENT * STRING_DIAMETER * site.STRING_LENGTH * mag * un[1]


def expected_transverse(speed, direction, cd, air_density, s, phase):
    """Steady transverse load at the string's top segment (N, positive east), for the string state s
    of read_string:
    - the drag of the wind normal to the line, 0.5 rho Cd d (V cos yaw)^2 per length, on half the arc
      of each span either side (wind_arc);
    - three quarters of the string's drag (string_drag, on the run's chord);
    - the pull of the bundle's horizontal tension H where the neighbouring strings' bottoms stand
      further across than 16/4's: H (dy_north / span_north + dy_south / span_south), a dead end's
      dy being 0. Their wind and weight spans differ from 16/4's, so they swing about 1 deg more
      (about 1 % of the load).
    The conductor's drag is taken on the wind normal to the line in plan; MoorDyn takes it normal to
    each sloping segment, which adds 0.2 % to 0.6 % at yaws of 35 to 53 deg."""
    q = 0.5 * air_density * speed * speed
    d = site.SUBCONDUCTORS * site.SUB_DIAMETER
    ux, uy = site.wind_vector(direction, speed)
    sign = 1.0 if uy >= 0.0 else -1.0
    cy = math.cos(math.radians(site.yaw(direction)))
    conductor = sign * q * cd * d * cy * cy * wind_arc(phase)
    top_share = 1.0 / (2.0 * STRING_SEGMENTS)
    pull = bundle_horizontal_tension() * ((s["offset_north"] - s["offset"]) / site.SPAN_NORTH
                                          + (s["offset_south"] - s["offset"]) / site.SPAN_SOUTH)
    return conductor + (1.0 - top_share) * string_drag(speed, direction, air_density, s["chord"]) + pull
