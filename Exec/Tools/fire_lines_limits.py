#!/usr/bin/env python3
"""Damage limits and type labels of each line: the temperatures above which fire_lines_fragility.py and
fire_lines_plot.py flag a wire or a tower's steel, and the names under which fire_lines_fragility.py pools lines.

    fire_lines_limits.py lines_config.json lines_meta.json     # exit 1 if their lines, limits or labels differ

Two optional keys per line of lines_config.json, which fire_lines_towers.py copies to lines_meta.json:
  wire_limit_C    conductor temperature, in (0, 660] C; default 100, a chosen value. 660 C, where aluminium melts,
                  only bounds the input: wires lose strength at far lower temperatures
  steel_limit_C   tower steel temperature, in (0, 1200) C (the run stops at 1200 C, the end of EN 1993-1-2
                  Table 3.1); default 400, above which k_y < 1 there. Only for a line with frame towers: no other
                  has a steel temperature.
A flag is raised above the limit, not at it; the csv files give the temperatures to 0.01 C. The limits are damage
flags, not operating limits or ratings, and the run does not use them: an existing run can be post-processed again
with other limits.
Two more optional keys per line, copied the same way:
  wire_type       a name for the line's wire, for example ACSR/Drake: 1 to 40 printable characters (plain spaces
                  only), no comma, no dollar sign, no space at either end. Names are compared as written:
                  ACSR/Drake and acsr/drake are two types
  tower_type      a name for the line's towers, with the same rules. Only for a line with frame towers.
fire_lines_fragility.py fits one curve per type and limit: lines with the same label and the same limit share a
curve, whatever their case. The labels are names only. The run does not read them, and fire_lines_towers.py
writes the same conductor and tower inputs for every line, so a label must describe what the deck holds.
tower_type here is not the deck's conductors.<line>.tower_type, and wire_type is not checked against
Structures/Tools/wire_types.
"""
import json, sys

# key: (default, upper bound, whether the bound itself is allowed), deg C
KEYS = {"wire_limit_C": (100.0, 660.0, True), "steel_limit_C": (400.0, 1200.0, False)}
# the type labels; a line without one has the value None
TYPES = ("wire_type", "tower_type")
TYPE_MAX = 40
# every other key of a line, in lines_config.json and in lines_meta.json (fire_lines_towers.py)
CONFIG_KEYS = ("name", "osm_way", "box_m", "min_span_m", "frames")
META_KEYS = ("name", "way", "voltage", "osm_name", "pts", "heights", "frames", "spans", "clearance", "clearance_fire_terrain")


def error(line):
    """What is wrong with the limits of one line's entry, or None."""
    for key, (_, top, closed) in KEYS.items():
        if key not in line:
            continue
        v = line[key]
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not (0 < v < top or (closed and v == top)):
            return f"{key} must be a number in (0, {top:g}{']' if closed else ')'} deg C"
    if "steel_limit_C" in line and line.get("frames") is not True:
        return "steel_limit_C needs frames = true (a line without frame towers has no steel temperature)"
    for key in TYPES:
        if key not in line:
            continue
        v = line[key]
        # a comma would split a csv field and a dollar sign starts mathematics in a figure's legend
        if (not isinstance(v, str) or not 1 <= len(v) <= TYPE_MAX or v != v.strip() or "," in v or "$" in v
                or not v.isprintable()):
            return (f"{key} must be a name of 1 to {TYPE_MAX} printable characters (plain spaces only), without a "
                    "comma, a dollar sign or a space at either end")
    if "tower_type" in line and line.get("frames") is not True:
        return "tower_type needs frames = true (a line without frame towers has no tower in the fragility fit)"
    return None


def read(meta, source, keys=META_KEYS):
    """{line name: {key: limit in deg C, or type label or None}} from the entries of lines_meta.json, or of lines_config.json with
    keys = CONFIG_KEYS; ValueError if one is wrong."""
    if not isinstance(meta, list) or not all(isinstance(m, dict) and isinstance(m.get("name"), str) for m in meta):
        raise ValueError(f"{source}: must be a list of lines, each with a name")
    out = {}
    for m in meta:
        # the file may be edited by hand, so a misspelt limit must not pass for a default
        unknown = sorted(k for k in m if k not in keys and k not in KEYS and k not in TYPES)
        e = f"unknown key(s) {unknown}" if unknown else error(m)
        if e:
            raise ValueError(f"{source}: line {m['name']}: {e}")
        if m["name"] in out:
            raise ValueError(f"{source}: line {m['name']} is there twice")
        out[m["name"]] = {key: float(m.get(key, k[0])) for key, k in KEYS.items()}
        out[m["name"]].update((key, m.get(key)) for key in TYPES)
    return out


def load(fn):
    """The entries of a lines_meta.json file and their limits and type labels; ValueError, naming the file, if it is wrong."""
    try:
        with open(fn, encoding="utf-8") as f:
            meta = json.load(f)
    except (OSError, ValueError) as e:
        raise ValueError(f"{fn}: {e}") from e
    return meta, read(meta, fn)


def distinct(limits, key):
    """[(limit, [names])], lowest limit first."""
    by_value = {}
    for name, lim in limits.items():
        by_value.setdefault(lim[key], []).append(name)
    return sorted(by_value.items())


def compare(config, meta):
    """Stop (ValueError) when lines_config.json and lines_meta.json differ in their lines, limits or type labels."""
    try:
        with open(config, encoding="utf-8") as f:
            cfg = json.load(f)
    except (OSError, ValueError) as e:
        raise ValueError(f"{config}: {e}") from e
    if not isinstance(cfg, dict) or "lines" not in cfg:
        raise ValueError(f"{config}: must be an object with the key lines")
    want, have = read(cfg["lines"], config, CONFIG_KEYS), load(meta)[1]
    for a, fa, b, fb in ((want, config, have, meta), (have, meta, want, config)):
        if set(a) - set(b):
            raise ValueError(f"line {', '.join(sorted(set(a) - set(b)))} is in {fa} and not in {fb}")
    for name, lim in want.items():
        for key, v in lim.items():
            if have[name][key] != v:
                say = lambda x: "not set" if x is None else f"{x:g}" if key in KEYS else json.dumps(x)
                raise ValueError(f"line {name}: {key} is {say(v)} in {config} and {say(have[name][key])} in {meta}; "
                                 "give both files the same value")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__.split("\n\n")[1])
    try:
        compare(sys.argv[1], sys.argv[2])
    except ValueError as err:
        sys.exit(str(err))
