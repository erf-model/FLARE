#!/usr/bin/env python3
"""Fragility ensemble driver for the conductor model (standard library only).

From one base deck and a plan (wind-speed stripes x wind directions x gust seeds) this script

  1. writes one run directory per member under <output_dir>/members, each with a deck that differs
     from the base deck only in the inputs listed for it in <output_dir>/manifest.json, with
     conductors.intensity_measure = wind switched on;
  2. runs the members one after another (subcommand run), waiting for a quiet machine before each
     run and pausing the run while the machine is busy; a member that finished is not run again;
     with the plan key spinup each distinct flow first runs once without the structure model under
     <output_dir>/spinup, and its members restart from that checkpoint;
  3. gathers every member's conductors/demand_table.csv and conductors/intensity.csv into two long
     tables keyed by member, stripe, direction and seed (subcommand collect), and lists every member
     that failed, did not run or lacks a table in members_status.csv; the failure logs
     (breaks.dat, tower_failures.dat, failures.dat) are gathered the same way, and
     damage_table_all.csv holds one damage summary per member.

    python3 fragility_ensemble.py run --plan plan.json --dry-run
    python3 fragility_ensemble.py run --plan plan.json --exe <build>/Exec/erf_exec --ranks 2
    python3 fragility_ensemble.py collect --plan plan.json

How a member's wind is set is described in README.md beside this file and in
Docs/sphinx_doc/theory/Conductors.rst ("An ensemble of runs for fragility curves").
"""
import argparse
import csv
import hashlib
import json
import math
import os
import shlex
import shutil
import signal
import subprocess
import sys
import time

TOOL = "fragility_ensemble"
MANIFEST_FORMAT = 1
MANIFEST = "manifest.json"
STATUS = "member_status.json"
RUN_LOG = "run.log"
LOCK = "run.lock"
DEMAND_ALL = "demand_table_all.csv"
INTENSITY_ALL = "intensity_all.csv"
STATUS_ALL = "members_status.csv"
KEY_COLUMNS = ("member", "stripe", "nominal_direction", "seed")
PLAN_KEYS = ("base_deck", "output_dir", "speeds", "directions", "seeds", "reference_height",
             "side_type", "inputs", "support_files", "spinup")
SIDE_TYPES = ("SlipWall", "NoSlipWall", "Symmetry")
# inputs the members' wind is derived from: a plan that set them would run another wind than the manifest's
DRIVER_KEYS = ("conductors.intensity_measure", "conductors.prescribed_velocity", "erf.init_type",
               "erf.input_sounding_file", "geometry.is_periodic", "geometry.prob_lo", "geometry.prob_hi",
               "amr.n_cell", "amr.restart", "erf.restart", "erf.input_bndry_planes", "erf.abl_driver_type",
               "erf.sounding_type")
LATERAL_FACES = ("xlo", "xhi", "ylo", "yhi")
MAX_SPEED = 150.0      # m/s: above any wind a line is designed for
MAX_MEMBERS = 100000
MAX_SPINUP_STEPS = 100000000
SPINUP_DIR = "spinup"
# the keys a spin-up leaves out: it runs the flow alone, so its checkpoint holds no conductor state and
# every member's lines start afresh at the restart (a checkpoint with conductor state would hand every
# member the spin-up's peaks, first exceedances and failure logs)
SPINUP_CHECK_KEYS = ("erf.check_int", "erf.check_per", "amr.check_int", "amr.check_per")
SPINUP_DROPPED = ("conductors.", "erf.structures.")
# the failure logs a member may write (whitespace tables), with the header each must have
FAILURE_LOGS = (("breaks", "breaks.dat", ("time", "line", "released", "component", "tension"), "breaks_all.csv"),
                ("tower_failures", "tower_failures.dat", ("time", "tower", "component", "releases"),
                 "tower_failures_all.csv"),
                ("failures", "failures.dat", ("time", "kind", "component", "demand", "capacity", "ratio"),
                 "failures_all.csv"))
DAMAGE_ALL = "damage_table_all.csv"
DAMAGE_COLUMNS = ("max_peak_ratio", "components_exceeded", "failures_log", "failures", "breaks_log",
                  "lines_released", "releases", "tower_log", "towers_lost")
PARALLEL = 1.0e-12     # a direction cosine below this is a wind along the face


class Stop(Exception):
    """An input the driver refuses; the message names the option."""


def stop(message):
    raise Stop(message)


def fmt(x):
    """A number as the decks and wind files carry it: 10 significant digits, no negative zero."""
    s = "%.10g" % x
    return "0" if float(s) == 0.0 else s


def read_text(path):
    """A text file as the driver reads every file: UTF-8, any other byte kept as it is."""
    with open(path, encoding="utf-8", errors="surrogateescape", newline=None) as f:
        return f.read()


def write_text(path, text):
    with open(path, "w", encoding="utf-8", errors="surrogateescape") as f:
        f.write(text)


def is_number(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


# ---------------------------------------------------------------------------------------------
# The deck: AMReX ParmParse text, one "key = value" per line, FILE = <name> includes read in place
# ---------------------------------------------------------------------------------------------

def split_comment(text):
    quote = None
    for i, ch in enumerate(text):
        if quote:
            if ch == quote:
                quote = None
        elif ch == '"':
            quote = ch
        elif ch == "#":
            return text[:i], text[i:]
    return text, ""


def tokens_of(value):
    lex = shlex.shlex(value, posix=True)
    lex.whitespace_split, lex.quotes, lex.commenters, lex.escape = True, '"', "", ""
    try:
        return list(lex)
    except ValueError:
        stop("cannot read the value '%s' (unbalanced quotes)" % value)


class Deck:
    """The lines of a deck in order, each [key, value, text]; key is None for a comment or a blank."""

    def __init__(self, path):
        self.path = path
        self.directory = os.path.dirname(os.path.abspath(path))
        self.lines = []
        self._read(os.path.abspath(path), [])

    def _read(self, path, parents):
        if path in parents:
            stop("base_deck: %s includes itself through FILE" % path)
        try:
            raw = read_text(path).splitlines()
        except OSError as e:
            stop("base_deck: cannot read %s (%s)" % (path, e.strerror))
        for text in raw:
            body, _ = split_comment(text)
            if not body.strip():
                self.lines.append([None, None, text])
                continue
            key, sep, value = body.partition("=")
            key, value = key.strip(), value.strip()
            if not sep or not key or len(key.split()) != 1 or "=" in split_quoted(value):
                stop("base_deck: cannot read the line '%s' of %s: the driver needs one 'key = value' per line"
                     % (text.strip(), path))
            if key == "FILE":
                names = tokens_of(value)
                if len(names) != 1:
                    stop("base_deck: FILE needs one file name in %s" % path)
                self.lines.append([None, None, "# %s: the lines of %s" % (TOOL, names[0])])
                self._read(os.path.join(os.path.dirname(path), names[0]), parents + [path])
            else:
                self.lines.append([key, value, text])

    def get(self, key):
        """The value of the last line that sets key (the one ParmParse's query returns), or None."""
        found = None
        for k, v, _ in self.lines:
            if k == key:
                found = v
        return found

    def tokens(self, key):
        v = self.get(key)
        return None if v is None else tokens_of(v)

    def keys_under(self, prefix):
        """{sub: value} of the keys prefix.sub, in the deck's order."""
        out = {}
        for k, v, _ in self.lines:
            if k is not None and k.startswith(prefix + "."):
                out[k[len(prefix) + 1:]] = v
        return out

    def text_with(self, changes):
        """The deck's text with changes {key: value, or None to remove the key} applied: the first
        line of a changed key is rewritten in place, its other lines are dropped, and keys the deck
        does not have are added at the end."""
        out, done = [], set()
        for k, _, text in self.lines:
            if k is None or k not in changes:
                out.append(text)
            elif changes[k] is not None and k not in done:
                out.append("%s = %s" % (k, changes[k]))
                done.add(k)
        new = [k for k in changes if changes[k] is not None and k not in done]
        if new:
            out.append("")
            out.append("# set by %s" % TOOL)
            out.extend("%s = %s" % (k, changes[k]) for k in new)
        return "\n".join(out) + "\n"


def split_quoted(value):
    """value with its quoted parts removed, to look for a second '=' outside quotes."""
    out, quote = [], None
    for ch in value:
        if quote:
            if ch == quote:
                quote = None
        elif ch == '"':
            quote = ch
        else:
            out.append(ch)
    return "".join(out)


def same_value(a, b):
    """Two deck values are the same when their tokens are (quotes aside), numbers compared as numbers."""
    if a is None or b is None:
        return a is b
    ta, tb = tokens_of(a), tokens_of(b)
    if len(ta) != len(tb):
        return False
    for x, y in zip(ta, tb):
        if x == y:
            continue
        try:
            if float(x) != float(y):
                return False
        except ValueError:
            return False
    return True


# ---------------------------------------------------------------------------------------------
# The wind files: ERF's input sounding (z theta qv u v under a header line), the profile of
# <face>.dirichlet_file (z u v w [theta]) and the profile of <face>.inflow_profile_file, whose
# columns ERF reads from a '# z ...' header (z u v w T tke in any order; theta for T, k for tke)
# or, without one, as z u v T (4 columns) or z u v T tke (5 columns)
# ---------------------------------------------------------------------------------------------

INFLOW_FILE_COLUMNS = {"z": "z", "u": "u", "v": "v", "w": "w", "t": "T", "theta": "T", "tke": "tke", "k": "tke"}


def inflow_file_columns(raw, path, option):
    """{column name: index} of an inflow_profile_file, by ERF's rules (ERF_InflowProfile.cpp)."""
    cols = None
    seen_data = False
    for text in raw:
        tok = text.split()
        if not tok:
            continue
        if tok[0].startswith("#"):
            words = (" ".join(tok)[1:]).lower().split()
            if not words or words[0] != "z":
                continue
            if cols is not None or seen_data:
                stop("%s: the '# z ...' column header of %s must come once, before the data" % (option, path))
            cols = {}
            for i, w in enumerate(words):
                if w not in INFLOW_FILE_COLUMNS:
                    stop("%s: unknown column '%s' in the header of %s (accepted: z u v w T tke)" % (option, w, path))
                if INFLOW_FILE_COLUMNS[w] in cols:
                    stop("%s: column '%s' appears twice in the header of %s" % (option, w, path))
                cols[INFLOW_FILE_COLUMNS[w]] = i
            continue
        seen_data = True
        if cols is None:
            if len(tok) == 4:
                cols = {"z": 0, "u": 1, "v": 2, "T": 3}
            elif len(tok) == 5:
                cols = {"z": 0, "u": 1, "v": 2, "T": 3, "tke": 4}
            else:
                stop("%s: %s has no '# z ...' header and %d columns; ERF reads such a table as z u v T "
                     "(4 columns) or z u v T tke (5)" % (option, path, len(tok)))
    if cols is not None and not all(c in cols for c in ("z", "u", "v")):
        stop("%s: the columns of %s must include z, u and v" % (option, path))
    return cols or {"z": 0, "u": 1, "v": 2}


class WindFile:
    def __init__(self, path, kind, option):
        """kind: "sounding", "profile" (a dirichlet_file) or "inflow_file" (an inflow_profile_file)."""
        self.path, self.kind = path, kind
        self.rows = []      # [tokens, z, u, v] or [None, text] for a line kept as it is
        try:
            self.text = read_text(path)
            raw = self.text.splitlines()
        except OSError as e:
            stop("%s: cannot read %s (%s)" % (option, path, e.strerror))
        if kind == "sounding":
            self.cols = {"z": 0, "u": 3, "v": 4}
        elif kind == "profile":
            self.cols = {"z": 0, "u": 1, "v": 2, "w": 3}
        else:
            self.cols = inflow_file_columns(raw, path, option)
        need = 5 if kind == "sounding" else (4 if kind == "profile" else max(self.cols.values()) + 1)
        header_left = 1 if kind == "sounding" else 0
        last_z = None
        for text in raw:
            tok = text.split()
            if not tok or tok[0].startswith("#"):
                self.rows.append([None, text])
                continue
            if header_left:
                header_left -= 1
                self.rows.append([None, text])
                continue
            try:
                z, u, v = (float(tok[self.cols[c]]) for c in ("z", "u", "v"))
            except (ValueError, IndexError):
                stop("%s: cannot read the row '%s' of %s (%d columns expected)" % (option, text.strip(), path, need))
            if len(tok) < need:
                stop("%s: the row '%s' of %s has fewer than %d columns" % (option, text.strip(), path, need))
            if kind == "inflow_file":
                # ERF's reader: every row has exactly the table's columns, all numbers, T > 0, tke >= 0
                if len(tok) != len(self.cols):
                    stop("%s: the row '%s' of %s has %d columns; its table has %d"
                         % (option, text.strip(), path, len(tok), len(self.cols)))
                try:
                    vals = [float(t) for t in tok]
                except ValueError:
                    stop("%s: the row '%s' of %s is not all numbers" % (option, text.strip(), path))
                if not all(math.isfinite(x) for x in vals):
                    stop("%s: the row '%s' of %s is not finite" % (option, text.strip(), path))
                if "T" in self.cols and not vals[self.cols["T"]] > 0.0:
                    stop("%s: the row '%s' of %s has T <= 0" % (option, text.strip(), path))
                if "tke" in self.cols and vals[self.cols["tke"]] < 0.0:
                    stop("%s: the row '%s' of %s has a negative tke" % (option, text.strip(), path))
            if not all(math.isfinite(x) for x in (z, u, v)):
                stop("%s: the row '%s' of %s is not finite" % (option, text.strip(), path))
            if last_z is not None and z <= last_z:
                stop("%s: the heights of %s must increase" % (option, path))
            last_z = z
            self.rows.append([tok, z, u, v])
        self.data = [r for r in self.rows if r[0] is not None]
        if not self.data:
            stop("%s: %s holds no wind rows" % (option, path))
        if kind == "inflow_file" and len(self.data) < 2:
            stop("%s: %s needs at least two heights, as ERF does" % (option, path))

    def at(self, height):
        """(u, v) at height by linear interpolation between the rows."""
        d = self.data
        if height < d[0][1] or height > d[-1][1]:
            stop("reference_height must be in [%s, %s] m, the heights of %s; got %s"
                 % (fmt(d[0][1]), fmt(d[-1][1]), self.path, fmt(height)))
        for lo, hi in zip(d, d[1:]):
            if height <= hi[1]:
                if lo[1] < height < hi[1] and math.hypot(lo[2], lo[3]) == 0.0:
                    stop("reference_height = %s m lies between the row at %s m, where the wind is zero, and the row "
                         "at %s m of %s: the rows do not resolve the profile there, so give a height from %s m up"
                         % (fmt(height), fmt(lo[1]), fmt(hi[1]), self.path, fmt(hi[1])))
                w = (height - lo[1]) / (hi[1] - lo[1])
                return lo[2] + w * (hi[2] - lo[2]), lo[3] + w * (hi[3] - lo[3])
        return d[-1][2], d[-1][3]   # a single row at that height

    def text_with(self, factor, cosr, sinr):
        """The file with every row's horizontal wind turned by the rotation and all three
        components multiplied by factor, and a tke column by factor squared; the other columns
        (theta, qv) and lines are kept as they are."""
        if factor == 1.0 and cosr == 1.0 and sinr == 0.0:
            return self.text
        out = []
        for r in self.rows:
            if r[0] is None:
                out.append(r[1])
                continue
            tok = list(r[0])
            tok[self.cols["u"]], tok[self.cols["v"]] = (fmt(c) for c in turned(r[2], r[3], factor, cosr, sinr))
            if "w" in self.cols:
                tok[self.cols["w"]] = fmt(factor * float(tok[self.cols["w"]]))
            if "tke" in self.cols:
                tok[self.cols["tke"]] = fmt(factor * factor * float(tok[self.cols["tke"]]))
            out.append(" ".join(tok))
        return "\n".join(out) + "\n"


    def max_speed(self):
        return max(math.hypot(r[2], r[3]) for r in self.data)


def turned(u, v, factor, cosr, sinr):
    """(u, v) turned and scaled; a component that is round-off of the speed is zero."""
    a, b = factor * (cosr * u - sinr * v), factor * (sinr * u + cosr * v)
    tiny = 1.0e-12 * math.hypot(a, b)
    return (0.0 if abs(a) <= tiny else a), (0.0 if abs(b) <= tiny else b)


def rotation(degrees):
    """(cos, sin) of an angle in degrees, exact at multiples of 90."""
    quarter = degrees / 90.0
    if quarter == round(quarter):
        return ((1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0))[int(round(quarter)) % 4]
    a = math.radians(degrees)
    return math.cos(a), math.sin(a)


def direction_of(u, v):
    """Degrees from +x towards +y of the direction the wind blows towards, in (-180, 180]."""
    return math.degrees(math.atan2(v, u))


# ---------------------------------------------------------------------------------------------
# The plan
# ---------------------------------------------------------------------------------------------

def deck_value(key, x):
    """A plan value as deck text."""
    if isinstance(x, bool):
        return "true" if x else "false"
    if is_number(x):
        return repr(x)
    if isinstance(x, str) and x.strip() and not any(c in x for c in "\n#="):
        return x.strip()
    if isinstance(x, list) and x and all(is_number(i) or (isinstance(i, str) and i.strip()) for i in x):
        return " ".join(deck_value(key, i) for i in x)
    stop("inputs: the value of %s must be a number, true or false, a string (without '#' or '=') or a list of them"
         % key)


def read_inputs(where, d):
    if not isinstance(d, dict):
        stop("%s must be an object of deck inputs, {\"key\": value}" % where)
    out = {}
    for k, v in d.items():
        if not k or len(k.split()) != 1 or "=" in k or k == "FILE":
            stop("%s: '%s' is not a deck key" % (where, k))
        out[k] = deck_value(k, v)
    return out


class Plan:
    def __init__(self, path):
        self.path = os.path.abspath(path)
        self.directory = os.path.dirname(self.path)
        try:
            with open(self.path) as f:
                p = json.load(f)
        except OSError as e:
            stop("--plan: cannot read %s (%s)" % (path, e.strerror))
        except ValueError as e:
            stop("--plan: %s is not JSON (%s)" % (path, e))
        if not isinstance(p, dict):
            stop("--plan: %s must hold one JSON object" % path)
        unknown = sorted(k for k in p if k not in PLAN_KEYS)
        if unknown:
            stop("--plan: unknown key(s) %s; the plan's keys are %s" % (", ".join(unknown), ", ".join(PLAN_KEYS)))

        self.base_deck = p.get("base_deck")
        if not isinstance(self.base_deck, str) or not self.base_deck.strip():
            stop("base_deck must name the base deck (a path relative to the plan)")
        self.output_dir = p.get("output_dir", "ensemble")
        if not isinstance(self.output_dir, str) or not self.output_dir.strip():
            stop("output_dir must name a directory (a path relative to the plan)")

        speeds = p.get("speeds")
        if not isinstance(speeds, list) or not speeds:
            stop("speeds must be a list of at least one wind speed (m/s)")
        self.speeds, self.speed_inputs = [], []
        for s in speeds:
            extra = {}
            if isinstance(s, dict):
                bad = sorted(k for k in s if k not in ("speed", "inputs"))
                if bad:
                    stop("speeds: unknown key(s) %s in a stripe; a stripe is a number or {\"speed\": .., \"inputs\": {..}}"
                         % ", ".join(bad))
                extra = read_inputs("speeds: a stripe's inputs", s.get("inputs", {}))
                s = s.get("speed")
            if not is_number(s) or not 0.0 < s <= MAX_SPEED:
                stop("speeds must be in (0, %s] m/s, got %s" % (fmt(MAX_SPEED), json.dumps(s)))
            if float(s) in self.speeds:
                stop("speeds: %s m/s is listed twice" % fmt(s))
            self.speeds.append(float(s))
            self.speed_inputs.append(extra)

        self.directions = None
        if "directions" in p:
            d = p["directions"]
            if not isinstance(d, list) or not d:
                stop("directions must be a list of at least one direction (degrees)")
            self.directions = []
            for x in d:
                if not is_number(x) or not -180.0 < x <= 180.0:
                    stop("directions must be in (-180, 180] degrees (the direction the wind blows towards, from +x "
                         "towards +y), got %s" % json.dumps(x))
                if float(x) in self.directions:
                    stop("directions: %s degrees is listed twice" % fmt(x))
                self.directions.append(float(x))

        self.seeds = None
        if "seeds" in p:
            s = p["seeds"]
            if not isinstance(s, list) or not s:
                stop("seeds must be a list of at least one gust seed")
            for x in s:
                if not isinstance(x, int) or isinstance(x, bool) or not 0 <= x <= 2147483647:
                    stop("seeds must be integers in [0, 2147483647], got %s" % json.dumps(x))
            if len(set(s)) != len(s):
                stop("seeds: a seed is listed twice")
            self.seeds = list(s)

        self.reference_height = p.get("reference_height")
        if self.reference_height is not None and (not is_number(self.reference_height)
                                                  or not 0.0 < self.reference_height <= 500.0):
            stop("reference_height must be in (0, 500] m, got %s" % json.dumps(self.reference_height))

        self.side_type = p.get("side_type")
        if self.side_type is not None and self.side_type not in SIDE_TYPES:
            stop("side_type must be one of %s, got %s" % (", ".join(SIDE_TYPES), json.dumps(self.side_type)))

        self.inputs = read_inputs("inputs", p.get("inputs", {}))

        files = p.get("support_files", [])
        if not isinstance(files, list) or not all(isinstance(f, str) and f.strip() for f in files):
            stop("support_files must be a list of file names (paths relative to the base deck)")
        for f in files:
            if os.path.isabs(f) or ".." in f.replace("\\", "/").split("/"):
                stop("support_files: '%s' must lie in the base deck's directory or below it" % f)
        if len(set(files)) != len(files):
            stop("support_files: a file is listed twice")
        self.support_files = list(files)

        self.spinup = None
        if "spinup" in p:
            s = p["spinup"]
            if not isinstance(s, dict) or sorted(s) != ["max_step"]:
                stop("spinup must be {\"max_step\": n}: the steps each stripe's flow runs alone before its members "
                     "restart from it")
            n = s["max_step"]
            if not isinstance(n, int) or isinstance(n, bool) or not 1 <= n <= MAX_SPINUP_STEPS:
                stop("spinup: max_step must be an integer in [1, %d], got %s" % (MAX_SPINUP_STEPS, json.dumps(n)))
            self.spinup = n

        n = len(self.speeds) * len(self.directions or [0]) * len(self.seeds or [0])
        if n > MAX_MEMBERS:
            stop("speeds x directions x seeds gives %d members; at most %d" % (n, MAX_MEMBERS))

    def path_of(self, name):
        return os.path.normpath(os.path.join(self.directory, name))


# ---------------------------------------------------------------------------------------------
# The members
# ---------------------------------------------------------------------------------------------

def name_tag(x):
    return fmt(x).replace("-", "m").replace(".", "p")


def lateral_faces(deck):
    """The x and y faces of the dimensions that are not periodic: [(dimension, low face, high face)]."""
    per = deck.tokens("geometry.is_periodic") or ["0", "0", "0"]
    try:
        flags = [int(t) for t in per[:2]]
    except ValueError:
        stop("base_deck: cannot read geometry.is_periodic = %s" % " ".join(per))
    if len(flags) < 2:
        stop("base_deck: geometry.is_periodic needs a value per dimension")
    return [(d, lo, hi) for d, (lo, hi) in enumerate((("xlo", "xhi"), ("ylo", "yhi"))) if flags[d] == 0]


def face_type(deck, face):
    t = deck.tokens(face + ".type")
    if not t:
        stop("base_deck: %s.type is not set" % face)
    return t[0]


def digest(text):
    return hashlib.sha256(text.encode("utf-8", "surrogateescape")).hexdigest()


class Ensemble:
    """The base deck read against the plan, and the members it gives."""

    def __init__(self, plan):
        self.plan = plan
        self.deck = Deck(plan.path_of(plan.base_deck))
        deck = self.deck
        self.deck_name = os.path.basename(deck.path)
        self.diagnostics_dir = (deck.tokens("conductors.diagnostics_dir") or ["conductors"])[0]
        if os.path.isabs(self.diagnostics_dir) or ".." in self.diagnostics_dir.replace("\\", "/").split("/"):
            stop("base_deck: conductors.diagnostics_dir = %s must lie inside the run directory, or the members "
                 "would write their tables to one place" % self.diagnostics_dir)
        for where, given in [("inputs", plan.inputs)] + [("speeds: a stripe's inputs", e) for e in plan.speed_inputs]:
            for key in given:
                if key in DRIVER_KEYS + ("conductors.diagnostics_dir",):
                    stop("%s: %s cannot be given: the driver sets it or reads the base deck's" % (where, key))
        # an ensemble needs every member to run to its end: with failure_stop the model aborts at the first
        # capacity exceeded, the member counts as failed and the members with damage would drop out of the tables
        for where, given in [("base_deck", {"conductors.failure_stop": (deck.tokens("conductors.failure_stop")
                                                                         or ["false"])[0]}),
                             ("inputs", plan.inputs)] + [("speeds: a stripe's inputs", e) for e in plan.speed_inputs]:
            if "conductors.failure_stop" in given and \
                    str(given["conductors.failure_stop"]).strip().lower() not in ("false", "0"):
                stop("%s: conductors.failure_stop must be false in an ensemble: it aborts a member at the first "
                     "capacity exceeded, and the members that fail would be left out of every table" % where)
        model = deck.tokens("erf.structures.model")
        if plan.inputs.get("erf.structures.model", model and model[0]) != "conductors":
            stop("base_deck: %s does not set erf.structures.model = conductors" % plan.base_deck)

        self.files = {}          # member file name -> WindFile
        self.sounding = self.profile = None
        self.faces = lateral_faces(deck)
        self.template = {}
        if deck.get("conductors.prescribed_velocity") is not None:
            self.mode = "prescribed"
            if plan.reference_height is not None:
                stop("reference_height is not used with conductors.prescribed_velocity (the wind has no profile)")
            if plan.side_type is not None:
                stop("side_type is not used with conductors.prescribed_velocity (the flow's boundaries are not changed)")
            v = deck.tokens("conductors.prescribed_velocity")
            try:
                self.prescribed = [float(t) for t in v]
            except ValueError:
                self.prescribed = []
            if len(self.prescribed) != 3:
                stop("base_deck: conductors.prescribed_velocity needs three components")
            u0, v0 = self.prescribed[0], self.prescribed[1]
            self.reference_file = None
        else:
            self.mode = "sounding"
            self._read_sounding_mode()
            height = plan.reference_height if plan.reference_height is not None else 10.0
            self.reference_height = height
            ref = self.profile if self.profile is not None else self.sounding
            self.reference_file = os.path.basename(ref.path)
            u0, v0 = ref.at(height)
        self.base_speed = math.hypot(u0, v0)
        if self.base_speed <= 0.0:
            stop("base_deck: the base wind is zero%s, so it cannot be scaled to a stripe"
                 % ("" if self.mode == "prescribed" else " at reference_height"))
        self.base_direction = direction_of(u0, v0)

        gust = plan.inputs.get("conductors.gust_type", deck.get("conductors.gust_type") or "none")
        if plan.seeds is not None and tokens_of(gust) != ["random"]:
            stop("seeds need conductors.gust_type = random in the base deck or the plan's inputs (the seed is "
                 "conductors.gust_seed); the deck has gust_type = %s" % gust)
        for name in plan.support_files:
            if not os.path.isfile(os.path.join(deck.directory, name)):
                stop("support_files: %s is not a file in the base deck's directory" % name)
        # a file the deck names that stands beside it must reach the members
        for key, value, _ in deck.lines:
            if key is None:
                continue
            for tok in tokens_of(value):
                if os.path.basename(tok) in self.files or tok in plan.support_files:
                    continue
                if not tok.replace(".", "").replace("-", "").isdigit() and os.path.isfile(os.path.join(deck.directory, tok)):
                    stop("support_files: the base deck's %s names the file %s, which the members would lack; list it "
                         "in support_files" % (key, tok))
        self.sources = {self.deck_name: digest(deck.text_with({}))}
        for name, wind in self.files.items():
            self.sources[name] = digest(wind.text)
        for name in plan.support_files:
            with open(os.path.join(deck.directory, name), "rb") as f:
                self.sources[name] = hashlib.sha256(f.read()).hexdigest()
        self.members = self._members()
        self.spinups = self._spinups() if plan.spinup is not None else []

    def _spinups(self):
        """The spin-ups: members whose decks and wind files are the same once the conductor keys are left out
        (members that differ only in the gust seed) share one. Each member's deck restarts from its spin-up's
        checkpoint (amr.restart, a path relative to the member's directory)."""
        plan, deck = self.plan, self.deck
        if self.mode != "sounding":
            stop("spinup needs a flow to spin up: conductors.prescribed_velocity runs no flow")
        n = plan.spinup
        dropped = {k: None for k, _, _ in deck.lines if k is not None and k.startswith(SPINUP_DROPPED)}
        groups, order = {}, []
        for m in self.members:
            changes = {k: v for k, v in m["inputs"].items() if not k.startswith(SPINUP_DROPPED)}
            last = changes.get("max_step", deck.get("max_step"))
            try:
                last = int(last)
            except (TypeError, ValueError):
                last = None
            if last is None or last < 0:
                stop("spinup: %s needs a max_step >= 0 in the base deck or the plan's inputs (the member's last step), "
                     "got %s" % (m["member"], changes.get("max_step", deck.get("max_step"))))
            if last <= n:
                stop("spinup: max_step = %d must be below %s's max_step = %d (the member runs on from the spin-up's "
                     "checkpoint to its own max_step)" % (n, m["member"], last))
            for key in SPINUP_CHECK_KEYS:
                if key in changes:
                    stop("spinup: %s's inputs set %s; the driver sets the spin-up's checkpoint itself" % (m["member"], key))
            stop_time, dt = changes.get("stop_time", deck.get("stop_time")), changes.get("erf.fixed_dt",
                                                                                        deck.get("erf.fixed_dt"))
            try:
                stop_time, dt = float(stop_time), float(dt)
            except (TypeError, ValueError):
                stop_time = dt = None
            if stop_time is not None and math.isfinite(stop_time) and math.isfinite(dt) and dt > 0.0 \
                    and stop_time <= n * dt * (1.0 + 1e-9):
                stop("spinup: %s's stop_time = %s s ends at or before the spin-up's end (max_step %d x erf.fixed_dt %s s "
                     "= %s s): the spin-up would write no checkpoint at step %d, or the member would stop at once"
                     % (m["member"], fmt(stop_time), n, fmt(dt), fmt(n * dt), n))
            changes.update(dropped)
            changes.update({"max_step": str(n), "erf.check_int": str(n), "erf.check_per": None,
                            "amr.check_int": None, "amr.check_per": None})
            text = deck.text_with(changes)
            winds = {name: wind.text_with(*m["_wind"]) for name, wind in self.files.items()}
            key = digest(text + "".join(name + "\n" + winds[name] for name in sorted(winds)))
            if key not in groups:
                check = (deck.tokens("erf.check_file") or ["chk"])[0]
                check = tokens_of(changes["erf.check_file"])[0] if "erf.check_file" in changes else check
                if os.path.isabs(check) or ".." in check.replace("\\", "/").split("/"):
                    stop("spinup: erf.check_file = %s must lie inside the run directory, or the spin-ups would write "
                         "their checkpoints to one place" % check)
                digits = (tokens_of(changes["erf.file_name_digits"]) if "erf.file_name_digits" in changes
                          else deck.tokens("erf.file_name_digits")) or ["5"]
                try:
                    digits = int(digits[0])
                except ValueError:
                    stop("spinup: erf.file_name_digits = %s is not an integer" % digits[0])
                if not 1 <= digits <= 20:
                    stop("spinup: erf.file_name_digits = %d must be in [1, 20]" % digits)
                name = "u%0*d_s%s_d%s" % (max(3, len(str(len(self.members)))), len(order) + 1, name_tag(m["stripe"]),
                                          name_tag(m["nominal_direction"]))
                groups[key] = {"spinup": name, "directory": SPINUP_DIR + "/" + name, "max_step": n,
                               "checkpoint": "%s%0*d" % (check, digits, n),
                               "initial_checkpoint": "%s%0*d" % (check, digits, 0), "members": [], "_text": text, "_winds": winds}
                order.append(key)
            g = groups[key]
            g["members"].append(m["member"])
            m["spinup"] = g["spinup"]
            m["inputs"]["amr.restart"] = "../../%s/%s" % (g["directory"], g["checkpoint"])
        return [groups[k] for k in order]

    def _read_sounding_mode(self):
        deck, plan = self.deck, self.plan
        init = deck.tokens("erf.init_type") or [""]
        if init[0].lower() != "input_sounding":
            stop("base_deck: the driver sets the wind through erf.init_type = input_sounding or "
                 "conductors.prescribed_velocity; the deck has erf.init_type = %s" % (init[0] or "(not set)"))
        for key in ("erf.input_bndry_planes", "erf.abl_driver_type", "erf.sounding_type"):
            v = deck.tokens(key)
            if v and v[0].lower() not in ("0", "false", "none", "ideal"):
                stop("base_deck: %s = %s is not supported (the wind would not follow the scaled sounding)" % (key, v[0]))
        for key in ("erf.abl_pressure_grad", "erf.abl_geo_wind"):
            if deck.get(key) is not None:
                stop("base_deck: %s is not supported (a forcing the driver does not scale or turn)" % key)
        for where, given in [("inputs", plan.inputs)] + [("speeds: a stripe's inputs", e) for e in plan.speed_inputs]:
            for key in given:
                if key.split(".")[0] in LATERAL_FACES:
                    stop("%s: %s cannot be given: the driver sets the lateral faces from each member's direction"
                         % (where, key))
        for key in ("amr.restart", "erf.restart"):
            if deck.get(key) is not None:
                stop("base_deck: %s is not supported: a restart would start every member from the checkpoint's wind, "
                     "not from its stripe's" % key)
        names = deck.tokens("erf.input_sounding_file") or ["input_sounding"]
        if len(names) != 1:
            stop("base_deck: erf.input_sounding_file must name one file")
        self.sounding_key_value = names[0]
        self.sounding = WindFile(os.path.join(deck.directory, names[0]), "sounding", "base_deck")
        self.files[os.path.basename(names[0])] = self.sounding

        roles = {"inflow": [], "outflow": [], "side": []}
        for _, lo, hi in self.faces:
            for face in (lo, hi):
                t = face_type(deck, face)
                role = t.lower() if t.lower() in ("inflow", "outflow") else "side"
                if role == "side" and t.lower() not in [x.lower() for x in SIDE_TYPES]:
                    stop("base_deck: %s.type = %s is not supported; a lateral face must be Inflow, Outflow, %s or periodic"
                         % (face, t, ", ".join(SIDE_TYPES)))
                sub = deck.keys_under(face)
                sub.pop("type", None)
                roles[role].append((face, t, sub))
        for role, found in roles.items():
            for face, t, sub in found:
                if "velocity" in sub:
                    stop("base_deck: %s.velocity is not supported; give the inflow as %s.dirichlet_file or "
                         "%s.inflow_profile = file" % (face, face, face))
                # ERF takes the value file in lower case only, stops on inflow_profile together with
                # dirichlet_file and on inflow_profile = file without inflow_profile_file, and ignores
                # inflow_profile_file without inflow_profile = file (the driver stops on that too: it
                # would scale a file the run never reads)
                if "inflow_profile" in sub and tokens_of(sub["inflow_profile"])[0].strip('"') != "file":
                    stop("base_deck: %s.inflow_profile = %s is not supported; give the inflow as %s.dirichlet_file or "
                         "%s.inflow_profile = file" % (face, sub["inflow_profile"], face, face))
                if "inflow_profile" in sub and "dirichlet_file" in sub:
                    stop("base_deck: %s gives both inflow_profile and dirichlet_file, which ERF stops on" % face)
                if "inflow_profile" in sub and "inflow_profile_file" not in sub:
                    stop("base_deck: %s.inflow_profile = file needs %s.inflow_profile_file" % (face, face))
                if "inflow_profile_file" in sub and "inflow_profile" not in sub:
                    stop("base_deck: %s.inflow_profile_file is given without %s.inflow_profile = file; ERF would "
                         "ignore the file" % (face, face))
            if not found:
                continue
            first = found[0]
            for face, t, sub in found[1:]:
                if t.lower() != first[1].lower() or set(sub) != set(first[2]) \
                        or any(not same_value(sub[k], first[2][k]) for k in sub):
                    if role == "side" and plan.side_type is not None:
                        continue
                    stop("base_deck: the %s faces %s and %s carry different inputs, so the driver cannot tell which "
                         "to give a face that becomes %s%s" % (role, first[0], face, role,
                                                              "; give side_type" if role == "side" else ""))
            self.template[role] = (first[1], dict(first[2]))
        if plan.side_type is not None:
            self.template["side"] = (plan.side_type, {})
        if "inflow" in self.template:
            # the profile file: <face>.dirichlet_file (z u v w [theta]), or <face>.inflow_profile_file with
            # inflow_profile = file (over terrain ERF takes the second; its columns follow its header)
            key = "dirichlet_file" if "dirichlet_file" in self.template["inflow"][1] else "inflow_profile_file"
            name = self.template["inflow"][1].get(key)
            if name is not None:
                name = tokens_of(name)[0].strip('"')
                self.profile = WindFile(os.path.join(deck.directory, name),
                                        "profile" if key == "dirichlet_file" else "inflow_file", "base_deck")
                if os.path.basename(name) in self.files:
                    stop("base_deck: the inflow profile and the sounding have the same file name")
                self.files[os.path.basename(name)] = self.profile
                self.template["inflow"][1][key] = '"%s"' % os.path.basename(name)

    def _face_changes(self, direction, factor, cx, cy):
        """The boundary inputs of a member whose wind blows along (cx, cy): on each dimension that is
        not periodic the face the wind enters is the inflow, the one it leaves the outflow, and both
        are side faces when the wind is along them."""
        deck, changes = self.deck, {}
        for dim, lo, hi in self.faces:
            c = (cx, cy)[dim]
            if abs(c) < PARALLEL:
                want = {lo: "side", hi: "side"}
            elif c > 0.0:
                want = {lo: "inflow", hi: "outflow"}
            else:
                want = {lo: "outflow", hi: "inflow"}
            for face in (lo, hi):
                role = want[face]
                now_type = face_type(deck, face)
                now_role = now_type.lower() if now_type.lower() in ("inflow", "outflow") else "side"
                if role not in self.template:
                    if role == "side":
                        stop("side_type: the direction %s degrees blows along the %s and %s faces, and the base deck "
                             "has no side face to copy; give side_type" % (fmt(direction), lo, hi))
                    stop("directions: the direction %s degrees blows through the %s and %s faces, which the base deck "
                         "closes (%s.type = %s); the base deck needs an Inflow and an Outflow face to copy"
                         % (fmt(direction), lo, hi, face, now_type))
                new_type, new_sub = self.template[role]
                new_sub = dict(new_sub)
                if role == "inflow" and "KE" in new_sub:
                    try:
                        new_sub["KE"] = fmt(float(tokens_of(new_sub["KE"])[0]) * factor * factor)
                    except (ValueError, IndexError):
                        stop("base_deck: cannot read the inflow face's KE = %s" % new_sub["KE"])
                if role != now_role or (role == "side" and new_type.lower() != now_type.lower()):
                    changes[face + ".type"] = '"%s"' % new_type
                old_sub = deck.keys_under(face)
                old_sub.pop("type", None)
                for sub in old_sub:
                    if sub not in new_sub:
                        changes["%s.%s" % (face, sub)] = None
                for sub, value in new_sub.items():
                    if not same_value(old_sub.get(sub), value):
                        changes["%s.%s" % (face, sub)] = value
        return changes

    def _members(self):
        plan, deck = self.plan, self.deck
        directions = plan.directions if plan.directions is not None else [self.base_direction]
        seeds = plan.seeds if plan.seeds is not None else [None]
        total = len(plan.speeds) * len(directions) * len(seeds)
        width = max(3, len(str(total)))
        members = []
        for speed, extra in zip(plan.speeds, plan.speed_inputs):
            for direction in directions:
                for seed in seeds:
                    factor = speed / self.base_speed
                    turn = direction - self.base_direction if plan.directions is not None else 0.0
                    cosr, sinr = rotation(turn)
                    cx, cy = rotation(direction) if plan.directions is not None else \
                        (math.cos(math.radians(direction)), math.sin(math.radians(direction)))
                    own = {}
                    if self.mode == "prescribed":
                        u, v, w = self.prescribed
                        own["conductors.prescribed_velocity"] = "%s %s %s" % (
                            tuple(fmt(c) for c in turned(u, v, factor, cosr, sinr)) + (fmt(factor * w),))
                    else:
                        base = os.path.basename(self.sounding_key_value)
                        if base != self.sounding_key_value:
                            own["erf.input_sounding_file"] = '"%s"' % base
                        own.update(self._face_changes(direction, factor, cx, cy))
                    top = None
                    if self.mode == "sounding":
                        top = factor * max(f.max_speed() for f in self.files.values())
                        if top > MAX_SPEED:
                            stop("speeds: the stripe %s m/s at %s m makes the profile's largest wind %s m/s; the wind "
                                 "must stay within (0, %s] m/s at every height" % (
                                     fmt(speed), fmt(self.reference_height), fmt(top), fmt(MAX_SPEED)))
                    own["conductors.intensity_measure"] = "wind"
                    if seed is not None:
                        own["conductors.gust_seed"] = str(seed)
                    for where, given in (("inputs", plan.inputs), ("speeds: a stripe's inputs", extra)):
                        for key in given:
                            if key in own:
                                stop("%s: %s is set by the driver for every member and cannot be given" % (where, key))
                    changes = dict(own)
                    changes.update(plan.inputs)
                    changes.update(extra)
                    changes = {k: v for k, v in changes.items() if not same_value(deck.get(k), v)}
                    index = len(members) + 1
                    name = "m%0*d_s%s_d%s" % (width, index, name_tag(speed), name_tag(direction))
                    if seed is not None:
                        name += "_seed%d" % seed
                    members.append({
                        "member": name, "stripe": speed, "nominal_direction": direction, "seed": seed,
                        "directory": "members/" + name, "scale": factor, "rotation": turn,
                        "max_wind": top, "courant": self._courant(factor, cosr, sinr, changes),
                        "inputs": changes,
                        "_wind": (factor, cosr, sinr)})
        return members

    def _courant(self, factor, cosr, sinr, changes):
        """The largest (|u|/dx + |v|/dy) dt of the member's profile on level 0 with erf.fixed_dt, or None when
        the deck does not give them (a prescribed wind does not move the flow)."""
        if self.mode != "sounding":
            return None
        try:
            lo = [float(t) for t in self.deck.tokens("geometry.prob_lo")]
            hi = [float(t) for t in self.deck.tokens("geometry.prob_hi")]
            n = [int(t) for t in self.deck.tokens("amr.n_cell")]
            dt = float(tokens_of(changes.get("erf.fixed_dt") or self.deck.get("erf.fixed_dt"))[0])
            dx, dy = (hi[0] - lo[0]) / n[0], (hi[1] - lo[1]) / n[1]
            worst = 0.0
            for f in self.files.values():
                for r in f.data:
                    u, v = turned(r[2], r[3], factor, cosr, sinr)
                    worst = max(worst, (abs(u) / dx + abs(v) / dy) * dt)
            return float(fmt(worst)) if dt > 0.0 else None
        except (TypeError, ValueError, IndexError, ZeroDivisionError, AttributeError):
            return None

    def manifest(self):
        wind = {"mode": self.mode, "base_speed": self.base_speed, "base_direction": self.base_direction}
        if self.mode == "sounding":
            wind.update({"reference_height": self.reference_height, "reference_file": self.reference_file,
                         "files": sorted(self.files)})
        return {
            "tool": TOOL, "format": MANIFEST_FORMAT,
            "base_deck": self.plan.base_deck, "deck": self.deck_name,
            "diagnostics_dir": self.diagnostics_dir,
            "wind": wind, "support_files": self.plan.support_files, "sources": self.sources,
            "members": [{k: v for k, v in m.items() if not k.startswith("_")} for m in self.members],
            **({"spinups": [{k: v for k, v in g.items() if not k.startswith("_")} for g in self.spinups]}
               if self.spinups else {})}

    def write(self, out):
        """Write the manifest and every member directory that is not there yet. An existing manifest
        must be the one this plan gives: a changed plan would mix two ensembles in one directory."""
        text = json.dumps(self.manifest(), indent=1) + "\n"
        path = os.path.join(out, MANIFEST)
        if os.path.exists(path):
            if read_text(path) != text:
                stop("output_dir: %s was written from another plan, base deck, wind file or support file; use a new "
                     "output_dir, or remove that directory" % path)
        elif os.path.exists(os.path.join(out, "members")):
            stop("output_dir: %s holds member directories but no %s, so they cannot be checked against the plan; use "
                 "a new output_dir, or remove that directory" % (out, MANIFEST))
        else:
            write_text(path + ".tmp", text)
            os.replace(path + ".tmp", path)     # the manifest first: every directory written is one it lists
        written = 0
        for m in self.members:
            d = os.path.join(out, m["directory"])
            deck_path = os.path.join(d, self.deck_name)
            if os.path.exists(deck_path):
                continue
            os.makedirs(d, exist_ok=True)
            try:
                for name in self.plan.support_files:
                    target = os.path.join(d, name)
                    os.makedirs(os.path.dirname(target), exist_ok=True)
                    shutil.copyfile(os.path.join(self.deck.directory, name), target)
                for name, wind in self.files.items():
                    write_text(os.path.join(d, name), wind.text_with(*m["_wind"]))
                write_text(deck_path + ".tmp", self.deck.text_with(m["inputs"]))
                os.replace(deck_path + ".tmp", deck_path)    # the deck last: its presence marks a whole directory
            except OSError as e:
                stop("output_dir: cannot write %s (%s)" % (d, e.strerror))
            written += 1
        for g in self.spinups:
            d = os.path.join(out, g["directory"])
            deck_path = os.path.join(d, self.deck_name)
            if os.path.exists(deck_path):
                continue
            os.makedirs(d, exist_ok=True)
            try:
                for name in self.plan.support_files:
                    target = os.path.join(d, name)
                    os.makedirs(os.path.dirname(target), exist_ok=True)
                    shutil.copyfile(os.path.join(self.deck.directory, name), target)
                for name, text in g["_winds"].items():
                    write_text(os.path.join(d, name), text)
                write_text(deck_path + ".tmp", g["_text"])
                os.replace(deck_path + ".tmp", deck_path)
            except OSError as e:
                stop("output_dir: cannot write %s (%s)" % (d, e.strerror))
        return written

    def fully_compressible(self):
        """True when the base deck runs every level up to amr.max_level fully compressible (ERF's default;
        erf.anelastic is the deprecated form of erf.compressibility_type). ERF (Initialization/ERF_InitBCs.cpp)
        honours a face's KE without its density when any of these levels is not fully compressible; one
        token sets every level and tokens past max_level are not read."""
        try:
            nlev = int((self.deck.tokens("amr.max_level") or ["0"])[0]) + 1
        except ValueError:
            nlev = 1
        anelastic = self.deck.tokens("erf.anelastic")
        if anelastic:
            flags = [t.strip('"').lower() in ("0", "false") for t in anelastic]
        else:
            kinds = self.deck.tokens("erf.compressibility_type") or ["FullyCompressible"]
            flags = [t.strip('"').lower() == "fullycompressible" for t in kinds]
        if len(flags) == 1:
            flags = flags * nlev
        return all(flags[:nlev])

    def notes(self):
        """What a user should know before the runs start."""
        out = []
        if self.mode == "sounding" and "inflow" in self.template:
            sub = self.template["inflow"][1]
            # ERF (Initialization/ERF_InitBCs.cpp) applies an anelastic or pseudo-incompressible face's KE as a
            # primitive value with the interior density; a fully compressible face needs <face>.density for it
            if "KE" in sub and "density" not in sub and self.fully_compressible():
                out.append("NOTE the inflow face's KE is scaled with the stripe, but a fully compressible ERF run uses "
                           "it only together with <face>.density; without it the inflow k is zero-gradient")
        for m in self.members:
            if m["courant"] is not None and m["courant"] > 1.0:
                out.append("NOTE %s: (|u|/dx + |v|/dy) erf.fixed_dt reaches %s on level 0 (largest wind %s m/s); give "
                           "the stripe its own erf.fixed_dt" % (m["member"], fmt(m["courant"]), fmt(m["max_wind"])))
        return out


# ---------------------------------------------------------------------------------------------
# Running the members, one at a time, behind the load gate
# ---------------------------------------------------------------------------------------------

def descendants(pid):
    """The processes started by pid, children first; None when ps cannot be run."""
    try:
        out = subprocess.run(["ps", "-axo", "pid=,ppid="], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                             universal_newlines=True, check=True).stdout
    except (OSError, subprocess.CalledProcessError):
        return None
    children = {}
    for line in out.splitlines():
        p = line.split()
        if len(p) == 2 and p[0].isdigit() and p[1].isdigit():
            children.setdefault(int(p[1]), []).append(int(p[0]))
    found, queue = [], [pid]
    while queue:
        for c in children.get(queue.pop(0), []):
            found.append(c)
            queue.append(c)
    return found


def signal_all(pids, sig):
    for p in pids:
        try:
            os.kill(p, sig)
        except OSError:
            pass


def machine_load():
    try:
        return os.getloadavg()[0]
    except (OSError, AttributeError):
        stop("--no-load-gate is needed: this system does not give its load average")


def end_run(proc):
    """End a run that is not to go on: its launcher is asked to stop (SIGTERM), then every process it
    started is killed. Open MPI puts each rank in its own process group, so the processes are found
    by their parents, before the launcher goes."""
    family = descendants(proc.pid) or []
    signal_all([proc.pid] + family, signal.SIGCONT)
    proc.terminate()
    try:
        proc.wait(timeout=10)
    except subprocess.TimeoutExpired:
        pass
    signal_all(family + (descendants(proc.pid) or []), signal.SIGKILL)
    try:
        os.killpg(proc.pid, signal.SIGKILL)
    except OSError:
        pass
    proc.wait()


class Gate:
    """Wait for a quiet machine before a run and pause the run while the machine is busy."""

    def __init__(self, start, pause, resume, poll, enabled=True, load=None, log=print):
        self.start, self.pause, self.resume, self.poll, self.enabled = start, pause, resume, poll, enabled
        self.load = load or machine_load
        self.log = log

    def wait_to_start(self, name):
        if not self.enabled:
            return
        told = False
        while self.load() >= self.start:
            if not told:
                self.log("%s: waiting for the 1-minute load to fall below %s" % (name, fmt(self.start)))
                told = True
            time.sleep(self.poll)

    def watch(self, name, proc):
        """Until proc ends: stop its processes when the load passes pause, continue them below resume."""
        stopped, paused = [], False
        try:
            while True:
                try:
                    proc.wait(timeout=self.poll)
                    break
                except subprocess.TimeoutExpired:
                    pass
                if not self.enabled:
                    continue
                load = self.load()
                if not paused and load > self.pause:
                    family = descendants(proc.pid)
                    if family is None:
                        self.log("%s: load %s above %s, but the run cannot be paused: ps did not list its processes"
                                 % (name, fmt(load), fmt(self.pause)))
                        self.enabled = False
                        continue
                    stopped = family or [proc.pid]
                    signal_all(stopped, signal.SIGSTOP)
                    paused = True
                    self.log("%s: paused, load %s above %s" % (name, fmt(load), fmt(self.pause)))
                elif paused and load < self.resume:
                    signal_all(reversed(stopped), signal.SIGCONT)
                    stopped, paused = [], False
                    self.log("%s: resumed, load %s below %s" % (name, fmt(load), fmt(self.resume)))
                elif paused:
                    late = [p for p in descendants(proc.pid) or [] if p not in stopped]   # started after the pause
                    signal_all(late, signal.SIGSTOP)
                    stopped += late
        finally:
            signal_all(reversed(stopped), signal.SIGCONT)   # never leave a run stopped behind


def read_status(directory):
    try:
        s = json.loads(read_text(os.path.join(directory, STATUS)))
        return s if isinstance(s, dict) else None
    except (OSError, ValueError):
        return None


def run_members(out, manifest, command, ranks, gate, log=print):
    """Run every member that has not finished. Returns the names of the members that failed."""
    failed = []
    diag = manifest["diagnostics_dir"]
    lock = os.path.join(out, LOCK)
    try:
        fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        stop("output_dir: %s exists: another driver is running these members (its process id is in the file); remove "
             "the file if that driver is gone" % lock)
    os.write(fd, ("%d\n" % os.getpid()).encode())
    os.close(fd)

    def ended(signum, frame):
        raise SystemExit(128 + signum)

    old = {sig: signal.signal(sig, ended) for sig in (signal.SIGTERM, signal.SIGHUP)}
    try:
        return _run_members(out, manifest, command, ranks, gate, log, failed, diag)
    finally:
        for sig, handler in old.items():
            signal.signal(sig, handler)
        os.remove(lock)


def write_status(d, status):
    with open(os.path.join(d, STATUS + ".tmp"), "w") as f:
        json.dump(status, f)
        f.write("\n")
    os.replace(os.path.join(d, STATUS + ".tmp"), os.path.join(d, STATUS))


def run_one(name, d, deck, command, gate, started, log):
    """Run one deck in its directory behind the gate, logging started once it may start; returns
    (return code, wall seconds)."""
    gate.wait_to_start(name)
    log(started)
    t0 = time.time()
    with open(os.path.join(d, RUN_LOG), "w") as logf:
        try:
            proc = subprocess.Popen(command + [deck], cwd=d, stdin=subprocess.DEVNULL, stdout=logf,
                                    stderr=subprocess.STDOUT, start_new_session=True)
        except OSError as e:
            stop("--exe/--mpiexec: cannot start '%s' (%s)" % (" ".join(command), e.strerror))
        try:
            gate.watch(name, proc)
        except BaseException:
            end_run(proc)   # interrupted: the run has no status and runs again next time
            raise
    return proc.returncode, round(time.time() - t0, 1)


def spinup_ready(out, g):
    """True when the spin-up finished and left its checkpoint."""
    d = os.path.join(out, g["directory"])
    status = read_status(d)
    return status is not None and status.get("status") == "done" and \
        os.path.isfile(os.path.join(d, g["checkpoint"], "Header"))


def run_spinup(out, manifest, g, command, ranks, gate, log):
    """Run a spin-up that has not finished. Returns None when its checkpoint is there, else why not."""
    if spinup_ready(out, g):
        return None
    d = os.path.join(out, g["directory"])
    if os.path.exists(os.path.join(d, STATUS)):
        os.remove(os.path.join(d, STATUS))
    # an earlier attempt's checkpoint must not be taken for this run's
    if os.path.isdir(os.path.join(d, g["checkpoint"])):
        shutil.rmtree(os.path.join(d, g["checkpoint"]))
    code, wall = run_one(g["spinup"], d, manifest["deck"], command, gate,
                         "%s: spin-up started (%d steps of the flow alone, for %d member(s))"
                         % (g["spinup"], g["max_step"], len(g["members"])), log)
    status = {"status": "done" if code == 0 else "failed", "returncode": code, "ranks": ranks, "wall_seconds": wall}
    if code == 0 and not os.path.isfile(os.path.join(d, g["checkpoint"], "Header")):
        status.update({"status": "failed", "detail": "the run ended without writing %s (does its stop_time end it "
                                                      "before max_step?)" % g["checkpoint"]})
    if status["status"] == "done" and g.get("initial_checkpoint"):
        # ERF also writes a checkpoint at step 0 of a run that is not a restart; the members do not use it
        shutil.rmtree(os.path.join(d, g["initial_checkpoint"]), ignore_errors=True)
    write_status(d, status)
    log("%s: spin-up %s (return code %d)" % (g["spinup"], status["status"], code))
    if status["status"] == "done":
        return None
    return status.get("detail") or "return code %d" % code


def _run_members(out, manifest, command, ranks, gate, log, failed, diag):
    spinups = {g["spinup"]: g for g in manifest.get("spinups", [])}
    tried = {}      # spin-up -> None (ready) or why it is not, once per invocation
    for m in manifest["members"]:
        name, d = m["member"], os.path.join(out, m["directory"])
        status = read_status(d)
        if status is not None and status.get("status") == "done":
            log("%s: finished earlier, skipped" % name)
            continue
        # a run starts from a clean record: an earlier attempt's status and tables must not be taken for this one's
        for stale in (STATUS, os.path.join(diag, "demand_table.csv"), os.path.join(diag, "intensity.csv")) + \
                tuple(os.path.join(diag, f[1]) for f in FAILURE_LOGS):
            if os.path.exists(os.path.join(d, stale)):
                os.remove(os.path.join(d, stale))
        if "spinup" in m:
            g = spinups[m["spinup"]]
            if g["spinup"] not in tried:
                tried[g["spinup"]] = run_spinup(out, manifest, g, command, ranks, gate, log)
            if tried[g["spinup"]] is not None:
                write_status(d, {"status": "failed", "returncode": None, "ranks": ranks, "wall_seconds": 0.0,
                                 "detail": "not run: its spin-up %s failed (%s)" % (g["directory"], tried[g["spinup"]])})
                log("%s: not run, its spin-up %s failed" % (name, g["spinup"]))
                failed.append(name)
                continue
        code, wall = run_one(name, d, manifest["deck"], command, gate, "%s: started (stripe %s m/s, direction %s degrees%s)" % (
            name, fmt(m["stripe"]), fmt(m["nominal_direction"]),
            "" if m["seed"] is None else ", seed %d" % m["seed"]), log)
        state = "done" if code == 0 else "failed"
        write_status(d, {"status": state, "returncode": code, "ranks": ranks, "wall_seconds": wall})
        log("%s: %s (return code %d)" % (name, state, code))
        if code != 0:
            failed.append(name)
    return failed


# ---------------------------------------------------------------------------------------------
# Collecting the members' tables
# ---------------------------------------------------------------------------------------------

def read_table(path, need):
    """(header, rows, problem) of a CSV table; problem is None for a table that can be used."""
    try:
        with open(path, newline="") as f:
            rows = [r for r in csv.reader(f) if r]
    except OSError:
        return None, None, "missing"
    if not rows:
        return None, None, "empty"
    header, body = rows[0], rows[1:]
    lacking = [c for c in need if c not in header]
    if lacking:
        return None, None, "no column %s" % ", ".join(lacking)
    clash = [c for c in KEY_COLUMNS if c in header]
    if clash:
        return None, None, "has the key column %s" % ", ".join(clash)
    if not body:
        return None, None, "no rows"
    if any(len(r) != len(header) for r in body):
        return None, None, "a row's length differs from the header's"
    return header, body, None


def read_log(path, header):
    """(rows, problem) of a failure log (a whitespace table with the given header); rows is None for a log the
    run did not write (its option was off), problem is None for a log that can be used."""
    try:
        with open(path) as f:
            lines = [ln.split() for ln in f if ln.strip()]
    except OSError:
        return None, None
    if not lines or tuple(lines[0]) != header:
        return None, "its header is not '%s'" % " ".join(header)
    body = lines[1:]
    for r in body:
        if len(r) != len(header):
            return None, "a row has %d fields, the header %d" % (len(r), len(header))
        try:
            float(r[0])
        except ValueError:
            return None, "a row's time is not a number"
    return body, None


def exact(x):
    """x in the fewest digits that read back as the same float (1.4, not 1.3999999999999999; 1, not 1.0)."""
    r = repr(float(x))
    return r[:-2] if r.endswith(".0") else r


def damage_row(header, body, logs):
    """The member's damage summary (DAMAGE_COLUMNS) from its demand table and failure logs."""
    # the model writes an empty ratio for a component it never recorded
    ratios = [float(r[header.index("peak_ratio")]) for r in body
              if r[header.index("peak_ratio")].strip()] if "peak_ratio" in header else []
    # full precision: a ratio just above 1 must not print as 1 (DS1 is a ratio above 1)
    out = [exact(max(ratios)) if ratios else "", str(sum(1 for x in ratios if x > 1.0)) if ratios else ""]
    for which, count in (("failures", lambda rows: str(len(rows))),
                         ("breaks", lambda rows: "%d %d" % (len(set(r[1] for r in rows)), len(rows))),
                         ("tower_failures", lambda rows: str(len(set(r[1] for r in rows))))):
        rows = logs[which]
        if rows is None:
            out += ["no", ""] + ([""] if which == "breaks" else [])
        else:
            out += ["yes"] + count(rows).split()
    return out


def log_detail(path):
    """The abort message of a run's log, or its last line."""
    try:
        with open(path, errors="replace") as f:
            lines = [ln.strip() for ln in f if ln.strip()]
    except OSError:
        return ""
    for ln in lines:
        if "amrex::Abort" in ln or "Assertion" in ln:
            return ln[:300]
    return lines[-1][:300] if lines else ""


def collect(out, log=print):
    """Write the two long tables, the three gathered failure logs, the damage table and the members' status.
    Returns the number of members not collected."""
    try:
        with open(os.path.join(out, MANIFEST)) as f:
            manifest = json.load(f)
        members, diag = manifest["members"], manifest["diagnostics_dir"]
        if manifest.get("tool") != TOOL or manifest.get("format") != MANIFEST_FORMAT:
            raise KeyError("format")
    except (OSError, ValueError, KeyError, TypeError):
        stop("output_dir: %s holds no %s written by this driver" % (out, MANIFEST))
    tables = {"demand": [None, []], "intensity": [None, []]}
    first = {"demand": None, "intensity": None}
    failure_rows = {f[0]: [] for f in FAILURE_LOGS}
    damage_rows = []
    status_rows = []
    for m in members:
        d = os.path.join(out, m["directory"])
        key = [m["member"], fmt(m["stripe"]), fmt(m["nominal_direction"]), "" if m["seed"] is None else str(m["seed"])]
        status = read_status(d)
        code = "" if status is None or status.get("returncode") is None else str(status["returncode"])
        counts = ["", ""]
        if status is None:
            state, detail = "not_run", ""
        elif status.get("status") != "done":
            state, detail = "failed", status.get("detail") or log_detail(os.path.join(d, RUN_LOG))
        else:
            state, detail, got = "complete", "", {}
            for which, name, need in (("demand", "demand_table.csv", ("kind", "component")),
                                      ("intensity", "intensity.csv", ("point",))):
                header, body, problem = read_table(os.path.join(d, diag, name), need)
                if problem is None and tables[which][0] is not None and header != tables[which][0]:
                    problem = "its header differs from %s's" % first[which]
                if problem is not None:
                    state = ("no_%s_table" if problem == "missing" else "bad_%s_table") % which
                    detail = "%s/%s: %s" % (diag, name, problem)
                    break
                got[which] = (header, body)
            logs = {}
            for which, name, header, _ in FAILURE_LOGS if state == "complete" else ():
                rows, problem = read_log(os.path.join(d, diag, name), header)
                if problem is not None:
                    state, detail = "bad_%s_log" % which, "%s/%s: %s" % (diag, name, problem)
                    break
                logs[which] = rows
            if state == "complete":     # a member goes into every table or into none
                for which, (header, body) in got.items():
                    if tables[which][0] is None:
                        tables[which][0], first[which] = header, m["member"]
                    tables[which][1].extend(key + r for r in body)
                counts = [str(len(got["demand"][1])), str(len(got["intensity"][1]))]
                for which, rows in logs.items():
                    failure_rows[which].extend(key + r for r in rows or [])
                damage_rows.append(key + damage_row(got["demand"][0], got["demand"][1], logs))
        status_rows.append(key + [state, code] + counts + [detail])

    for which, name in (("demand", DEMAND_ALL), ("intensity", INTENSITY_ALL)):
        header, rows = tables[which]
        with open(os.path.join(out, name), "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(list(KEY_COLUMNS) + (header or []))
            w.writerows(rows)
    for which, _, header, name in FAILURE_LOGS:
        with open(os.path.join(out, name), "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(list(KEY_COLUMNS) + list(header))
            w.writerows(failure_rows[which])
    with open(os.path.join(out, DAMAGE_ALL), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(list(KEY_COLUMNS) + list(DAMAGE_COLUMNS))
        w.writerows(damage_rows)
    with open(os.path.join(out, STATUS_ALL), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(list(KEY_COLUMNS) + ["status", "returncode", "demand_rows", "intensity_rows", "detail"])
        w.writerows(status_rows)
    missing = [r for r in status_rows if r[4] != "complete"]
    log("collected %d of %d members into %s, %s and %s" % (len(members) - len(missing), len(members),
                                                           DEMAND_ALL, INTENSITY_ALL, DAMAGE_ALL))
    for r in missing:
        log("NOT COLLECTED %s: %s%s" % (r[0], r[4], (" (" + r[8] + ")") if r[8] else ""))
    return len(missing)


# ---------------------------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------------------------

def parse(argv):
    ap = argparse.ArgumentParser(prog=TOOL + ".py", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command")
    run = sub.add_parser("run", help="write the members' decks and the manifest, run the members, collect their tables")
    run.add_argument("--plan", required=True, help="the plan (JSON)")
    run.add_argument("--dry-run", action="store_true", help="write the decks and the manifest and run nothing")
    run.add_argument("--exe", help="the ERF executable (needed unless --dry-run)")
    run.add_argument("--mpiexec", default="mpiexec", help="the MPI launcher; '' runs the executable directly "
                                                          "(default mpiexec)")
    run.add_argument("--mpiexec-args", default="", help="further launcher arguments in one string, "
                     "written with '=': --mpiexec-args='--oversubscribe'")
    run.add_argument("--ranks", type=int, default=4, help="MPI ranks of each run (default 4)")
    run.add_argument("--max-ranks", type=int, default=4, help="the most ranks --ranks may ask for (default 4)")
    run.add_argument("--load-start", type=float, default=6.0,
                     help="a run starts when the 1-minute load is below this (default 6)")
    run.add_argument("--load-pause", type=float, default=12.0,
                     help="a run is paused when the load passes this (default 12)")
    run.add_argument("--load-resume", type=float, default=7.0,
                     help="a paused run goes on when the load falls below this (default 7)")
    run.add_argument("--load-poll", type=float, default=20.0, help="seconds between looks at the load (default 20)")
    run.add_argument("--no-load-gate", action="store_true", help="run without looking at the load")
    col = sub.add_parser("collect", help="gather the members' tables again")
    col.add_argument("--plan", required=True, help="the plan (JSON)")
    a = ap.parse_args(argv)
    if a.command is None:
        ap.error("give a subcommand: run or collect")
    return a


def check_run_options(a):
    """The range of every run option; returns the command that starts a member, without the deck."""
    if a.max_ranks < 1 or a.max_ranks > 1048576:
        stop("--max-ranks must be in [1, 1048576], got %d" % a.max_ranks)
    if not 1 <= a.ranks <= a.max_ranks:
        stop("--ranks must be in [1, --max-ranks = %d], got %d" % (a.max_ranks, a.ranks))
    for name, value in (("--load-start", a.load_start), ("--load-pause", a.load_pause), ("--load-resume", a.load_resume)):
        if not (math.isfinite(value) and 0.0 < value <= 100000.0):
            stop("%s must be in (0, 100000], got %s" % (name, value))
    if not a.load_resume < a.load_pause:
        stop("--load-resume must be below --load-pause = %s, got %s" % (fmt(a.load_pause), fmt(a.load_resume)))
    if not a.load_start <= a.load_pause:
        stop("--load-start must not be above --load-pause = %s, got %s" % (fmt(a.load_pause), fmt(a.load_start)))
    if not (math.isfinite(a.load_poll) and 0.0 < a.load_poll <= 3600.0):
        stop("--load-poll must be in (0, 3600] s, got %s" % a.load_poll)
    if not a.exe:
        if a.dry_run:
            return None
        stop("--exe is needed to run the members (or give --dry-run)")
    exe = os.path.abspath(a.exe)
    if not (os.path.isfile(exe) and os.access(exe, os.X_OK)):
        stop("--exe: %s is not an executable file" % a.exe)
    try:
        extra = shlex.split(a.mpiexec_args)
    except ValueError:
        stop("--mpiexec-args: cannot read '%s' (unbalanced quotes)" % a.mpiexec_args)
    if not a.mpiexec:
        if a.ranks != 1:
            stop("--ranks must be 1 without a launcher (--mpiexec ''), got %d" % a.ranks)
        if extra:
            stop("--mpiexec-args needs a launcher (--mpiexec)")
        return [exe]
    if shutil.which(a.mpiexec) is None:
        stop("--mpiexec: '%s' is not on the PATH" % a.mpiexec)
    return [a.mpiexec, "-n", str(a.ranks)] + extra + [exe]


def main(argv=None, gate=None):
    try:
        a = parse(sys.argv[1:] if argv is None else argv)
        plan = Plan(a.plan)
        out = plan.path_of(plan.output_dir)
        if a.command == "collect":
            return 1 if collect(out) else 0
        command = check_run_options(a)
        ensemble = Ensemble(plan)
        os.makedirs(out, exist_ok=True)
        written = ensemble.write(out)
        print("%d members%s in %s (%d directories written now); the base wind is %s m/s towards %s degrees%s" % (
            len(ensemble.members),
            " and %d spin-up(s)" % len(ensemble.spinups) if getattr(ensemble, "spinups", None) else "",
            out, written, fmt(ensemble.base_speed), fmt(ensemble.base_direction),
            "" if ensemble.mode == "prescribed" else " at %s m in %s" % (fmt(ensemble.reference_height),
                                                                        ensemble.reference_file)))
        for note in ensemble.notes():
            print(note)
        if a.dry_run:
            return 0
        if gate is None:
            gate = Gate(a.load_start, a.load_pause, a.load_resume, a.load_poll, enabled=not a.no_load_gate)
        failed = run_members(out, ensemble.manifest(), command, a.ranks, gate)
        missing = collect(out)
        return 1 if failed or missing else 0
    except Stop as e:
        print("%s: %s" % (TOOL, e), file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
