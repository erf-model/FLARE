#!/usr/bin/env python3
"""Check the damage limits per line (fire_lines_limits.py) through the tools that take them.

    python3 test_fire_lines_limits.py Towers       # needs numpy
    python3 test_fire_lines_limits.py Fragility    # needs numpy, scipy and matplotlib

Towers: fire_lines_towers.py copies the limits of lines_config.json to lines_meta.json, leaves the conductor block
as it is without them, and stops on a value out of range; a hand-edited lines_meta.json with a wrong entry, or with
other limits than lines_config.json, is refused. Fragility: made-up spans and towers, all at the same
temperature, of which only the ones of the line with the lower limit pass it. The lines have different numbers of
items, so a limit shared by all lines, or taken from the wrong line, gives another count. With temperatures that rise
with the exposure, T = 20 + 4 E, a limit T_f is passed at E = (T_f - 20) / 4, the median its fit must give.
A fit with many items without exposure is checked against its known answer; test_fire_lines_run.py has more of them.
Type labels (wire_type, tower_type) take the same path as the limits. In the fragility tests two lines with the same
limit follow T = 20 + 4 E and T = 20 + 2 E, so their medians are 20 and 40 kW/m^2: two types must give these two
curves, and one type the curve of the tool without labels.
"""
import json, os, subprocess, sys, tempfile, unittest

HERE = os.path.dirname(os.path.abspath(__file__))


def tool(name, *args, cwd):
    return subprocess.run([sys.executable, os.path.join(HERE, name), *args], cwd=cwd, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)


class Case(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = tmp.name

    def write(self, name, text):
        with open(os.path.join(self.d, name), "w") as f:
            f.write(text)

    def read(self, name):
        with open(os.path.join(self.d, name)) as f:
            return json.load(f)


class Towers(Case):
    """Two straight lines over flat ground."""

    def build(self, l1, l2, *args):
        self.write("terrain.txt", "2\n2\n0\n2000\n0\n2000\n0\n0\n0\n0\n")
        self.write("inputs", "geometry.prob_lo = 0 0 0\ngeometry.prob_hi = 2000 2000 900\namr.n_cell = 4 4 9\n")
        self.write("osm.json", json.dumps([dict(id=i, voltage=None, name=None, pts=[[300.0 * k + 100, 500.0 * i] for k in range(5)])
                                           for i in (1, 2)]))
        line = dict(box_m=[0, 2000, 0, 2000], min_span_m=150)
        self.write("config.json", json.dumps(dict(air_density=1.0, elevation_m=0, lines=[
            dict(line, name="L1", osm_way=1, frames=True, **l1), dict(line, name="L2", osm_way=2, frames=False, **l2)])))
        return tool("fire_lines_towers.py", "config.json", "--osm", "osm.json", "--terrain", "terrain.txt",
                    "--deck", "inputs", "--meta", "meta.json", *args, cwd=self.d)

    def test_limits_reach_the_meta_file_only(self):
        plain = self.build({}, {})
        self.assertEqual(plain.returncode, 0, plain.stderr)
        for m in self.read("meta.json"):
            self.assertFalse({"wire_limit_C", "steel_limit_C"} & set(m))
        run = self.build(dict(steel_limit_C=500), dict(wire_limit_C=200.5))
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual(run.stdout, plain.stdout)
        l1, l2 = self.read("meta.json")
        self.assertEqual((l1.get("wire_limit_C"), l1.get("steel_limit_C")), (None, 500))
        self.assertEqual((l2.get("wire_limit_C"), l2.get("steel_limit_C")), (200.5, None))

    def test_types_reach_the_meta_file_only(self):
        plain = self.build({}, {})
        self.assertEqual(plain.returncode, 0, plain.stderr)
        for m in self.read("meta.json"):
            self.assertFalse({"wire_type", "tower_type"} & set(m))
        run = self.build(dict(wire_type="ACSR/Drake", tower_type="lattice 230 kV"), dict(wire_type="AAC/Tulip"))
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual(run.stdout, plain.stdout)
        l1, l2 = self.read("meta.json")
        self.assertEqual((l1.get("wire_type"), l1.get("tower_type")), ("ACSR/Drake", "lattice 230 kV"))
        self.assertEqual((l2.get("wire_type"), l2.get("tower_type")), ("AAC/Tulip", None))

    def test_check_sees_a_changed_type(self):
        run = self.build({}, dict(wire_type="AAC/Tulip"))
        self.assertEqual(run.returncode, 0, run.stderr)
        deck = "geometry.prob_lo = 0 0 0\ngeometry.prob_hi = 2000 2000 900\namr.n_cell = 4 4 9\n" + run.stdout
        for label, code in (("AAC/Tulip", 0), ("AAC/Cosmos", 1), (None, 1)):
            cfg = self.read("config.json")
            cfg["lines"][1].pop("wire_type")
            if label:
                cfg["lines"][1]["wire_type"] = label
            self.write("config.json", json.dumps(cfg))
            self.write("inputs", deck)
            check = tool("fire_lines_towers.py", "config.json", "--osm", "osm.json", "--terrain", "terrain.txt",
                         "--deck", "inputs", "--meta", "meta.json", "--check", cwd=self.d)
            self.assertEqual(check.returncode, code, check.stderr)
            self.assertIn("the type labels" if code else "match", check.stderr)

    def test_type_names(self):
        words = "must be a name of 1 to 40 printable characters"
        for l1, l2, say in ((dict(wire_type=""), {}, "line L1: wire_type " + words),
                            ({}, dict(wire_type="x" * 41), "line L2: wire_type " + words),
                            (dict(wire_type="a,b"), {}, words), (dict(wire_type=" a"), {}, words),
                            (dict(wire_type="a "), {}, words), (dict(wire_type="a\nb"), {}, words),
                            (dict(wire_type="a\tb"), {}, words), (dict(wire_type=7), {}, words),
                            (dict(wire_type="a$b"), {}, words), (dict(wire_type="a\u00a0b"), {}, words),
                            (dict(wire_type=None), {}, words), (dict(wire_type=["a"]), {}, words),
                            (dict(tower_type=""), {}, "line L1: tower_type " + words),
                            ({}, dict(tower_type="pole"), "line L2: tower_type needs frames = true"),
                            (dict(wire_typ="a"), {}, "unknown key(s) ['wire_typ']")):
            with self.subTest(l1=l1, l2=l2):
                run = self.build(l1, l2)
                self.assertEqual(run.returncode, 1)
                self.assertIn(say, run.stderr)
                self.assertNotIn("Traceback", run.stderr)
        self.assertEqual(self.build(dict(wire_type="x" * 40, tower_type="H-frame (wood) 1"), dict(wire_type="x")).returncode, 0)

    def test_meta_file_with_other_types(self):
        cfg = dict(lines=[dict(name="L1", frames=True, tower_type="lattice"), dict(name="L2", wire_type="AAC/Tulip")])
        self.write("config.json", json.dumps(cfg))
        good = [dict(name="L1", frames=True, tower_type="lattice"), dict(name="L2", wire_type="AAC/Tulip")]
        def meta(n, **keys):
            return json.dumps([dict(m, **keys) if k == n else m for k, m in enumerate(good)])
        for text, say in ((json.dumps(good), None),
                          (meta(1, wire_type="AAC/Cosmos"), 'line L2: wire_type is "AAC/Tulip" in config.json and "AAC/Cosmos" in'),
                          (json.dumps([good[0], dict(name="L2")]), 'line L2: wire_type is "AAC/Tulip" in config.json and not set in'),
                          (meta(0, wire_type="ACSR/Drake"), 'line L1: wire_type is not set in config.json and "ACSR/Drake" in'),
                          (meta(0, tower_type="pole"), 'line L1: tower_type is "lattice" in config.json and "pole" in'),
                          (meta(1, wire_type="AAC/Tulip "), "line L2: wire_type must be a name"),
                          (meta(1, tower_type="pole"), "line L2: tower_type needs frames = true")):
            with self.subTest(text=text):
                self.write("meta.json", text)
                run = tool("fire_lines_limits.py", "config.json", "meta.json", cwd=self.d)
                self.assertEqual(run.returncode, 1 if say else 0, run.stderr)
                self.assertIn(say or "", run.stderr)
                self.assertNotIn("Traceback", run.stderr)

    def test_check_sees_a_changed_limit(self):
        run = self.build({}, dict(wire_limit_C=200))
        self.assertEqual(run.returncode, 0, run.stderr)
        deck = "geometry.prob_lo = 0 0 0\ngeometry.prob_hi = 2000 2000 900\namr.n_cell = 4 4 9\n" + run.stdout
        for limit, code in ((200, 0), (180, 1)):
            cfg = self.read("config.json")
            cfg["lines"][1]["wire_limit_C"] = limit
            self.write("config.json", json.dumps(cfg))
            self.write("inputs", deck)
            check = tool("fire_lines_towers.py", "config.json", "--osm", "osm.json", "--terrain", "terrain.txt",
                         "--deck", "inputs", "--meta", "meta.json", "--check", cwd=self.d)
            self.assertEqual(check.returncode, code, check.stderr)

    def test_range(self):
        for l1, l2, words in ((dict(wire_limit_C=0), {}, "line L1: wire_limit_C must be a number in (0, 660]"),
                              ({}, dict(wire_limit_C=660.1), "line L2: wire_limit_C must be a number in (0, 660]"),
                              (dict(wire_limit_C="200"), {}, "wire_limit_C must be a number"),
                              (dict(wire_limit_C=True), {}, "wire_limit_C must be a number"),
                              (dict(wire_limit_C=float("nan")), {}, "wire_limit_C must be a number"),
                              (dict(wire_limit_C=10**400), {}, "wire_limit_C must be a number"),
                              (dict(steel_limit_C=1200), {}, "steel_limit_C must be a number in (0, 1200)"),
                              ({}, dict(steel_limit_C=500), "line L2: steel_limit_C needs frames = true"),
                              (dict(wire_limit=200), {}, "unknown key(s) ['wire_limit']")):
            with self.subTest(l1=l1, l2=l2):
                run = self.build(l1, l2)
                self.assertEqual(run.returncode, 1)
                self.assertIn(words, run.stderr)
        self.assertEqual(self.build(dict(wire_limit_C=660, steel_limit_C=1199.9), {}).returncode, 0)

    def test_check_names_the_limits(self):
        run = self.build({}, {})
        self.write("inputs", "geometry.prob_lo = 0 0 0\ngeometry.prob_hi = 2000 2000 900\namr.n_cell = 4 4 9\n" + run.stdout)
        cfg = self.read("config.json")
        cfg["lines"][0]["steel_limit_C"] = 500
        self.write("config.json", json.dumps(cfg))
        check = tool("fire_lines_towers.py", "config.json", "--osm", "osm.json", "--terrain", "terrain.txt",
                     "--deck", "inputs", "--meta", "meta.json", "--check", cwd=self.d)
        self.assertEqual(check.returncode, 1)
        self.assertIn("the damage limits", check.stderr)

    def test_meta_file_edited_by_hand(self):
        cfg = dict(lines=[dict(name="L1"), dict(name="L2", wire_limit_C=200)])
        self.write("config.json", json.dumps(cfg))
        good = [dict(name="L1", wire_limit_C=100.0), dict(name="L2", wire_limit_C=200)]
        for text, words in ((json.dumps(good), None),
                            (json.dumps([dict(name="L1"), dict(name="L2")]), "line L2: wire_limit_C is 200 in config.json and 100 in"),
                            (json.dumps([dict(name="L1", wire_lim_C=300)]), "line L1: unknown key(s) ['wire_lim_C']"),
                            (json.dumps(good[1:]), "line L1 is in config.json and not in meta.json"),
                            (json.dumps(good + [dict(name="L9")]), "line L9 is in meta.json and not in config.json"),
                            (json.dumps([dict(name="L1", wire_limit=300)]), "line L1: unknown key(s) ['wire_limit']"),
                            (json.dumps(good + [dict(name="L1")]), "line L1 is there twice"),
                            ("null", "must be a list of lines"), ("[null]", "must be a list of lines"),
                            ("[{]", "meta.json: ")):
            with self.subTest(text=text):
                self.write("meta.json", text)
                run = tool("fire_lines_limits.py", "config.json", "meta.json", cwd=self.d)
                self.assertEqual(run.returncode, 1 if words else 0, run.stderr)
                self.assertIn(words or "", run.stderr)
                self.assertNotIn("Traceback", run.stderr)

    def test_config_file_edited_by_hand(self):
        self.write("meta.json", json.dumps([dict(name="L1")]))
        for text, words in ((json.dumps(dict(lines=[dict(name="L1", wire_max_C=200)])), "unknown key(s) ['wire_max_C']"),
                            ("[]", "must be an object with the key lines"), ("{", "config.json: ")):
            with self.subTest(text=text):
                self.write("config.json", text)
                run = tool("fire_lines_limits.py", "config.json", "meta.json", cwd=self.d)
                self.assertEqual(run.returncode, 1)
                self.assertIn(words, run.stderr)
                self.assertNotIn("Traceback", run.stderr)

    def test_towers_messages(self):
        run = self.build({}, {})
        self.write("inputs", "geometry.prob_lo = 0 0 0\ngeometry.prob_hi = 2000 2000 900\namr.n_cell = 4 4 9\n" + run.stdout)
        args = ("config.json", "--osm", "osm.json", "--terrain", "terrain.txt", "--deck", "inputs", "--meta", "meta.json", "--check")
        meta = self.read("meta.json")
        meta[0]["wire_limit"] = 200
        for text, words in (("[null]", "must be a list of lines"), (json.dumps(meta), "unknown key(s) ['wire_limit']")):
            self.write("meta.json", text)
            check = tool("fire_lines_towers.py", *args, cwd=self.d)
            self.assertEqual(check.returncode, 1)
            self.assertIn(words, check.stderr)
            self.assertNotIn("Traceback", check.stderr)
        os.remove(os.path.join(self.d, "meta.json"))
        self.assertIn("meta.json: no such file", tool("fire_lines_towers.py", *args, cwd=self.d).stderr)
        cfg = self.read("config.json")
        cfg["lines"].append(None)
        self.write("config.json", json.dumps(cfg))
        self.assertIn("every entry of lines must be an object", tool("fire_lines_towers.py", *args[:-1], cwd=self.d).stderr)


class Fragility(Case):
    """L1 has 1 span and 1 tower, L2 has 2 spans and 3 towers; every wire at wire_T, all steel at steel_T."""

    def files(self, l1, l2, wire_T=150.0, steel_T=450.0):
        spans = [("L1", 0), ("L2", 0), ("L2", 1)]
        towers = [("L1", 1), ("L2", 1), ("L2", 2), ("L2", 3)]
        self.write("c_spans.csv", "case,line,span,length_m,peak_T_C,peak_fire_flux_W_m2,closest_burn_m,fire_dx_m\n" + "".join(
            f"c,{l},{k},300,{wire_T},{1000.0 * (n + 1)},0,40\n" for n, (l, k) in enumerate(spans)))
        self.write("c_towers.csv", "case,line,tower,x,y,peak_steel_T_C,closest_burn_m,peak_fire_flux_W_m2\n" + "".join(
            f"c,{l},{k},0,0,{steel_T},0,{1000.0 * (n + 1)}\n" for n, (l, k) in enumerate(towers)))
        self.write("fire_stats.csv", "step,time_s,head_ros_ms,burned_area_ha\n0,0,1,0\n9,2000,1,5\n")
        self.write("ignitions_spinup.csv", "# t x y radius\n0 0 0 100\n")
        self.write("lines_meta.json", json.dumps([dict(name="L1", frames=True, **l1), dict(name="L2", frames=True, **l2)]))

    def flagged(self, *args):
        self.files(*args)
        self.run_ = tool("fire_lines_fragility.py", self.d, f"c={self.d}", cwd=self.d)
        if self.run_.returncode:
            return None
        self.assertTrue(os.path.getsize(os.path.join(self.d, "fragility_fire.png")) > 0)
        f = self.read("summary.json")["pool"]["flagged"]
        return f["wire"], f["tower"]

    def test_each_line_flags_at_its_own_limit(self):
        self.assertEqual(self.flagged({}, dict(wire_limit_C=200, steel_limit_C=500)), (1, 1), self.run_.stderr)
        self.assertEqual(self.flagged(dict(wire_limit_C=200, steel_limit_C=500), {}), (2, 3), self.run_.stderr)

    def test_defaults(self):
        self.assertEqual(self.flagged({}, {}, 100.0, 400.0), (0, 0), self.run_.stderr)
        self.assertEqual(self.flagged({}, {}, 100.1, 400.1), (3, 4), self.run_.stderr)

    def test_limits_are_recorded_when_set(self):
        self.assertEqual(self.flagged(dict(wire_limit_C=180), dict(wire_limit_C=200, steel_limit_C=500), 150.0, 390.0), (0, 0),
                         self.run_.stderr)
        self.assertEqual(self.read("summary.json")["pool"]["limits_C"],
                         dict(wire={"c L1": 180.0, "c L2": 200.0}, tower={"c L1": 400.0, "c L2": 500.0}))
        self.flagged({}, {})
        self.assertNotIn("limits_C", self.read("summary.json")["pool"])

    def test_one_curve_per_limit(self):
        self.files({}, dict(wire_limit_C=200))
        rows = [(l, k, 1000.0 * (k + 1), 20 + 4 * (k + 1) * (0.8, 1.0, 1.25)[k % 3]) for l in ("L1", "L2") for k in range(80)]
        self.write("c_spans.csv", "case,line,span,length_m,peak_T_C,peak_fire_flux_W_m2,closest_burn_m,fire_dx_m\n" + "".join(
            f"c,{l},{k},300,{T:.2f},{E},0,40\n" for l, k, E, T in rows))
        run = tool("fire_lines_fragility.py", self.d, f"c={self.d}", cwd=self.d)
        self.assertEqual(run.returncode, 0, run.stderr)
        fits = self.read("summary.json")["pool"]["fits"]
        self.assertEqual(set(fits), {"wire 100 C", "wire 200 C", "tower"})
        for name, median in (("wire 100 C", 20.0), ("wire 200 C", 45.0)):
            self.assertAlmostEqual(fits[name]["median_kW"] / median, 1.0, delta=0.08)

    def typed(self, l1, l2, slopes=(4, 2), folder=None, case="c"):
        """80 spans per line with T = 20 + slope E (E in kW/m^2, scattered by 0.8, 1 and 1.25), one slope per line."""
        self.files(l1, l2)
        rows = [(l, k, 1000.0 * (k + 1), 20 + m * (k + 1) * (0.8, 1.0, 1.25)[k % 3]) for l, m in zip(("L1", "L2"), slopes) for k in range(80)]
        self.write(f"{case}_spans.csv", "case,line,span,length_m,peak_T_C,peak_fire_flux_W_m2,closest_burn_m,fire_dx_m\n" + "".join(
            f"{case},{l},{k},300,{T:.2f},{E},0,40\n" for l, k, E, T in rows))
        if folder:      # a second case: its figure files beside the first one's, its run files in a folder of its own
            os.rename(os.path.join(self.d, "c_towers.csv"), os.path.join(self.d, f"{case}_towers.csv"))
            os.mkdir(os.path.join(self.d, folder))
            for name in ("fire_stats.csv", "ignitions_spinup.csv", "lines_meta.json"):
                os.rename(os.path.join(self.d, name), os.path.join(self.d, folder, name))

    def pool(self, *cases, code=0):
        self.run_ = tool("fire_lines_fragility.py", self.d, *(cases or (f"c={self.d}",)), cwd=self.d)
        self.assertEqual(self.run_.returncode, code, self.run_.stderr)
        self.assertNotIn("Traceback", self.run_.stderr)
        return None if code else self.read("summary.json")["pool"]

    def test_one_curve_per_type(self):
        self.typed(dict(wire_type="ACSR/Drake"), dict(wire_type="AAC/Tulip"))
        pool = self.pool()
        self.assertEqual(set(pool["fits"]), {"wire ACSR/Drake", "wire AAC/Tulip", "tower"})
        for name, median in (("wire ACSR/Drake", 20.0), ("wire AAC/Tulip", 40.0)):
            self.assertAlmostEqual(pool["fits"][name]["median_kW"] / median, 1.0, delta=0.08)
        self.assertEqual(pool["types"], dict(wire={"c L1": "ACSR/Drake", "c L2": "AAC/Tulip"}, tower={"c L1": None, "c L2": None}))
        self.assertNotIn("limits_C", pool)
        self.assertEqual(pool["counts"], {"wire ACSR/Drake": dict(n=80, flagged=59), "wire AAC/Tulip": dict(n=80, flagged=40),
                                          "tower": dict(n=4, flagged=4)})

    def test_one_type_is_one_curve(self):
        self.typed({}, {})
        plain = self.pool()
        self.assertEqual(set(plain["fits"]), {"wire", "tower"})
        self.assertNotIn("types", plain)
        self.assertNotIn("counts", plain)
        self.typed(dict(wire_type="ACSR/Drake"), dict(wire_type="ACSR/Drake"))
        pool = self.pool()
        self.assertEqual(set(pool["fits"]), {"wire ACSR/Drake", "tower"})
        self.assertEqual(pool["fits"]["wire ACSR/Drake"], plain["fits"]["wire"])
        # between the curves of its two halves, 20 and 40 kW/m^2
        self.assertTrue(24.0 < plain["fits"]["wire"]["median_kW"] < 34.0, plain["fits"])

    def test_one_curve_per_type_and_limit(self):
        self.typed(dict(wire_type="ACSR/Drake"), dict(wire_type="ACSR/Drake", wire_limit_C=200), slopes=(4, 4))
        fits = self.pool()["fits"]
        self.assertEqual(set(fits), {"wire ACSR/Drake 100 C", "wire ACSR/Drake 200 C", "tower"})
        for name, median in (("wire ACSR/Drake 100 C", 20.0), ("wire ACSR/Drake 200 C", 45.0)):
            self.assertAlmostEqual(fits[name]["median_kW"] / median, 1.0, delta=0.08)
        # two types that share one of two limits stay apart
        self.typed(dict(wire_type="ACSR/Drake", wire_limit_C=200), dict(wire_type="AAC/Tulip"), folder="d", case="d")
        self.typed(dict(wire_type="ACSR/Drake"), dict(wire_type="AAC/Tulip"))
        fits = self.pool(f"c={self.d}", f"d={os.path.join(self.d, 'd')}")["fits"]
        self.assertEqual(set(fits), {"wire AAC/Tulip 100 C", "wire ACSR/Drake 100 C", "wire ACSR/Drake 200 C", "tower"})

    def test_a_type_pools_its_cases(self):
        # Drake is L1 in case c and L2 in case d and follows 20 + 4 E in both; Tulip is the other line, with 20 + 2 E
        self.typed(dict(wire_type="AAC/Tulip"), dict(wire_type="ACSR/Drake"), slopes=(2, 4), folder="d", case="d")
        self.typed(dict(wire_type="ACSR/Drake"), dict(wire_type="AAC/Tulip"))
        pool = self.pool(f"c={self.d}", f"d={os.path.join(self.d, 'd')}")
        self.assertEqual(set(pool["fits"]), {"wire ACSR/Drake", "wire AAC/Tulip", "tower"})
        for name, median, flagged in (("wire ACSR/Drake", 20.0, 118), ("wire AAC/Tulip", 40.0, 80)):
            self.assertAlmostEqual(pool["fits"][name]["median_kW"] / median, 1.0, delta=0.08)
            self.assertEqual(pool["counts"][name], dict(n=160, flagged=flagged))
        # the same lines pooled by their place in the file instead: each curve between the two
        self.typed(dict(wire_type="ACSR/Drake"), dict(wire_type="AAC/Tulip"), slopes=(2, 4), folder="e", case="e")
        self.typed(dict(wire_type="ACSR/Drake"), dict(wire_type="AAC/Tulip"))
        fits = self.pool(f"c={self.d}", f"e={os.path.join(self.d, 'e')}")["fits"]
        for name in ("wire ACSR/Drake", "wire AAC/Tulip"):
            self.assertTrue(24.0 < fits[name]["median_kW"] < 34.0, fits)

    def test_tower_types(self):
        self.files(dict(tower_type="lattice"), dict(tower_type="H-frame", steel_limit_C=500))
        pool = self.pool()
        self.assertEqual(set(pool["fits"]) | set(pool["no_fit"]), {"wire", "tower H-frame 500 C", "tower lattice 400 C"})
        self.assertEqual(pool["types"], dict(wire={"c L1": None, "c L2": None}, tower={"c L1": "lattice", "c L2": "H-frame"}))
        self.files(dict(tower_type="lattice"), dict(tower_type="H-frame"))
        self.assertEqual(set(self.pool()["fits"]), {"wire", "tower H-frame", "tower lattice"})

    def test_named_and_unnamed_lines_do_not_mix(self):
        self.files(dict(wire_type="ACSR/Drake"), {})
        self.pool(code=1)
        self.assertIn("wire_type: no name for line(s) c L2 (case and line), and another line has one", self.run_.stderr)
        self.files({}, dict(tower_type="lattice"))
        self.pool(code=1)
        self.assertIn("tower_type: no name for line(s) c L1 (case and line)", self.run_.stderr)
        self.typed({}, {}, folder="d", case="d")
        self.typed(dict(wire_type="ACSR/Drake"), dict(wire_type="ACSR/Drake"))
        self.pool(f"c={self.d}", f"d={os.path.join(self.d, 'd')}", code=1)
        self.assertIn("wire_type: no name for line(s) d L1, d L2 (case and line)", self.run_.stderr)
        # limits that the names of the curves cannot tell apart
        self.files({}, dict(wire_limit_C=100.0000001))
        self.pool(code=1)
        self.assertIn("two limits of one kind and type are written alike", self.run_.stderr)

    def fit(self, towers):
        """The tool's (fit, no_fit) of made-up towers (kW/m^2, flagged), and its exit code."""
        self.files({}, {})
        self.write("c_towers.csv", "case,line,tower,x,y,peak_steel_T_C,closest_burn_m,peak_fire_flux_W_m2\n" + "".join(
            f"c,{('L1', 'L2')[n % 2]},{n + 1},0,0,{500 if y else 20},0,{1000.0 * E}\n" for n, (E, y) in enumerate(towers)))
        self.run_ = tool("fire_lines_fragility.py", self.d, f"c={self.d}", cwd=self.d)
        self.assertEqual(self.run_.returncode, 0, self.run_.stderr)
        pool = self.read("summary.json")["pool"]
        return pool["fits"]["tower"], pool["no_fit"].get("tower")

    def test_items_without_exposure_do_not_move_the_fit(self):
        f, why = self.fit([(0, 0)] * 10 + [(10, 0), (20, 1), (30, 0), (50, 1)])      # test_fire_lines_run.py has more
        self.assertIsNone(why)
        self.assertAlmostEqual(f["median_kW"], 23.772, places=2)

    def test_a_tower_has_its_own_exposure(self):
        f, why = self.fit([(3, 0), (4, 1)])        # its spans have 1, 2 and 3 kW/m^2
        self.assertEqual((f, why["median_above_kW"], why["median_below_kW"]), (None, 3, 4))

    def test_missing_data_stop_the_tool(self):
        good = ("spans", "line,span,peak_T_C,peak_fire_flux_W_m2,closest_burn_m,fire_dx_m\n", "L1,0,20,0,inf,40\n", "L2,0,20,0,inf,40\n")
        for what, head, l1, l2, words in ((*good[:3], "", "no spans of line L2"), (*good[:3], "L2,0,nan,0,inf,40\n", "peak_T_C is not a finite"),
                                          ("towers", "line,tower,peak_steel_T_C,peak_fire_flux_W_m2\n", "L1,1,20,0\n", "", "no towers of line L2"),
                                          ("towers", "line,tower,peak_steel_T_C\n", "L1,1,20\n", "L2,1,20\n", "run fire_lines_plot.py again"),
                                          ("spans", good[1].replace(",closest_burn_m", ""), "L1,0,20,0,40\n", "L2,0,20,0,40\n", "no column closest_burn_m")):
            with self.subTest(words=words):
                self.files({}, {})
                self.write(f"c_{what}.csv", head + l1 + l2)
                run = tool("fire_lines_fragility.py", self.d, f"c={self.d}", cwd=self.d)
                self.assertEqual(run.returncode, 1)
                self.assertIn(words, run.stderr)
                self.assertNotIn("Traceback", run.stderr)

    def test_bad_meta_file_stops_the_tool(self):
        self.assertIsNone(self.flagged(dict(wire_limit_C=-5), {}))
        self.assertIn("line L1: wire_limit_C must be a number", self.run_.stderr)
        self.files({}, {})
        self.write("lines_meta.json", json.dumps([dict(name="L1", frames=True)]))
        run = tool("fire_lines_fragility.py", self.d, f"c={self.d}", cwd=self.d)
        self.assertEqual(run.returncode, 1)
        self.assertIn("no line named L2", run.stderr)


if __name__ == "__main__":
    unittest.main()
