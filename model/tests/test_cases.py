import contextlib
import copy
import glob
import io
import math
import os
import unittest

from model import check_cases as cc

EXPECTED = {
    "flat_plate": "compressible",
    "naca0012_a00": "incompressible", "naca0012_a10": "incompressible", "naca0012_a15": "incompressible",
    "naca0012_a00_comp": "compressible", "naca0012_a10_comp": "compressible", "naca0012_a15_comp": "compressible",
    "rae2822": "compressible", "onera_m6": "compressible", "crm_wb": "compressible", "crm_wbt": "compressible",
}


class Cases(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = cc.check_all()
        cls.cases = {c["name"]: c for _, c, _ in cls.result if c}

    def test_all_valid(self):
        for f, _, errors in self.result:
            self.assertEqual(errors, [], f)

    def test_command(self):
        with contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertEqual(cc.main(), 0)
        for name in EXPECTED:
            self.assertIn(name, out.getvalue())

    def test_equations(self):
        self.assertEqual({n: cc.equations(c) for n, c in self.cases.items()}, EXPECTED)
        c = dict(self.cases["rae2822"], mach=0.3)
        self.assertEqual(cc.equations(c), "compressible")
        self.assertEqual(cc.equations(dict(c, mach=0.2999)), "incompressible")

    def test_geometry_names(self):
        self.assertEqual(cc.geometry_of("crm_wbt"), "crm_wbt")
        self.assertEqual(cc.geometry_of("crm_wb"), "crm_wb")
        self.assertEqual(cc.geometry_of("naca0012_a10_comp"), "naca0012")
        self.assertIsNone(cc.geometry_of("naca00125"))

    def test_naca_pairs_differ_only_in_equations(self):
        for a in ("a00", "a10", "a15"):
            p, q = self.cases["naca0012_" + a], self.cases["naca0012_" + a + "_comp"]
            self.assertEqual(p["alpha_deg"], float(a[1:]))
            self.assertEqual({k for k in p if p[k] != q[k]}, {"name", "force_equations"})

    def test_conditions(self):
        want = {"flat_plate": (0.2, 5e6, 0.0), "rae2822": (0.729, 6.5e6, 2.31),
                "onera_m6": (0.84, 14.6e6, 3.06), "crm_wb": (0.85, 5e6, 2.2), "crm_wbt": (0.85, 5e6, 2.2)}
        for n, w in want.items():
            c = self.cases[n]
            self.assertEqual((c["mach"], c["reynolds"], c["alpha_deg"]), w)
        self.assertEqual(self.cases["onera_m6"]["sections_eta"], [0.20, 0.44, 0.65, 0.80, 0.90, 0.96, 0.99])

    def test_temperatures(self):
        t = {n: c["temperature_K"] for n, c in self.cases.items()}
        self.assertEqual(t["flat_plate"], 300.0)            # 540 R / 1.8
        self.assertEqual(t["onera_m6"], 300.0)
        self.assertAlmostEqual(t["rae2822"]*1.8, 460.0, 10)
        for n in ("crm_wb", "crm_wbt"):
            self.assertAlmostEqual((t[n] - 273.15)*1.8 + 32, 100.0, 10)

    def test_crm_reference(self):
        for n in ("crm_wb", "crm_wbt"):
            r = self.cases[n]["reference"]
            self.assertAlmostEqual(r["area"]*275.80**2*2, 594720.0, 6)
            self.assertAlmostEqual(r["moment_center"][0]*275.80, 1325.90, 9)
            self.assertAlmostEqual(r["moment_center"][2]*275.80, 177.95, 9)
            # The rounded example in PLAN.md section 5.5
            self.assertAlmostEqual(r["area"], 3.90926, 5)
            self.assertAlmostEqual(r["moment_center"][0], 4.80747, 5)
            self.assertAlmostEqual(r["moment_center"][2], 0.64521, 5)

    def test_m6_area_is_one_half(self):
        """Straight-tapered wing, root chord 1: the area fixes the taper, which must return the mean chord."""
        semispan, r = 1.47602, self.cases["onera_m6"]["reference"]
        taper = 2*r["area"]/semispan - 1
        self.assertTrue(0 < taper < 1)
        self.assertAlmostEqual(2/3*(1 + taper + taper**2)/(1 + taper), r["chord"], 5)
        self.assertLess(2*(r["area"]/2)/semispan - 1, 0)    # as a full area it would need a negative tip chord
        self.assertAlmostEqual(14.6*r["chord"], 11.7, 1)    # both published Reynolds numbers agree

    def test_two_dimensional_reference(self):
        for n, c in self.cases.items():
            if not c["half_model"]:
                x = 0.0 if n == "flat_plate" else 0.25
                self.assertEqual(c["reference"], {"area": 2.0 if n == "flat_plate" else 1.0, "chord": 1.0,
                                                   "moment_center": [x, 0.0, 0.0]})

    def test_every_data_file(self):
        found = {os.path.relpath(f, cc.ROOT) for f in glob.glob(os.path.join(cc.ROOT, "data", "*", "*.csv"))}
        unused = {"data/onera_m6/cp_experiment_a606.csv",       # other angle, no case yet
                  "data/rae2822/coordinates.csv"}               # shape, read by model.rae2822
        self.assertEqual(found, unused | {f for c in self.cases.values() for f in c["data_files"]})
        for f in found:
            self.assertEqual(cc.check_data(f), [])

    def test_m6_mesh_levels(self):
        """The four NASA meshes stay apart at every station; points per section as in NASA's file."""
        _, rows = cc.read_data(os.path.join(cc.ROOT, "data/onera_m6/cp_cf_cfl3d_sa.csv"))
        n = {}
        for r in rows:
            n[r["eta"], r["cells"]] = n.get((r["eta"], r["cells"]), 0) + 1
        for eta in {e for e, _ in n}:
            sizes = [n[eta, c] for c in ("69206016", "8650752", "1081344", "135168")]
            self.assertEqual(sizes, sorted(sizes, reverse=True))
            self.assertEqual(len(set(sizes)), 4)
        self.assertEqual(len(n), 28)

    def test_lift_estimate(self):
        _, rows = cc.read_data(os.path.join(cc.ROOT, "data/naca0012/forces_cfl3d_sst.csv"))
        cl = {r["alpha_deg"]: float(r["cl"]) for r in rows}
        self.assertAlmostEqual(cl["10"]*math.sqrt(1 - 0.15**2), 1.066, 3)

    def test_bad_cases_are_rejected(self):
        def change(*path_value):
            c = copy.deepcopy(self.cases["crm_wb"])
            d = c
            for k in path_value[:-2]:
                d = d[k]
            d[path_value[-2]] = path_value[-1]
            return c
        good = self.cases["crm_wb"]
        self.assertEqual(cc.check_case(good, "crm_wb.json"), [])
        bad = [change("extra", 1), change("name", "other"), change("mach", "0.85"), change("mach", -1),
               change("mach", True), change("temperature_K", 100.0), change("force_equations", "auto"),
               change("turbulence", "model", "SA"), change("turbulence", "extra", 1),
               change("reference", "area", 0), change("reference", "moment_center", [0, 0]),
               change("half_model", False), change("target_cl", None), change("target_cl_tolerance", None),
               change("sections_eta", [0.5, 0.2]), change("sections_eta", [1.2]),
               change("data_files", ["data/none.csv"]), change("data_files", ["../x.csv"]),
               {k: v for k, v in good.items() if k != "alpha_deg"}]
        for c in bad:
            self.assertNotEqual(cc.check_case(c, "crm_wb.json"), [], c)


if __name__ == "__main__":
    unittest.main()
