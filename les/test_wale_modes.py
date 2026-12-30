"""Small analytical and diagnostic regressions, one worker, NumPy only."""
import unittest

import numpy as np

from wale_modes import (C, SHAPE, W, band, controls, eddy_sensitivity, hidden_stress, install,
                        markers, periodic, precursor, state)


class WaleModes(unittest.TestCase):
    def test_analytical_modes(self):
        data = controls()
        for h in (data["hidden"], data["advected_hidden"]):
            self.assertLess(h["max_error"], 1.e-13)
            self.assertLess(h["max_velocity_error"], 1.e-13)
            self.assertLess(h["max_final_eddy"], 1.e-13)
        for p in data["planes"]:
            self.assertLessEqual(p["gain"], 1.+1.e-12)
            self.assertLess(p["momentum_error"], 4.e-6)
            self.assertLess(p["impulse_error"], 4.e-6)
        normal = [p for p in data["planes"] if p["polarization"] == "normal"]
        # The half-site plane has exactly zero overlap with alternating x momentum.
        self.assertAlmostEqual(normal[-1]["most_negative"], -1., places=12)
        self.assertGreater(normal[1]["most_negative"], -.99999)
        for row in data["shear"]:
            self.assertAlmostEqual(row["predicted"], row["measured"], places=10)
        self.assertAlmostEqual(data["shear"][1]["predicted_constant_005_nu_ratio"],
                               1.54959, places=5)
        self.assertLess(abs(data["shear"][-1]["nu_ratio"]-1.), .001)
        self.assertGreater(data["modes"][2]["gain"], 1.00001)
        self.assertGreater(data["modes"][3]["gain"], 1.0004)

    def test_hidden_stress_guard(self):
        # This deliberately invalid initial shear exceeds the raw stress limit.
        with self.assertRaises(RuntimeError):
            hidden_stress(amplitude=.8, steps=1)

    def test_precursor(self):
        # A stress of alternating sign, uniform in x and z. The next xy
        # moment changes sign on streaming. The velocity gradient stays zero.
        raw = np.r_[W, 0.][:, None]+np.r_[9*W*C[:, 0]*C[:, 1], 0.][:, None]*(
            .04*(-1.)**np.arange(SHAPE[1]))
        f = np.broadcast_to(raw[:, None, :, None], (20,)+SHAPE)
        q = precursor(f, 0)
        self.assertAlmostEqual(q["next_xy"], -.04*(-1.)**q["site"][1])
        self.assertAlmostEqual(q["next_xy_fd"], 0.)
        np.testing.assert_allclose(q["spanwise_xy"], np.array([-1., 1., -1.])*q["next_xy"])
        with periodic((8, 8, 8)) as flow:
            with self.assertRaises(ValueError):
                state(flow, np.empty((1,)))
        with self.assertRaisesRegex(RuntimeError, "closed"):
            state(flow)

    def test_foil_markers(self):
        for section, count in [(False, 1728), (True, 44)]:
            p, area = markers(section)
            self.assertEqual(p.shape, (count, 3))
            self.assertGreater(min(area), 0.)
            self.assertAlmostEqual(np.average(p[:, 2], weights=area), 23.5)
            self.assertAlmostEqual(np.average(p[:, 1], weights=area), 0. if section else 31.5)
            self.assertAlmostEqual(min(p[:, 0]), 24.+16*.0005)
            self.assertAlmostEqual(max(p[:, 0]), 24.+16*.997)

    def test_force_band(self):
        t = np.arange(100)
        self.assertAlmostEqual(band(4.+2*(-1.)**t), 2.)
        self.assertAlmostEqual(band(3.*np.sin(2*np.pi*.41*t)), 3./np.sqrt(2))
        self.assertLess(band(np.cos(2*np.pi*.12*t)), 1.e-14)
        t = np.arange(101)
        self.assertAlmostEqual(band(np.sin(2*np.pi*t*50/101)), 1./np.sqrt(2))

    def test_eddy_derivative_after_projection(self):
        # Vary only Cw at a fixed state. The measured delta in every committed
        # population must match its local sensitivity times the delta in eddy
        # viscosity, even at nonzero velocity under a moving wall projection.
        shape = (8, 5, 6)
        rng = np.random.default_rng(117)
        p = rng.uniform((1., 1., 1.), (7., 4., 5.), (12, 3))
        v = rng.normal(0., .004, p.shape)
        area = rng.uniform(.4, .8, len(p))
        with periodic(shape) as flow:
            flow.initialize(rng.normal(0., .007, shape+(3,)))
            flow.trial(p, v, area)
            flow.commit()
            initial = state(flow)

        def projected(cw):
            with periodic(shape, cw=cw) as flow:
                install(flow, initial)
                flow.trial(p, v, area)
                flow.commit()
                return state(flow)

        phi = eddy_sensitivity(initial, projected(.5))
        change = projected(.5+1.e-5)-projected(.5-1.e-5)
        self.assertGreater(abs(change[:19]).max(), 1.e-10)
        np.testing.assert_allclose(change[:19], phi*change[19], rtol=1.e-6, atol=2.e-14)


if __name__ == "__main__":
    unittest.main()
