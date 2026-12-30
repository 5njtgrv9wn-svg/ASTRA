"""Stress blend controls, moving-wall reversibility and restart compatibility."""

import json
import unittest
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from analytic import sheet
from astra_les import Flow, _library
from hrr_study import activation_report, history, records, spectrum
from refined_les import RefinedFlow
from surface_study import box, couette
from taylor_green import run as vortex
from test_les import C, W, H, config, markers, equilibrium, recursive_populations
from test_wale import balance, viscosity, wale
from wale_modes import (C as DIRECTIONS, DT, SHAPE, activation, hidden_stress, shear, state)


def hybrid(**options):
    return wale(**{"collision": "recursive", "hrr": "defect", **options})


def reference(a, f):
    """Independent full tensor and entropy-defect calculation in test_les order."""
    b = np.stack([np.roll(a[..., q], c, axis=(0, 1, 2)) for q, c in enumerate(C)], axis=-1)
    r = b.sum(axis=-1)
    u = (b@C)/r[..., None]
    vel = u*f.dx/f.dt
    gradient = np.stack([(np.roll(vel, -1, j)-np.roll(vel, 1, j))/(2*f.dx)
                         for j in range(3)], axis=-1)
    eddy = viscosity(gradient, f.dx, f.config.cw)
    tau = .5+3*(f.nu+eddy)*f.dt/f.dx**2

    def dev(z):
        return z-np.eye(3)*np.trace(z, axis1=-1, axis2=-2)[..., None, None]/3.

    raw = dev(np.einsum("...q,qi,qj->...ij", b-equilibrium(r, u), C, C))
    fd = dev(gradient+gradient.swapaxes(-1, -2))*(-r*tau*f.dt/3.)[..., None, None]
    # Use the quadratic population norm, independently of the tensor identity in C++.
    defect = 4.5*W*np.einsum("qij,...ij->...q", H, raw-fd)/r[..., None]
    d = .5*np.sum(defect**2/W, axis=-1)
    beta = d/(1.+d)
    stress = (raw+fd*d[..., None, None])*((1.-1./tau)/(1.+d))[..., None, None]
    return recursive_populations(r, u, stress), beta, eddy


class HrrTests(unittest.TestCase):
    def test_configuration(self):
        for options in (dict(collision="regularized"), dict(sgs="smagorinsky", cw=None),
                        dict(boundary="channel"), dict(cs=.16), dict(cw=None),
                        *(dict(hrr=x) for x in (True, False, .005, 0., [], "deffect", "HRR"))):
            with self.subTest(options=options), self.assertRaises(ValueError):
                hybrid(**options)
        with self.assertRaises(ValueError):
            Flow.grid_bytes((8, 1, 8), hrr="defect")
        with self.assertRaisesRegex(ValueError, "uniform"):
            RefinedFlow(**config(), fine_box=((0, 0, 0), (8, 7, 8)), hrr="defect")
        with self.assertRaisesRegex(ValueError, "uniform"):
            RefinedFlow.grid_bytes((9, 8, 9), fine_box=((0, 0, 0), (8, 7, 8)), hrr="defect")
        with hybrid() as f:
            size = Flow.grid_bytes(f.shape, sgs="wale")
            actual = Flow.grid_bytes(f.shape, sgs="wale", hrr="defect")
            self.assertEqual(actual-size, 16*np.prod(f.shape))
            self.assertEqual(asdict(f.config)["hrr"], "defect")
            self.assertFalse(f.hrr_weights().any())
            x, tri = box((3., 3., 3.), (5., 4., 5.))
            with self.assertRaisesRegex(ValueError, "exterior"):
                f.set_surface(f.origin+x*f.dx, tri, interior=True)
        for args in (config(), config(collision="recursive", sgs="wale", cs=0., cw=.5)):
            with Flow(**args) as f:
                self.assertNotIn("hrr", asdict(f.config))
                with self.assertRaisesRegex(RuntimeError, "hrr"):
                    f.hrr_weights()
        with patch("astra_les._library", return_value=SimpleNamespace(astra_les_trial=None)):
            with self.assertRaisesRegex(RuntimeError, "rebuilding"):
                hybrid()

    def test_three_dimensional_populations(self):
        with hybrid(cw=.41) as f:
            rng = np.random.default_rng(127)
            vel = rng.uniform(-.32, .32, f.shape+(3,))
            rho = f.rho*rng.uniform(.996, 1.004, f.shape)
            f.initialize(vel, rho)
            a = recursive_populations(rho/f.rho, vel*f.dt/f.dx, np.zeros(f.shape+(3, 3)))
            p = f.rho*(a@C).sum(axis=(0, 1, 2))
            order = [np.flatnonzero(np.all(DIRECTIONS == c, axis=1)).item() for c in C]
            for _ in range(5):
                a, weights, eddy = reference(a, f)
                f.trial()
                f.commit()
                actual = np.moveaxis(state(f)[order], 0, -1)
                assert_allclose(actual, a, atol=3.e-15, rtol=2.e-13)
                assert_allclose(f.hrr_weights(), weights, atol=1.e-16, rtol=1.e-11)
                assert_allclose(f.fields()["nu_sgs"], eddy, atol=1.e-14)
                assert_allclose(f.rho*(actual@C).sum(axis=(0, 1, 2)), p, atol=1.e-12)
                self.assertAlmostEqual(f.fields()["density"].sum(), rho.sum(), delta=1.e-10)
            self.assertGreater(f.hrr_weights().max(), 1.e-6)

    def test_shear_and_stress(self):
        for a, u in ((.05, 0.), (.24, 0.), (.05, .06)):
            h = hidden_stress(amplitude=a, steps=200, hrr="defect", speed=u, modulated=u != 0.)
            self.assertLess(h["max_error"], 2.e-13)
            self.assertLess(h["max_weight_error"], 2.e-13)
            self.assertLess(h["max_velocity_error"], 1.e-13)
        with self.assertRaisesRegex(RuntimeError, "WALE"):
            hidden_stress(amplitude=.8, steps=1, hrr="defect")
        for n in (8, 16, 64):
            q = shear(n, hrr="defect")
            self.assertAlmostEqual(q["measured"], q["predicted"], places=10)

    def test_discarded_first_predictor(self):
        with hybrid() as f:
            v = np.random.default_rng(44).uniform(-.08, .08, f.shape+(3,))
            f.initialize(v)
            f.trial()
            f.rollback()
            f.initialize(np.zeros_like(v))
            self.assertFalse(f.hrr_weights().any())

    def test_comoving_body(self):
        p, faces = box((3.96, 3.4, 4.04), (11.96, 7.7, 8.04))
        move = np.array([.035, .012, -.03])
        with hybrid(shape=(17, 13, 15)) as f:
            u = move*f.dx/f.dt
            f.initialize(np.broadcast_to(u, f.shape+(3,)))
            f.set_surface(p*f.dx+f.origin, faces)
            for step in range(1, 5):
                x = (p+step*move)*f.dx+f.origin
                force = f.trial_surface(x, np.broadcast_to(u, p.shape))
                f.commit()
                self.assertLess(abs(force).max(), 5.e-12)
                self.assertLess(f.hrr_weights().max(), 1.e-24)

    def test_diffuse_commit_and_restart(self):
        kernels = ["roma", "linear"]
        if hasattr(_library(), "astra_les_trial_bao5"):
            kernels.append("bao5")
        for bc in ("open", "radiation", "periodic"):
            for kernel in kernels:
                with self.subTest(bc=bc, kernel=kernel), TemporaryDirectory() as tmp, \
                        hybrid(boundary=bc, marker_kernel=kernel) as f:
                    path = Path(tmp)/"snapshot"
                    f.initialize(np.random.default_rng(40).normal(0., .08, f.shape+(3,)))
                    p, v, area = markers(f)
                    target = f.trial(p, v, area)
                    f.trial(p+.2*f.dx, -v, area)
                    self.assertFalse(f.hrr_weights().any())
                    assert_array_equal(target, f.trial(p, v, area))
                    f.commit()
                    weights = f.hrr_weights()
                    self.assertGreater(weights.max(), 0.)
                    if bc != "periodic":
                        self.assertFalse(weights[[0, -1]].any())
                    current = state(f)
                    f.trial(p, -v, area)
                    f.save(path)
                    f.rollback()
                    assert_array_equal(weights, f.hrr_weights())
                    assert_array_equal(current, state(f))
                    with Flow.load(path) as restored:
                        self.assertEqual(asdict(f.config), asdict(restored.config))
                        assert_array_equal(weights, restored.hrr_weights())
                        assert_array_equal(f.trial(p, v, area), restored.trial(p, v, area))
                        f.commit()
                        restored.commit()
                        assert_array_equal(state(f), state(restored))
                        assert_array_equal(f.hrr_weights(), restored.hrr_weights())

    def test_sharp_retrial_occupancy_and_balance(self):
        p, faces = box((3.98, 3.14, 4.79), (11.98, 7.65, 9.45))
        with TemporaryDirectory() as tmp, hybrid(shape=(17, 13, 15)) as f:
            path = Path(tmp)/"state"
            x = f.origin+p*f.dx
            f.initialize(np.random.default_rng(78).normal(0., .011, f.shape+(3,)))
            f.set_surface(x, faces)
            mass0, momentum = balance(f)
            velocity = np.broadcast_to([.033, .001, -.002], p.shape)*f.dx/f.dt
            for i in range(1, 4):
                dest = x+i*f.dt*velocity
                before = f.hrr_weights()
                expected = f.trial_surface(dest, velocity)
                f.save(path)
                with Flow.load(path) as single:
                    self.assertEqual(single.config, f.config)
                    assert_array_equal(single.hrr_weights(), before)
                    # A different occupancy, a rejected trial, and a retrial.
                    f.trial_surface(dest-2*f.dt*velocity, -velocity)
                    with self.assertRaisesRegex(RuntimeError, "half a cell"):
                        f.trial_surface(dest+f.dx, velocity)
                    f.rollback()
                    f.trial_surface(dest-2*f.dt*velocity, -velocity)
                    assert_array_equal(before, f.hrr_weights())
                    assert_array_equal(expected, f.trial_surface(dest, velocity))
                    assert_array_equal(expected, single.trial_surface(dest, velocity))
                    f.commit()
                    single.commit()
                    assert_array_equal(f.hrr_weights(), single.hrr_weights())
                    assert_array_equal(state(f), state(single))
                self.assertFalse(f.hrr_weights()[f.solid_mask()].any())
                self.assertGreater(f.hrr_weights().max(), 0.)
                self.assertEqual(activation(f)[0], (~f.solid_mask()).sum())
                d = f.diagnostics()
                if i == 1:
                    self.assertGreater(min(d["covered_sites"], d["uncovered_sites"]), 0)
                mass, now = balance(f)
                self.assertAlmostEqual(mass, mass0, delta=1.e-12)
                assert_allclose(now-momentum+f.dt*expected.sum(axis=0),
                                d["wall_transport_impulse"], atol=2.e-13)
                self.assertAlmostEqual(d["ib_body_work"], f.dt*np.sum(expected*velocity), delta=1.e-14)
                momentum = now

    def test_reject_stale_settings_and_bad_weights(self):
        with TemporaryDirectory() as tmp, hybrid(boundary="radiation") as f:
            path = Path(tmp)/"state.npz"
            f.trial()
            f.commit()
            f.save(path)
            with np.load(path, allow_pickle=False) as archive:
                saved = dict(archive)
            for value in (None, "other", .5, False, True):
                meta = json.loads(saved["metadata"].item())
                meta["config"]["hrr"] = value
                np.savez(path, **{**saved, "metadata": json.dumps(meta)})
                with self.assertRaises(ValueError):
                    Flow.load(path)
            for k in ("hrr", "collision", "cw", "sgs"):
                meta = json.loads(saved["metadata"].item())
                del meta["config"][k]
                np.savez(path, **{**saved, "metadata": json.dumps(meta)})
                with self.assertRaises(ValueError):
                    Flow.load(path)
            meta = json.loads(saved["metadata"].item())
            meta["version"] = 7
            np.savez(path, **{**saved, "metadata": json.dumps(meta)})
            with self.assertRaises(ValueError):
                Flow.load(path)
            for value in (None, np.nan, -.1, 1.001, .5):
                data = saved.copy()
                if value is None:
                    del data["hrr_weights"]
                else:
                    data["hrr_weights"] = data["hrr_weights"].copy()
                    data["hrr_weights"][0, 2, 1] = value
                np.savez(path, **data)
                with self.assertRaises((ValueError, RuntimeError)):
                    Flow.load(path)

    def test_observer_failure_releases_flow(self):
        observed = []

        def interrupt(f):
            self.assertEqual(f.step, 1)
            observed.append(f)
            raise RuntimeError("test interruption")

        with TemporaryDirectory() as folder:
            tests = [(sheet, (12,)), (couette, (4,)),
                     (vortex, (16, 1, 0., Path(folder)/"vortex"))]
            for case, args in tests:
                with self.subTest(case=case.__name__), self.assertRaisesRegex(
                        RuntimeError, "test interruption"):
                    opts = dict(sgs="wale", cw=.5, hrr="defect",
                                collision="recursive", observe=interrupt)
                    case(*args, **opts)
                with self.assertRaisesRegex(RuntimeError, "closed"):
                    observed[-1].hrr_weights()
        self.assertEqual(len(observed), len(tests))

    def test_report(self):
        rows = [[100, .01, .2, 5, 4, 2, 1, 2, 4, 7],
                [120, .03, .3, 32, 20, 4, 3, 3, 5, 8]]
        info = activation_report(rows, [5, 6])
        self.assertEqual(info["max_step"], 6)
        self.assertEqual(info["max_site"], [3, 5, 8])
        self.assertAlmostEqual(info["mean_beta"], 4.6/220.)
        self.assertAlmostEqual(info["fraction_over"]["0.1"], 4./220.)
        rows[0][5] = 8
        with self.assertRaises(ValueError):
            activation_report(rows, [5, 6])
        x = np.arange(1000)
        v = .2+np.cos(2*np.pi*x/200)+2*(-1.)**x
        stats = spectrum(v, .00005)
        self.assertAlmostEqual(stats["rms_to_150_Hz"], .5**.5)
        self.assertAlmostEqual(stats["rms_over_80pct_nyquist"], 2.)
        self.assertAlmostEqual(stats["high_fraction"], 4./4.5)

    def test_force_history_and_blocks(self):
        steps = np.arange(1, 20001)
        raw = np.zeros((len(steps), 5))
        raw[:, 0], raw[:, 1], raw[:, 2] = steps, DT*steps, .2+.06*(-1.)**steps
        raw[:, 3] = .1*np.cos(2*np.pi*steps/500.)
        raw[:, 4] = 1.e-4
        sites = (SHAPE[0]-2)*SHAPE[1]*SHAPE[2]
        beta = np.tile([sites, .0001, .002, 30, 15, 0, 0, 4, 3, 2], (len(steps), 1))
        blended = np.column_stack((raw, beta))
        blended[:, 2] = .19
        blended[5998, 7] = .004
        report = history(blended, True)
        self.assertEqual(report["samples"], 14001)
        self.assertEqual(report["activation_full"]["max_step"], 5999)
        self.assertEqual(report["activation_post"]["max_beta"], .002)
        self.assertEqual(report["activation_post"]["site_updates"], 14001*sites)
        self.assertAlmostEqual(report["lift"]["rms_to_150_Hz"], .1/np.sqrt(2.), delta=.0001)
        with TemporaryDirectory() as root:
            records(Path(root), raw, blended)
            blocks = np.genfromtxt(Path(root)/"blocks.csv", delimiter=",", names=True)
            onset = np.genfromtxt(Path(root)/"onset.csv", delimiter=",", names=True)
        self.assertEqual(len(blocks), 200)
        assert_allclose(blocks["alt_original"], .06, atol=1.e-14)
        assert_allclose(blocks["alt_defect"], 0., atol=1.e-14)
        assert_allclose(blocks["fraction_over_0001"], 15./sites)
        self.assertEqual(len(onset), 81)
        self.assertEqual(onset["step"][0], 3830)


if __name__ == "__main__":
    unittest.main()
