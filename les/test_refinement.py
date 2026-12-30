"""Serial regression checks for transfer, synchronization, physical units and wall reactions."""
import copy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from astra_les import Flow
from refined_les import RefinedFlow
from refinement_study import pulse
from refinement_symbol import plane_wave
from surface_study import box, ring
from test_les import C, recursive_populations


DIRECTIONS = np.array([(0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0),
                       (0, 0, 1), (0, 0, -1), (1, 1, 0), (-1, -1, 0), (1, -1, 0),
                       (-1, 1, 0), (1, 0, 1), (-1, 0, -1), (1, 0, -1), (-1, 0, 1),
                       (0, 1, 1), (0, -1, -1), (0, 1, -1), (0, -1, 1)])
ORDER = [np.flatnonzero(np.all(C == q, axis=1)).item() for q in DIRECTIONS]


def options(**changes):
    args = dict(shape=(48, 1, 44), dx=.02, dt=.0008, rho=1.2, nu=.003, boundary="periodic",
                fine_box=((6, 0, 6), (40, 0, 38)), collision="recursive")
    args.update(changes)
    return args


def uniform(args):
    return Flow(**{k: v for k, v in args.items() if k != "fine_box"})


def advance(f, steps):
    for _ in range(steps):
        f.trial()
        f.commit()


def arrays(path):
    with np.load(path, allow_pickle=False) as archive:
        return {name: archive[name] for name in archive.files}


def independent_budget(path):
    """Trapezoidal composite quadrature of postcollision populations at synchronization."""
    data = arrays(path)
    meta = json.loads(data["refinement"].item())
    assert not meta["last"]["step"] % 2
    c = meta["config"]
    assert c["boundary"] == "periodic"
    lo, hi = np.asarray(c["fine_box"])
    a, b = data["fine"][:19], data["coarse"][:19]
    tile = np.zeros(a.shape[1:])
    tile[tuple(slice(2, -2) if n != m else slice(None)
               for n, m in zip(a.shape[1:], c["shape"]))] = 1.
    for d, (n, m) in enumerate(zip(a.shape[1:], c["shape"])):
        if n != m:
            q = np.moveaxis(tile, d, 0)
            q[[2, -3]] *= .5
    other = np.ones(b.shape[1:])
    other[tuple(slice(l//2, h//2+1) for l, h in zip(lo, hi))] -= tile[::2, ::2, ::2]
    ratio = 4 if c["shape"][1] == 1 else 8
    sums = np.einsum("qijk,ijk->q", a, tile) + ratio*np.einsum("qijk,ijk->q", b, other)
    unit = c["rho"]*c["dx"]**3
    return sums.sum()*unit, (sums @ DIRECTIONS)*(unit*c["dx"]/c["dt"])


class Refinement(unittest.TestCase):
    def equal_fields(self, a, b):
        self.assertEqual(a.keys(), b.keys())
        for name in a:
            np.testing.assert_array_equal(a[name], b[name], err_msg=name)

    def test_alignment_domain_and_guard(self):
        for changes in (dict(shape=(47, 1, 44)), dict(shape=(48, 3, 44)),
                        dict(shape=(48, 1, 45)), dict(boundary="channel"),
                        dict(fine_box=((0, 0, 0), (47, 0, 43))),
                        dict(fine_box=((2, 0, 4), (40, 0, 38))),
                        dict(fine_box=((7, 0, 6), (40, 0, 38))),
                        dict(fine_box=((6, 0, 6), (14, 0, 38))),
                        dict(fine_box=((6, 0, 6), (40, 0, 41))),
                        dict(fine_box=((6., 0, 6), (40, 0, 38))),
                        dict(shape=(49, 1, 44), boundary="open", gust_frequency=325.,
                             gust_amplitude=.2)):
            with self.subTest(changes=changes), self.assertRaises((TypeError, ValueError)):
                RefinedFlow(**options(**changes))
        with RefinedFlow(**options()) as f:
            self.assertEqual(f.fine_interior, ((8, 0, 8), (38, 0, 36)))
            f.trial()
            with self.assertRaisesRegex(ValueError, "10 fine"):
                f.trial([[.30, 0., .4]], [[0., 0., 0.]], [.001])
            with self.assertRaises(RuntimeError):
                f.commit()
            for p in ([(48, 0, 1)], [(1, -1, 1)], [(2, 0, 44)]):
                with self.assertRaises(IndexError):
                    f.probes(p)
            with self.assertRaises(ValueError):
                f.probes([(3., 0, 9)])
            with self.assertRaises(TypeError):
                copy.deepcopy(f)
        with self.assertRaisesRegex(RuntimeError, "closed"):
            f.trial()

    def test_corner_free_stream_and_units(self):
        speed = (.71, .14, -.12)
        for collision in ("recursive", "regularized"):
            with RefinedFlow(**options(shape=(32, 28, 28), fine_box=((4, 4, 4), (26, 22, 22)),
                                       velocity=speed, collision=collision)) as f:
                initial = f.fields()
                u = initial["velocity"]
                rho = 1.012*f.rho
                f.initialize(u, np.full(f.shape, rho))
                expected_volume = np.prod(f.shape)*f.dx**3
                for n in (1, 1, 7, 7):
                    advance(f, n)
                    state = f.fields()
                    np.testing.assert_allclose(state["velocity"], u, atol=9e-13, rtol=0.)
                    np.testing.assert_allclose(state["pressure"], .012*f.rho*(f.dx/f.dt)**2/3,
                                               rtol=0., atol=4e-12)
                    totals = f.integrals()
                    self.assertAlmostEqual(totals["volume_m3"], expected_volume, places=13)
                    self.assertAlmostEqual(totals["mass_kg"], rho*expected_volume, places=12)
                    self.assertAlmostEqual(totals["kinetic_energy_J"],
                                           .5*np.dot(speed, speed)*rho*expected_volume, places=12)
                    np.testing.assert_allclose(totals["momentum_kg_m_s"],
                                               np.array(speed)*rho*expected_volume, atol=1e-13)
                self.assertLess(f.interface_diagnostics()["velocity_max"], 2e-13)

    def test_initialization_and_sparse_outputs(self):
        rng = np.random.default_rng(61)
        for dims, bounds in [((48, 1, 44), ((6, 0, 0), (40, 0, 43))),
                             ((40, 24, 32), ((0, 4, 4), (39, 18, 26))),
                             ((24, 2, 24), ((0, 0, 4), (23, 1, 18)))]:
            with RefinedFlow(**options(shape=dims, fine_box=bounds)) as f:
                u = rng.normal(size=dims+(3,))*.03
                f.initialize(u)
                start = f.fields()
                bad = u.copy()
                bad[(0, 0, 0)] = 100.
                with self.assertRaises(RuntimeError):
                    f.initialize(bad)
                self.equal_fields(f.fields(), start)
                ijk = rng.integers(0, dims, size=(97, 3))
                for n in (0, 1, 1, 3):
                    advance(f, n)
                    all_fields = f.fields()
                    self.equal_fields(f.fields(ijk), f.probes(ijk))
                    self.equal_fields(f.probes(ijk),
                                      {k: a[tuple(ijk.T)] for k, a in all_fields.items()})
                    clip = tuple(slice(a, b+1) for a, b in zip(*f.fine_interior))
                    self.equal_fields(f.fine_fields(), {k: a[clip] for k, a in all_fields.items()})
                    mx = f.extrema()
                    self.assertLessEqual(np.max(abs(all_fields["density"]-f.rho)),
                                         mx["density_departure_max"]+1e-14)
                    self.assertLessEqual(np.linalg.norm(all_fields["velocity"], axis=-1).max(),
                                         mx["speed_max"]+1e-14)
                    self.assertLessEqual(all_fields["nu_sgs"].max(), mx["nu_sgs_max"]+1e-14)

    def test_actual_inlet_and_odd_interpolation(self):
        for boundary in ("open", "radiation"):
            args = options(shape=(49, 1, 44), boundary=boundary, velocity=(1.05, 0., -.03),
                           ramp_steps=11, gust_amplitude=.16, gust_frequency=50., gust_cycles=1)
            with RefinedFlow(**args) as f, uniform(args) as g:
                for step in range(32):
                    a = f.probes([[0, 0, 0]])
                    advance(f, 1)
                    advance(g, 1)
                    self.assertEqual(f.inlet_velocity, g.inlet_velocity)
                    b = f.probes([[0, 0, 0]])
                    if not step % 2:
                        old, mid = a, b
                    else:
                        np.testing.assert_allclose(b["velocity"][0], f.inlet_velocity, atol=2e-14)
                        np.testing.assert_allclose(mid["density"], .5*(old["density"]+b["density"]))
                        np.testing.assert_allclose(mid["velocity"]*mid["density"], .5*(
                            old["velocity"]*old["density"] + b["velocity"]*b["density"]))

    def test_periodic_mass_and_impulse_independent_of_solver_totals(self):
        with TemporaryDirectory() as folder, RefinedFlow(**options(
            shape=(40, 32, 28), fine_box=((6, 4, 4), (34, 26, 22)))) as f:
            path = Path(folder)/"flow.npz"
            rng = np.random.default_rng(502)
            f.initialize(rng.normal(.13, .04, size=f.shape+(3,)),
                         rng.normal(f.rho, .001, size=f.shape))
            f.save(path)
            m, p = independent_budget(path)
            for _ in range(24):
                advance(f, 1)
                state = f.integrals()
                self.assertLess(abs(state["mass_kg"]-m), 4e-14)
                self.assertLess(np.linalg.norm(state["momentum_kg_m_s"]-p), 3e-14)
            f.save(path)
            m2, p2 = independent_budget(path)
            self.assertLess(abs(m-m2), 4e-14)
            self.assertLess(np.linalg.norm(p-p2), 3e-14)
            np.testing.assert_allclose(f.integrals()["momentum_kg_m_s"], p2, atol=1e-14)

    def test_affine_strain_at_tau_one(self):
        # One exactly affine shear, well away from its periodic discontinuity.
        # For tau_f=1 an attempted post-collision rescaling by 1/(tau_f-1)
        # fails. The expected shear stress is obtained directly from the slope.
        with TemporaryDirectory() as folder:
            path = Path(folder)/"flow.npz"
            args = options(shape=(80, 1, 8), dx=1., dt=1., rho=1., nu=1./6, cs=0.,
                           fine_box=((22, 0, 0), (58, 0, 7)))
            with RefinedFlow(**args) as f:
                f.save(path)
            data = arrays(path)
            slope = 1.e-6
            for key, h, start in (("fine", 1, 22), ("coarse", 2, 0)):
                shape = data[key].shape[1:]
                u = np.zeros(shape+(3,))
                u[..., 2] = slope*(np.indices(shape)[0]*h+start-40.)
                stress = np.zeros(shape+(3, 3))
                tau = .5+.5/h
                stress[..., 0, 2] = stress[..., 2, 0] = (1.-tau)*slope*h/3.
                post = recursive_populations(np.ones(shape), u, stress)
                data[key][:19] = np.moveaxis(post[..., ORDER], -1, 0)
            np.savez(path, **data)
            with RefinedFlow.load(path) as f:
                expected = f.fields()["velocity"][18:62, :, :, 2]
                advance(f, 6)
                np.testing.assert_allclose(f.fields()["velocity"][18:62, :, :, 2],
                                           expected, rtol=0., atol=4e-13)
                self.assertLess(f.interface_diagnostics()["velocity_max"], 5e-13)

    def test_diffuse_reactions_and_momentum(self):
        for marker in ("roma", "linear", "bao5"):
            args = options(marker_kernel=marker)
            with RefinedFlow(**args) as f, uniform(args) as g:
                p = np.array([[20.1, 0., 21.], [21., 0., 21.], [22.8, 0., 21.3]])*f.dx
                v = np.broadcast_to([.01, .005, -.12], p.shape)
                a = np.full(len(p), f.dx**2)
                impulse = np.zeros(3)
                for j in range(32):
                    force = f.trial(p, v, a)
                    force_g = g.trial(p, v, a)
                    if j < 5:
                        np.testing.assert_allclose(force, force_g, atol=2e-14, rtol=0.)
                    f.trial(p+v*f.dt, 2*v, a)
                    np.testing.assert_array_equal(f.trial(p, v, a), force)
                    f.commit()
                    g.commit()
                    impulse += force.sum(axis=0)*f.dt
                    self.assertLess(np.linalg.norm(f.integrals()["momentum_kg_m_s"]
                                                   + impulse), 3e-14)

    def test_moving_sharp_three_dimensional_accepted_balance(self):
        args = options(shape=(40, 36, 36), fine_box=((6, 4, 4), (34, 30, 30)))
        with RefinedFlow(**args) as f, uniform(args) as g:
            p, t = box((17.2, 15.6, 16.1), (21.9, 18.1, 19.2))
            p *= f.dx
            v = np.broadcast_to([.65, -.22, -.3], p.shape)
            u = np.random.default_rng(73).normal(.03, .005, f.shape+(3,))
            for solver in (f, g):
                solver.initialize(u)
                solver.set_surface(p, t)

            def mass():
                d = f.diagnostics()
                return (f.integrals()["mass_kg"] + d["surface_reference_density"] *
                        (d["solid_sites"]*f.dx**3-d["solid_volume"]))

            m = mass()
            budget = np.array(f.integrals()["momentum_kg_m_s"])
            changes = 0
            for j in range(20):
                q = p+(j+1)*f.dt*v
                force, ref = f.trial_surface(q, v), g.trial_surface(q, v)
                if j < 4:
                    np.testing.assert_allclose(force, ref, atol=1e-13, rtol=0.)
                f.commit()
                g.commit()
                diag = f.diagnostics()
                changes += diag["covered_sites"]+diag["uncovered_sites"]
                self.assertAlmostEqual(diag["ib_body_work"], f.dt*np.sum(force*v), places=14)
                budget += diag["wall_transport_impulse"] - f.dt*force.sum(axis=0)
                self.assertLess(abs(m-mass()), 3e-13)
                self.assertLess(np.linalg.norm(f.integrals()["momentum_kg_m_s"]-budget), 1e-13)
            self.assertGreater(changes, 0)
            np.testing.assert_array_equal(f.solid_mask(), g.solid_mask())

    def test_projected_common_trace_and_rejected_second_step(self):
        # Exercise shared-node backups at edges and corners with independent
        # non-equilibrium states. Read every equivalent site during a trial.
        cfg = options(shape=(32, 28, 28), fine_box=((4, 4, 4), (26, 22, 22)))
        with TemporaryDirectory() as folder, RefinedFlow(**cfg) as f:
            path = Path(folder)/"grid.npz"
            rng = np.random.default_rng(830)
            f.initialize(rng.normal(.01, .03, f.shape+(3,)), rng.normal(f.rho, .001, f.shape))
            advance(f, 1)
            old = f.fields()
            totals, limits = f.integrals(), f.extrema()
            f.trial()
            raw = f.interface_diagnostics()
            self.assertGreater(raw["pressure_max"], 1.e-6)
            self.equal_fields(old, f.fields())
            self.assertEqual(totals, f.integrals())
            self.assertEqual(limits, f.extrema())
            f.save(path)
            f.rollback()
            self.equal_fields(old, f.fields())
            self.assertIsNone(f.interface_diagnostics())
            with RefinedFlow.load(path) as other:
                f.trial()
                other.trial()
                self.assertEqual(raw, f.interface_diagnostics())
                self.assertEqual(raw, other.interface_diagnostics())
                f.commit()
                other.commit()
                self.equal_fields(f.fields(), other.fields())
            f.save(path)
            states = arrays(path)
            lo, hi = np.asarray(f.fine_box)
            ijk = np.indices(states["coarse"].shape[1:]).reshape(3, -1).T*2
            common = ijk[np.min(np.minimum(ijk-lo, hi-ijk), axis=1) == 2]
            p = states["fine"][:19][(slice(None), *tuple((common-lo).T))]
            q = states["coarse"][:19][(slice(None), *tuple((common//2).T))]
            np.testing.assert_allclose(p.sum(axis=0), q.sum(axis=0), atol=2e-15, rtol=0.)
            np.testing.assert_allclose(p.T@DIRECTIONS, q.T@DIRECTIONS, atol=3e-16, rtol=0.)
            meta = json.loads(states["refinement"].item())
            meta["version"] -= 1
            states["refinement"] = json.dumps(meta)
            np.savez(path, **states)
            with self.assertRaisesRegex(ValueError, "version"):
                RefinedFlow.load(path)

    def test_pulse_crosses_in_both_directions(self):
        with TemporaryDirectory() as folder:
            results = pulse(Path(folder), 1, 1)
        for r in results.values():
            self.assertLess(r["reflected_fraction"], .01)
            self.assertLess(abs(r["transmitted_peak_change"]), .01)
            self.assertLess(r["mass_fraction"], 1.e-11)
            self.assertLess(r["impulse_fraction"], 1.e-11)

    def test_linearized_oblique_wave_control(self):
        # The independent Fourier control has no refinement interface.
        # At first order SGS contributes no stress around translation.
        cfg = dict(shape=(22, 14, 16), dx=.5, dt=.5, nu=2.4e-5, rho=1.,
                   velocity=(.04, .01, .005), collision="recursive", boundary="periodic")
        result, wave = plane_wave(cfg, 10, 1)
        angle = np.einsum("d,dijk->ijk", wave, np.indices(cfg["shape"]))
        phase = np.exp(1j*cfg["dx"]*angle)
        amplitude = 1.e-7
        density = 1.+amplitude*phase.imag
        direction = wave/(np.sqrt(3.)*np.linalg.norm(wave))
        with Flow(**cfg) as f:
            f.initialize(cfg["velocity"]+np.log(density)[..., None]*direction, density)
            advance(f, 10)
            state = f.fields()
        np.testing.assert_allclose((state["density"]-1.)/amplitude,
                                   (result[-1, 0]*phase).imag, rtol=0., atol=1.e-6)
        np.testing.assert_allclose((state["velocity"]-cfg["velocity"])/amplitude,
                                   (result[-1, 1:]*phase[..., None]).imag, rtol=0., atol=1.e-6)

    def test_no_large_period_two_line_in_thin_wake(self):
        # This pressure-neutral parallel shear crosses both interfaces.
        # A correction concentrated on even steps can contaminate the body
        # region with an alternating pressure and velocity. Resolve each
        # individual step and limit the even-odd signal against physical scales.
        speed, shape = .06, (96, 1, 40)
        z = np.arange(shape[2]) - 20.5
        u = np.zeros(shape+(3,))
        u[..., 0] = speed-.025*np.exp(-.5*(z/3.)**2)
        probes = [(x, 0, k) for x in (25, 34, 52, 62) for k in (17, 20, 22)]
        values = []
        with RefinedFlow(shape, 1., 1., 1., .00096, velocity=(speed, 0., 0.),
                         fine_box=((18, 0, 0), (70, 0, 39)), collision="recursive",
                         cs=0., boundary="periodic") as f:
            f.initialize(u)
            advance(f, 384)
            for _ in range(256):
                advance(f, 1)
                a = f.probes(probes)
                values.append(np.column_stack((a["pressure"]/(.5*speed**2),
                                               a["velocity"]/speed)))
        q = np.asarray(values)
        self.assertLess(np.max(abs(np.mean(q[1::2]-q[::2], axis=0))), .001)

    def test_restart_pending_trials_both_parities_and_failed_rollback(self):
        args = options(shape=(49, 1, 44), velocity=(.8, 0., 0.), boundary="radiation",
                       ramp_steps=13, gust_amplitude=.04, gust_frequency=70.)
        p, t = ring(.062, args["dx"], 27)
        p += [.46, 0., .42]
        v = np.broadcast_to([.2, 0., .12], p.shape)
        for n in (0, 5, 6):
            with TemporaryDirectory() as folder, RefinedFlow(**args) as f:
                path = Path(folder)/"flow.npz"
                f.set_surface(p, t, periodic_y=True)
                for j in range(1, n+1):
                    f.trial_surface(p+j*v*f.dt, v)
                    f.commit()
                before = f.fields()
                q = p+(n+1)*v*f.dt
                expected = f.trial_surface(q, v)
                f.trial_surface(q-v*f.dt, 2*v)
                self.equal_fields(before, f.fields())
                f.save(path)
                with RefinedFlow.load(path, threads=1) as other:
                    self.equal_fields(before, other.fields())
                    self.assertEqual(f.step, other.step)
                    with self.assertRaises(ValueError):
                        f.trial_surface(q+.2, v)
                    with self.assertRaises(RuntimeError):
                        f.commit()
                    self.equal_fields(before, f.fields())
                    np.testing.assert_array_equal(f.trial_surface(q, v), expected)
                    f.rollback()
                    for k in range(n+1, n+7):
                        w = p+k*v*f.dt
                        np.testing.assert_array_equal(f.trial_surface(w, v),
                                                      other.trial_surface(w, v))
                        self.assertEqual(f.interface_diagnostics(), other.interface_diagnostics())
                        f.commit()
                        other.commit()
                        self.equal_fields(f.fields(), other.fields())
                        self.assertEqual(f.diagnostics(), other.diagnostics())
                if n % 2:
                    data = arrays(path)
                    data["flux_register"][0] = np.nan
                    np.savez(path, **data)
                    with self.assertRaisesRegex(RuntimeError, "flux"):
                        RefinedFlow.load(path)


if __name__ == "__main__":
    unittest.main()
