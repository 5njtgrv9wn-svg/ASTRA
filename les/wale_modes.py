"""Near-grid oscillations of a thin fixed foil, using a single ASTRA lattice.

The `controls` and `foil` commands require NumPy and a local ASTRA LES build.
The optional `tangent` command also uses scipy.sparse.linalg.eigs. Private
checkpoint access is confined to these diagnostics. No Terra checkout, measured
load histories, or downloaded data are required. See WALE_MODES.md.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from astra_les import Flow, _check, _ptr
from stability_study import E, REDUCE, jacobian


# Native population order, with each direction immediately followed by its opposite.
PAIRS = np.array([(1, 0, 0), (0, 1, 0), (0, 0, 1),
                  (1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1),
                  (0, 1, 1), (0, 1, -1)])
C = np.vstack([np.zeros(3, int), np.stack([PAIRS, -PAIRS], axis=1).reshape(-1, 3)])
W = np.array([1./3., 1./18., 1./36.])[abs(C).sum(axis=1)]
DX, DT, RHO, NU, U = .005, .00005, 1.2, 1.5e-5, 6.
TAU = .5 + 3.*NU*DT/DX**2
SHAPE = (97, 64, 48)
ORIGIN = np.array([-.12, -.0775, -.1175])
REF_FORCE = .5*RHO*U**2*.08*.16
WALE = dict(sgs="wale", cs=0., cw=.5, collision="recursive")


def state(flow, out=None):
    """Copy committed native populations plus the last eddy viscosity, in lattice units."""
    if out is None:
        out = np.empty((20,)+flow.shape)
    if (out.shape != (20,)+flow.shape or out.dtype != np.float64
            or not out.flags.c_contiguous or not out.flags.writeable):
        raise ValueError("invalid diagnostic buffer")
    with flow._lock:
        flow._ensure_open()
        flow._lib.astra_les_checkpoint(flow._handle, _ptr(out))
    return out


def install(flow, f):
    """Initialize a diagnostic state in an unforced periodic box."""
    if f.shape != (20,)+flow.shape or f.dtype != np.float64 or not f.flags.c_contiguous:
        raise ValueError("invalid diagnostic state")
    with flow._lock:
        flow._ensure_open()
        _check(flow._lib.astra_les_restore(flow._handle, _ptr(f)))


def periodic(shape, **options):
    return Flow(shape, 1., 1., 1., (TAU-.5)/3., boundary="periodic",
                ib_iterations=4, threads=1, **{**WALE, **options})


def hidden_stress(amplitude=.05, steps=512, hrr=None, speed=0., modulated=False):
    """Uniform x velocity and a modulated xy stress on alternate y planes."""
    with periodic((8, 8, 6), hrr=hrr, velocity=(speed, 0., 0.)) as flow:
        _, y, z = np.indices(flow.shape)
        alternating = (-1.)**y
        amplitude_map = amplitude*(np.cos(2.*np.pi*z/3.) if modulated else np.ones(flow.shape))
        xy = C[:, 0]*C[:, 1]
        f = state(flow)
        f[:19] += (9*W*xy)[:, None, None, None]*alternating*amplitude_map
        install(flow, f)
        expected, error, weight_error = amplitude_map.copy(), 0., 0.
        for _ in range(steps):
            flow.trial()
            flow.commit()
            d = 4.5*expected**2 if hrr else 0.
            if hrr:
                weight_error = max(weight_error, abs(flow.hrr_weights()-d/(1.+d)).max())
            expected *= (1./TAU-1.)/(1.+d)
            actual = np.einsum("q,qijk->ijk", xy, state(flow, f)[:19])*alternating
            error = max(error, abs(actual-expected).max())
        fields = flow.fields()
        return dict(steps=steps, initial=amplitude, speed=speed, modulated=modulated,
                    predicted=float(abs(expected).max()), final=float(abs(actual).max()),
                    max_error=float(error),
                    max_weight_error=float(weight_error),
                    max_velocity_error=float(abs(fields["velocity"]-flow.config.velocity).max()),
                    max_final_eddy=float(abs(fields["nu_sgs"]).max()))


def plane_symbol(n, transverse, offset):
    """Linear periodic map of postcollision moments at rest, with one x plane.

    Normal state is (density perturbation, x momentum, deviatoric xx stress).
    Transverse state is (z momentum, xz stress). Motion is uniform in y and z.
    """
    r, m, p = np.eye(3*n).reshape(3, n, 3*n)
    if transverse:
        m, p = np.eye(2*n).reshape(2, n, 2*n)

    def average(x):
        return .5*(np.roll(x, 1, axis=0)+np.roll(x, -1, axis=0))

    def difference(x):
        return .5*(np.roll(x, 1, axis=0)-np.roll(x, -1, axis=0))

    if transverse:
        u = (2*m+average(m))/3+difference(p)
        stress = average(p)+difference(m)/3
        rows = []
    else:
        q = r/3+p
        rows = [r+average(q)-q+difference(m)]
        u = average(m)+difference(q)
        h = 4*r/27+p/2
        stress = p+average(h)-h+4*difference(m)/9
    impulse = np.zeros(u.shape[1])
    if offset is not None:
        # Roma three-point weights at x/h between 0 and 1/2 inclusive.
        w = np.zeros(n)
        mid = (1.+np.sqrt(1.-3*offset**2))/3.
        w[[-1, 0, 1]] = [(1.-mid-offset)/2., mid, (1.-mid+offset)/2.]
        impulse = w@u/(w@w)
        u = u-np.outer(w, impulse)
    return np.vstack([*rows, u, (1.-1./TAU)*stress]), impulse


def plane(transverse, offset, n=16, steps=64, amplitude=1.e-7, hrr=None):
    """Compare the linearized state and integrated impulse against native flow."""
    matrix, impulse = plane_symbol(n, transverse, offset)
    axis = 2 if transverse else 0
    x = np.arange(n)
    m = (-1.)**x+.23*np.sin(2*np.pi*x/n)
    moments = np.zeros(matrix.shape[1])
    moments[-2*n:-n] = m
    with periodic((n, 1, 4), hrr=hrr) as flow:
        u = np.zeros(flow.shape+(3,))
        u[..., axis] = amplitude*m[:, None, None]
        flow.initialize(u)
        p = np.column_stack((np.full(4, offset or 0.), np.zeros(4), np.arange(4)))
        err_m, err_i = 0., 0.
        for _ in range(steps):
            w = flow.trial() if offset is None else flow.trial(p, np.zeros_like(p), np.ones(4))
            flow.commit()
            obs = flow.fields()
            actual = (obs["density"]*obs["velocity"][..., axis])[:, 0, 0]/amplitude
            err_i = max(err_i, abs(w[:, axis].sum()/(4*amplitude)-impulse@moments))
            moments = matrix@moments
            err_m = max(err_m, abs(actual-moments[-2*n:-n]).max())
        eig = np.linalg.eigvals(matrix)
        return dict(polarization="transverse" if transverse else "normal", x_over_h=offset,
                    gain=float(abs(eig).max()), most_negative=float(min(eig.real)),
                    momentum_error=float(err_m), impulse_error=float(err_i))


def symbol(speed, k):
    """Uniform-flow symbol in density, momentum and five raw stress differences."""
    return (REDUCE*np.exp(-1j*(E@k)))@jacobian(speed, TAU, "recursive")


def shear_symbol(k, beta):
    """Two-state map at rest, including the analytical constant-weight control."""
    c, s = np.cos(k), -1j*np.sin(k)
    velocity = np.array([(2.+c)/3., s])
    stress = (1.-beta)*np.array([s/3., c])+beta*TAU*s*velocity/3.
    return np.array([velocity, (1.-1./TAU)*stress])


def shear(n, steps=100, amplitude=1.e-5, hrr=None):
    """A single shear eigenvector initialized with its own postcollision stress."""
    k = 2*np.pi/n
    x = k*np.arange(n)
    matrix = symbol((0., 0., 0.), np.array([k, 0., 0.]))
    sub = matrix[np.ix_([2, 6], [2, 6])]
    # REDUCE acts on incoming moments. The two-state map and the actual
    # lattice checkpoint act on outgoing moments, after stress relaxation.
    relaxation = np.diag([1., 1.-1./TAU])
    if not np.allclose(relaxation@sub, shear_symbol(k, 0.)@relaxation,
                       rtol=0., atol=2.e-15):
        raise AssertionError("inconsistent shear moment conventions")
    rate = max(np.linalg.eigvals(sub), key=lambda v: v.real).real
    control = max(np.linalg.eigvals(shear_symbol(k, .005)), key=lambda v: v.real).real
    stress = (rate-(2.+np.cos(k))/3.)*1j/np.sin(k)
    with periodic((n, 1, 4), hrr=hrr) as flow:
        v = np.zeros(flow.shape+(3,))
        v[..., 1] = amplitude*np.cos(x)[:, None, None]
        flow.initialize(v)
        a = state(flow)
        basis = 9*W*C[:, 0]*C[:, 1]
        profile = amplitude*np.real(stress*np.exp(1j*x))
        a[:19] += basis[:, None, None, None]*profile[None, :, None, None]
        install(flow, a)
        for _ in range(steps):
            flow.trial()
            flow.commit()
        z = flow.fields()["velocity"][:, 0, 0, 1]
        measured = (2*np.cos(x)@z/n/amplitude)**(1./steps)
    return dict(wavelength_sites=n, predicted=rate, measured=measured,
                nu_ratio=-np.log(measured)/k**2/((TAU-.5)/3.),
                predicted_constant_005_nu_ratio=-np.log(control)/k**2/((TAU-.5)/3.))


def controls(hrr=None):
    modes = []
    for speed, wave in [((.06, 0., 0.), (.5, 0., 0.)),
                        ((.06, 0., 0.), (0., .5, .5)),
                        ((.05, .03, .015), (.5, 1/64, 1/64)),
                        ((.1, 0., 0.), (1/64, 15/32, 15/32))]:
        eig = np.linalg.eigvals(symbol(speed, 2*np.pi*np.array(wave)))
        peak = max(eig, key=abs)
        modes.append(dict(velocity=speed, wave=wave, gain=abs(peak),
                          cycles_per_step=abs(np.angle(peak))/(2*np.pi)))
    return dict(tau=TAU, hrr=hrr, hidden=hidden_stress(hrr=hrr),
                advected_hidden=hidden_stress(hrr=hrr, speed=.06, modulated=True),
                planes=[plane(t, x, hrr=hrr) for t in [True, False] for x in [None, 0., .25, .5]],
                shear=[shear(n, hrr=hrr) for n in (8, 16, 32, 64)], modes=modes)


def markers(section=False):
    """Midpoints and areas in lattice coordinates, independent of a solid code.

    NACA 0012 with NASA's scaled closed trailing edge. Trim and connect the
    stations exactly as in the coarse structural model. See WALE_MODES.md.
    """
    x = .0005+.9965*.5*(1.-np.cos(np.linspace(0., np.pi, 13)))
    h = .594689181*(.298222773*np.sqrt(x) +
                    x*(-.127125232+x*(-.357907906+x*(.291984971-.105174606*x))))
    lines = []
    for i in (0, -1):
        for j in range(4):
            lines.append((x[i], h[i]*((j+.5)/2-1), h[i]/2))
    tips = []
    for i in range(12):
        dx, dz = x[i+1]-x[i], h[i+1]-h[i]
        length = np.hypot(dx, dz)
        count = max(1, round(16*length))
        for j in range(count):
            t = (j+.5)/count
            xx, zz = x[i]+t*dx, h[i]+t*dz
            lines.extend((xx, s*zz, length/count) for s in (-1, 1))
            for k in range(4):
                tips.append((xx, zz*((k+.5)/2-1), dx*zz/(2*count)))
    rows, span = (1, 1.) if section else (36, 32.)
    points, areas = [], []
    for j in range(rows):
        y = 0. if section else 15.5+(j+.5)*span/rows
        for xx, zz, ds in lines:
            points.append((24.+16*xx, y, 23.5+16*zz))
            areas.append(ds*16*span/rows)
    if not section:
        for y in (15.5, 47.5):
            for xx, zz, da in tips:
                points.append((24.+16*xx, y, 23.5+16*zz))
                areas.append(da*256)
    return np.array(points), np.array(areas)


def band(x):
    """Absolute RMS in [0.4,0.5] cycles/step, without a taper."""
    x = np.asarray(x)
    f = np.fft.rfftfreq(len(x))
    power = 2*(abs(np.fft.rfft(x-x.mean()))/len(x))**2
    power[0] *= .5
    if len(x) % 2 == 0:
        power[-1] *= .5
    return float(np.sqrt(power[f >= .4].sum()))


def diagnostics(flow, previous, older):
    """Report postcollision populations, stress and a temporal high-pass indicator."""
    obs = flow.fields()
    f = state(flow)
    u, rho = obs["velocity"], obs["density"]
    xy = f[7]+f[8]-f[9]-f[10]-(rho/RHO)*(DT/DX)**2*u[..., 0]*u[..., 1]
    alt = .25*(u-2*previous+older)
    peak = np.unravel_index(abs(alt).argmax(), alt.shape)
    return dict(min_pdf=float(f[:19].min()), max_abs_post_xy=float(abs(xy).max()),
                max_nu_sgs_ratio=float(obs["nu_sgs"].max()/NU),
                max_lattice_speed=float(np.linalg.norm(u, axis=-1).max()*DT/DX),
                max_density_departure=float(abs(rho/RHO-1.).max()),
                max_alt_velocity_m_s=float(abs(alt[peak])),
                max_alt_xyzc=[int(i) for i in peak])


def activation(flow):
    """Accepted weight statistics on all independent collision sites."""
    beta = flow.hrr_weights()
    if flow.config.boundary != "periodic":
        if beta[0].any() or beta[-1].any():
            raise AssertionError("blend on an imposed end plane")
        active = beta[1:-1]
    else:
        active = beta
    mask = flow.solid_mask()
    if mask.any():
        if beta[mask].any():
            raise AssertionError("blend on an excluded site")
        if flow.config.boundary != "periodic":
            mask = mask[1:-1]
        active = active[~mask]
    if active.max() > 0.:
        peak = np.unravel_index(beta.argmax(), beta.shape)
    else:
        # All sites tie. Do not report an inactive end or a solid cell.
        local = np.unravel_index((~mask).argmax(), mask.shape)
        peak = (local[0]+int(flow.config.boundary != "periodic"), *local[1:])
    return [active.size, float(active.mean()), float(active.max()),
            *(int(np.count_nonzero(active > t)) for t in (1.e-4, 1.e-3, 1.e-2, .1)),
            *map(int, peak)]


ACTIVITY = ["sites", "mean_beta", "max_beta", "gt_1e-4", "gt_1e-3", "gt_1e-2", "gt_0.1",
            "max_x", "max_y", "max_z"]


def foil(out, steps, section=False, hrr=None):
    """Fixed control, no structural time integrator, motion or feedback."""
    if steps < 100 or steps % 100:
        raise ValueError("use a positive multiple of 100 steps")
    p, areas = markers(section)
    p, areas = p*DX+ORIGIN, areas*DX**2
    ref = REF_FORCE/(32 if section else 1)
    shape = (97, 1, 48) if section else SHAPE
    name = "section" if section else "foil"
    log, stress = [], []
    drag = []
    with Flow(shape, DX, DT, RHO, NU, velocity=(U, 0., 0.), origin=ORIGIN,
              boundary="radiation", ramp_steps=800, gust_amplitude=.018,
              gust_frequency=12., gust_cycles=2, marker_kernel="roma",
              ib_iterations=4, threads=1, hrr=hrr, **WALE) as flow, \
            (out/(name+".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["step", "time_s", "CD", "CL", "side_N"]+(ACTIVITY if hrr else []))
        v = np.zeros_like(p)
        for step in range(1, steps+1):
            force = flow.trial(p, v, areas)
            flow.commit()
            x, y, z = force.sum(axis=0)
            writer.writerow([step, step*DT, x/ref, z/ref, y]+(activation(flow) if hrr else []))
            drag.append(x/ref)
            if not section and step in (3000, 3400, 3750):
                stress.append(precursor(state(flow), step))
            if not section and not hrr and step == 3750:
                flow.save(out/"step3750.npz")
            if step % 100 == 98:
                older = flow.fields()["velocity"]
            if step % 100 == 99:
                previous = flow.fields()["velocity"]
            if step % 100 == 0:
                burst = np.diff(drag[-100:], n=2)/4
                log.append(dict(step=step, rms_alt_CD=float(np.sqrt(np.mean(burst**2))),
                                **diagnostics(flow, previous, older)))
                print(step, "max |alt u| (m/s)", log[-1]["max_alt_velocity_m_s"],
                      "min population", log[-1]["min_pdf"], flush=True)
                stream.flush()
    n = min(400, len(drag))
    return dict(shape=shape, hrr=hrr, steps=steps, markers=len(p), dt_s=DT, dx_m=DX,
                final_window_steps=n, mean_final_CD=float(np.mean(drag[-n:])),
                rms_high_final_CD=band(drag[-n:]), precursor=stress, samples=log)


def incoming_stress(state0):
    """Stream the diagnostic populations and subtract the isotropic pressure."""
    pulled = np.array([np.roll(a, c, axis=(0, 1, 2)) for a, c in zip(state0, C)])
    rho = pulled.sum(axis=0)
    m = np.einsum("q...,qi->...i", pulled, C, optimize=True)
    p = np.einsum("q...,qi,qj->...ij", pulled, C, C, optimize=True)
    p -= m[..., None, :]*m[..., None]/rho[..., None, None]
    return p-np.eye(3)*np.trace(p, axis1=-1, axis2=-2)[..., None, None]/3.


def precursor(f, step):
    """Near-nose kinetic stress and its gradient estimate at the next collision."""
    if f.shape != (20,)+SHAPE:
        raise ValueError("expected the fixed-foil lattice")
    # Include one halo for streaming, a second for gradient evaluation.
    local = f[:19, 14:38, 20:44, 14:34]
    raw = incoming_stress(local)[..., 0, 1]
    core = raw[2:-2, 2:-2, 2:-2]
    i, j, k = np.array(np.unravel_index(abs(core).argmax(), core.shape))+2
    pulled = np.array([np.roll(a, c, axis=(0, 1, 2)) for a, c in zip(local, C)])
    rho = pulled.sum(axis=0)
    u = np.einsum("q...,qi->...i", pulled, C, optimize=True)/rho[..., None]
    gradient = .5*np.stack([u[i+1,j,k]-u[i-1,j,k], u[i,j+1,k]-u[i,j-1,k],
                            u[i,j,k+1]-u[i,j,k-1]], axis=-1)
    strain = .5*(gradient+gradient.T)
    square = gradient@gradient
    sd = .5*(square+square.T)-np.eye(3)*np.trace(square)/3.
    a, b = np.sum(strain**2), np.sum(sd**2)
    eddy = WALE["cw"]**2*b**1.5/(a**2.5+b**1.25) if b else 0.
    fd = -(TAU+3.*eddy)*rho[i,j,k]*2.*strain[0, 1]/3.
    return dict(step=step, min_pdf=float(f[:19].min()), next_xy=float(raw[i,j,k]),
                next_xy_fd=float(fd), site=[int(i+14), int(j+20), int(k+14)],
                spanwise_xy=raw[i, j-1:j+2, k].tolist())


def eddy_sensitivity(initial, post):
    """Derivative of the accepted populations w.r.t. each local eddy viscosity.

    For a fixed incoming state, eddy viscosity changes only non-equilibrium
    stress. The diffuse projection preserves this stress and re-evaluates the
    mixed third moments with the projected velocity.
    """
    tau = TAU+3.*post[19]
    y = incoming_stress(initial)*(3./tau**2)[..., None, None]
    r = post[:19].sum(axis=0)
    u = np.einsum("q...,qi->...i", post[:19], C, optimize=True)/r[..., None]
    phi = 4.5*W[:, None, None, None]*np.einsum(
        "qi,qj,...ij->q...", C, C, y, optimize=True)
    axis = abs(C).sum(axis=1) == 1
    for i in range(3):
        for j in range(3):
            if i != j:
                t = u[..., i]*y[..., j, j]+2.*u[..., j]*y[..., i, j]
                phi += .25*(C[:, i]*(C[:, j]**2-2*axis))[:, None, None, None]*t
    return phi


def extract(checkpoint, box):
    with np.load(checkpoint, allow_pickle=False) as saved:
        meta = json.loads(str(saved["metadata"].item()))
        if (meta["last"]["step"] != 3750 or tuple(meta["config"]["shape"]) != SHAPE
                or meta["config"]["collision"] != "recursive"
                or meta["config"]["sgs"] != "wale" or "hrr" in meta["config"]):
            raise ValueError("expected a fixed 16/c WALE foil checkpoint at step 3750")
        window = tuple(slice(i, j) for i, j in zip(box[::2], box[1::2]))
        a = saved["state"][(slice(None),)+window].copy(order="C")
    p, area = markers()
    p -= np.array(box[::2])
    inside = np.all((p >= -.5) & (p < np.array(a.shape[1:])-.5), axis=1)
    return a, p[inside], area[inside]


def tangent_case(checkpoint, box, eps, wall=True, ablate=False):
    """Eigenanalysis of a frozen, spatially restricted one-step derivative."""
    from scipy.sparse.linalg import LinearOperator, eigs

    a, p, area = extract(checkpoint, box)
    zero = np.zeros_like(p)
    inner = np.s_[:19, 2:-2, 2:-2, 2:-2]
    sub = a[inner].shape
    n = int(np.prod(sub))
    w = np.zeros_like(a)
    out = np.empty_like(a)
    with periodic(a.shape[1:]) as flow:
        def advance(cur, model=flow):
            install(model, cur)
            if wall:
                model.trial(p, zero, area)
            else:
                model.trial()
            model.commit()
            return state(model, out)

        base = advance(a).copy()
        phi = eddy_sensitivity(a, base) if ablate else None

        def mv(x, current=a, freeze=False, model=flow):
            peak = abs(x).max()
            if peak == 0.:
                return np.zeros(n)
            step = eps/peak
            w[inner] = x.reshape(sub)
            plus = advance(current+step*w, model).copy()
            minus = advance(current-step*w, model)
            raw = (plus-minus)/(2*step)
            if freeze:
                raw[:19] -= phi*raw[19]
            return raw[inner].ravel()

        linear = LinearOperator((n, n), matvec=mv, dtype=float)
        eig, vectors = eigs(linear, k=2, ncv=24, which="SR", tol=5.e-7,
                            v0=np.random.default_rng(32).normal(size=n), maxiter=60)
        i = np.argmin(eig.real)
        v, lam = vectors[:, i], eig[i]
        resid = np.linalg.norm(mv(v.real)+1j*mv(v.imag)-lam*v)
        result = dict(box=box, dimension=n, wall=wall, eps=eps,
                      real=lam.real, abs_imag=abs(lam.imag), gain=abs(lam),
                      cycles_per_step=abs(np.angle(lam))/(2*np.pi), residual=resid)
        if ablate:
            # Eliminate just the raw xy population moment in the reference
            # state. This leaves density, momentum and all other second
            # moments intact. This is a local probe, not state repair.
            xy = C[:, 0]*C[:, 1]
            raw_xy = np.einsum("q...,q->...", a[:19], xy, optimize=True)
            removed = a.copy()
            removed[:19] -= 9*(W*xy)[:, None, None, None]*raw_xy

            def response(current, freeze, model=flow):
                u = v
                for _ in range(100):
                    u = mv(u.real, current, freeze, model)+1j*mv(u.imag, current, freeze, model)
                return float(np.linalg.norm(u)**.01)

            result.update(original_response=response(a, False),
                          fixed_eddy_response=response(a, True),
                          removed_xy_response=response(removed, False))
            # Each product evaluates the alternate derivative at exactly
            # the same (already contaminated) state. Activation is recomputed
            # from the trial state at every evaluation, never prescribed.
            with periodic(a.shape[1:], hrr="defect") as hybrid:
                result["defect_response"] = response(a, False, hybrid)
    return result


def tangent(checkpoint):
    box = (16, 36, 22, 42, 16, 32)
    small = (18, 33, 24, 40, 17, 31)
    return dict(reference=tangent_case(checkpoint, box, 1.e-7, ablate=True),
                smaller_eps=tangent_case(checkpoint, box, 1.e-8),
                smaller_box=tangent_case(checkpoint, small, 1.e-7),
                no_projection=tangent_case(checkpoint, box, 1.e-7, wall=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("controls", "foil", "section", "tangent"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--steps", type=int, help="foil/section only, default 4200")
    parser.add_argument("--hrr", choices=("defect",), help="experimental stress blend")
    args = parser.parse_args()
    if args.steps is not None and args.case not in ("foil", "section"):
        parser.error("--steps applies only to foil and section")
    if args.hrr and args.case == "tangent":
        parser.error("the frozen derivative requires the original unblended WALE checkpoint")
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    if args.case == "controls":
        report = controls(args.hrr)
    elif args.case == "tangent":
        checkpoint = out/"step3750.npz"
        if not checkpoint.exists():
            parser.error("run foil for at least 3800 steps in this --out directory first")
        report = tangent(checkpoint)
    else:
        steps = args.steps if args.steps is not None else 4200
        report = foil(out, steps, section=args.case == "section", hrr=args.hrr)
    path = out/(args.case+".json")
    path.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(path)


if __name__ == "__main__":
    main()
