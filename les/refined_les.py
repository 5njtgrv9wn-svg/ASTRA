"""Optional single fixed 2:1 box for ASTRA LES. Public inputs and outputs are SI.

RefinedFlow uses the equivalent uniform-fine shape, spacing, time step and origin.
Both fine_box bounds are inclusive indices on that equivalent fine lattice.
See REFINEMENT.md for the overlap scheme and tested limits.
"""
import ctypes as ct
from dataclasses import asdict, dataclass
from functools import lru_cache
import json
import math
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
from threading import RLock
import weakref
from zipfile import ZipFile

import numpy as np

from astra_les import (Config, Flow, _INDEX_PTR, _PTR, _STATE_FIELDS, _array, _check,
                       _integer, _library, _ptr, _shape, _vector)


_VERSION = 4  # two conservative half-interval corrections, symmetric ghost reconstruction
_BUFFER = 10  # fine-grid intervals between the proposed wall and each cut face


@lru_cache(maxsize=1)
def _refined_library():
    lib = _library()
    if not hasattr(lib, "astra_les_refine_abi") or lib.astra_les_refine_abi() != _VERSION:
        raise RuntimeError("Build the refinement-enabled ASTRA library and restart Python")
    obj, integer, real, err = ct.c_void_p, ct.c_int, ct.c_double, ct.c_char_p

    def bind(name, result, *args):
        fn = getattr(lib, "astra_les_refine" + name)
        fn.argtypes = args
        fn.restype = result

    bind("", err, ct.POINTER(obj), obj, obj, *(integer,)*6)
    bind("_free", None, obj)
    bind("_reset", None, obj)
    bind("_history_size", ct.c_size_t, obj)
    bind("_history", err, obj, _PTR, ct.c_size_t, integer)
    bind("_init", err, obj, _PTR, _PTR, real, real)
    bind("_commit", None, obj, integer)
    bind("_predict", err, obj, real, real)
    bind("_step", err, obj, integer, _PTR, ct.c_size_t)
    bind("_read", integer, obj, integer, ct.c_size_t, _INDEX_PTR, _PTR, _PTR, _PTR)
    bind("_integrals", err, obj, integer, _PTR)
    bind("_extrema", err, obj, integer, _PTR)
    return lib


@dataclass(frozen=True)
class RefinedConfig(Config):
    fine_box: tuple = ()


@dataclass(frozen=True)
class _MarkerRefinedConfig(RefinedConfig):
    marker_kernel: str = "linear"


def _layout(shape, boundary, fine_box):
    if boundary not in ("periodic", "open", "radiation"):
        raise ValueError("refinement requires periodic, open or radiation boundaries")
    limits = np.asarray(fine_box)
    if (limits.shape != (2, 3) or limits.dtype.kind not in "iu"
            or any(isinstance(n, (bool, np.bool_)) for row in fine_box for n in row)):
        raise ValueError("fine_box must contain two integer triplets")
    low, high = (tuple(map(int, a)) for a in limits)
    sizes, coarse, cut = [], [], []
    for axis, (n, a, b) in enumerate(zip(shape, low, high)):
        periodic = axis > 0 or boundary == "periodic"
        if n != 1 and n % 2 == int(periodic):
            raise ValueError("periodic extents must be even or ny=1, inlet/outlet nx must be odd")
        size = b-a+1
        if (a, b) == (0, n-1):
            if not periodic:
                raise ValueError("inlet and outlet must stay on the coarse lattice")
        elif a % 2 or b % 2 or size < 13 or a < 4 or b > n-5:
            raise ValueError("cut extents require even inclusive bounds at least 12 intervals "
                             "apart, at least 4 intervals from each global end")
        sizes.append(size)
        coarse.append(n//2 + int(n == 1 or not periodic))
        cut.append(size != n)
    if not any(cut):
        raise ValueError("at least one fine_box axis must be refined locally")
    return (low, high), _shape(sizes), _shape(coarse), tuple(cut)


def _store(archive, key, value):
    with archive.open(key + ".npy", "w", force_zip64=True) as stream:
        np.lib.format.write_array(stream, np.asarray(value), allow_pickle=False)


class RefinedFlow:
    """Two-rate Cartesian LES with one body-carrying fine box.

    Supply the fine-equivalent Flow arguments and keyword-only fine_box.
    The two bounds are inclusive fine site indices. Each cut axis must have
    even end indices, and each periodic axis can instead span 0 through n-1.
    Keep the entire moving skin or all markers at least 10 fine intervals
    from cut faces. An FSI trial remains exactly one fine time step.
    """

    def __init__(self, shape, dx, dt, rho, nu, velocity=(0., 0., 0.),
                 origin=(0., 0., 0.), cs=0.16, boundary="open", ib_iterations=3, threads=1,
                 ramp_steps=0, gust_amplitude=0., gust_frequency=0., gust_cycles=0,
                 collision="regularized", marker_kernel="roma", *, fine_box, sgs="smagorinsky", cw=None,
                 hrr=None):
        if hrr is not None:
            raise ValueError("defect HRR requires a uniform grid")
        if sgs != "smagorinsky" or cw is not None:
            raise ValueError("RefinedFlow supports Smagorinsky only. WALE requires a uniform grid")
        shape = _shape(shape)
        limits, fine, coarse, self._cut = _layout(shape, boundary, fine_box)
        self._lib = _refined_library()
        self._lock = RLock()
        dx, dt = float(dx), float(dt)
        ramp_steps = _integer(ramp_steps, "ramp_steps", 0)
        # This child only supplies coarse grid storage and the exterior operator.
        # Evaluate the actual ramp and gust at global fine steps 2,4,... below.
        self._coarse = Flow(coarse, 2*dx, 2*dt, rho, nu, velocity, origin, cs, boundary,
                            ib_iterations, threads, (ramp_steps+1)//2, gust_amplitude,
                            gust_frequency, gust_cycles, collision, marker_kernel)
        self._fine = None
        try:
            c = self._coarse.config
            public = asdict(c)
            public.update(shape=shape, dx=dx, dt=dt, ramp_steps=ramp_steps, fine_box=limits)
            config = RefinedConfig if c.marker_kernel == "roma" else _MarkerRefinedConfig
            self._config = config(**public)
            self._low = limits[0]
            self._valid = tuple(slice(2, -2) if cut else slice(None) for cut in self._cut)
            self._tile = tuple(slice(a, b+1) for a, b in zip(*limits))
            fine_origin = tuple(o+i*dx for o, i in zip(c.origin, self._low))
            initial = (0., 0., 0.) if ramp_steps else c.velocity
            self._fine = Flow(fine, dx, dt, c.rho, c.nu, initial, fine_origin, c.cs, "periodic",
                              c.ib_iterations, c.threads, collision=c.collision,
                              marker_kernel=c.marker_kernel)
            self._speed = self._fine._speed
            self._handle = ct.c_void_p()
            _check(self._lib.astra_les_refine(ct.byref(self._handle), self._fine._handle,
                                              self._coarse._handle, *shape, *self._low))
            self._release = weakref.finalize(self, self._lib.astra_les_refine_free, self._handle)
            self._interface = self._pending_interface = None
            self._stats = np.empty(9)
        except BaseException:
            if self._fine is not None:
                self._fine.close()
            self._coarse.close()
            raise

    config, shape, dx, dt = Flow.config, Flow.shape, Flow.dx, Flow.dt
    rho, nu, origin, time = Flow.rho, Flow.nu, Flow.origin, Flow.time
    _inflow, _gust, _inlet = Flow._inflow, Flow._gust, Flow._inlet
    inlet_velocity, _ensure_open = Flow.inlet_velocity, Flow._ensure_open
    __enter__, __exit__ = Flow.__enter__, Flow.__exit__

    @property
    def step(self):
        return self._fine.step

    @property
    def fine_box(self):
        return self.config.fine_box

    @property
    def fine_interior(self):
        """Inclusive bounds of directly sampled fine sites, excluding the two halo layers."""
        lo, hi = self.fine_box
        return (tuple(a+2*cut for a, cut in zip(lo, self._cut)),
                tuple(b-2*cut for b, cut in zip(hi, self._cut)))

    @staticmethod
    def grid_bytes(shape, boundary="open", *, fine_box, sgs="smagorinsky", hrr=None):
        """Estimate native storage, allowing 2x vector capacity for interface lists.

        Excludes temporary fields, Python, marker and sharp-surface allocations.
        """
        if hrr is not None:
            raise ValueError("defect HRR requires a uniform grid")
        if sgs != "smagorinsky":
            raise ValueError("WALE requires a uniform grid")
        _, fine, coarse, cut = _layout(_shape(shape), boundary, fine_box)
        grids = Flow.grid_bytes(coarse, boundary) + Flow.grid_bytes(fine, "periodic")
        incoming = (math.prod(n-2*d for n, d in zip(fine, cut)) -
                    math.prod(n-4*d for n, d in zip(fine, cut)))

        def common(inset):
            return math.prod((m+1)//2-2*inset if d else n
                             for m, n, d in zip(fine, coarse, cut))

        # Three 16-byte point lists, one int donor list and dense 4-double cache.
        flux = 0
        for normal, local in enumerate(cut):
            if local:
                lengths = [n-4*d for i, (n, d) in enumerate(zip(fine, cut)) if i != normal]
                flux += 64*(math.prod(lengths)+2*math.prod((n+1)//2 for n in lengths))
        fine_trace = (math.prod(n-4*d for n, d in zip(fine, cut)) -
                      math.prod(n-6*d for n, d in zip(fine, cut)))
        matching = 224*(common(1)-common(2)) + 48*fine_trace
        return grids + 32*(incoming + common(1)-common(3)) + 40*math.prod(coarse) + flux + matching

    def _guard(self, positions):
        x = _array(positions, (len(positions), 3), "wall positions")
        if not np.isfinite(x).all():
            raise ValueError("wall coordinates must be finite")
        for axis, cut in enumerate(self._cut):
            if cut:
                p = (x[:, axis] - self._fine.origin[axis])/self.dx
                eps = 16*np.spacing(float(self._fine.shape[axis]))
                if np.any(p < _BUFFER-eps) or np.any(p > self._fine.shape[axis]-1-_BUFFER+eps):
                    raise ValueError("wall requires 10 fine intervals from every refined face")
        return x

    def initialize(self, velocity, density=None):
        """Set both levels from the equivalent fine equilibrium field at step zero."""
        with self._lock:
            self._ensure_open()
            if self.step or self._fine._pending is not None or self._fine._surface is not None:
                raise RuntimeError("initialize before stepping or attaching a surface")
            u = _array(velocity, self.shape+(3,), "velocity")
            r = None if density is None else _array(density, self.shape, "density")
            _check(self._lib.astra_les_refine_init(self._handle, _ptr(u), _ptr(r),
                                                   self._speed, self.rho))

    def set_surface(self, points, triangles, *, periodic_y=False):
        """Attach a sharp exterior-only body inside the fine region."""
        with self._lock:
            self._ensure_open()
            self._fine.set_surface(self._guard(points), triangles, periodic_y=periodic_y)

    def _predict_outer(self):
        target = self.step + (1 if self.step % 2 else 2)
        _check(self._lib.astra_les_refine_predict(self._handle, self._inflow(target),
                                                  self._gust(target)/self._speed))

    def _trial(self, surface, positions, velocities, areas):
        with self._lock:
            self._ensure_open()
            try:
                if positions is not None:
                    positions = self._guard(positions)
                self._predict_outer()
                second = self.step % 2
                _check(self._lib.astra_les_refine_step(self._handle, second, _ptr(self._stats),
                                                       self._stats.size))
                if second and self._pending_interface is None:
                    n, sr, mr, su, mu, dm, px, py, pz = map(float, self._stats)
                    mass = self.rho*self.dx**3
                    impulse = mass*self._speed
                    self._pending_interface = dict(
                        step=self.step+1, sites=int(n), pressure_rms=sr*self._fine._pressure,
                        pressure_max=mr*self._fine._pressure, velocity_rms=su*self._speed,
                        velocity_max=mu*self._speed, flux_mass_kg=dm*mass,
                        flux_x_Ns=px*impulse, flux_y_Ns=py*impulse, flux_z_Ns=pz*impulse)
                    if not all(map(math.isfinite, self._pending_interface.values())):
                        raise RuntimeError("non-finite interface diagnostic")
                if surface:
                    return self._fine.trial_surface(positions, velocities)
                return self._fine.trial(positions, velocities, areas)
            except BaseException:
                self.rollback()
                raise

    def trial(self, positions=None, velocities=None, areas=None):
        """Prepare one fine time step and return integrated forces on diffuse markers in N."""
        return self._trial(False, positions, velocities, areas)

    def trial_surface(self, points, velocities):
        """Prepare one fine step and return sharp-wall vertex forces in N."""
        return self._trial(True, points, velocities, None)

    def commit(self):
        """Accept a prepared interval. Both native swaps are performed in one noexcept call."""
        with self._lock:
            self._ensure_open()
            f = self._fine
            if f._pending is None:
                raise RuntimeError("commit requires a successful trial")
            self._lib.astra_les_refine_commit(self._handle, self.step % 2)
            f._last, f._pending = f._pending, None
            if f._surface is not None:
                f._surface, f._pending_surface = f._pending_surface, None
            if self._pending_interface is not None:
                self._interface, self._pending_interface = self._pending_interface, None

    def rollback(self):
        """Discard a trial. The coarse forward estimate at an odd accepted step stays readable."""
        with self._lock:
            self._ensure_open()
            self._fine.rollback()
            if not self.step % 2:
                self._coarse.rollback()
            self._pending_interface = None

    def diagnostics(self):
        """Wall diagnostics and exact inlet command at the fine trial or committed time."""
        with self._lock:
            self._ensure_open()
            d = self._fine.diagnostics()
            d.update(inlet_velocity=self._inlet(d["step"]), gust_z=self._gust(d["step"]))
            return d

    def interface_diagnostics(self):
        """Mismatch before endpoint trace matching and the net flux correction over both steps."""
        with self._lock:
            self._ensure_open()
            stats = self._pending_interface or self._interface
            return None if stats is None else dict(stats)

    def extrema(self):
        """Committed maxima on both active grids including coincident traces.

        The SI bounds cover speed, absolute density departure from the reference
        in kg/m³ and SGS viscosity. No whole-domain snapshot is allocated.
        """
        with self._lock:
            self._ensure_open()
            v = np.empty(3)
            _check(self._lib.astra_les_refine_extrema(self._handle, self.step % 2, _ptr(v)))
            return dict(speed_max=float(v[0]*self._speed),
                        density_departure_max=float(v[1]*self.rho),
                        nu_sgs_max=float(v[2]*self._fine._viscosity))

    def integrals(self):
        """Trapezoidal composite mass, momentum and kinetic energy at the committed time.

        For a sharp wall the solid is excluded at occupied lattice sites. This is
        a voxel diagnostic. Use wall-volume and transport corrections separately
        when comparing configurations with a changing set of occupied sites.
        """
        with self._lock:
            self._ensure_open()
            v = np.empty(6)
            _check(self._lib.astra_les_refine_integrals(self._handle, self.step % 2, _ptr(v)))
            sites = self._fine._last.get("solid_sites", 0)
            volume = self.dx**3
            scale = self.rho*volume
            return dict(volume_m3=float((v[0]-sites)*volume),
                        mass_kg=float((v[0]-sites+v[1])*scale),
                        excess_mass_kg=float(v[1]*scale),
                        momentum_kg_m_s=tuple(map(float, v[2:5]*scale*self._speed)),
                        kinetic_energy_J=float(v[5]*scale*self._speed**2))

    def _read(self, sites, shape):
        count = math.prod(shape)
        u = np.empty(shape+(3,))
        r, sgs = np.empty(shape), np.empty(shape)
        p = None if sites is None else sites.ctypes.data_as(_INDEX_PTR)
        if not self._lib.astra_les_refine_read(self._handle, self.step % 2, count, p,
                                               _ptr(u), _ptr(r), _ptr(sgs)):
            raise IndexError(f"probe site outside lattice {self.shape} or missing coarse estimate")
        return self._fine._observables(u, r, sgs)

    def probes(self, indices):
        """Sample committed observables without allocating the equivalent fine domain.

        Exact fine-site values on fine_interior. Else trilinear interpolation of
        coarse density, momentum and nu_sgs, also centered in time on odd steps.
        """
        with self._lock:
            self._ensure_open()
            sites = np.asarray(indices)
            if sites.ndim != 2 or sites.shape[1] != 3 or sites.dtype.kind not in "iu":
                raise ValueError("probes require an integer array of shape (n,3)")
            sites = np.require(sites, dtype=np.int64, requirements=["C", "A"])
            return self._read(sites, (len(sites),))

    def fields(self, indices=None):
        """Composite SI fields at every equivalent fine site, or a sparse probes request."""
        if indices is not None:
            return self.probes(indices)
        with self._lock:
            self._ensure_open()
            return self._read(None, self.shape)

    def fine_fields(self):
        """Only the body-region fine solution. Its origin is fine_interior[0] in index space."""
        with self._lock:
            self._ensure_open()
            return {key: a[self._valid] for key, a in self._fine.fields().items()}

    def solid_mask(self):
        """Equivalent full fine mask, with all coarse exterior sites False."""
        with self._lock:
            self._ensure_open()
            mask = np.zeros(self.shape, dtype=bool)
            if self._fine._surface is not None:
                mask[self._tile] = self._fine.solid_mask()
            return mask

    def save(self, path):
        """Atomically save both committed states. No unaccepted wall trial or predictor is saved."""
        with self._lock:
            self._ensure_open()
            path = Path(path)
            f = self._fine
            meta = dict(version=_VERSION, config=asdict(self.config), last=f._last,
                        interface=self._interface)
            extra = {}
            if self.step % 2:
                carry = np.empty(self._lib.astra_les_refine_history_size(self._handle))
                _check(self._lib.astra_les_refine_history(self._handle, _ptr(carry), carry.size, 0))
                extra["flux_register"] = carry
            if f._surface is not None:
                p, t, meta["periodic_y"] = f._surface
                h = np.empty(f._last["links"]+1)
                _check(self._lib.astra_les_surface_history(f._handle, _ptr(h), h.size, 0))
                extra.update(points=p, triangles=t, history=h)
            tmp = NamedTemporaryFile(dir=path.parent, delete=False)
            try:
                with tmp, ZipFile(tmp, "w", allowZip64=True) as out:
                    _store(out, "refinement", json.dumps(meta, allow_nan=False))
                    for key, child in (("fine", f), ("coarse", self._coarse)):
                        a = np.empty((_STATE_FIELDS,)+child.shape)
                        self._lib.astra_les_checkpoint(child._handle, _ptr(a))
                        _store(out, key, a)
                        del a
                    for name, a in extra.items():
                        _store(out, name, a)
                os.replace(tmp.name, path)
            finally:
                Path(tmp.name).unlink(missing_ok=True)

    def _restore(self, data, meta):
        f = self._fine
        last = meta["last"]
        last["step"] = _integer(last["step"], "checkpoint step", 0, 2**63-1)
        last["force"] = _vector(last["force"], "checkpoint force")
        if "periodic_y" in meta:
            self.set_surface(data["points"], data["triangles"], periodic_y=meta["periodic_y"])
            history = _array(data["history"], (f._last["links"]+1,), "history")
            _check(self._lib.astra_les_surface_history(f._handle, _ptr(history), history.size, 1))
            last["wall_transport_impulse"] = _vector(last["wall_transport_impulse"], "transport")
            if (history[0]*self.rho != last["surface_reference_density"] or
                    any(last[k] != f._last[k] for k in
                        ("markers", "sites", "links", "solid_sites", "solid_volume"))):
                raise ValueError("checkpoint geometry or wall history mismatch")
        if (last.keys() != f._last.keys() or last["time"] != last["step"]*self.dt
                or last["inlet_velocity"] is not None or last["gust_z"] != 0.
                or not all(math.isfinite(v) for k, v in last.items()
                           if k not in ("force", "inlet_velocity", "wall_transport_impulse"))):
            raise ValueError("invalid fine checkpoint diagnostics")
        interface = meta["interface"]
        expected = last["step"]//2*2
        if expected == 0:
            if interface is not None:
                raise ValueError("unexpected interface diagnostics")
        elif (not isinstance(interface, dict) or
              set(interface) != {"step", "sites", "pressure_rms", "pressure_max",
                                 "velocity_rms", "velocity_max", "flux_mass_kg",
                                 "flux_x_Ns", "flux_y_Ns", "flux_z_Ns"} or
              interface["step"] != expected or interface["sites"] < 1 or
              not all(math.isfinite(v) and (k.startswith("flux_") or v >= 0)
                      for k, v in interface.items())):
            raise ValueError("invalid interface diagnostics")
        for key, child in (("fine", f), ("coarse", self._coarse)):
            a = _array(data[key], (_STATE_FIELDS,)+child.shape, key)
            _check(self._lib.astra_les_restore(child._handle, _ptr(a)))
            del a
        self._lib.astra_les_refine_reset(self._handle)
        f._last, self._interface = last, interface
        if self.step % 2:
            n = self._lib.astra_les_refine_history_size(self._handle)
            carry = _array(data["flux_register"], (n,), "flux register")
            _check(self._lib.astra_les_refine_history(self._handle, _ptr(carry), carry.size, 1))
            self._predict_outer()
        elif "flux_register" in data:
            raise ValueError("unexpected flux register at a synchronized checkpoint")

    @classmethod
    def load(cls, path, threads=None):
        """Restore a trusted two-level checkpoint. Odd-time forward estimates are rebuilt."""
        with np.load(path, allow_pickle=False) as data:
            if "refinement" not in data:
                raise ValueError("expected a RefinedFlow checkpoint")
            meta = json.loads(str(data["refinement"].item()))
            if meta["version"] != _VERSION:
                raise ValueError("unsupported refinement checkpoint version")
            config = meta["config"]
            if threads is not None:
                config["threads"] = threads
            flow = cls(**config)
            try:
                flow._restore(data, meta)
                return flow
            except BaseException:
                flow.close()
                raise

    def close(self):
        with self._lock:
            self._release()
            self._fine.close()
            self._coarse.close()

    def __copy__(self):
        raise TypeError("use save() and RefinedFlow.load() to duplicate a flow")

    def __deepcopy__(self, memo):
        raise TypeError("use save() and RefinedFlow.load() to duplicate a flow")
