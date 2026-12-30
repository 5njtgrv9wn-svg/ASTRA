"""Physical-time ASTRA LES and moving immersed walls. All public quantities use SI.

Build the C++ engine with 'make -C les' in the ASTRA tree. Add its les directory
to sys.path for 'from astra_les import Flow'. Only NumPy is required by this API.
"""
import ctypes as ct
from dataclasses import asdict, dataclass, fields
from functools import lru_cache
import json
import math
import operator
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
from threading import RLock
import weakref

import numpy as np


_ABI = 4
_VERSION = 3  # checkpoint format
_SURFACE_VERSION = 4  # excludes interior populations, requires a matching mesh
_CAVITY_VERSION = 5  # initial reference density and whole-cell fluctuations
_VOLUME_VERSION = 6  # geometric volume times the mean density
_WALE_VERSION = 7  # uniform flow with explicitly recorded WALE coefficient
_WALE_SURFACE_VERSION = 8  # WALE with sharp exterior and reflected-link history
_HRR_VERSION = 9  # defect-weighted recursive stress and last accepted weights
_HRR_SURFACE_VERSION = 10  # as above with a sharp exterior wall
_STATE_FIELDS = 20  # 19 populations plus the last local SGS viscosity
_PTR = ct.POINTER(ct.c_double)
_INDEX_PTR = ct.POINTER(ct.c_int64)
_MASK_PTR = ct.POINTER(ct.c_uint8)


@lru_cache(maxsize=1)
def _library():
    path = Path(__file__).resolve().parent / "build" / "libastra_les.so"
    try:
        lib = ct.CDLL(str(path))
    except OSError as exc:
        raise RuntimeError(f"Build ASTRA LES with 'make -C {path.parent.parent}'") from exc
    obj, integer, real = ct.c_void_p, ct.c_int, ct.c_double
    err = ct.c_char_p

    def bind(name, returns, *args):
        method = getattr(lib, "astra_les_" + name)
        method.argtypes = args
        method.restype = returns

    bind("abi", integer)
    if lib.astra_les_abi() != _ABI:
        raise RuntimeError("ASTRA LES ABI mismatch. Rebuild and restart Python")
    if hasattr(lib, "astra_les_channel"):
        bind("channel", integer)
    if hasattr(lib, "astra_les_radiation"):
        bind("radiation", integer)
    bind("create", err, ct.POINTER(obj), integer, integer, integer, integer,
         integer, integer, real, real, _PTR, integer)
    if hasattr(lib, "astra_les_create_mode"):
        bind("create_mode", err, ct.POINTER(obj), integer, integer, integer, integer,
             integer, integer, real, real, _PTR, integer, integer)
    if hasattr(lib, "astra_les_create_wale"):
        bind("create_wale", err, ct.POINTER(obj), integer, integer, integer, integer,
             integer, integer, real, real, _PTR, integer, integer, real)
    if hasattr(lib, "astra_les_create_hrr") and hasattr(lib, "astra_les_hrr_weights"):
        bind("create_hrr", err, ct.POINTER(obj), integer, integer, integer, integer,
             integer, integer, real, real, _PTR, integer, integer, real)
        bind("hrr_weights", err, obj, _PTR, integer)
    bind("destroy", None, obj)
    bind("init", err, obj, _PTR, _PTR)
    bind("trial", err, obj, real, real, ct.c_size_t, _PTR, _PTR, _PTR, _PTR, _PTR)
    for rule in ("linear", "bao5"):
        if hasattr(lib, "astra_les_trial_"+rule):
            bind("trial_"+rule, err, obj, real, real, ct.c_size_t, _PTR, _PTR, _PTR, _PTR, _PTR)
    if hasattr(lib, "astra_les_surface_history"):
        bind("set_surface", err, obj, integer, _PTR, integer, _INDEX_PTR, integer, _INDEX_PTR, _PTR)
        if hasattr(lib, "astra_les_set_cavity"):
            bind("set_cavity", err, obj, integer, _PTR, integer, _INDEX_PTR, _PTR)
        if hasattr(lib, "astra_les_set_cavity_volume"):
            bind("set_cavity_volume", err, obj, integer, _PTR, integer, _INDEX_PTR, _PTR, real)
        bind("trial_surface", err, obj, real, real, _PTR, _PTR, _PTR, _PTR)
        bind("solid_mask", None, obj, _MASK_PTR)
        bind("surface_history", err, obj, _PTR, ct.c_size_t, integer)
    bind("commit", None, obj)
    bind("rollback", None, obj)
    bind("fields", None, obj, _PTR, _PTR, _PTR)
    bind("probes", integer, obj, ct.c_size_t, _INDEX_PTR, _PTR, _PTR, _PTR)
    bind("checkpoint", None, obj, _PTR)
    bind("restore", err, obj, _PTR)
    return lib


def _check(error):
    if error:
        raise RuntimeError(error.decode("utf-8", errors="replace"))


def _array(value, shape, name):
    a = np.asarray(value)
    if a.dtype.kind == "c":
        raise ValueError(f"{name} must be real")
    a = np.require(a, dtype=np.float64, requirements=["C", "A"])
    if a.shape != shape:
        raise ValueError(f"{name} must have shape {shape}, got {a.shape}")
    return a


def _ptr(array):
    return None if array is None else array.ctypes.data_as(_PTR)


def _integer(value, name, minimum=1, maximum=2**31 - 1):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be an integer")
    value = operator.index(value)
    if not minimum <= value <= maximum:
        raise ValueError(f"{name} must lie between {minimum} and {maximum}")
    return value


def _shape(value):
    shape = tuple(_integer(n, "lattice dimension", 1 if axis == 1 else 4)
                  for axis, n in enumerate(value))
    if len(shape) != 3 or math.prod(shape) > 2**31 - 1:
        raise ValueError("shape must be a triplet with fewer than 2^31 sites")
    return shape


def _vector(value, name):
    v = tuple(float(x) for x in value)
    if len(v) != 3 or not all(map(math.isfinite, v)):
        raise ValueError(f"{name} must have three finite components")
    return v


def _cavity_topology(size, faces):
    """One connected closed sheet with a single face ring per vertex."""
    rings = [{} for _ in range(size)]
    for a, b, c in faces.tolist():
        rings[a][b], rings[b][c], rings[c][a] = c, a, b
    seen = set()
    todo = [0]
    while todo:
        v = todo.pop()
        if v in seen:
            continue
        seen.add(v)
        ring = rings[v]
        start = next(iter(ring))
        k = ring[start]
        count = 1
        while k != start:
            k = ring[k]
            count += 1
        if count != len(ring):
            raise ValueError("cavity boundary has a singular vertex")
        todo.extend(k for k in ring if k not in seen)
    if len(seen) != size:
        raise ValueError("use one connected sealing surface per interior domain")


def _topology(x, triangles, periodic_y):
    """Check oriented edge incidence and match both rings of an extruded section."""
    faces = np.asarray(triangles)
    if (faces.ndim != 2 or faces.shape[1] != 3 or faces.dtype.kind not in "iu"
            or not 4 <= len(faces) <= (2**31-1)//3):
        raise ValueError("triangles must be an integer (m,3) array with at least four rows")
    if np.any(faces < 0) or np.any(faces >= len(x)):
        raise IndexError("triangle vertex index outside point array")
    faces = np.array(faces, dtype=np.int64, order="C", copy=True)
    if len(np.unique(faces)) != len(x):
        raise ValueError("each surface vertex must be used")
    if not np.isfinite(x).all():
        raise ValueError("surface coordinates must be finite")
    pairs = np.empty((0, 2), dtype=np.int64)
    if periodic_y:
        def ring(y):
            ids = np.flatnonzero(np.abs(x[:, 1]-y) < 1.e-9)
            return ids[np.lexsort((x[ids, 2], x[ids, 0]))]

        lo, hi = ring(-.5), ring(.5)
        if (len(lo) != len(hi) or 2*len(lo) != len(x)
                or not np.allclose(x[lo, ::2], x[hi, ::2], atol=1.e-9, rtol=0.)):
            raise ValueError("extrude matching rings from origin_y - dx/2 to origin_y + dx/2")
        pairs = np.ascontiguousarray(np.column_stack((lo, hi)), dtype=np.int64)
        partner = np.empty(len(x), dtype=np.int64)
        partner[lo], partner[hi] = hi, lo
    edges = set()
    for a, b, c in faces.tolist():
        if periodic_y and not any(partner[i] in (a, b, c) for i in (a, b, c)):
            raise ValueError("periodic section requires uncapped extruded side triangles")
        for edge in ((a, b), (b, c), (c, a)):
            if edge[0] == edge[1] or edge in edges:
                raise ValueError("degenerate triangle, duplicate edge or inconsistent winding")
            edges.add(edge)
    for a, b in edges:
        if (b, a) in edges:
            continue
        if (periodic_y and x[a, 1]*x[b, 1] > 0
                and (partner[b], partner[a]) in edges):
            continue
        raise ValueError("open edge in surface. Weld vertices and close the skin")
    return faces, pairs


@dataclass(frozen=True)
class Config:
    shape: tuple
    dx: float
    dt: float
    rho: float
    nu: float
    velocity: tuple
    origin: tuple
    cs: float
    boundary: str
    ib_iterations: int
    threads: int
    ramp_steps: int
    gust_amplitude: float
    gust_frequency: float
    gust_cycles: int
    collision: str = "regularized"
    marker_kernel = "roma"  # keep the original asdict() and checkpoint metadata
    sgs = "smagorinsky"
    cw = None
    hrr = None


@dataclass(frozen=True)
class _MarkerConfig(Config):
    marker_kernel: str = "linear"


@dataclass(frozen=True)
class _WaleConfig(Config):
    marker_kernel: str = "roma"
    sgs: str = "wale"
    cw: float = 0.5


@dataclass(frozen=True)
class _HrrConfig(_WaleConfig):
    hrr: str = "defect"


def _check_sgs(sgs, boundary, hrr=None):
    if not isinstance(sgs, str) or sgs not in ("smagorinsky", "wale"):
        raise ValueError("sgs must be 'smagorinsky' or 'wale'")
    if sgs == "wale" and boundary not in ("periodic", "open", "radiation"):
        raise ValueError("WALE requires boundary='periodic', 'open' or 'radiation'")
    if hrr is not None and (not isinstance(hrr, str) or hrr != "defect" or sgs != "wale"):
        raise ValueError("hrr must be None or 'defect' with sgs='wale'")


class Flow:
    """Independent Cartesian D3Q19 flow region.

    Each trial evaluates the same interval [time, time + dt] until commit().
    The input origin is the position of lattice site (0,0,0), not a cell corner.
    'open' has x-min velocity, x-max pressure and periodic y,z. 'periodic'
    wraps all axes. 'channel' uses a parabolic inlet specified by the continuum
    bulk speed, periodic y and no-slip z walls half a cell beyond the grid.
    'radiation' replaces the open outlet with a relaxed characteristic exit.
    collision='recursive' retains all six mixed third-order moments on D3Q19.
    For diffuse markers, marker_kernel='linear' selects trilinear transfer
    and 'bao5' selects a smoother five-point rule on each axis in place
    of the default three-point 'roma' rule.
    Use cs=0 to disable the Smagorinsky model.
    Select sgs='wale', cs=0, cw=0.5 for wall-adapting local eddy viscosity
    on a uniform periodic, open or radiation grid with exterior flow.
    Experimental hrr='defect' blends the recursive WALE stress locally with
    a velocity-gradient estimate. Use hrr_weights() to inspect activation.
    With open ends, ramp_steps initializes rest with a half-cosine inlet ramp.
    A gust adds a sinusoid along z starting at t=0 and shares this ramp.
    """

    def __init__(self, shape, dx, dt, rho, nu, velocity=(0., 0., 0.),
                 origin=(0., 0., 0.), cs=0.16, boundary="open", ib_iterations=3, threads=1,
                 ramp_steps=0, gust_amplitude=0., gust_frequency=0., gust_cycles=0,
                 collision="regularized", marker_kernel="roma", *, sgs="smagorinsky", cw=None,
                 hrr=None):
        shape = _shape(shape)
        _check_sgs(sgs, boundary, hrr)
        if hrr is not None and collision != "recursive":
            raise ValueError("hrr='defect' requires collision='recursive'")
        if sgs == "wale":
            if (any(isinstance(v, (bool, np.bool_)) or
                    not isinstance(v, (float, int, np.floating, np.integer)) for v in (cs, cw))
                    or cs != 0 or not 0 < cw <= 1 or float(cw)**2 == 0.):
                raise ValueError("WALE requires cs=0 and 0 < cw <= 1 with representable square")
            cw = float(cw)
        elif cw is not None:
            raise ValueError("cw requires sgs='wale'")
        dx, dt, rho, nu, cs = map(float, (dx, dt, rho, nu, cs))
        if not all(math.isfinite(v) and v > 0 for v in (dx, dt, rho, nu)):
            raise ValueError("dx, dt, rho and nu must be positive finite SI values")
        if not 0 <= cs <= 1:
            raise ValueError("Smagorinsky coefficient must be in [0,1]")
        velocity = _vector(velocity, "velocity")
        origin = _vector(origin, "origin")
        if boundary not in ("periodic", "open", "channel", "radiation"):
            raise ValueError("boundary must be 'periodic', 'open', 'channel' or 'radiation'")
        if collision not in ("regularized", "recursive"):
            raise ValueError("collision must be 'regularized' or 'recursive'")
        if marker_kernel not in ("roma", "linear", "bao5"):
            raise ValueError("marker_kernel must be 'roma', 'linear' or 'bao5'")
        if boundary != "periodic" and velocity[0] < 0:
            raise ValueError("open inlet requires non-negative x velocity")
        ib_iterations = _integer(ib_iterations, "ib_iterations")
        threads = _integer(threads, "threads", 1, 96)
        ramp_steps = _integer(ramp_steps, "ramp_steps", 0)
        gust_cycles = _integer(gust_cycles, "gust_cycles", 0)
        gust_amplitude, gust_frequency = float(gust_amplitude), float(gust_frequency)
        if not all(math.isfinite(v) and v >= 0 for v in (gust_amplitude, gust_frequency)):
            raise ValueError("gust amplitude and frequency must be finite and non-negative")
        if (gust_amplitude or gust_cycles) and not 0 < gust_frequency*dt < 0.5:
            raise ValueError("gust requires positive frequency strictly below Nyquist")
        if ramp_steps and boundary == "periodic":
            raise ValueError("a ramp requires an inlet")
        if (gust_amplitude or gust_frequency or gust_cycles) and boundary not in ("open", "radiation"):
            raise ValueError("gusts require boundary='open' or 'radiation'")
        if boundary == "channel" and (velocity[1] or velocity[2]):
            raise ValueError("channel velocity must be (mean_U, 0, 0)")
        config = Config if marker_kernel == "roma" else _MarkerConfig
        extra = {} if marker_kernel == "roma" else dict(marker_kernel=marker_kernel)
        if sgs == "wale":
            config = _WaleConfig
            extra = dict(marker_kernel=marker_kernel, sgs=sgs, cw=cw)
            if hrr is not None:
                config = _HrrConfig
                extra["hrr"] = hrr
        self._config = config(shape, dx, dt, rho, nu, velocity, origin, cs,
                              boundary, ib_iterations, threads, ramp_steps, gust_amplitude,
                              gust_frequency, gust_cycles, collision, **extra)
        self._lock = RLock()
        self._speed = dx/dt
        self._area = dx*dx
        self._viscosity = self._speed*dx
        self._force = rho*self._viscosity*self._viscosity
        self._energy = self._force*dx
        self._pressure = rho*self._speed*self._speed/3.
        if not all(math.isfinite(v) and v > 0 for v in
                   (self._speed, self._area, self._viscosity, self._force,
                    self._energy, self._pressure)):
            raise ValueError("invalid SI to lattice scaling")
        tau = 0.5 + 3*nu/self._viscosity
        if not 0.5 < tau or not math.isfinite(tau*tau):
            raise ValueError("molecular relaxation time outside representable range")
        inlet = np.asarray(velocity)/self._speed
        if boundary == "channel" and 1.5*velocity[0] > .1*self._speed:
            raise ValueError("reduce dt until 1.5 mean_U dt/dx <= 0.1")
        if math.hypot(velocity[0], velocity[1], abs(velocity[2])+gust_amplitude) > .1*self._speed:
            raise ValueError("reduce dt until peak |velocity including gust| dt/dx <= 0.1")
        self._lib = _library()
        self._prepare = self._lib.astra_les_trial
        if marker_kernel != "roma":
            self._prepare = getattr(self._lib, "astra_les_trial_"+marker_kernel, None)
            if self._prepare is None:
                raise RuntimeError(f"{marker_kernel} markers require rebuilding ASTRA LES and restarting Python")
        mode = int(boundary == "periodic")
        if boundary == "channel":
            # Older ABI-4 libraries interpret every nonzero mode as periodic.
            if not hasattr(self._lib, "astra_les_channel") or self._lib.astra_les_channel() != 2:
                raise RuntimeError("Channel support requires rebuilding ASTRA LES and restarting Python")
            mode = 2
        if boundary == "radiation":
            if not hasattr(self._lib, "astra_les_radiation") or self._lib.astra_les_radiation() != 3:
                raise RuntimeError("Radiation support requires rebuilding ASTRA LES and restarting Python")
            mode = 3
        self._handle = ct.c_void_p()
        args = (ct.byref(self._handle), *shape, mode, threads, ib_iterations, tau, cs,
                _ptr(inlet), bool(ramp_steps))
        if hrr is not None:
            if (not hasattr(self._lib, "astra_les_create_hrr") or
                    not hasattr(self._lib, "astra_les_hrr_weights")):
                raise RuntimeError("Defect HRR requires rebuilding ASTRA LES and restarting Python")
            _check(self._lib.astra_les_create_hrr(*args, 1, cw))
        elif sgs == "wale":
            if not hasattr(self._lib, "astra_les_create_wale"):
                raise RuntimeError("WALE requires rebuilding ASTRA LES and restarting Python")
            _check(self._lib.astra_les_create_wale(*args, int(collision == "recursive"), cw))
        elif collision == "recursive":
            if not hasattr(self._lib, "astra_les_create_mode"):
                raise RuntimeError("Recursive collision requires rebuilding ASTRA LES and restarting Python")
            _check(self._lib.astra_les_create_mode(*args, 1))
        else:
            _check(self._lib.astra_les_create(*args))
        self._release = weakref.finalize(self, self._lib.astra_les_destroy, self._handle)
        self._last = self._diagnostics(0, np.zeros((0, 3)), np.zeros(6))
        self._pending = None
        self._surface = self._pending_surface = None
        self._interior = False
        self._interior_mass = None
        self._bulk_tau = None

    @staticmethod
    def grid_bytes(shape, boundary="open", *, sgs="smagorinsky", hrr=None):
        """Persistent native grid allocation, excluding marker scratch and snapshots."""
        nx, ny, nz = _shape(shape)
        _check_sgs(sgs, boundary, hrr)
        scratch = 2*4*8*ny*nz if boundary == "radiation" else 0
        if sgs == "wale":
            scratch += 3*8*nx*ny*nz
        if hrr is not None:
            scratch += 2*8*nx*ny*nz
        return (2*_STATE_FIELDS*8 + 4)*nx*ny*nz + 4*nx*ny + scratch

    @property
    def config(self):
        return self._config

    @property
    def shape(self):
        return self._config.shape

    @property
    def dx(self):
        return self._config.dx

    @property
    def dt(self):
        return self._config.dt

    @property
    def rho(self):
        return self._config.rho

    @property
    def nu(self):
        return self._config.nu

    @property
    def origin(self):
        return self._config.origin

    @property
    def step(self):
        return self._last["step"]

    @property
    def time(self):
        return self.step*self.dt

    def _inflow(self, step):
        n = self._config.ramp_steps
        return 1. if step >= n else .5*(1.-math.cos(math.pi*step/n))

    def _gust(self, step):
        config = self._config
        if not config.gust_amplitude:
            return 0.
        cycles = step*self.dt*config.gust_frequency
        if config.gust_cycles and cycles >= config.gust_cycles:
            return 0.
        return self._inflow(step)*config.gust_amplitude*math.sin(2.*math.pi*(cycles % 1.))

    def _inlet(self, step):
        if self._config.boundary == "periodic":
            return None
        ramp = self._inflow(step)
        x, y, z = self._config.velocity
        return x*ramp, y*ramp, z*ramp+self._gust(step)

    @property
    def inlet_velocity(self):
        """SI inlet command, bulk mean for channel flow, None for fully periodic flow."""
        return self._inlet(self.step)

    def _ensure_open(self):
        if not self._release.alive:
            raise RuntimeError("flow is closed")

    def initialize(self, velocity, density=None):
        """Set equilibrium populations at step zero from SI fields in (x,y,z) order."""
        with self._lock:
            self._ensure_open()
            if self.step or self._pending is not None or self._surface is not None:
                raise RuntimeError("initialize before stepping or attaching a surface")
            u = _array(velocity, self.shape+(3,), "velocity")/self._speed
            d = None if density is None else _array(density, self.shape, "density")/self.rho
            _check(self._lib.astra_les_init(self._handle, _ptr(u), _ptr(d)))

    def _diagnostics(self, step, forces, info):
        values = dict(step=step, time=step*self.dt, force=tuple(float(x) for x in forces.sum(axis=0)),
                      inlet_velocity=self._inlet(step), gust_z=self._gust(step),
                      markers=len(forces), sites=int(info[3]),
                      slip_rms=float(info[0]*self._speed), slip_max=float(info[1]*self._speed),
                      slip_initial_rms=float(info[2]*self._speed),
                      ib_fluid_energy_change=float(info[4]*self._energy),
                      ib_body_work=float(info[5]*self._energy))
        if (not all(map(math.isfinite, values["force"])) or not all(
                math.isfinite(v) for k, v in values.items() if k not in ("force", "inlet_velocity"))):
            raise RuntimeError("non-finite SI diagnostics")
        return values

    def diagnostics(self):
        """Current trial diagnostics if pending, else last committed. SI, including joules."""
        with self._lock:
            self._ensure_open()
            return dict(self._pending if self._pending is not None else self._last)

    def trial(self, positions=None, velocities=None, areas=None):
        """Prepare a candidate and return integrated reactions ON THE BODY, in N.

        positions and velocities are (n,3) at the new time level, areas is (n,).
        Omit all three for unforced flow. Any failed trial invalidates the candidate.
        """
        with self._lock:
            self._ensure_open()
            self._pending = None
            try:
                if self._surface is not None:
                    self._pending_surface = None
                    raise RuntimeError("attached surface requires trial_surface")
                if positions is None and velocities is None and areas is None:
                    n = 0
                    x = u = a = None
                else:
                    if positions is None or velocities is None or areas is None:
                        raise ValueError("supply positions, velocities and areas together")
                    n = len(positions)
                    x = (_array(positions, (n, 3), "positions") - self.origin)/self.dx
                    u = _array(velocities, (n, 3), "velocities")/self._speed
                    a = _array(areas, (n,), "areas")/self._area
                forces = np.empty((n, 3), dtype=np.float64)
                info = np.empty(6, dtype=np.float64)
                _check(self._prepare(self._handle, self._inflow(self.step+1),
                                     self._gust(self.step+1)/self._speed, n,
                                     _ptr(x), _ptr(u), _ptr(a), _ptr(forces), _ptr(info)))
                forces *= self._force
                if not np.isfinite(info).all() or not np.isfinite(forces).all():
                    raise RuntimeError("non-finite immersed response")
                self._pending = self._diagnostics(self.step+1, forces, info)
                return forces
            except BaseException:
                self._pending = None
                self._lib.astra_les_rollback(self._handle)
                raise

    def _surface_diagnostics(self, step, forces, info):
        volume = self.dx**3
        mass = self.rho*volume
        values = dict(step=step, time=step*self.dt,
                      force=tuple(float(x) for x in forces.sum(axis=0)),
                      inlet_velocity=self._inlet(step), gust_z=self._gust(step),
                      markers=len(forces), sites=int(info[0]), links=int(info[1]),
                      fallback_links=int(info[2]), solid_sites=int(info[3]),
                      covered_sites=int(info[4]), uncovered_sites=int(info[5]),
                      solid_volume=float(info[6]*volume), wall_mass_error=float(info[7]*mass),
                      wall_mass_correction=float(info[8]*mass), ib_body_work=float(info[9]*self._energy),
                      wall_transport_impulse=tuple(float(v*self._force*self.dt) for v in info[10:13]),
                      surface_reference_density=float(info[13]*self.rho))
        if self._interior:
            values["fluid_volume"] = values["solid_volume"]
            values["solid_volume"] = float(math.prod(self.shape)*volume-values["fluid_volume"])
        for key, value in values.items():
            if key != "inlet_velocity" and not all(map(math.isfinite, value if isinstance(value, tuple)
                                                       else (value,))):
                raise RuntimeError("non-finite surface diagnostics")
        return values

    @property
    def interior(self):
        """Whether this grid contains only the fluid inside a closed wall."""
        return self._interior

    @property
    def interior_mass(self):
        """Mass quadrature of a sealed grid, or None for an exterior."""
        return self._interior_mass

    @property
    def bulk_tau(self):
        """Dimensionless trace relaxation time for sealed flow, else None."""
        return self._bulk_tau

    def set_surface(self, points, triangles, *, periodic_y=False, interior=False,
                    interior_mass=None, bulk_tau=None):
        """Attach a sharp triangular wall at step zero.

        Supply points in metres and outward-wound zero-based triangle indices.
        Use a closed skin for 3-D, or an uncapped extrusion with matching rings
        at origin_y +/- dx/2 for a homogeneous one-plane periodic_y section.
        Initialize any flow first. Use trial_surface for all subsequent steps.
        With interior=True a single connected fluid volume lives INSIDE
        the outward-wound surface on a padded 3-D periodic background.
        This requires a separate Flow from any simultaneous exterior.
        The default interior_mass="volume" integrates the mean density on
        the enclosed volume. "reference" retains whole-cell fluctuations
        about the initial density for comparisons with version 5 restarts.
        For the volume rule bulk_tau controls isotropic stress relaxation.
        Its default is 1. Reducing it decreases acoustic damping and can
        destabilize poorly resolved flow. Verify before using it in FSI.
        """
        with self._lock:
            self._ensure_open()
            if self.step or self._pending is not None or self._surface is not None:
                raise RuntimeError("attach the surface once, before stepping")
            if self.config.marker_kernel != "roma":
                raise ValueError("non-default marker kernels apply only to diffuse markers")
            if not hasattr(self._lib, "astra_les_surface_history"):
                raise RuntimeError("Sharp walls require rebuilding ASTRA LES and restarting Python")
            if not isinstance(interior, (bool, np.bool_)):
                raise ValueError("interior must be boolean")
            if interior and self.config.sgs == "wale":
                raise ValueError("WALE requires an exterior sharp wall")
            if interior and (self.config.boundary != "periodic" or self.shape[1] == 1):
                raise ValueError("interior needs a closed 3-D wall on a periodic background")
            if interior:
                if bulk_tau is None:
                    bulk_tau = 1.
                if (isinstance(bulk_tau, (bool, np.bool_)) or
                        not isinstance(bulk_tau, (float, int, np.floating, np.integer)) or
                        not .5 < bulk_tau <= 1.):
                    raise ValueError("require 0.5 < bulk_tau <= 1 for a sealed volume")
                bulk_tau = float(bulk_tau)
                if interior_mass is None:
                    interior_mass = "volume"
                if not isinstance(interior_mass, str) or interior_mass not in ("volume", "reference"):
                    raise ValueError("interior_mass must be 'volume' or 'reference'")
                if interior_mass == "reference" and bulk_tau != 1.:
                    raise ValueError("variable bulk_tau requires the volume mass rule")
                api = "astra_les_set_cavity" + ("_volume" if interior_mass == "volume" else "")
                if not hasattr(self._lib, api):
                    raise RuntimeError("Interior walls require rebuilding ASTRA LES and restarting Python")
            elif interior_mass is not None or bulk_tau is not None:
                raise ValueError("interior_mass and bulk_tau require interior=True")
            if not isinstance(periodic_y, (bool, np.bool_)) or periodic_y != (self.shape[1] == 1):
                raise ValueError("periodic_y=True is required exactly for one-plane y sections")
            n = _integer(len(points), "surface vertices", 4, (2**31-1)//3)
            positions = _array(points, (n, 3), "points").copy()
            x = (positions-self.origin)/self.dx
            faces, pairs = _topology(x, triangles, periodic_y)
            info = np.empty(14)
            if interior:
                _cavity_topology(n, faces)
                extra = (bulk_tau,) if interior_mass == "volume" else ()
                _check(getattr(self._lib, api)(self._handle, n, _ptr(x), len(faces),
                                               faces.ctypes.data_as(_INDEX_PTR), _ptr(info), *extra))
            else:
                _check(self._lib.astra_les_set_surface(self._handle, n, _ptr(x), len(faces),
                                                       faces.ctypes.data_as(_INDEX_PTR), len(pairs),
                                                       pairs.ctypes.data_as(_INDEX_PTR), _ptr(info)))
            self._interior = bool(interior)
            self._interior_mass = interior_mass
            self._bulk_tau = bulk_tau
            self._surface = (positions, faces, bool(periodic_y))
            self._last = self._surface_diagnostics(0, np.zeros((n, 3)), info)

    def trial_surface(self, points, velocities):
        """Prepare a sharp-wall trial at the new time. Return integrated vertex forces in N."""
        with self._lock:
            self._ensure_open()
            self._pending = self._pending_surface = None
            try:
                if self._surface is None:
                    raise RuntimeError("call set_surface before trial_surface")
                previous, triangles, periodic_y = self._surface
                positions = _array(points, previous.shape, "points").copy()
                x = (positions-self.origin)/self.dx
                u = _array(velocities, previous.shape, "velocities")/self._speed
                step = self.step+1
                forces, info = np.empty_like(positions), np.empty(14)
                _check(self._lib.astra_les_trial_surface(
                    self._handle, self._inflow(step), self._gust(step)/self._speed,
                    _ptr(x), _ptr(u), _ptr(forces), _ptr(info)))
                forces *= self._force
                if not np.isfinite(info).all() or not np.isfinite(forces).all():
                    raise RuntimeError("non-finite surface response")
                self._pending = self._surface_diagnostics(step, forces, info)
                self._pending_surface = (positions, triangles, periodic_y)
                return forces
            except BaseException:
                self._pending = self._pending_surface = None
                self._lib.astra_les_rollback(self._handle)
                raise

    def surface_mesh(self):
        """Copy committed wall coordinates in m and the caller's triangle winding."""
        with self._lock:
            self._ensure_open()
            if self._surface is None:
                raise RuntimeError("attach a surface first")
            points, faces, _ = self._surface
            return points.copy(), faces.copy()

    def solid_mask(self):
        """Committed grid mask, True at excluded solid sites. Diffuse walls exclude no sites."""
        with self._lock:
            self._ensure_open()
            mask = np.zeros(self.shape, dtype=bool)
            if self._surface is not None:
                self._lib.astra_les_solid_mask(self._handle, mask.ctypes.data_as(_MASK_PTR))
            return mask

    def commit(self):
        """Accept the last prepared candidate. No solve or array copy occurs here."""
        with self._lock:
            self._ensure_open()
            if self._pending is None:
                raise RuntimeError("commit requires a successful trial")
            self._lib.astra_les_commit(self._handle)
            self._last = self._pending
            self._pending = None
            if self._surface is not None:
                self._surface = self._pending_surface
                self._pending_surface = None

    def rollback(self):
        """Discard a pending candidate without changing the committed state."""
        with self._lock:
            self._ensure_open()
            self._lib.astra_les_rollback(self._handle)
            self._pending = None
            self._pending_surface = None

    def _observables(self, u, r, sgs):
        pressure = (r-1.)*self._pressure
        u *= self._speed
        r *= self.rho
        sgs *= self._viscosity
        return dict(velocity=u, density=r, pressure=pressure, nu_sgs=sgs)

    def fields(self):
        """Copy committed SI fields. Pressure is gauge. nu_sgs is the collision
        viscosity before diffuse projection, including any sharp-link correction.
        """
        with self._lock:
            self._ensure_open()
            u = np.empty(self.shape+(3,))
            r, sgs = np.empty(self.shape), np.empty(self.shape)
            self._lib.astra_les_fields(self._handle, _ptr(u), _ptr(r), _ptr(sgs))
            return self._observables(u, r, sgs)

    def hrr_weights(self):
        """Last committed dimensionless stress weights in (x,y,z) order.

        Imposed end planes and excluded solid sites have zero weight. Call
        only with hrr='defect'. A pending trial never changes this observable.
        """
        with self._lock:
            self._ensure_open()
            if self.config.hrr is None:
                raise RuntimeError("hrr_weights() requires hrr='defect'")
            weights = np.empty(self.shape)
            _check(self._lib.astra_les_hrr_weights(self._handle, _ptr(weights), 0))
            return weights

    def probes(self, indices):
        """Read committed SI observables at n integer (i,j,k) sites in supplied order.

        No interpolation or periodic wrapping. The result uses the fields() keys,
        with velocity shape (n,3) and all scalar fields shape (n,).
        """
        with self._lock:
            self._ensure_open()
            ijk = np.asarray(indices)
            if ijk.ndim != 2 or ijk.shape[1] != 3 or ijk.dtype.kind not in "iu":
                raise ValueError("probes require an integer array of shape (n,3)")
            ijk = np.require(ijk, dtype=np.int64, requirements=["C", "A"])
            n = len(ijk)
            u, r, sgs = np.empty((n, 3)), np.empty(n), np.empty(n)
            if not self._lib.astra_les_probes(self._handle, n, ijk.ctypes.data_as(_INDEX_PTR),
                                              _ptr(u), _ptr(r), _ptr(sgs)):
                raise IndexError(f"probe site outside lattice {self.shape}")
            return self._observables(u, r, sgs)

    def save(self, path):
        """Atomically checkpoint only the last committed state to the exact path."""
        with self._lock:
            self._ensure_open()
            path = Path(path)
            state = np.empty((_STATE_FIELDS,)+self.shape)
            self._lib.astra_les_checkpoint(self._handle, _ptr(state))
            data = dict(version=_VERSION, config=asdict(self.config), last=self._last)
            arrays = {}
            if self._surface is not None:
                p, t, periodic_y = self._surface
                version = {None: _SURFACE_VERSION, "reference": _CAVITY_VERSION,
                           "volume": _VOLUME_VERSION}[self.interior_mass]
                data.update(version=version, periodic_y=periodic_y)
                if version == _VOLUME_VERSION:
                    data["bulk_tau"] = self.bulk_tau
                history = np.empty(self._last["links"]+1)
                _check(self._lib.astra_les_surface_history(self._handle, _ptr(history), history.size, 0))
                arrays.update(surface_points=p, surface_triangles=t, surface_history=history)
            if self.config.hrr is not None:
                data["version"] = _HRR_VERSION if self._surface is None else _HRR_SURFACE_VERSION
                arrays["hrr_weights"] = self.hrr_weights()
            elif self.config.sgs == "wale":
                data["version"] = _WALE_VERSION if self._surface is None else _WALE_SURFACE_VERSION
            meta = json.dumps(data, allow_nan=False)
            tmp = NamedTemporaryFile(dir=path.parent, delete=False)
            try:
                with tmp:
                    np.savez(tmp, metadata=meta, state=state, **arrays)
                os.replace(tmp.name, path)
            finally:
                Path(tmp.name).unlink(missing_ok=True)

    @classmethod
    def load(cls, path, threads=None):
        """Restore a trusted local restart including all non-equilibrium populations."""
        with np.load(path, allow_pickle=False) as data:
            meta = json.loads(str(data["metadata"].item()))
            version = meta["version"]
            if version not in (_VERSION, _SURFACE_VERSION, _CAVITY_VERSION, _VOLUME_VERSION,
                               _WALE_VERSION, _WALE_SURFACE_VERSION, _HRR_VERSION, _HRR_SURFACE_VERSION):
                raise ValueError("unsupported ASTRA LES checkpoint version")
            config = meta["config"]
            if not isinstance(config, dict):
                raise ValueError("invalid checkpoint configuration")
            hybrid = version in (_HRR_VERSION, _HRR_SURFACE_VERSION)
            if not hybrid and ("hrr" in config or "hrr_weights" in data.files):
                raise ValueError("unexpected HRR state in legacy checkpoint")
            if hybrid or version in (_WALE_VERSION, _WALE_SURFACE_VERSION):
                # No silent defaults on a closure-specific restart. In particular,
                # a missing collision or boundary setting could change the solution.
                expected_config = _HrrConfig if hybrid else _WaleConfig
                if (not isinstance(version, int) or
                        config.get("sgs") != "wale" or set(config) != {f.name for f in fields(expected_config)}):
                    raise ValueError("invalid WALE checkpoint settings")
                expected = {"metadata", "state"}
                keys = {"version", "config", "last"}
                if hybrid:
                    if config.get("hrr") != "defect" or config.get("collision") != "recursive":
                        raise ValueError("invalid HRR checkpoint settings")
                    expected.add("hrr_weights")
                if version in (_WALE_SURFACE_VERSION, _HRR_SURFACE_VERSION):
                    expected.update(("surface_points", "surface_triangles", "surface_history"))
                    keys.add("periodic_y")
                if set(data.files) != expected or meta.keys() != keys:
                    raise ValueError("inconsistent WALE checkpoint geometry")
            elif "sgs" in config or "cw" in config:
                raise ValueError("unexpected subgrid settings in legacy checkpoint")
            shape = _shape(config["shape"])
            state = _array(data["state"], (_STATE_FIELDS,)+shape, "state")
            if threads is not None:
                config["threads"] = threads
            flow = cls(**config)
            try:
                sharp = version not in (_VERSION, _WALE_VERSION, _HRR_VERSION)
                if sharp:
                    rule = {_CAVITY_VERSION: "reference", _VOLUME_VERSION: "volume"}.get(meta["version"])
                    flow.set_surface(data["surface_points"], data["surface_triangles"],
                                     periodic_y=meta["periodic_y"], interior=rule is not None,
                                     interior_mass=rule, bulk_tau=meta["bulk_tau"]
                                     if rule == "volume" else None)
                    history = _array(data["surface_history"], (flow._last["links"]+1,),
                                     "surface_history")
                    _check(flow._lib.astra_les_surface_history(flow._handle, _ptr(history),
                                                              history.size, 1))
                    if history[0]*flow.rho != meta["last"]["surface_reference_density"]:
                        raise ValueError("checkpoint surface density mismatch")
                last = meta["last"]
                last["step"] = _integer(last["step"], "checkpoint step", 0, 2**63-1)
                last["force"] = _vector(last["force"], "checkpoint force")
                if sharp:
                    last["wall_transport_impulse"] = _vector(last["wall_transport_impulse"],
                                                             "wall transport impulse")
                    if any(last[k] != flow._last[k] for k in
                           ("markers", "sites", "links", "solid_sites", "solid_volume")):
                        raise ValueError("checkpoint surface geometry mismatch")
                    if flow.interior and last.get("fluid_volume") != flow._last["fluid_volume"]:
                        raise ValueError("checkpoint cavity volume mismatch")
                if last["inlet_velocity"] is not None:
                    last["inlet_velocity"] = _vector(last["inlet_velocity"], "checkpoint inlet")
                if (last.keys() != flow._last.keys() or last["time"] != last["step"]*flow.dt
                        or last["inlet_velocity"] != flow._inlet(last["step"])
                        or last["gust_z"] != flow._gust(last["step"])
                        or not all(math.isfinite(v) for k, v in last.items()
                                   if k not in ("force", "inlet_velocity", "wall_transport_impulse"))):
                    raise ValueError("invalid checkpoint diagnostics")
                _check(flow._lib.astra_les_restore(flow._handle, _ptr(state)))
                if hybrid:
                    weights = _array(data["hrr_weights"], shape, "hrr_weights")
                    if (not np.isfinite(weights).all() or np.any((weights < 0.) | (weights > 1.))
                            or (not last["step"] and np.any(weights))):
                        raise ValueError("invalid checkpoint HRR weights")
                    _check(flow._lib.astra_les_hrr_weights(flow._handle, _ptr(weights), 1))
                flow._last = last
                return flow
            except BaseException:
                flow.close()
                raise

    def close(self):
        with self._lock:
            self._release()

    def __enter__(self):
        self._ensure_open()
        return self

    def __copy__(self):
        raise TypeError("use save() and Flow.load() to duplicate a flow")

    def __deepcopy__(self, memo):
        raise TypeError("use save() and Flow.load() to duplicate a flow")

    def __exit__(self, *_):
        self.close()
