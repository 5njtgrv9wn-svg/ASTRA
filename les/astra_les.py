"""Physical-time ASTRA LES and moving immersed walls. All public quantities use SI.

Build the C++ engine with 'make -C les' in the ASTRA tree. Add its les directory
to sys.path for 'from astra_les import Flow'. Only NumPy is required by this API.
"""
import ctypes as ct
from dataclasses import asdict, dataclass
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
_STATE_FIELDS = 20  # 19 populations plus the last local SGS viscosity
_PTR = ct.POINTER(ct.c_double)
_INDEX_PTR = ct.POINTER(ct.c_int64)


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
    bind("destroy", None, obj)
    bind("init", err, obj, _PTR, _PTR)
    bind("trial", err, obj, real, real, ct.c_size_t, _PTR, _PTR, _PTR, _PTR, _PTR)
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


class Flow:
    """Independent Cartesian D3Q19 flow region.

    Each trial evaluates the same interval [time, time + dt] until commit().
    The input origin is the position of lattice site (0,0,0), not a cell corner.
    'open' has x-min velocity, x-max pressure and periodic y,z. 'periodic'
    wraps all axes. 'channel' uses a parabolic inlet specified by the continuum
    bulk speed, periodic y and no-slip z walls half a cell beyond the grid.
    'radiation' replaces the open outlet with a relaxed characteristic exit.
    collision='recursive' retains all six mixed third-order moments on D3Q19.
    Use cs=0 to disable the Smagorinsky model.
    With open ends, ramp_steps initializes rest with a half-cosine inlet ramp.
    A gust adds a sinusoid along z starting at t=0 and shares this ramp.
    """

    def __init__(self, shape, dx, dt, rho, nu, velocity=(0., 0., 0.),
                 origin=(0., 0., 0.), cs=0.16, boundary="open", ib_iterations=3, threads=1,
                 ramp_steps=0, gust_amplitude=0., gust_frequency=0., gust_cycles=0,
                 collision="regularized"):
        shape = _shape(shape)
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
        self._config = Config(shape, dx, dt, rho, nu, velocity, origin, cs,
                              boundary, ib_iterations, threads, ramp_steps, gust_amplitude,
                              gust_frequency, gust_cycles, collision)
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
        if collision == "recursive":
            if not hasattr(self._lib, "astra_les_create_mode"):
                raise RuntimeError("Recursive collision requires rebuilding ASTRA LES and restarting Python")
            _check(self._lib.astra_les_create_mode(*args, 1))
        else:
            _check(self._lib.astra_les_create(*args))
        self._release = weakref.finalize(self, self._lib.astra_les_destroy, self._handle)
        self._last = self._diagnostics(0, np.zeros((0, 3)), np.zeros(6))
        self._pending = None

    @staticmethod
    def grid_bytes(shape, boundary="open"):
        """Persistent native grid allocation, excluding marker scratch and snapshots."""
        nx, ny, nz = _shape(shape)
        scratch = 2*4*8*ny*nz if boundary == "radiation" else 0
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
            if self.step or self._pending is not None:
                raise RuntimeError("initialize only before stepping")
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
                _check(self._lib.astra_les_trial(self._handle, self._inflow(self.step+1),
                                                 self._gust(self.step+1)/self._speed, n,
                                                 _ptr(x), _ptr(u), _ptr(a),
                                                 _ptr(forces), _ptr(info)))
                forces *= self._force
                if not np.isfinite(info).all() or not np.isfinite(forces).all():
                    raise RuntimeError("non-finite immersed response")
                self._pending = self._diagnostics(self.step+1, forces, info)
                return forces
            except BaseException:
                self._pending = None
                self._lib.astra_les_rollback(self._handle)
                raise

    def commit(self):
        """Accept the last prepared candidate. No solve or array copy occurs here."""
        with self._lock:
            self._ensure_open()
            if self._pending is None:
                raise RuntimeError("commit requires a successful trial")
            self._lib.astra_les_commit(self._handle)
            self._last = self._pending
            self._pending = None

    def rollback(self):
        """Discard a pending candidate without changing the committed state."""
        with self._lock:
            self._ensure_open()
            self._lib.astra_les_rollback(self._handle)
            self._pending = None

    def _observables(self, u, r, sgs):
        pressure = (r-1.)*self._pressure
        u *= self._speed
        r *= self.rho
        sgs *= self._viscosity
        return dict(velocity=u, density=r, pressure=pressure, nu_sgs=sgs)

    def fields(self):
        """Copy the last accepted SI fields. Pressure is gauge, nu_sgs is pre-IB."""
        with self._lock:
            self._ensure_open()
            u = np.empty(self.shape+(3,))
            r, sgs = np.empty(self.shape), np.empty(self.shape)
            self._lib.astra_les_fields(self._handle, _ptr(u), _ptr(r), _ptr(sgs))
            return self._observables(u, r, sgs)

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
            meta = json.dumps(dict(version=_VERSION, config=asdict(self.config), last=self._last),
                              allow_nan=False)
            tmp = NamedTemporaryFile(dir=path.parent, delete=False)
            try:
                with tmp:
                    np.savez(tmp, metadata=meta, state=state)
                os.replace(tmp.name, path)
            finally:
                Path(tmp.name).unlink(missing_ok=True)

    @classmethod
    def load(cls, path, threads=None):
        """Restore a trusted local restart including all non-equilibrium populations."""
        with np.load(path, allow_pickle=False) as data:
            meta = json.loads(str(data["metadata"].item()))
            if meta["version"] != _VERSION:
                raise ValueError("unsupported ASTRA LES checkpoint version")
            config = meta["config"]
            shape = _shape(config["shape"])
            state = _array(data["state"], (_STATE_FIELDS,)+shape, "state")
            if threads is not None:
                config["threads"] = threads
            flow = cls(**config)
            try:
                last = meta["last"]
                last["step"] = _integer(last["step"], "checkpoint step", 0, 2**63-1)
                last["force"] = _vector(last["force"], "checkpoint force")
                if last["inlet_velocity"] is not None:
                    last["inlet_velocity"] = _vector(last["inlet_velocity"], "checkpoint inlet")
                if (last.keys() != flow._last.keys() or last["time"] != last["step"]*flow.dt
                        or last["inlet_velocity"] != flow._inlet(last["step"])
                        or last["gust_z"] != flow._gust(last["step"])
                        or not all(math.isfinite(v) for k, v in last.items()
                                   if k not in ("force", "inlet_velocity"))):
                    raise ValueError("invalid checkpoint diagnostics")
                _check(flow._lib.astra_les_restore(flow._handle, _ptr(state)))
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
