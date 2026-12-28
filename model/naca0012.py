"""NACA 0012 with NASA's closed (sharp) trailing edge, chord 1. PLAN.md 3.1 [S2]."""
from .geometry import ExtrudedAirfoil, Geometry, Line, SectionCurve

SCALE = 0.594689181
A = (0.298222773, -0.127125232, -0.357907906, 0.291984971, -0.105174606)


def thickness(x):
    """Half thickness at x."""
    return SCALE * (A[0]*x**0.5 + x*(A[1] + x*(A[2] + x*(A[3] + x*A[4]))))


# With s = 2t - 1 and x = s*s, sqrt(x) = |s|, so z(s) is smooth on each side of
# the leading edge and its slope there is continuous.
def section(t):
    if t <= 0.0 or t >= 1.0:
        return (1.0, 0.0)          # exact closure
    s = 2.0*t - 1.0
    x = s*s
    z = thickness(x)
    return (x, z if s >= 0.0 else -z)


def slope(t):
    s = 2.0*t - 1.0
    a, x = abs(s), s*s
    dz = SCALE * (A[0] + 2*a*(A[1] + x*(2*A[2] + x*(3*A[3] + x*4*A[4]))))
    return (4.0*s, 2.0*dz)


def build():
    return Geometry(
        "naca0012",
        curves={"airfoil": SectionCurve(section)},
        surfaces={"airfoil": ExtrudedAirfoil(section, slope)},
        edges={"leading_edge": Line((0., 0., 0.), (0., 1., 0.)),
               "trailing_edge_lower": Line((1., 0., 0.), (1., 1., 0.)),
               "trailing_edge_upper": Line((1., 0., 0.), (1., 1., 0.))},
        info={"source": "https://tmbwg.github.io/turbmodels/naca0012_val.html",
              "chord": 1.0, "trailing_edge": "sharp"})


def bspline():
    """The same section as an exact degree-8 B-spline: z is a polynomial in s = 2t - 1."""
    from math import comb
    n = 8
    cz = [0.0, A[0], A[1], 0.0, A[2], 0.0, A[3], 0.0, A[4]]
    cx = [0.0, 0.0, 1.0] + [0.0]*6

    def bernstein(c):
        return [sum(comb(i, k)/comb(n, k)*c[k] for k in range(i+1)) for i in range(n+1)]
    x, z = bernstein(cx), [SCALE*b for b in bernstein(cz)]
    x[n], z[n] = 1.0, 0.0          # exact closure, as in section()
    upper = list(zip(x, z))
    lower = [(a, -b) for a, b in reversed(upper)]
    knots = [0.0]*(n+1) + [0.5]*n + [1.0]*(n+1)
    return n, knots, lower + upper[1:]


def bspline_text():
    from .export import section_shape
    n, knots, xz = bspline()
    return section_shape("naca0012", n, knots, xz,
                         {"leading_edge": (0.5, 0.0, 0.0),
                          "trailing_edge_lower": (0.0, 1.0, 0.0),
                          "trailing_edge_upper": (1.0, 1.0, 0.0)})
