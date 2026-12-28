"""Write a geometry as B-splines for the C++ mesh code: python3 -m model.export NAME [...]

model/shapes/NAME.bsp is plain text, whitespace separated:
  bsp 1 NAME
  curve|edge NAME degree n            then n+degree+1 knots, n lines "x y z w"
  surface NAME pu pv nu nv flip       then u knots, v knots, nu*nv lines "x y z w"
                                      (v index fastest); flip 1 reverses dS/du x dS/dv
  on EDGE SURFACE degree n            then knots and n lines "u v 0 1": where the edge
                                      lies on that surface, at the same edge parameter
  group NAME n SURFACE_1 ... SURFACE_n      patches that together form one body
  end
To give two meshes identical points on a shared edge, take them from the edge itself.
Weights are 1 for polynomial shapes. Control points are plain xyz, not multiplied by w.
Numbers carry 17 digits, so doubles survive exactly. model/shape.hpp reads the file.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def _num(v):
    return "%.17g" % (v + 0.0)          # + 0.0 turns -0 into 0


def _write_points(out, pts):
    for p in pts:
        w = p[3] if len(p) > 3 else 1.0
        out.append(" ".join(_num(c) for c in (p[0], p[1], p[2], w)))


def curve_text(kind, name, degree, knots, pts):
    assert len(knots) == len(pts) + degree + 1
    out = ["%s %s %d %d" % (kind, name, degree, len(pts)), " ".join(map(_num, knots))]
    _write_points(out, pts)
    return out


def surface_text(name, pu, pv, uk, vk, rows, flip):
    nu, nv = len(rows), len(rows[0])
    assert len(uk) == nu + pu + 1 and len(vk) == nv + pv + 1
    out = ["surface %s %d %d %d %d %d" % (name, pu, pv, nu, nv, int(flip)),
           " ".join(map(_num, uk)), " ".join(map(_num, vk))]
    for r in rows:
        _write_points(out, r)
    return out


def _full_domain(ax):
    if ax.lo != ax.k[ax.p] or ax.hi != ax.k[ax.n]:
        raise ValueError("a B-spline limited to part of its knots cannot be exported")
    return ax.p, ax.k


def nurbs_curve(kind, name, c):
    """Text for a model.nurbs.NurbsCurve."""
    p, k = _full_domain(c.axis)
    return curve_text(kind, name, p, k, [tuple(q) + (w,) for q, w in zip(c.points, c.weights)])


def nurbs_surface(name, s):
    """Text for a model.nurbs.NurbsSurface."""
    (pu, uk), (pv, vk) = _full_domain(s.au), _full_domain(s.av)
    rows = [[tuple(q) + (w,) for q, w in zip(r, ws)] for r, ws in zip(s.points, s.weights)]
    return surface_text(name, pu, pv, uk, vk, rows, s.flip)


def section_shape(name, degree, knots, xz, edges):
    """Text for a 2-D section (list of (x, z)) swept from y=0 to y=1.

    edges: name -> (u, x, z), a line across the span at section parameter u.
    """
    out = ["bsp 1 " + name]
    out += curve_text("curve", "airfoil", degree, knots, [(x, 0.0, z) for x, z in xz])
    out += surface_text("airfoil", degree, 1, knots, [0., 0., 1., 1.],
                        [[(x, 0.0, z), (x, 1.0, z)] for x, z in xz], False)
    line = [0., 0., 1., 1.]
    for ename, (u, x, z) in edges.items():
        out += curve_text("edge", ename, 1, line, [(x, 0., z), (x, 1., z)])
        out += curve_text("on", ename + " airfoil", 1, line, [(u, 0., 0.), (u, 1., 0.)])
    return out + ["end"]


def export(name):
    import importlib
    mod = importlib.import_module("model." + name)
    if not hasattr(mod, "bspline_text"):
        raise NotImplementedError("%s has no B-spline export yet" % name)
    path = os.path.join(HERE, "shapes", name + ".bsp")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write("\n".join(mod.bspline_text()) + "\n")
    return path


if __name__ == "__main__":
    for a in sys.argv[1:]:
        print(export(a))
