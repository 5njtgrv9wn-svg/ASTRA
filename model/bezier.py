"""Small exact tools on polynomial B-spline curves: split into Bezier pieces, multiply, join."""
from math import comb


def pieces(degree, knots, points):
    """[(a, b, control values)]: one Bezier piece per knot span, by blossoming.
    points are tuples of any length; weights must all be 1."""
    p, out = degree, []

    def blossom(i, args):
        d = [list(points[j]) for j in range(i-p, i+1)]
        for r in range(1, p+1):
            t = args[r-1]
            for j in range(p, r-1, -1):
                lo, hi = knots[i-p+j], knots[i+1+j-r]
                w = (t - lo)/(hi - lo)
                d[j] = [(1-w)*x + w*y for x, y in zip(d[j-1], d[j])]
        return tuple(d[p])
    for i in range(p, len(points)):
        a, b = knots[i], knots[i+1]
        if b > a:
            out.append((a, b, [blossom(i, [a]*(p-k) + [b]*k) for k in range(p+1)]))
    return out


def multiply(f, g):
    """Bernstein coefficients of the product of two scalar polynomials."""
    m, n = len(f)-1, len(g)-1
    return [sum(comb(m, i)*comb(n, k-i)*f[i]*g[k-i] for i in range(max(0, k-n), min(m, k)+1))
            / comb(m+n, k) for k in range(m+n+1)]


def elevate(f, degree):
    """The same polynomial (scalar coefficients) written at a higher degree."""
    return multiply(f, [1.0]*(degree - len(f) + 2))


def joined_knots(breaks, degree):
    """Knots of Bezier pieces that share their end points."""
    k = [breaks[0]]*(degree+1)
    for b in breaks[1:-1]:
        k += [b]*degree
    return k + [breaks[-1]]*(degree+1)
