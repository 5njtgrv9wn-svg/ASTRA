"""Cubic B-spline interpolation of curves and point grids (not-a-knot ends)."""


def knots_for(x):
    """Cubic knots for interpolation at the nodes x (at least 4, increasing)."""
    return [x[0]]*4 + list(x[2:-2]) + [x[-1]]*4


def _basis(knots, i, t):
    """The four cubic basis values on span i."""
    n = [1.0, 0.0, 0.0, 0.0]
    for j in range(1, 4):
        saved = 0.0
        for r in range(j):
            a, b = knots[i+1-j+r], knots[i+1+r]
            q = n[r]/(b - a)
            n[r] = saved + (b - t)*q
            saved = (t - a)*q
        n[j] = saved
    return n


def interpolate(x, rows):
    """Control rows of the spline through rows (tuples of any length) at nodes x."""
    n, k = len(x), knots_for(x)
    a, i = [], 3                              # band matrix: a[r][c - r + 3]
    for r, t in enumerate(x):
        while i < n-1 and t >= k[i+1]:
            i += 1
        line = [0.0]*7
        for c, v in enumerate(_basis(k, i, t)):
            if v != 0.0:
                line[i-3+c - r + 3] = v
        a.append(line)
    b = [list(r) for r in rows]
    for p in range(n):                        # no pivoting: the matrix is totally positive
        for r in range(p+1, min(n, p+4)):
            f = a[r][p-r+3]/a[p][3]
            if f:
                for c in range(p, min(n, p+4)):
                    a[r][c-r+3] -= f*a[p][c-p+3]
                b[r] = [u - f*v for u, v in zip(b[r], b[p])]
    for p in range(n-1, -1, -1):
        s = b[p]
        for c in range(p+1, min(n, p+4)):
            f = a[p][c-p+3]
            if f:
                s = [u - f*v for u, v in zip(s, b[c])]
        b[p] = [u/a[p][3] for u in s]
    b[0], b[-1] = list(rows[0]), list(rows[-1])       # end points exact
    return b


def surface_net(xu, xv, grid):
    """Control net through grid[i][j] = (x, y, z) at (xu[i], xv[j])."""
    nv = len(xv)
    flat = interpolate(xu, [[c for p in row for c in p] for row in grid])
    turned = [[c for row in flat for c in row[3*j:3*j+3]] for j in range(nv)]
    net = interpolate(xv, turned)
    return [[tuple(net[j][3*i:3*i+3]) for j in range(nv)] for i in range(len(xu))]


def join(parts):
    """Joins control rows of pieces that share their border row, and their knots.
    parts: [(nodes, rows)] with nodes of each piece starting where the last one ended."""
    k, out = [], []
    for m, (x, rows) in enumerate(parts):
        q = knots_for(x)
        k = q if not m else k[:-1] + q[4:]
        out = list(rows) if not m else out + list(rows[1:])
    return k, out
