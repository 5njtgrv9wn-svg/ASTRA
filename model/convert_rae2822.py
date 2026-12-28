"""data/downloads/rae2822/ -> data/rae2822/*.csv: python3 -m model.convert_rae2822"""
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC, OUT = (os.path.join(ROOT, *p) for p in (("data", "downloads", "rae2822"), ("data", "rae2822")))
W = "https://www.grc.nasa.gov/www/wind/valid/raetaf/"


def rows(name, columns):
    out = []
    with open(os.path.join(SRC, name)) as f:
        for line in f:
            try:
                r = [float(a) for a in line.split()]
            except ValueError:
                continue
            if len(r) == columns:
                out.append((r, line.split()))
    return out


def main():
    g = rows("geom.txt", 3)
    assert len(g) == 65 and g[0][0] == [0, 0, 0] and g[-1][0] == [1, 0, 0]
    with open(os.path.join(OUT, "coordinates.csv"), "w") as f:
        f.write("# RAE 2822 measured ordinates, table 6.1 of Cook, McDonald and Firmin, AGARD AR-138 (1979)\n"
                "# Source: [S4] %sgeom.txt\n# Units: chord\n"
                "# Turbulence model: none, geometry\n# Conditions: none, geometry\n"
                "# The source lists the lower surface as a depth; its sign is reversed here so z points up.\n"
                "surface,x,z\n" % W)
        for _, t in g:
            f.write("upper,%s,%s\n" % (t[0], t[2]))
        for v, t in g:
            f.write("lower,%s,%s\n" % (t[0], "%.5f" % (0.0 - v[1])))
    p = [r for r, _ in rows("cp.exp.gen", 2)]
    le = min(range(len(p)), key=lambda i: p[i][0])
    assert len(p) == 103 and p[0][0] > 0.9 and p[-1][0] > 0.9
    with open(os.path.join(OUT, "cp_experiment.csv"), "w") as f:
        f.write("# RAE 2822 measured surface pressure, Cook, McDonald and Firmin, AGARD AR-138 (1979)\n"
                "# Source: [S4] %sraetaf04/cp.exp.gen, labelled M 0.729, alpha 2.31 deg\n"
                "# Units: x in chords, cp dimensionless. The source lists -cp; the sign is restored here.\n"
                "# Turbulence model: none, experiment\n# Conditions: Mach 0.729, alpha 2.31 deg, Re 6.5e6\n"
                "# Caution: upper, x = 0.0002, cp = -0.4219 is as in NASA's file, but breaks the trend of its\n"
                "# neighbours (0.8328 and 0.1042); its sign is probably wrong there. Value left unchanged.\n"
                "surface,x,cp\n" % W)
        for i, (x, c) in enumerate(p):
            f.write("%s,%.4f,%.4f\n" % ("upper" if i < le else "lower", x, -c))
    return p, le


if __name__ == "__main__":
    p, le = main()
    cl = sum((b[0]-a[0])*(a[1]+b[1])/2 for a, b in zip(p, p[1:]))
    print("points", len(p), "leading edge at row", le, "normal force coefficient %.4f" % -cl)
