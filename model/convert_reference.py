"""Tecplot text files in data/downloads/ -> CSV in data/: python3 -m model.convert_reference

Numbers are copied as text, unchanged. Each CSV has '#' lines with source, conditions and
units, then one header row. 'case' is the zone name in the original file.
"""
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOWN, DATA = os.path.join(ROOT, "data", "downloads"), os.path.join(ROOT, "data")
T = "https://tmbwg.github.io/turbmodels/"
NACA, M6 = T + "NACA0012_validation/", T + "Onerawingnumerics_val/"
ETA = (0.20, 0.44, 0.65, 0.80, 0.90, 0.96, 0.99)


def zones(path):
    """[(zone name, [row of number strings])] and the file's comment lines."""
    out, notes = [], []
    with open(path, encoding="latin-1") as f:
        for line in f:
            line = line.strip()
            m = re.match(r'zone\s*,?\s*t\s*=\s*"([^"]*)"', line, re.I)
            if m:
                out.append((m.group(1).strip(" ,"), []))
            elif line.startswith("#"):
                notes.append(line.lstrip("# "))
            elif re.match(r"^[-+.\d]", line):
                if not out:
                    out.append(("", []))
                row = line.split()
                [float(a) for a in row]
                out[-1][1].append(row)
    return out, notes


def write(name, title, url, notes, columns, rows, units, model, conditions):
    notes = ["Units: " + units, "Turbulence model: " + model, "Conditions: " + conditions] + notes
    path = os.path.join(DATA, name)
    with open(path, "w") as f:
        f.write("# %s\n# Source: [%s] %s\n" % (title, "S5" if name.startswith("onera") else "S2", url))
        f.writelines("# %s\n" % n for n in notes)
        f.write(",".join(columns) + "\n")
        f.writelines(",".join(r) + "\n" for r in rows)
    print("%-44s %5d rows" % (name, len(rows)))


def alpha(zone):
    return re.search(r"alpha\s*=\s*(-?[\d.]+)", zone).group(1)


def main():
    def naca(f):
        return zones(os.path.join(DOWN, "naca0012", f))
    force = "alpha in degrees; cl, cd dimensionless, on chord"
    axis = "alpha in degrees, x in chords, cp and cf dimensionless"
    cfl3d = "Mach 0.15, Re 6e6, fully turbulent, sharp trailing edge, compressible code"

    z, n = naca("n0012clcd_cfl3d_sst.dat")
    write("naca0012/forces_cfl3d_sst.csv", "NACA 0012: NASA CFL3D lift and drag, SST",
          NACA + "n0012clcd_cfl3d_sst.dat",
          n, ("alpha_deg", "cl", "cd"),
          [["%g" % float(r[0])] + r[1:] for _, rs in z for r in rs], force, "SST", cfl3d)
    z, n = naca("CLCD_Ladson_expdata.dat")
    z80 = [(k, rs) for k, rs in z if k.startswith("80")]
    write("naca0012/forces_ladson_80grit.csv", "NACA 0012: Ladson lift and drag, tripped, 80 grit",
          NACA + "CLCD_Ladson_expdata.dat", n, ("alpha_deg", "cl", "cd"),
          [r for _, rs in z80 for r in rs], force, "none, experiment",
          "Mach 0.15, Re 6e6, transition tripped")
    for f, q in (("n0012cp_cfl3d_sst.dat", "cp"), ("n0012cf_cfl3d_sst.dat", "cf")):
        z, n = naca(f)
        write("naca0012/%s_cfl3d_sst.csv" % q, "NACA 0012: NASA CFL3D surface %s, SST" % q, NACA + f,
              n + ["cf: upper surface only" if q == "cf" else "cp: both surfaces, in file order"],
              ("alpha_deg", "x", q), [[alpha(k)] + r for k, rs in z for r in rs], axis, "SST", cfl3d)
    z, n = naca("CP_Gregory_expdata.dat")
    write("naca0012/cp_gregory.csv", "NACA 0012: measured surface pressure, upper surface only",
          NACA + "CP_Gregory_expdata.dat", n, ("alpha_deg", "x", "cp"),
          [[alpha(k)] + r for k, rs in z for r in rs], axis, "none, experiment", "Re 2.88e6")
    z, n = naca("CP_Ladson.dat")
    write("naca0012/cp_ladson.csv", "NACA 0012: measured surface pressure, both surfaces",
          NACA + "CP_Ladson.dat", n, ("re_million", "alpha_deg", "transition", "x", "cp"),
          [[re.search(r"Re=(\d+)", k).group(1), alpha(k), "free" if "free" in k else "fixed"] + r
           for k, rs in z for r in rs], axis, "none, experiment", "Mach 0.3, see the columns")

    for f, name in (("case_2308.dat", "cp_experiment_a306"), ("case_2565.dat", "cp_experiment_a606")):
        z, _ = zones(os.path.join(DOWN, "onera_m6", f))
        assert len(z) == 7
        rows = []
        for eta, (_, rs) in zip(ETA, z):
            for r in rs:
                rows.append(["%.2f" % eta, "upper" if float(r[3]) > 0 else "lower", r[2], r[3], r[4]])
        write("onera_m6/%s.csv" % name, "ONERA M6: measured surface pressure, Schmitt and Charpin, AGARD AR-138",
              M6 + f, ["The Reynolds number is on the blunt mean aerodynamic chord, 646.07 mm",
                       "surface is taken from the sign of z_c"],
              ("eta", "surface", "x_c", "z_c", "cp"), rows, "x_c, z_c in local chords",
              "none, experiment", z[0][0].rsplit(",", 1)[0].strip(", "))
    z, _ = zones(os.path.join(DOWN, "onera_m6", "CFL3D_OM6_A3p06_CPCF.dat"))
    cells = {"L1": "69206016", "L2": "8650752", "L3": "1081344", "L4": "135168"}
    rows = [[re.search(r"eta=([\d.]+)", k).group(1), cells[re.search(r"\bL\d\b", k).group()]] + r
            for k, rs in z for r in rs]
    write("onera_m6/cp_cf_cfl3d_sa.csv", "ONERA M6: NASA CFL3D surface pressure and friction, SA-neg model (not SST)",
          M6 + "SA/CFL3D_OM6_A3p06_CPCF.dat",
          ["cells: mesh level L1 to L4 matched to the four structured meshes in the force file"],
          ("eta", "cells", "x", "y", "z", "cp", "cfx", "cfy", "cfz", "x_c"), rows,
          "x, y, z in root chords, rest dimensionless", "SA-neg, not SST",
          "Mach 0.84, alpha 3.06 deg, Re 14.6e6 on root chord")


if __name__ == "__main__":
    main()
