"""Check cases/*.json against PLAN.md section 5.5.  Run: python3 -m model.check_cases"""
import csv
import json
import math
import os
import re
import sys

from model.api import NAMES

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GEOMETRY_2D = ("naca0012", "rae2822", "flat_plate")
GEOMETRIES = NAMES + ("flat_plate",)   # the plate needs no model geometry
MODELS = ("SSTm", "SST-Vm")
MACH_SPLIT = 0.3
KEYS = {"name", "mach", "reynolds", "reynolds_length", "temperature_K", "alpha_deg", "target_cl",
        "target_cl_tolerance", "force_equations", "turbulence", "reference", "half_model",
        "sections_eta", "data_files"}
TURBULENCE_KEYS = {"model", "k_over_a2", "mut_over_mu"}
REFERENCE_KEYS = {"area", "chord", "moment_center"}


def geometry_of(name):
    """naca0012_a10_comp -> naca0012.  A case name is a geometry name, or that plus _suffix."""
    for g in GEOMETRIES:
        if name == g or name.startswith(g + "_"):
            return g
    return None


def equations(case):
    if case["force_equations"] is not None:
        return case["force_equations"]
    return "incompressible" if case["mach"] < MACH_SPLIT else "compressible"


def _no_duplicates(pairs):
    d = dict(pairs)
    if len(d) != len(pairs):
        raise ValueError("duplicate key")
    return d


def _no_constant(text):
    raise ValueError("%s is not a JSON number" % text)


def load_case(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f, object_pairs_hook=_no_duplicates, parse_constant=_no_constant)


def is_number(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def read_data(path):
    """Return (header lines, rows as dicts)."""
    with open(path, encoding="utf-8", newline="") as f:
        lines = f.read().splitlines()
    header = [s for s in lines if s.startswith("#")]
    table = list(csv.reader(s for s in lines if s and not s.startswith("#")))
    if len(table) < 2:
        raise ValueError("no data rows")
    if any(len(r) != len(table[0]) for r in table):
        raise ValueError("rows of unequal length")
    return header, [dict(zip(table[0], r)) for r in table[1:]]


def check_data(path, root=ROOT):
    """Errors of one entry of data_files."""
    if not isinstance(path, str) or not path.startswith("data/") or ".." in path.split("/"):
        return ["data file %r must be a path inside data/" % (path,)]
    full = os.path.join(root, path)
    if not os.path.isfile(full):
        return ["data file %s does not exist" % path]
    try:
        header, _ = read_data(full)
    except (ValueError, csv.Error) as e:
        return ["data file %s: %s" % (path, e)]
    text = "\n".join(header)
    if not re.search(r"^# Source: \[S\d+\] https?://", text, re.M):
        return ["data file %s: no source tag and URL" % path]
    return ["data file %s: header lacks '%s'" % (path, w)
            for w in ("# Units:", "# Turbulence model:", "# Conditions:") if w not in text]


def check_case(case, file_name, root=ROOT):
    """List of errors; empty when the case is valid."""
    errors = []

    def keys(d, expected, where):
        if not isinstance(d, dict):
            errors.append("%s must be an object" % where)
            return False
        for k in sorted(expected - set(d)):
            errors.append("%s: missing key %s" % (where, k))
        for k in sorted(set(d) - expected):
            errors.append("%s: unknown key %s" % (where, k))
        return set(d) == expected

    def number(v, name, low, high):
        """low < v <= high"""
        if not is_number(v):
            errors.append("%s must be a number" % name)
        elif not low < v <= high:
            errors.append("%s = %g is outside (%g, %g]" % (name, v, low, high))

    if not keys(case, KEYS, "case"):
        return errors
    name = case["name"]
    if not isinstance(name, str) or name + ".json" != file_name:
        errors.append("name %r does not match file %s" % (name, file_name))
    geometry = geometry_of(name) if isinstance(name, str) else None
    if geometry is None:
        errors.append("name must begin with a known geometry: " + ", ".join(GEOMETRIES))

    number(case["mach"], "mach", 0, 1.5)
    number(case["reynolds"], "reynolds", 0, 1e9)
    number(case["reynolds_length"], "reynolds_length", 0, 1e3)
    number(case["temperature_K"], "temperature_K", 100, 500)
    number(case["alpha_deg"], "alpha_deg", -30, 30)
    if case["target_cl"] is None:
        if case["target_cl_tolerance"] is not None:
            errors.append("target_cl_tolerance must be null when target_cl is null")
    else:
        number(case["target_cl"], "target_cl", -3, 3)
        number(case["target_cl_tolerance"], "target_cl_tolerance", 0, 0.1)
    if case["force_equations"] not in (None, "compressible", "incompressible"):
        errors.append("force_equations must be null, compressible or incompressible")

    t = case["turbulence"]
    if keys(t, TURBULENCE_KEYS, "turbulence"):
        if t["model"] not in MODELS:
            errors.append("turbulence.model must be one of " + ", ".join(MODELS))
        number(t["k_over_a2"], "turbulence.k_over_a2", 0, 1e-2)
        number(t["mut_over_mu"], "turbulence.mut_over_mu", 0, 100)

    half = case["half_model"]
    if not isinstance(half, bool):
        errors.append("half_model must be true or false")
    elif geometry is not None and half == (geometry in GEOMETRY_2D):
        errors.append("half_model must be false in 2-D and true for the 3-D shapes")

    r = case["reference"]
    if keys(r, REFERENCE_KEYS, "reference"):
        number(r["area"], "reference.area", 0, 1e3)
        number(r["chord"], "reference.chord", 0, 1e3)
        # NASA's flat-plate drag is based on the plate length, 2.
        area_2d = 2 if geometry == "flat_plate" else 1
        if geometry in GEOMETRY_2D and r["area"] != area_2d:
            errors.append("reference.area must be %d for %s" % (area_2d, geometry))
        m = r["moment_center"]
        if not isinstance(m, list) or len(m) != 3 or not all(map(is_number, m)):
            errors.append("reference.moment_center must be three numbers")
        elif m[1] != 0:
            errors.append("reference.moment_center must have y = 0")

    eta = case["sections_eta"]
    if not isinstance(eta, list) or not all(is_number(e) and 0 <= e <= 1 for e in eta):
        errors.append("sections_eta must be a list of numbers from 0 to 1")
    elif any(a >= b for a, b in zip(eta, eta[1:])):
        errors.append("sections_eta must increase")

    files = case["data_files"]
    if not isinstance(files, list):
        errors.append("data_files must be a list")
    else:
        for f in files:
            errors += check_data(f, root)
    return errors


def check_all(root=ROOT):
    """[(file name, case or None, errors)] for every case file."""
    folder = os.path.join(root, "cases")
    result = []
    for f in sorted(os.listdir(folder)):
        if f.endswith(".json"):
            try:
                case = load_case(os.path.join(folder, f))
            except ValueError as e:
                result.append((f, None, ["not valid JSON: %s" % e]))
                continue
            result.append((f, case, check_case(case, f, root)))
    return result


def main():
    result = check_all()
    row = "%-20s %-11s %6s %8s %7s %8s %6s %-15s %s"
    print(row % ("case", "geometry", "mach", "Re", "T [K]", "alpha", "CL", "equations", "chosen by"))
    for f, c, errors in result:
        if errors:
            print("%-20s INVALID" % f)
            for e in errors:
                print("    " + e)
            continue
        print(row % (c["name"], geometry_of(c["name"]), "%.3f" % c["mach"], "%.3g" % c["reynolds"],
                     "%.2f" % c["temperature_K"], "%.2f" % c["alpha_deg"],
                     "free" if c["target_cl"] is None else "%.3f" % c["target_cl"],
                     equations(c), "Mach" if c["force_equations"] is None else "forced"))
    bad = sum(1 for r in result if r[2])
    print("%d cases, %d invalid" % (len(result), bad))
    return 1 if bad or not result else 0


if __name__ == "__main__":
    sys.exit(main())
