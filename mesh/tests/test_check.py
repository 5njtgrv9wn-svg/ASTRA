"""Tests of bin/check on grids with known answers and on damaged grids. Run by `make -C mesh test`."""
import json, math, os, resource, shutil, struct, subprocess, sys, tempfile, time
import xml.dom.minidom

here = os.path.dirname(os.path.abspath(__file__))
bins = os.path.join(here, "..", "bin")
root = tempfile.mkdtemp(prefix="meshtest")
failures = 0
count = 0


def note(ok, name, text=""):
    global failures, count
    count += 1
    failures += not ok
    if not ok or "-v" in sys.argv:
        print("ok  " if ok else "FAIL", name, text)


def check(folder):
    r = subprocess.run([os.path.join(bins, "check"), folder], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    with open(folder + "/grid.json") as f:
        js = json.load(f)
    return r.returncode, js, r.stdout


def failed(js):
    return sorted(n for n, c in js["checks"].items() if c["result"] in ("fail", "not_run"))


def good(name, **want):
    code, js, out = check(f"{root}/{name}/coarse")
    note(code == 0 and js["pass"] and not failed(js), "good " + name, out if code else "")
    for key, (value, tol) in want.items():
        got = js
        for part in key.split("__"):
            got = got[part]
        note(abs(got - value) <= tol, f"  {name} {key}", f"got {got}, want {value}")
    return js


class Grid:
    """Raw access to a copied grid, independent of both C++ programs."""

    def __init__(self, source, name):
        self.dir = f"{root}/bad_{name}/coarse"
        shutil.copytree(f"{root}/{source}/coarse", self.dir)
        with open(self.dir + "/grid.x", "rb") as f:
            self.raw = bytearray(f.read())
        nb = struct.unpack_from("<i", self.raw)[0]
        self.dims = [struct.unpack_from("<3i", self.raw, 4 + 12 * b) for b in range(nb)]

    def at(self, b, i, j, k, c):
        o = 4 + 12 * len(self.dims)
        for d in self.dims[:b]:
            o += 24 * d[0] * d[1] * d[2]
        ni, nj, nk = self.dims[b]
        return o + 8 * (c * ni * nj * nk + i + ni * (j + nj * k))

    def get(self, *a):
        return struct.unpack_from("<d", self.raw, self.at(*a))[0]

    def set(self, *a):
        struct.pack_into("<d", self.raw, self.at(*a[:-1]), a[-1])

    def points(self, b):
        ni, nj, nk = self.dims[b]
        return ((b, i, j, k) for k in range(nk) for j in range(nj) for i in range(ni))

    def edit_map(self, f):
        p = self.dir + "/grid.nmf"
        lines = open(p).read().split("\n")
        with open(p, "w") as g:
            g.write("\n".join(f(lines)))

    def save(self):
        with open(self.dir + "/grid.x", "wb") as f:
            f.write(self.raw)


def bad(source, name, must_fail, change, exactly=False):
    g = Grid(source, name)
    change(g)
    g.save()
    code, js, out = check(g.dir)
    got = failed(js)
    ok = code == 1 and not js["pass"] and (got == sorted(must_fail) if exactly else set(must_fail) <= set(got))
    note(ok, "bad  " + name, f"exit {code}, failed {got}, expected {must_fail}")
    return js


def next_up(x):  # one unit in the last place
    n = struct.unpack("<q", struct.pack("<d", x))[0]
    return struct.unpack("<d", struct.pack("<q", n + 1))[0]


t0 = time.time()
subprocess.check_call([os.path.join(bins, "make_grids"), root])

# --- good grids with known answers
good("uniform", cells_total=(8 * 5 * 6, 0), first_cell_height=(0.25, 1e-14), largest_growth_ratio=(1, 1e-12),
     total_volume=(1.5, 1e-12), checks__angle_near_wall__worst__value=(90, 1e-6))
L = 1e-5 * (1.15 ** 42 - 1) / 0.15
js = good("stretched", first_cell_height=(1e-5, 1e-14), first_cell_height_max=(1e-5, 1e-14), largest_growth_ratio=(1.15, 1e-8),
          total_volume=(L, 1e-9 * L), checks__angle_near_wall__worst__value=(60, 1e-6),
          largest_interior_angle_deg=(120, 1e-6), smallest_interior_angle_deg=(60, 1e-6))
note(js["wall_names"] == ["wing"] and js["case"] == "stretched" and js["level"] == "coarse", "  names")
note(sum(js["angle_histogram_5deg_near_wall"]) == 60 * 14, "  first third of 42 layers is near the wall")
for m in range(24):
    good(f"joined_0_{m}", total_volume=(5 * 0.1 * (0.4 + 0.16) * 0.5, 1e-12))
    good(f"joined_{m}_{(7 * m + 5) % 24}")
swaps = sum("TRUE" in open(f"{root}/joined_0_{m}/coarse/grid.nmf").read() for m in range(24))
note(swaps == 12, "  half of the 24 orientations are swapped", str(swaps))
js = good("cmesh")
note(js["two_d"] and js["wall_names"] == ["airfoil"], "  cmesh is 2-D")
good("warped", first_cell_height=(1e-5, 2e-7))
good("pole")

# --- damaged grids
bad("growth", "growth", ["growth_near_wall"], lambda g: None, True)
bad("folded", "folded", ["joins_opposite_sides"], lambda g: None, True)
js = bad("sheared", "angle", ["angle_near_wall"], lambda g: None, True)
note(abs(js["checks"]["angle_near_wall"]["worst"]["value"] - 15) < 1e-6, "  sheared by 15 degrees")

def nudge(g):
    p = (1, 0, 2, 3, 1)  # block 2, imin, y
    g.set(*p, next_up(g.get(*p)))
js = bad("joined_0_0", "ulp", ["joins_bit_identical"], nudge, True)
w = js["checks"]["joins_bit_identical"]["worst"]
note((w["block"], w["i"], w["j"], w["k"]) == (1, 4, 3, 4), "  place of the nudged point", str(w))

def nudge_wake(g):
    x = next_up(g.get(0, 3, 0, 0, 0))
    for k in (0, 1):
        g.set(0, 3, 0, k, 0, x)
bad("cmesh", "ulp_wake", ["joins_bit_identical"], nudge_wake, True)

def negzero(g):  # equal as numbers, different as bits
    g.set(1, 0, 0, 0, 1, -0.0)
bad("joined_0_0", "negative_zero", ["joins_bit_identical"], negzero, True)

def drop(word):
    return lambda g: g.edit_map(lambda l: [s for s in l if not s.startswith(word)])
bad("uniform", "missing_patch", ["faces_covered_once"], drop("FARFIELD"), True)
bad("joined_0_7", "missing_join", ["faces_covered_once"], drop("ONE_TO_ONE"), True)
bad("uniform", "overlap", ["faces_covered_once"], lambda g: g.edit_map(lambda l: l + ["FARFIELD 1 2 1 3 1 3"]), True)
bad("uniform", "unknown_type", ["map_file"], lambda g: g.edit_map(lambda l: [s.replace("FARFIELD", "FARFEILD") for s in l]))
bad("uniform", "out_of_range", ["map_file"], lambda g: g.edit_map(lambda l: [s.replace("WALL 1 1 1 9", "WALL 1 1 1 10") for s in l]))

def join(f):
    def one(s):
        if not s.startswith("ONE"):
            return s
        t = s.split()
        f(t)
        return " ".join(t)
    return lambda g: g.edit_map(lambda l: [one(s) for s in l])

def reverse(t):
    t[9], t[10] = t[10], t[9]
def shorter(t):
    t[10] = str(int(t[10]) - 1)
def swapflag(t):
    t[13] = "FALSE" if t[13] == "TRUE" else "TRUE"
bad("joined_0_0", "wrong_direction", ["joins_bit_identical"], join(reverse), True)
bad("joined_0_0", "unequal_sizes", ["join_sizes_equal", "faces_covered_once"], join(shorter))
bad("joined_0_0", "wrong_swap", ["join_sizes_equal"], join(swapflag))
bad("cmesh", "wake_not_reversed", ["joins_bit_identical"],
    join(lambda t: t.__setitem__(slice(11, 13), t[11:13][::-1])))

def flip(g):  # push an interior point through its neighbour
    g.set(0, 4, 2, 3, 0, g.get(0, 6, 2, 3, 0))
js = bad("uniform", "flipped_cell", ["volume_corner_tetrahedra", "volume_split_tetrahedra"], flip)
note("right_handed" not in failed(js), "  one flipped cell does not make the block left-handed")

def fold_line(g):  # a whole layer line crossed: hexahedra negative too
    for j in range(6):
        for k in range(7):
            g.set(0, 4, j, k, 0, 0.7)
bad("uniform", "negative_volume", ["volume_hexahedron", "volume_corner_tetrahedra", "volume_split_tetrahedra"], fold_line)

def mirror(g):
    for p in g.points(0):
        g.set(*p, 0, 1 - g.get(*p, 0))
bad("uniform", "left_handed", ["right_handed", "volume_hexahedron"], mirror)
def mirror1(g):  # second block turned inside out: x mirrored about the joint, so both blocks overlap
    for p in g.points(1):
        g.set(*p, 0, 2 * g.get(1, 0, 0, 0, 0) - g.get(*p, 0) if p[1] else g.get(*p, 0))
bad("joined_0_0", "left_handed_second", ["right_handed"], mirror1)

def cut(g):
    del g.raw[-8:]
bad("uniform", "truncated", ["file_size", "remaining_checks"], cut)
bad("uniform", "too_long", ["file_size"], lambda g: g.raw.extend(b"\0" * 4))
bad("uniform", "header_only", ["file_size"], lambda g: g.raw.__delitem__(slice(10, None)))
bad("uniform", "nan", ["finite"], lambda g: g.set(0, 1, 2, 3, 2, math.nan))
bad("uniform", "infinity", ["finite"], lambda g: g.set(0, 1, 2, 3, 2, math.inf))
bad("uniform", "bent_symmetry", ["symmetry_plane"], lambda g: g.set(0, 3, 0, 3, 1, 1e-6), True)

def thick(g):
    for p in g.points(0):
        g.set(*p, 1, 2 * g.get(*p, 1))
bad("cmesh", "two_d_thickness", ["two_d_unit_thickness"], thick, True)
bad("pole", "pole_not_declared", ["volume_corner_tetrahedra", "volume_split_tetrahedra"],
    lambda g: g.edit_map(lambda l: [s.replace("POLE_DIR1", "FARFIELD") for s in l]))

# --- listed exceptions: excused only where they apply
g = Grid("sheared", "excused")
g.save()
with open(g.dir + "/exceptions.txt", "w") as f:
    f.write("# block and cell ranges\n1 1 10 1 6 1 42 test of the exception list\n")
code, js, out = check(g.dir)
note(code == 0 and js["checks"]["angle_near_wall"]["excused"] == 10 * 6 * 14 and js["exceptions"][0]["reason"] == "test of the exception list", "listed exception", out)
with open(g.dir + "/exceptions.txt", "w") as f:
    f.write("1 1 10 1 6 1 3 too small\n")
note(check(g.dir)[0] == 1, "exception that covers only a part")
g = Grid("growth", "not_excused")
g.save()
with open(g.dir + "/exceptions.txt", "w") as f:
    f.write("1 1 10 1 6 1 42 growth cannot be excused\n")
note(check(g.dir)[0] == 1, "growth has no exceptions")

# --- a grid.json from another tool is kept and its wall names are used
g = Grid("cmesh", "foreign")
g.save()
os.remove(g.dir + "/gen.json")
with open(g.dir + "/grid.json", "w") as f:
    f.write('{"wall_names": ["profile"]}')
subprocess.run([os.path.join(bins, "check"), g.dir], stdout=subprocess.DEVNULL)
note(open(g.dir + "/grid.json").read() == '{"wall_names": ["profile"]}' and json.load(open(g.dir + "/check.json"))["wall_names"] == ["profile"], "foreign grid.json kept")

# --- size, speed and memory
subprocess.check_call([os.path.join(bins, "make_grids"), root, "big"])
before = time.time()
code, js, out = check(root + "/big/coarse")
seconds = time.time() - before
note(code == 0 and js["cells_total"] == 4850000 and any("4800000" in w for w in js["warnings"]), "4.85 M cells pass with a warning", out)
code, js, out = check(root + "/toobig/coarse")
note(code == 1 and failed(js) == ["cell_count"], "5.02 M cells fail", out)
gen = root + "/toobig/coarse/gen.json"
info = json.load(open(gen))
info["case"] = "crm_wbt_display"
json.dump(info, open(gen, "w"))
code, js, out = check(root + "/toobig/coarse")
note(code == 0 and not failed(js), "5.02 M cells pass for the display airplane only", out)
gb = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e9
note(gb < 2, "memory", f"{gb:.2f} GB")
print(f"check of 4.85 M cells: {seconds:.1f} s, at most {gb:.2f} GB")

# --- figures: every file must be made, valid and small
for name in ("cmesh", "stretched", "joined_0_7"):
    out = f"{root}/fig_{name}"
    r = subprocess.run([os.path.join(bins, "plot"), f"{root}/{name}/coarse", out], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    files = sorted(os.listdir(out)) if os.path.isdir(out) else []
    small = all(os.path.getsize(os.path.join(out, f)) < 1e6 for f in files)
    for f in files:
        xml.dom.minidom.parse(os.path.join(out, f))
    note(r.returncode == 0 and len(files) >= 3 and small, "plot " + name, f"{r.stdout} {files}")

if "-k" in sys.argv:
    print("kept", root)
else:
    shutil.rmtree(root)
print(f"{count - failures} of {count} tests passed in {time.time() - t0:.0f} s")
sys.exit(failures > 0)
