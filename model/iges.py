"""Reader for fixed-format IGES files (B-spline surfaces and what comes with them).

    python3 -m model.iges FILE      list entity types, counts, units, bounding box

The field layout below was written from memory of the IGES 5.3 standard. It reads NASA's
ONERA M6 file (CATIA) and CRM files (NX) with matching units and dimensions.
File contents are untrusted: counts are checked before use, pointers are followed with
a depth limit, numbers must match a strict pattern and printed text is cleaned.
"""
import collections
import math
import os
import re
import sys

from model import nurbs
from model.nurbs import NurbsCurve, NurbsSurface

MAX_BYTES = 500_000_000
MAX_DEPTH = 20

TYPES = {
    0: "null", 100: "circular arc", 102: "composite curve", 104: "conic arc",
    106: "copious data", 108: "plane", 110: "line", 112: "parametric spline curve",
    114: "parametric spline surface", 116: "point", 118: "ruled surface",
    120: "surface of revolution", 122: "tabulated cylinder", 123: "direction",
    124: "transformation matrix", 125: "flash", 126: "B-spline curve",
    128: "B-spline surface", 130: "offset curve", 140: "offset surface",
    141: "boundary", 142: "curve on a parametric surface", 143: "bounded surface",
    144: "trimmed surface", 186: "manifold solid B-rep", 190: "plane surface",
    192: "cylindrical surface", 194: "conical surface", 196: "spherical surface",
    198: "toroidal surface", 212: "general note", 308: "subfigure definition",
    314: "colour definition", 402: "associativity instance", 404: "drawing",
    406: "property", 408: "subfigure instance", 410: "view", 502: "vertex list",
    504: "edge list", 508: "loop", 510: "face", 514: "shell"}

# flag: (name, metres per unit). Flag 3 means "use the units name field".
UNITS = {1: ("inch", 0.0254), 2: ("millimetre", 1e-3), 4: ("foot", 0.3048),
         5: ("mile", 1609.344), 6: ("metre", 1.0), 7: ("kilometre", 1e3),
         8: ("mil", 2.54e-5), 9: ("micron", 1e-6), 10: ("centimetre", 1e-2),
         11: ("microinch", 2.54e-8)}
UNIT_NAMES = {"IN": 1, "INCH": 1, "MM": 2, "FT": 4, "MI": 5, "M": 6, "KM": 7,
              "MIL": 8, "UM": 9, "CM": 10, "UIN": 11}

GLOBAL_FIELDS = (
    "parameter_delimiter", "record_delimiter", "sender_product", "file_name",
    "system_id", "preprocessor", "integer_bits", "single_power", "single_digits",
    "double_power", "double_digits", "receiver_product", "model_scale", "units_flag",
    "units_name", "line_weights", "max_line_width", "file_date", "resolution",
    "max_coordinate", "author", "organisation", "version_flag", "drafting_flag",
    "model_date", "protocol")

# Colour numbers 1..8, red-green-blue in percent.
COLOURS = {1: (0, 0, 0), 2: (100, 0, 0), 3: (0, 100, 0), 4: (0, 0, 100),
           5: (100, 100, 0), 6: (100, 0, 100), 7: (0, 100, 100), 8: (100, 100, 100)}


class IgesError(ValueError):
    pass


class Unsupported(IgesError):
    pass


class TrimmedSurfaceError(TypeError):
    pass


def clean(text, limit=80):
    """File text made safe to print (no terminal control characters)."""
    s = "".join(c if " " <= c <= "~" else "?" for c in str(text))
    return s if len(s) <= limit else s[:limit - 3] + "..."


def type_name(n):
    return TYPES.get(n, "unknown type")


# --- free-format values

_NUMBER = re.compile(r"[+-]?(\d+\.?\d*|\.\d+)([EeDd][+-]?\d+)?\Z")
_INTEGER = re.compile(r"[+-]?\d{1,18}\Z")
_HOLLERITH = re.compile(r" *(\d{1,9})H")


def number(s):
    """float from an IGES number (D or E exponent). None stays None."""
    if s is None:
        return None
    if not isinstance(s, str) or len(s) > 64 or not _NUMBER.match(s):
        raise IgesError("not a number: %s" % clean(repr(s), 40))
    x = float(s.replace("D", "E").replace("d", "e"))
    if not math.isfinite(x):
        raise IgesError("number out of range: %s" % clean(s, 40))
    return x


def integer(s):
    if s is None:
        return None
    if isinstance(s, str) and _INTEGER.match(s):
        return int(s)
    x = number(s)
    if x != int(x) or abs(x) > 1e15:
        raise IgesError("not an integer: %s" % clean(repr(s), 40))
    return int(x)


class Text(str):
    """A Hollerith string, kept apart from bare tokens."""


def split_fields(data, delim=",", end=";", pos=0):
    """Fields up to the record delimiter: str tokens, Text strings, None if empty."""
    out, size = [], len(data)
    while True:
        m = _HOLLERITH.match(data, pos)
        if m:
            stop = m.end() + int(m.group(1))
            if stop > size:
                raise IgesError("a text field runs past the end of its record")
            value = Text(data[m.end():stop])
            pos = stop
            while pos < size and data[pos] == " ":
                pos += 1
        else:
            stop = pos
            while stop < size and data[stop] != delim and data[stop] != end:
                stop += 1
            value = data[pos:stop].strip() or None
            pos = stop
        out.append(value)
        if pos >= size:
            raise IgesError("record delimiter %r is missing" % end)
        if data[pos] == end:
            return out
        if data[pos] != delim:
            raise IgesError("text after a string field: %s" % clean(data[pos:pos+20]))
        pos += 1


def parse_global(data):
    """(dict of named fields, parameter delimiter, record delimiter)."""
    delim, end, pos = ",", ";", 0
    m = _HOLLERITH.match(data)
    if m and m.group(1) == "1":
        delim = data[m.end():m.end() + 1]
        pos = m.end() + 1
    if data[pos:pos + 1] != delim:
        raise IgesError("the global section does not start with its delimiters")
    pos += 1
    m = _HOLLERITH.match(data, pos)
    if m and m.group(1) == "1":
        end = data[m.end():m.end() + 1]
        pos = m.end() + 1
    if delim == end or not delim or not end or (delim + end).strip("+-. ") != delim + end \
            or any(c.isalnum() for c in delim + end):
        raise IgesError("bad delimiters %r %r" % (delim, end))
    if data[pos:pos + 1] == end:
        fields = []
    elif data[pos:pos + 1] == delim:
        fields = split_fields(data, delim, end, pos + 1)
    else:
        raise IgesError("the global section does not start with its delimiters")
    vals = [delim, end] + fields
    vals += [None] * (len(GLOBAL_FIELDS) - len(vals))
    return dict(zip(GLOBAL_FIELDS, vals)), delim, end


# --- file structure

Entity = collections.namedtuple(
    "Entity", "de type form pointer lines transform colour status label subscript")
Entity.__doc__ = "One directory entry; de is its (odd) directory sequence number."


def _field(line, i):
    s = line[8 * i:8 * i + 8].strip()
    if s and not _INTEGER.match(s):
        raise IgesError("directory field is not an integer: %s" % clean(repr(s)))
    return int(s) if s else 0


class Item:
    """A converted entity: de, type, form, label, colour (rgb percent or None),
    blanked, and shape."""
    def __init__(self, entity, colour, shape):
        self.de, self.type, self.form = entity.de, entity.type, entity.form
        self.label = clean(entity.label)
        self.colour, self.shape = colour, shape
        self.blanked = entity.status[:2] == "01"

    @property
    def name(self):
        return "%s_%d" % (self.label or "E%d" % self.type, self.de)


class Loop:
    """One closed trimming boundary, as the file gives it.

    model: curves in space. parameter: the same boundary as curves whose x and y are the
    base surface's u and v in [0, 1] (z = 0). Either list may be empty. preferred is
    "model", "parameter", "either" or None. reversed_flags belongs to model.
    """
    def __init__(self, model, parameter, preferred, reversed_flags=()):
        self.model, self.parameter = model, parameter
        self.preferred, self.reversed_flags = preferred, tuple(reversed_flags)


class TrimmedSurface:
    """A surface of which only part belongs to the shape. Not a Surface on purpose.

    base is the whole underlying surface and extends beyond the real shape.
    outer is a Loop, or None when the outer boundary is the edge of base itself.
    problems lists trimming curves that could not be read: if it is not empty, the
    boundary is incomplete.
    """
    trimmed = True

    def __init__(self, base, outer, inner, problems):
        self.base, self.outer, self.inner = base, outer, inner
        self.problems = problems

    def _refuse(self, *a, **k):
        raise TrimmedSurfaceError("this surface is trimmed; use .base with .outer and "
                                  ".inner, and deal with the trimming")

    point = normal = project = _refuse


class Shapes:
    """Result of IgesFile.convert(); each dict maps a directory number to an Item.

    dependents holds shapes the file marks as part of another entity that was not
    converted. problems lists (de, type, text) for everything left out or doubtful.
    """
    def __init__(self):
        self.curves, self.surfaces, self.trimmed = {}, {}, {}
        self.dependents, self.problems = {}, []


class IgesFile:
    def __init__(self, text):
        self.warnings = []
        self._sections = self._split(text)
        self.globals, self._delim, self._end = parse_global(
            "".join(self._sections["G"]))
        self._read_directory()
        self._check_counts()
        self._read_units()

    def _split(self, text):
        lines = text.replace("\r\n", "\n").replace("\r", "\n").rstrip("\n").split("\n")
        if len(lines) == 1 and len(text) > 80 and len(text) % 80 == 0:
            lines = [text[i:i + 80] for i in range(0, len(text), 80)]
        out = {k: [] for k in "SGDPT"}
        order, bad_seq = "SGDPT", 0
        for n, line in enumerate(lines, 1):
            if not line.strip(" \x1a\x00"):
                continue
            code = line[72:73]
            if n == 1 and code in ("C", "B"):
                raise IgesError("compressed or binary IGES is not supported")
            if code not in out or not code:
                raise IgesError("line %d has no section letter in column 73: %s"
                                % (n, clean(line, 40)))
            if code not in order:
                raise IgesError("line %d: section %s is out of order" % (n, code))
            order = order[order.index(code):]
            out[code].append(line[:72])
            if line[73:80].strip() != str(len(out[code])) and \
                    line[73:80].strip().lstrip("0") != str(len(out[code])):
                bad_seq += 1
        for code in "GDP":
            if not out[code]:
                raise IgesError("section %s is missing" % code)
        if bad_seq:
            self.warnings.append("%d lines have an unexpected sequence number" % bad_seq)
        return out

    def _check_counts(self):
        t = self._sections["T"]
        if not t:
            self.warnings.append("no terminate line: the file may be cut short")
            return
        for i, code in enumerate("SGDP"):
            want = "%s%7d" % (code, len(self._sections[code]))
            got = t[0][8 * i:8 * i + 8]
            if got[:1] != code or got[1:].strip().lstrip("0") != want[1:].strip():
                self.warnings.append("terminate line says %s, file has %s"
                                     % (clean(repr(got)), want))

    def _read_directory(self):
        d = self._sections["D"]
        if len(d) % 2:
            raise IgesError("odd number of directory lines")
        self.entities = {}
        for n in range(0, len(d), 2):
            a, b = d[n].ljust(72), d[n + 1].ljust(72)
            try:
                e = Entity(n + 1, _field(a, 0), _field(b, 4), _field(a, 1), _field(b, 3),
                           _field(a, 6), _field(b, 2), a[64:72].replace(" ", "0"),
                           b[56:64].strip(), _field(b, 8))
                if _field(b, 0) != e.type:
                    raise IgesError("the two lines name different types")
            except IgesError as x:
                raise IgesError("directory entry %d: %s" % (n + 1, x)) from None
            self.entities[e.de] = e

    def _read_units(self):
        flag = integer(self.globals["units_flag"])
        name = str(self.globals["units_name"] or "").strip().upper()
        named = UNIT_NAMES.get(name)
        if flag is None:
            flag = 1
            self.warnings.append("no units flag; the standard's default is inches")
        if flag == 3:
            flag = named
        elif named is not None and named != flag:
            self.warnings.append("units flag %d and units name %s disagree"
                                 % (flag, clean(name)))
        # units: (name, metres per unit), or None when unknown.
        self.units = UNITS.get(flag)
        if self.units is None:
            self.warnings.append("unknown units: flag %s, name %s" % (
                clean(self.globals["units_flag"]), clean(name)))
        self.model_scale = number(self.globals["model_scale"])
        if self.model_scale not in (None, 1.0):
            self.warnings.append("model space scale is %r and has NOT been applied"
                                 % self.model_scale)

    def counts(self):
        """{(type, form): number of entities}"""
        return dict(collections.Counter((e.type, e.form)
                                        for e in self.entities.values()))

    def entity(self, de):
        if de not in self.entities:
            raise IgesError("pointer to directory entry %r, which does not exist" % de)
        return self.entities[de]

    def params(self, e):
        """Parameter fields of an entity, without the leading type number."""
        p = self._sections["P"]
        a, n = e.pointer - 1, e.lines
        if a < 0 or n < 1 or a + n > len(p):
            raise IgesError("parameter lines %d+%d are outside the file" % (a + 1, n))
        rows = [s.ljust(72) for s in p[a:a + n]]
        for s in rows:
            if s[64:72].strip().lstrip("0") != str(e.de):
                raise IgesError("a parameter line belongs to entry %s, not %d"
                                % (clean(s[64:72].strip()), e.de))
        f = split_fields("".join(s[:64] for s in rows), self._delim, self._end)
        if integer(f[0]) != e.type:
            raise IgesError("parameter record is for type %s" % clean(f[0]))
        return f[1:]

    # --- colour and position

    def colour(self, e):
        """Red, green, blue in percent, or None."""
        if e.colour >= 0:
            return COLOURS.get(e.colour)
        c = self.entity(-e.colour)
        if c.type != 314:
            raise IgesError("colour pointer leads to type %d" % c.type)
        return tuple(number(v) or 0.0 for v in _take(self.params(c), 0, 3))

    def matrix(self, e, depth=0):
        """(matrix, offset) that places the entity, or None."""
        if e.transform == 0:
            return None
        if depth > MAX_DEPTH:
            raise IgesError("transforms refer to each other in a circle")
        t = self.entity(e.transform)
        if t.type != 124:
            raise IgesError("transform pointer leads to type %d" % t.type)
        if t.form not in (0, 1):
            raise Unsupported("transformation matrix (124) form %d" % t.form)
        v = [number(x) or 0.0 for x in _take(self.params(t), 0, 12)]
        m, o = (tuple(v[0:3]), tuple(v[4:7]), tuple(v[8:11])), (v[3], v[7], v[11])
        for i in range(3):
            for j in range(3):
                if abs(nurbs.dot(m[i], m[j]) - (i == j)) > 1e-5:
                    raise IgesError("transform is not a rotation or mirror")
        outer = self.matrix(t, depth + 1)
        return _compose(outer, (m, o)) if outer else (m, o)

    # --- shapes

    def convert(self, scale=1.0, axes=("x", "y", "z")):
        """Shapes in file units times scale, axes renamed as in nurbs.axis_matrix.

        Never raises for one bad entity: it goes to problems instead.
        """
        out, used, bases = Shapes(), set(), self._trimmed_bases()
        final = (scale, nurbs.axis_matrix(axes))
        for e in self.entities.values():
            if e.type in (0, 124, 314):       # nothing to draw; read through pointers
                continue
            if e.type in (141, 142):          # read through 143 and 144
                continue
            if e.type == 102 and e.status[2:4] in ("01", "03"):
                continue                      # part of a 142, read through it
            try:
                shape = self._shape(e, None, used, 0)
                shape = _final(shape, *final)
            except (ValueError, OverflowError, ZeroDivisionError) as x:
                out.problems.append((e.de, e.type, clean(x, 200)))
                continue
            try:
                colour = self.colour(e)
            except (ValueError, OverflowError) as x:
                colour = None
                out.problems.append((e.de, e.type, "colour not read: " + clean(x, 200)))
            item = Item(e, colour, shape)
            if isinstance(shape, TrimmedSurface):
                out.trimmed[e.de] = item
                out.problems += [(e.de, e.type, clean(t, 200)) for t in shape.problems]
            elif isinstance(shape, NurbsSurface):
                out.surfaces[e.de] = item
            else:
                out.curves[e.de] = item
        for group in (out.curves, out.surfaces, out.trimmed):
            for de in list(group):
                if de in used:
                    del group[de]             # it is part of a trimmed surface
                elif self.entities[de].status[2:4] in ("01", "03") or \
                        de in bases:
                    out.dependents[de] = group.pop(de)
                    out.problems.append((de, self.entities[de].type,
                                         "is part of another entity that was not "
                                         "converted; see dependents"))
        for e in self.entities.values():
            if e.type in (141, 142) and e.de not in used:
                out.problems.append((e.de, e.type, "%s is not used by any converted "
                                     "surface" % type_name(e.type)))
        return out

    def _trimmed_bases(self):
        """Every surface named by a 143 or 144, even one that cannot be converted, so
        that its base never passes for a whole surface."""
        out = set()
        for e in self.entities.values():
            if e.type in (143, 144):
                try:
                    out.add(integer(self.params(e)[0 if e.type == 144 else 1]))
                except (ValueError, IndexError):
                    pass                      # convert() reports the entity itself
        return out

    def _shape(self, e, parent, used, depth):
        """Shape in file units, placed by its own transform and then the parent's."""
        if depth > MAX_DEPTH:
            raise IgesError("entities refer to each other in a circle")
        make = {100: _arc, 110: _line, 126: _curve, 128: _surface}.get(e.type)
        if make is None and e.type not in (143, 144):
            raise Unsupported("unsupported entity: %s (type %d, form %d)"
                              % (type_name(e.type), e.type, e.form))
        place = self.matrix(e)
        if parent:
            place = _compose(parent, place) if place else parent
        if make is None:
            return self._trimmed(e, place, used, depth)
        shape = make(e, self.params(e))
        return shape.transformed(1.0, *place) if place else shape

    def _trimmed(self, e, place, used, depth):
        f = self.params(e)
        if e.type == 144:
            sptr, n1, n2 = (integer(v) or 0 for v in _take(f, 0, 3))
            pto = integer(_take(f, 3, 1)[0]) or 0
            loops = [pto] if n1 else [None]
            loops += [integer(v) or 0 for v in _take(f, 4, n2)]
        else:
            sptr, n = (integer(v) or 0 for v in _take(f, 1, 2))
            loops = [integer(v) or 0 for v in _take(f, 3, n)]
        b = self.entity(sptr)
        if b.type != 128:
            raise Unsupported("unsupported base surface: %s (type %d)"
                              % (type_name(b.type), b.type))
        base = self._shape(b, place, used, depth + 1)
        used.add(b.de)
        problems, read = [], []
        for ptr in loops:
            loop = None
            if ptr is not None:
                try:
                    c = self.entity(ptr)
                    if c.type != (142 if e.type == 144 else 141):
                        raise IgesError("boundary pointer leads to type %d" % c.type)
                    used.add(c.de)
                    loop = self._loop(c, sptr, base, place, used, depth + 1, problems)
                except (ValueError, OverflowError, ZeroDivisionError) as x:
                    problems.append("trimming boundary at entry %d not read: %s"
                                    % (ptr, x))
                    loop = Loop([], [], None)
            read.append(loop)
        # A 143 does not say which boundary is the outer one: the first is assumed.
        if e.type == 143 and len(read) > 1:
            problems.append("bounded surface with %d boundaries: the first is assumed "
                            "to be the outer one" % len(read))
        if not read:
            problems.append("bounded surface without boundaries")
        return TrimmedSurface(base, read[0] if read else None, read[1:], problems)

    def _loop(self, e, sptr, base, place, used, depth, problems):
        f = self.params(e)
        own = self.matrix(e)
        if own:
            place = _compose(place, own) if place else own
        flags, space, flat = [], [], []
        if e.type == 142:
            _, s, bptr, cptr, pref = (integer(v) or 0 for v in _take(f, 0, 5))
            space, flat = [cptr] if cptr else [], [bptr] if bptr else []
            preferred = {1: "parameter", 2: "model", 3: "either"}.get(pref)
        else:
            _, pref, s, n = (integer(v) or 0 for v in _take(f, 0, 4))
            preferred = {1: "model", 2: "parameter", 3: "either"}.get(pref)
            at = 4
            for _ in range(_count(n, f)):
                c, sense, k = (integer(v) or 0 for v in _take(f, at, 3))
                space.append(c)
                flags.append(sense == 2)
                flat += [integer(v) or 0 for v in _take(f, at + 3, k)]
                at += 3 + k
        if s != sptr:
            raise IgesError("boundary names surface %d, not %d" % (s, sptr))

        def read(ptrs, where, level=0):
            out = []
            for ptr in ptrs:
                try:
                    c = self.entity(ptr)
                    if c.type == 102:         # a chain of curves, taken in its order
                        if level > MAX_DEPTH:
                            raise IgesError("composite curves refer to each other in a circle")
                        used.add(c.de)
                        g, m = self.params(c), self.matrix(c)
                        n = _count(integer(_take(g, 0, 1)[0]) or 0, g)
                        out += read([integer(v) or 0 for v in _take(g, 1, n)],
                                    (_compose(where, m) if where else m) if m else where,
                                    level + 1)
                        continue
                    if c.type not in (100, 110, 126):
                        used.add(c.de)
                        raise Unsupported("unsupported trimming curve: %s (type %d)"
                                          % (type_name(c.type), c.type))
                    out.append(self._shape(c, where, used, depth + 1))
                    used.add(c.de)
                except (ValueError, OverflowError, ZeroDivisionError) as x:
                    problems.append("trimming curve at entry %d not read: %s" % (ptr, x))
            return out

        # Curves in the surface's own parameters are not lengths: no placing, no units.
        au, av = base.au, base.av
        unit = ((1.0 / au.width, 0.0, 0.0), (0.0, 1.0 / av.width, 0.0), (0.0, 0.0, 1.0))
        shift = (-au.lo / au.width, -av.lo / av.width, 0.0)
        return Loop(read(space, place),
                    [c.transformed(1.0, unit, shift) for c in read(flat, None)],
                    preferred, flags)


def _final(shape, scale, matrix):
    if not isinstance(shape, TrimmedSurface):
        return shape.transformed(scale, matrix)

    def loop(a):
        return a and Loop([c.transformed(scale, matrix) for c in a.model], a.parameter,
                          a.preferred, a.reversed_flags)
    return TrimmedSurface(shape.base.transformed(scale, matrix), loop(shape.outer),
                          [loop(a) for a in shape.inner], shape.problems)


def _compose(outer, inner):
    """The placement that applies inner first, then outer."""
    (a, p), (b, q) = outer, inner
    cols = list(zip(*b))
    return (tuple(tuple(nurbs.dot(r, c) for c in cols) for r in a),
            tuple(nurbs.dot(r, q) + o for r, o in zip(a, p)))


def _count(n, fields):
    if n is None or not 0 <= n <= len(fields):
        raise IgesError("count %r does not fit the record" % n)
    return n


def _take(f, at, n):
    if n < 0 or at + n > len(f):
        raise IgesError("record is too short: %d fields, %d needed" % (len(f), at + n))
    return f[at:at + n]


def _reals(f, at, n):
    out = [number(v) for v in _take(f, at, n)]
    if None in out:
        raise IgesError("a required number is empty")
    return out


def _line(e, f):
    if e.form != 0:
        raise Unsupported("unsupported entity: line (type 110) form %d, unbounded"
                          % e.form)
    v = _reals(f, 0, 6)
    return nurbs.line(v[:3], v[3:])


def _arc(e, f):
    """Counter-clockwise from start to end in a plane z = constant."""
    z, cx, cy, x1, y1, x2, y2 = _reals(f, 0, 7)
    r, r2 = math.hypot(x1 - cx, y1 - cy), math.hypot(x2 - cx, y2 - cy)
    if not r > 0.0 or abs(r - r2) > 1e-5 * r:
        raise IgesError("arc end points have radii %r and %r" % (r, r2))
    a = math.atan2(y1 - cy, x1 - cx)
    if (x1, y1) == (x2, y2):
        sweep = 2 * math.pi
    else:
        sweep = (math.atan2(y2 - cy, x2 - cx) - a) % (2 * math.pi)
    c = nurbs.arc((cx, cy), r, a, sweep, z)
    # The file's end points are exact by definition; the angles are rounded.
    pts = [(x1, y1, z)] + c.points[1:-1] + [(x2, y2, z)]
    return NurbsCurve(2, c.axis.k, pts, c.weights)


def _curve(e, f):
    k, m = (integer(v) for v in _take(f, 0, 2))
    if k is None or m is None or k < 1 or m < 1:
        raise IgesError("B-spline curve with K=%r, M=%r" % (k, m))
    a = 6                                     # K, M, PROP1..4
    n = k + 1
    v = _reals(f, a, (n + m + 1) + n + 3 * n + 2)
    knots, w, v = v[:n + m + 1], v[n + m + 1:2 * n + m + 1], v[2 * n + m + 1:]
    pts = [v[3 * i:3 * i + 3] for i in range(n)]
    return NurbsCurve(m, knots, pts, w, (v[-2], v[-1]))


def _surface(e, f):
    k1, k2, m1, m2 = (integer(v) for v in _take(f, 0, 4))
    if None in (k1, k2, m1, m2) or min(k1, k2, m1, m2) < 1:
        raise IgesError("B-spline surface with K1=%r K2=%r M1=%r M2=%r"
                        % (k1, k2, m1, m2))
    a, nu, nv = 9, k1 + 1, k2 + 1             # K1, K2, M1, M2, PROP1..5
    ns, nt, n = nu + m1 + 1, nv + m2 + 1, nu * nv
    v = _reals(f, a, ns + nt + 4 * n + 4)
    s, t = v[:ns], v[ns:ns + nt]
    w, p = v[ns + nt:ns + nt + n], v[ns + nt + n:ns + nt + 4 * n]
    u0, u1, v0, v1 = v[-4:]
    # The first (u) index runs fastest in both tables.
    return NurbsSurface(
        m1, m2, s, t,
        [[p[3 * (i + nu * j):3 * (i + nu * j) + 3] for j in range(nv)]
         for i in range(nu)],
        [[w[i + nu * j] for j in range(nv)] for i in range(nu)],
        ((u0, u1), (v0, v1)))


def loads(text):
    return IgesFile(text)


def read(path):
    if os.path.getsize(path) > MAX_BYTES:
        raise IgesError("file is larger than %d bytes" % MAX_BYTES)
    with open(path, encoding="latin-1", newline=None) as h:
        return IgesFile(h.read())


# --- summary

def bounding_box(shapes, samples=20):
    """(outer, sampled) boxes as (low, high). The control points bound the shape from
    outside, samples from inside. Trimmed surfaces count with their whole base."""
    outer, inner = [], []
    n = samples
    for group in (shapes.surfaces, shapes.trimmed, shapes.dependents, shapes.curves):
        for item in group.values():
            s = item.shape.base if isinstance(item.shape, TrimmedSurface) else item.shape
            if isinstance(s, NurbsSurface):
                outer += [p for r in s.points for p in r]
                inner += [s._point(i/n, j/n) for i in range(n+1) for j in range(n+1)]
            else:
                outer += s.points
                inner += [s._point(i/n) for i in range(n + 1)]

    def box(pts):
        c = list(zip(*pts))
        return tuple(map(min, c)), tuple(map(max, c))
    return (box(outer), box(inner)) if outer else None


def summary(f):
    shapes = f.convert()
    out = ["Entity types:"]
    for (t, form), n in sorted(f.counts().items()):
        out.append("  %5d  form %-3d %-32s %d" % (t, form, type_name(t), n))
    out.append("Units: %s" % ("%s (%g m)" % f.units if f.units else "UNKNOWN"))
    out.append("Written by: %s" % clean(f.globals["system_id"] or "not stated"))
    out.append("Converted: %d surfaces, %d TRIMMED surfaces, %d curves, %d parts of "
               "unconverted entities" % (len(shapes.surfaces), len(shapes.trimmed),
                                         len(shapes.curves), len(shapes.dependents)))
    box = bounding_box(shapes)
    if box:
        for name, (lo, hi) in zip(("control points", "sampled points"), box):
            out.append("Bounding box in file units, %s:" % name)
            out += ["  %s  %.9g .. %.9g" % (c, a, b) for c, a, b in zip("xyz", lo, hi)]
        if shapes.trimmed:
            out.append("  (trimmed surfaces are counted with their whole base surface)")
    else:
        out.append("Bounding box: none, no shape was converted")
    for group, title in ((shapes.surfaces, "Surfaces"), (shapes.trimmed, "TRIMMED")):
        if group:
            out.append(title + ":")
        for i in group.values():
            b = i.shape.base if i.shape.__class__ is TrimmedSurface else i.shape
            out.append("  %s: %d x %d points, degree %d x %d%s%s" % (
                i.name, b.au.n, b.av.n, b.au.p, b.av.p,
                ", rational" if b.rational else "", ", blanked" if i.blanked else ""))
    if f.warnings:
        out += ["Warnings:"] + ["  " + w for w in f.warnings]
    if shapes.problems:
        groups = collections.defaultdict(list)
        for de, t, text in shapes.problems:
            groups[t, text].append(de)
        out.append("NOT CONVERTED OR DOUBTFUL:")
        for (t, text), des in sorted(groups.items()):
            out.append("  %s (%d), %d times, first at entry %d: %s"
                       % (type_name(t), t, len(des), des[0], text))
    return "\n".join(out)


def main(argv):
    if len(argv) != 2:
        print("usage: python3 -m model.iges FILE", file=sys.stderr)
        return 2
    try:
        print(summary(read(argv[1])))
    except (IgesError, OSError) as e:
        print("error: %s" % clean(e, 300), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
