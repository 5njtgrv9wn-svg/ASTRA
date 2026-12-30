"""Re-extract a few comparison points from the published vector drawing.

Optional literature audit only. Supply the PDF of van Rees et al. (2011),
doi:10.1016/j.jcp.2010.11.031, from the author's publication list
https://bpb-us-e1.wpmucdn.com/sites.mit.edu/dist/1/2096/files/2026/01/rees-2011.pdf
Requires pypdf. The solver and benchmarks use the small CSV directly.
"""
import argparse
import bisect
import hashlib
import math
from pathlib import Path


def path_samples(lines, start, axes):
    """Map the solid black PS path in Fig. 8 to the printed axis limits."""
    x0, width, t0, t1, e0, e1 = axes
    xbase, ybase = 0., 0.
    points = []
    i = next(i for i, line in enumerate(lines)
             if line == start and lines[i-2:i] == ["0 0 0 RG", "[]0 d"])
    for line in lines[i:]:
        if line == "Q":
            break
        parts = line.split()
        if "cm" in parts:  # a translated subpath, with no scale or rotation
            if parts[1:5] != ["1", "0", "0", "1"] or parts[7:] != ["cm", "0", "0", "m"]:
                raise ValueError("unexpected transform")
            xbase += float(parts[5])
            ybase += float(parts[6])
            x, y = xbase, ybase
        elif line.endswith(" l"):
            x = xbase + float(parts[0])
            y = ybase + float(parts[1])
        elif line == "S":
            continue
        else:
            raise ValueError("unexpected path operator")
        t = t0 + (x-x0)*(t1-t0)/width
        e = e0 + (y-346.967)*(e1-e0)/118.034
        points.append((t, e))
    # Subpaths restart at the last point rounded to 0.001 PDF units.
    return sorted(points)


def sample(points, time):
    i = max(1, min(len(points)-1, bisect.bisect_left(points, (time,))))
    left, a = points[i-1]
    right, b = points[i]
    return a + (b-a)*(time-left)/(right-left)


def integral(points, start, end):
    """Integrate the digitized piecewise linear curve, retaining every vertex."""
    path = [(start, sample(points, start))]
    path.extend((t, e) for t, e in points if start<t<end)
    path.append((end, sample(points, end)))
    return math.fsum(.5*(a+b)*(t1-t0) for (t0, a), (t1, b) in zip(path, path[1:]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("--energy", action="store_true",
                        help="infer kinetic energy by integrating the drawing from K(0)=1/8")
    args = parser.parse_args()
    if hashlib.sha256(args.pdf.read_bytes()).hexdigest() != (
            "e11b7eb480f3086b24428b0337ca85570531a094c6f8fed5e4ecb3051cb49fe6"):
        raise ValueError("expected the author's PDF. Other editions may use different coordinates")
    from pypdf import PdfReader
    lines = PdfReader(args.pdf).pages[6].get_contents().get_data().decode("latin1").split("\n")
    overview = path_samples(lines, "q 1 0 0 1 108.238 350.909 cm 0 0 m",
                            (108.238, 156.424, 0., 10., 0., .014))
    zoom = path_samples(lines, "q 1 0 0 1 323.736 352.996 cm 0 0 m",
                        (323.736, 152.596, 7.5, 10., .0085, .013))
    print("time,kinetic_energy_from_integral" if args.energy else "time,epsilon_from_figure")
    for t in [0, 1, 2, 3, 4, 5, 6, 7, 7.5, 8, 8.5, 8.75, 9, 9.5, 10]:
        a = sample(overview, t)
        b = sample(zoom, t) if t >= 7.5 else a
        if abs(a-b) > 1.e-5:
            raise ValueError("published panels disagree beyond drawing precision")
        result = f"{t},{b:.6f}"
        if args.energy:
            energy = .125-integral(overview, 0., min(t, 7.5))
            if t>7.5:
                energy -= integral(zoom, 7.5, t)
                if abs(energy-(.125-integral(overview, 0., t)))>1.e-5:
                    raise ValueError("area estimates differ between source panels")
            result = f"{t},{energy:.6f}"
        print(result)


if __name__ == "__main__":
    main()
