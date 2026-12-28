"""Area vector magnitude and projected sample position for a wall in a structured mesh."""
import math


def face_metrics(wall, outer):
    """Reproduce the face vector and the wall projection used by solver/core/mesh.cpp."""
    a, b, c, d = wall
    u = [x-y for x, y in zip(d, a)]
    v = [x-y for x, y in zip(c, b)]
    normal = [u[i-2]*v[i-1] - u[i-1]*v[i-2] for i in range(3)]
    length = math.hypot(*normal)
    if not math.isfinite(length) or length <= 0:
        raise ValueError("invalid wall face area")
    face = [sum(axis)/4 for axis in zip(*wall)]
    cell = [sum(axis)/8 for axis in zip(*wall, *outer)]
    scale = sum((x-y)*n for x, y, n in zip(face, cell, normal)) / length**2
    return 0.5*length, tuple(x+scale*n for x, n in zip(cell, normal))
