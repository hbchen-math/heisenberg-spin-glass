#!/usr/bin/env python3
"""Extend the spectral certificate in verify_rotation_spectrum.py to 0 <= g <= 7/4.
Place the two files together.
Use Python 3.9 or later without -O.
"""
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled.")
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import verify_rotation_spectrum as spectrum

D = spectrum.D
original_modes = spectrum.modes


def checked_modes(x, g):
    """Check every returned mode using its defining quadratic or the elementary cap."""
    result = original_modes(x, g)
    assert len(result) == 9 and all(r >= 0 for r in result)
    assert all(a >= b for a, b in zip(result, result[1:]))
    for n, r in enumerate(result, 1):
        if r*10000*n >= 1592*D:
            continue
        assert g*r <= D**2
        assert spectrum.tL*n*n*r*D**3 >= x*(D**2-g*r)**2
    return result


def verify():
    spectrum.constants()
    spectrum.scalar_inequalities()
    spectrum.modes = checked_modes
    boxes = [((0, 0, 0, 0), (7*D//4, D, D, D), 0)]
    counts = [0]*5
    depth = 0
    while boxes:
        lo, hi, j = boxes.pop()
        a = (lo[0],) + tuple(max(lo[1:i+1]) for i in (1, 2, 3))
        b = (hi[0],) + tuple(min(hi[i:]) for i in (1, 2, 3))
        if any(l > h for l, h in zip(a, b)):
            continue
        code = spectrum.cell(a, b)
        if code >= 0:
            counts[code] += 1
            depth = max(depth, j)
            continue
        weights = (27, 20, 20, 20)
        i = max(range(4), key=lambda i: weights[i]*(b[i]-a[i]))
        m = (a[i]+b[i])//2
        assert j < 60 and a[i] < m < b[i]
        boxes.append((a, b[:i]+(m,)+b[i+1:], j+1))
        boxes.append((a[:i]+(m,)+a[i+1:], b, j+1))
    print("Terminal boxes by test", counts, "maximal depth", depth)
    assert (counts, depth) == ([937, 1795, 0, 3162, 0], 39)
    print("Verified spectral bounds throughout 0 < g <= 7/4.")


if __name__ == '__main__':
    verify()
