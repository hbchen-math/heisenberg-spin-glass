"""Export a candidate coefficient table and subdivision for A150, Section 5.

Optional. The verifier does not import this file or the code used to export it.
"""
import json
from math import comb
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "thermal"))
from verify_radial_support import q, box, degrees, along, convert


def leaves(coeffs, deg, address=""):
    if min(coeffs.values()) > 0:
        return [address]
    axis = len(address) % 3
    n = deg[axis]
    def half(a):
        return [sum(a[j] * comb(i, j) for j in range(i + 1)) * 2**(n-i)
                for i in range(n+1)]
    left = along(coeffs, deg, axis, half)
    right = along(coeffs, deg, axis, lambda a: half(a[::-1])[::-1])
    return leaves(left, deg, address+"0") + leaves(right, deg, address+"1")


if __name__ == "__main__":
    trees = []
    for row in range(3):
        p = box(row)
        d = degrees(p)
        trees.append(leaves(convert(p,d), d))
    data = dict(terms=[[*idx, int(c)] for idx, c in q.terms()], leaves=trees)
    (here / "A150.json").write_text(json.dumps(data, indent=1)+"\n")
