"""P118, Lemma 2.1. Check the arithmetic of the three printed rows.

The input estimates are those of P056, P054 and P059. This calculation
does not replace their proofs or the compactness argument in P118.
"""

from fractions import Fraction as F
from pathlib import Path
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
rows = [l.split() for l in Path(__file__).with_name("P118.tsv").read_text().splitlines()[1:]]
assert len(rows)==3
expected = F(813,400)
for row in rows:
    lo, hi, gap, nu, b, h, cap = map(F, row)
    assert lo == expected and lo < hi and gap > 0 and h > F(".00046")
    expected = hi
    k = 3 * lo**2 * (1 - nu * hi**2) / 4
    slack = k * (h - F(".00046"))**2 - gap
    factor = F(".406") * hi**2 * (b + h)
    assert slack > 0 and factor < cap <= F(".999892")
    assert lo**2 * (1 - cap) / 2 > F(".00022")
    print(row[:2], "slack", slack, "angular factor", factor)
assert expected == F(41,20)
assert F(".2163") * F("2.15")**2 < 1
