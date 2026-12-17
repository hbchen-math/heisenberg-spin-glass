"""Check every entry of the scalar endpoint table in Chapter 8, §8.7.

Evaluate the two Taylor majorants by backward recurrence with exact fractions.
Compare each sum with the printed integer and with the value recovered from
verify_scalar_endpoint.bound, which returns the final endpoint estimate.
"""
from fractions import Fraction as F
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "pressure"))
import verify_scalar_endpoint as reference


# Upper bound for lambda, starting d, 10^12 L, strict upper d in millionths.
ROWS = (
    (F("4.2025"), F(1, 3),     356667128651, 308753),
    (F("4.2025"), F(".308753"), 374044303415, 304969),
    (F(500, 121), F(1, 3),     360470395072, 307951),
    (F(500, 121), F(".31"),    376978919595, 304300),
    (F(961, 256), F(1, 3),     382358353377, 303051),
    (F(961, 256), F(".305"),   402909004976, 298011),
)


def exponential(x):
    assert 0 <= x <= 13
    # The tail starts with x^37/37! and successive ratios are at most x/38.
    t = 1 / (1 - x / 38)
    for j in range(37, 0, -1):
        t = 1 + t * x / j
    return t


def hyperbolic(y):
    assert 0 <= y <= 36
    # For cosh(sqrt(y)) the first omitted term is y^17/34!.
    t = 1 / (1 - y / (35 * 36))
    for j in range(34, 0, -2):
        t = 1 + t * y / (j * (j - 1))
    return t


def main():
    assert F(".797")**2 < F(7, 11)
    grid = []
    for i in range(1250):
        a, b = F(i, 250), F(i + 1, 250)
        grid.append((b*b, F(".797") * a*a / (250 * exponential(b*b / 2))))
    for i, (lam, d, printed_sum, printed_upper) in enumerate(ROWS):
        if i % 2 == 0:
            assert d == F(1, 3)
        else:
            assert lam == ROWS[i-1][0] and d >= F(ROWS[i-1][3], 10**6)
        v = lam * d
        # Round down separately on each cell before summing.
        total = sum((10**12 * w) // hyperbolic(v * b2) for b2, w in grid)
        x = (1 - F(total, 10**12) / ((1 + v) * exponential(v / 2))) / 3
        assert total == printed_sum and 1 + (10**6 * x) // 1 == printed_upper

        # Invert the final affine transformation in the original calculation.
        ref = reference.bound(v)
        recovered = (1 - 3*ref) * (1 + v) * reference.exp_up(v / 2) * 10**12
        assert recovered == total and ref == x
        print("lambda", lam, "d0", d, "10^12 L", total, "upper in 1e-6", printed_upper)
    print("All six endpoint rows passed.")


if __name__ == "__main__":
    main()
