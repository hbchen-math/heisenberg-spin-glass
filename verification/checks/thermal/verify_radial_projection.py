#!/usr/bin/env python3
# A147, Lemma 4.2. Bound the trace multiplier on 80 rational cells and both tails.
"""Exact arithmetic for A147, Lemma 4.2.

Requires only the Python standard library. Run without arguments to reproduce
the five grouped bounds, or pass --all for all eighty cells. All decisions use
integers and fractions. A printed strict decimal upper bound is always rounded
outward by taking the next integer at the stated scale.

The analytic inputs are the hyperbolic cotangent series, the bounds at small
and large field, and monotonicity as proved in the lemma. This program also
checks the partial fractions and the arithmetic in the two analytic tails.
"""

from argparse import ArgumentParser
from fractions import Fraction as Q
from functools import lru_cache


L, H = Q(173205, 100000), Q(173206, 100000)
PUBLISHED = (828, 908, 909, 904, 902)
SCALE = 10**10


def check(test, message):
    # Keep the verification active also under python -O.
    if not test:
        raise ArithmeticError(message)


def strict_upper(x, scale):
    return x.numerator * scale // x.denominator + 1


def decimal_upper(x, places=12):
    unit = 10**places
    whole, part = divmod(strict_upper(x, unit), unit)
    return f"{whole}.{part:0{places}d}"


def exp_sum(x):
    """Return S_80(x) and its last term."""
    term = total = Q(1)
    for j in range(1, 81):
        term = term * x / j
        total += term
    return total, term


@lru_cache(maxsize=None)
def coth(t):
    """Enclose coth(t) with the two rational endpoints printed in A147."""
    x = 2 * t
    check(0 < x <= 24, "Taylor domain")
    S, term = exp_sum(x)
    # The first ratio in the tail is x/81. All later ratios are smaller.
    T = S + term * x / (81 - x)
    lo = 1 + Q((2 * SCALE) // (T - 1), SCALE)
    hi = 1 + Q(1 + (2 * SCALE) // (S - 1), SCALE)
    check(1 <= lo <= 1 + 2 / (T - 1) <= 1 + 2 / (S - 1) < hi,
          "outward rounding for coth")
    return lo, hi


def theta(inv_m, v, eta, r, P):
    """Use v=rw/m. The last radius enters only through r squared."""
    check(all(isinstance(x, Q) and x >= 0 for x in (inv_m, v, eta, r, *P)),
          "nonnegative rational inputs to Theta required")
    return inv_m * (P[0] + 3*P[1] + Q(5, 2)*eta*P[2]
                    + (Q(25, 12)*eta**2 + v*(Q(7, 8) + r**2/2))*P[3])


def cell(i):
    a, b = Q(i, 16), Q(i+1, 16)
    lower, upper = coth(b)[0], coth(a)[1]
    s = coth(H*b)[0]
    P = (Q(11, 4)*upper + 7*a/8*(upper**2 - 1)
         - Q(18, 11)*coth(b/2)[0] - 31*L*s/88,
         upper - b/2*(lower**2 - 1) - L*s/2,
         2*upper - 2*s/H - 4/(3*b),
         2*b/9 - 2*s/(3*H) + 2/(9*a))
    # r*csch^2(r) and 2r/sinh(2r) decrease, while 2r*coth(2r) increases.
    v = a*(upper - 1/upper)
    eta = v*(2*b*coth(2*b)[1] - 1)/(2 + v)
    return theta(upper, v, eta, b, P)


def verify_decompositions():
    # After a common denominator the four identities have degree <= 4.
    # Five different positive rational arguments suffice.
    for X in map(Q, range(1, 6)):
        u, v, z = 1/(X+1), 1/(X+3), 1/(X+Q(1, 4))
        reference = (X*(26*X+47)*u**2*v/(1+4*X), 4*X*u**2*v,
                     8*u*v, 4*v/X)
        pieces = (15*u/4 + 7*u**2/2 - 18*z/11 - 93*v/44,
                  3*u - 2*u**2 - 3*v, 4*u - 4*v, Q(4, 3)*(1/X-v))
        check(reference == pieces, f"partial fractions at X={X}")
    # The rational 1/r terms cancel in P0 and P1.
    check(-Q(15, 8)-Q(7, 4)+Q(36, 11)+Q(93, 264) == 0, "P0 at 1/r")
    check(-Q(3, 2)+1+Q(1, 2) == 0, "P1 at 1/r")


def small_radius():
    # Verify C_j / X^2 dominates the j-th summand for every X > 0.
    # Multiply the positive denominators and check each coefficient.
    def multiply(*polys):
        result = [1]
        for poly in polys:
            product = [0] * (len(poly) + len(result) - 1)
            for j, a in enumerate(result):
                for k, b in enumerate(poly):
                    product[j+k] += a*b
            result = product
        return result

    one, three = [1, 1], [3, 1]
    for C, numerator, denominator in [
        (8, [0, 47, 26], multiply(one, one, three, [1, 4])),
        (4, [0, 4], multiply(one, one, three)),
        (8, [8], multiply(one, three)),
        (4, [4], multiply([0, 1], three)),
    ]:
        lhs = [0, 0] + numerator
        check(len(lhs) == len(denominator), "polynomial degree")
        check(all(a <= C*b for a, b in zip(lhs, denominator)), "low-field bounds")

    # Use [X^-2] = r^3/90 and 1/m <= 4/(3r), then bound the
    # resulting nonnegative polynomial in r by its value at r=1.
    bound = theta(Q(4, 3), Q(1), Q(4, 9), Q(1),
                  tuple(Q(j, 90) for j in (8, 4, 8, 4)))
    check(bound < Q(56, 100), "small radius")
    return bound


def large_radius():
    # The positive Taylor sum proves exp(-12) < 1/160000.
    check(exp_sum(Q(12))[0] > 160000, "exp(12)")
    r, q = Q(6), Q(1, 160000)
    check((1-q)/(1+q) > Q(999, 1000), "tanh lower bound")
    check(2/(1-q) <= 3 and 4/(1-q)**2 <= 5 and 4/(1-q*q) <= 5,
          "coth, csch and rw/m estimates")
    # In each positive exponential term r^k exp(-2jr), one has
    # j >= 1 and 0 <= k <= 5. These decrease for r >= 6.
    P0 = Q(11, 4)*(1+3*q) + Q(7, 8)*5*r*q - Q(18, 11) - 31*L/88
    P1 = 1 + 3*q - L/2
    P2 = 2*(1 + 3*q) - 2/H
    check(P0 < Q(505, 1000) and P1 < Q(135, 1000) and P2 < 1,
          "large-radius P0, P1, P2")
    check(2/(9*r) <= 2/(3*H), "large-radius P3")
    bound = theta(Q(1000, 999), 5*r*q, 5*r*r*q, r,
                  (Q(505, 1000), Q(135, 1000), Q(1), 2*r/9))
    check(bound < Q(92, 100), "large radius")
    return bound


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="show every cell")
    args = parser.parse_args()
    check(0 < L < H and L**2 < 3 < H**2, "sqrt(3) enclosure")
    verify_decompositions()
    print("A147, Lemma 4.2. Exact rational verification")
    print("Partial fractions and enclosure of sqrt(3) verified.")
    low, high = small_radius(), large_radius()
    print("0 < r <= 1      Theta <", decimal_upper(low))
    print("6 <= r          Theta <", decimal_upper(high))
    values = {i: cell(i) for i in range(16, 96)}
    if args.all:
        for i, value in values.items():
            print(f"i={i:2d}  Theta < {decimal_upper(value)}")
    print("floor(i/16)   maximizing i   Theta upper bound       strict bound for 1000 Theta")
    for group, expected in enumerate(PUBLISHED, start=1):
        indices = range(16*group, 16*(group+1))
        i = max(indices, key=values.__getitem__)
        upper = values[i]
        bound = strict_upper(upper, 1000)
        check(bound <= expected, f"group {group} exceeds published bound")
        check(all(1000*values[j] < expected for j in indices), "group inequality")
        print(f"{group:>6d} {i:>15d}       {decimal_upper(upper)} {bound:>20d}")
    check(max(low, high, *values.values()) < Q(37, 40), "Theta inequality")
    check(Q(37, 40)/Q(24, 25) < Q(31, 32), "diagonal gap reserve")
    print("All 80 cells and both tails verified. Theta < 37/40.")
    print("Trace multiplier < (37/40)/(24/25) = 185/192 < 31/32.")


if __name__ == "__main__":
    main()
