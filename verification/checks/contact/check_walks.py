"""Exact signed-walk and Pauli moment checks. Run with Python 3 and NumPy."""

from fractions import Fraction
from itertools import combinations, product
from math import isqrt

import numpy as np


def pauli_pair(n, i, j):
    # Use iY in place of Y, so that every Kronecker product is integral.
    identity = np.eye(2, dtype=np.int64)
    terms = ((1, [[0, 1], [1, 0]]), (-1, [[0, 1], [-1, 0]]),
             (1, [[1, 0], [0, -1]]))
    out = 0
    for sign, matrix in terms:
        term = np.array([[sign]], dtype=np.int64)
        for site in range(n):
            term = np.kron(term, matrix if site in (i, j) else identity)
        out = out + term
    return out


def check(n):
    edges = list(combinations(range(n), 2))
    size, count = 2**n, 2**len(edges)
    # Each signed pair sum has absolute row and column sums at most 3 per edge.
    assert size * (3 * len(edges))**8 < 2**63
    pairs = [pauli_pair(n, i, j) for i, j in edges]
    y = np.arange(size)
    swaps = []
    for i, j in edges:
        a, b = n - 1 - i, n - 1 - j
        flip = ((y >> a) ^ (y >> b)) & 1
        swaps.append(y ^ (flip << a) ^ (flip << b))

    products, half = [1] * 5, [1] * 5
    for signs in product((-1, 1), repeat=len(edges)):
        op = sum(s * p for s, p in zip(signs, pairs))  # 4 sqrt(n) H
        square = op @ op
        power = walks = np.eye(size, dtype=np.int64)
        for k in range(5):
            if k:
                walks = sum(s * (2 * walks[:, perm] - walks)
                            for s, perm in zip(signs, swaps))
                power = power @ square
            c = int((walks * walks).sum())
            trace = int(power.trace())
            assert c == trace > 0, (n, signs, k, c, trace)
            if k == 1:
                assert Fraction(c, size * 16 * n) == Fraction(3 * (n - 1), 32)
            products[k] *= c
            if signs[0] == 1:
                half[k] *= trace

    # Check geometric means by their exact integer powers, pairing opposite signs.
    assert products == [p * p for p in half]
    assert all(products[k]**2 <= products[k-1] * products[k+1] for k in (1, 2, 3))
    values = []
    for k, p in enumerate(products):
        den = size * (16 * n)**k
        if n == 2:
            assert p == (3 + 9**k)**count
        # count is a power of two. Nested integer square roots give floor(10^9 b).
        scaled = p * 10**(9 * count)
        root = scaled // den**count
        for _ in edges:
            root = isqrt(root)
        assert (den * root)**count <= scaled < (den * (root + 1))**count
        values.append(f"{root // 10**9}.{root % 10**9:09d}")
    print(n, count, *values)
    return count


if __name__ == "__main__":
    print("n signings b_0 ... b_4 (truncated to 9 decimal places)")
    total = sum(check(n) for n in range(2, 6))
    print(f"Passed {total} signings and {5 * total} moment comparisons.")
