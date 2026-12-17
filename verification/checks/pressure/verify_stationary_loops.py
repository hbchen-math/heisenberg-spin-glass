#!/usr/bin/env python3
"""Exact angular estimates for P208.

Run with Python 3.9+ and assertions on. No external modules.
The partition, elevation and matching routines follow verify_rotation_loops.py.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial as fac, isqrt, lcm, prod


def partitions(n, top=100):
    if n == 0:
        yield ()
    for j in range(min(n, top), 0, -1):
        for p in partitions(n-j, j):
            yield (j,) + p


def elevate(values, degree):
    # Multiply by sum x_i. Divide the output by degree.
    def coefficient(p):
        ans = 0
        for j, x in enumerate(p):
            q = p[:j] + ((x-1,) if x > 1 else ()) + p[j+1:]
            ans += x * values.get(tuple(sorted(q, reverse=True)), 0)
        return ans
    return {p: coefficient(p) for p in partitions(degree)}


def higher(values, degree):
    return {p: F(x, degree) for p, x in elevate(values, degree).items()}


def integer_elevation(values, start, target):
    den = lcm(*(v.denominator for v in values.values()))
    tab = {p: int(v*den) for p, v in values.items()}
    for d in range(start+1, target+1):
        tab = elevate(tab, d)
        den *= d
    return tab, den


def phase(a, b):
    # sigma_a sigma_b = i^phase sigma_(a XOR b), sigma_0=I.
    if not a or not b or a == b:
        return 0
    return 1 if (b-a) % 3 == 1 else -1


def trace_powers(a, b, limit):
    # Terms of H. Omit unused zero rows of the integer input matrices.
    terms = [(i+1, 0, 0) for i in range(a)] + [(0, i+1, 1) for i in range(a)]
    terms.extend((i+1, j+1, 2) for i in range(b) for j in range(b))
    # Each exponent uses five bits. No carry in the degrees retained.
    assert sum(limit) < 32
    powers = [1 << (5*i) for i in range(len(terms))]
    trace = [{(0, (0, 0, 0)): 1}]
    current = {(0, 0, 0, 0, (0, 0, 0)): 1}
    # A key records the two Pauli labels, phase modulo two, monomial
    # and three group degrees. Phases 2 and 3 pay a minus sign.
    for _ in range(sum(limit)):
        nxt = defaultdict(int)
        for (i, j, q, mon, deg), c in current.items():
            for mark, (u, v, w) in enumerate(terms):
                if deg[w] >= limit[w]:
                    continue
                nd = deg[:w] + (deg[w]+1,) + deg[w+1:]
                ph = q + phase(i, u) + phase(j, v)
                key = (i ^ u, j ^ v, ph % 2, mon+powers[mark], nd)
                nxt[key] += c if ph % 4 < 2 else -c
        current = {key: v for key, v in nxt.items() if v}
        # Normalized traces of powers of the real-variable Hermitian H are real.
        assert all(i or j or not q for i, j, q, m, d in current)
        trace.append({(m, d): v for (i, j, q, m, d), v in current.items()
                      if not i and not j})
    return trace


def multiply(left, right, limit):
    ans = defaultdict(int)
    for (m, d), u in left.items():
        for (n, e), v in right.items():
            x, y, z = d[0]+e[0], d[1]+e[1], d[2]+e[2]
            if x <= limit[0] and y <= limit[1] and z <= limit[2]:
                ans[(m+n, (x, y, z))] += u*v
    return {key: v for key, v in ans.items() if v}


def wick(mon, A, B):
    # A is diagonal. B is a signed weighted symmetric permutation,
    # given by the unique nonzero (column, value) in each row.
    a, b = len(A), len(B)
    deg = [(mon >> (5*i)) & 31 for i in range(2*a+b*b)]
    value = 1
    for i, d in enumerate(deg):
        if d == 0:
            continue
        if i < 2*a:
            if d % 2:
                return 0
            value *= prod(range(1, d, 2))*A[i % a]**(d//2)
            continue
        j, k = divmod(i-2*a, b)
        r, s = B[j]
        t, u = B[k]
        partner = 2*a+r*b+t
        if partner == i:
            if d % 2:
                return 0
            value *= prod(range(1, d, 2))*(s*u)**(d//2)
        else:
            if deg[partner] != d:
                return 0
            if partner > i:
                value *= fac(d)*(s*u)**d
    return value


def shared_square(A, B, k, i):
    assert sum(A) == 0
    assert sum(s for j, (r, s) in enumerate(B) if r == j) == 0
    assert all(B[r] == (j, s) for j, (r, s) in enumerate(B))
    limit = (2*(k-i), 2*(k-i), 2*i)
    n = sum(limit)
    norm = sum(s*s for s in A)**(k-i) * sum(s*s for r, s in B)**i
    den = fac(n) // (2**(n//2) * prod(fac(d//2) for d in limit))
    trace = trace_powers(len(A), len(B), limit)

    @lru_cache(None)
    def polynomial(p):
        if len(p) == 1:
            return trace[p[0]]
        return multiply(trace[p[0]], polynomial(p[1:]), limit)

    out = {}
    for p in partitions(n):
        if 1 in p:
            continue
        words = polynomial(p)
        assert all(d == limit for m, d in words)
        v = sum(c*wick(m, A, B) for (m, d), c in words.items())
        out[p] = F(v, norm*den)
    return out


def mean_square(p, c):
    # Multiplicity must be even in each half of the two sign moments.
    n = sum(p)
    if any(x % 2 for x in p):
        return F(0)
    nums = (prod(comb(x, y) for x, y in zip(p, take))
            for take in product(*(range(0, x+1, 2) for x in p))
            if sum(take) == n//2)
    return c * sum(nums) / comb(n, n//2)


def variance(k, i, A, B, c, bound):
    values = shared_square(A, B, k, i)
    for n in range(4*k-2*i+1, 4*k+1):
        values = higher(values, n)
    values = {p: v-mean_square(p, c) for p, v in values.items()}
    N = 26
    tab, den = integer_elevation(values, 4*k, N)
    worst = F(0)
    for p, v in tab.items():
        # Coefficient of S_2^2 at degree N.
        d = sum(q*(q-1) for q in p)**2 - sum(q*(q-1)*(4*q-6) for q in p)
        assert d >= 0
        if not d:
            assert v <= 0
        else:
            worst = max(worst, F(v*fac(N), d*den*fac(N-4)))
    print("Variance", k, i, A, B, "ratio", worst, "<=", bound, "squared")
    assert worst <= bound**2


def matchings(v):
    if not v:
        yield ()
    for j in range(1, len(v)):
        for tail in matchings(v[1:j]+v[j+1:]):
            yield ((v[0], v[j]),) + tail


def tail(n):
    match = list(matchings(tuple(range(n))))
    assert len(match) == prod(range(1, n, 2))
    values = {}
    for p in partitions(n):
        if 1 in p:
            continue
        vertex, edges = [], set()
        start = 0
        for j, x in enumerate(p):
            vertex += [j]*x
            for a in range(x):
                edges.add(tuple(sorted((start+a, start+(a+1) % x))))
            start += x
        counts = [0, 0]
        for m in match:
            if edges.isdisjoint(m):
                counts[any(vertex[a] != vertex[b] for a, b in m)] += 1
        # All pairs internal, or at least one pair joining distinct loops.
        values[p] = F(9*counts[0]+4*counts[1], 16*len(match))
    N = 24
    tab, den = integer_elevation(values, n, N)
    worst = max(F(v, den)-F(145*sum(q*(q-1) for q in p), 1000*N*(N-1))
                for p, v in tab.items())
    print("Tail", n//2, "offset", worst, "<= 35/1000")
    assert worst <= F(35, 1000)


def closing():
    def root(x):
        return F(isqrt(10**16*x.numerator//x.denominator)+1, 10**8)
    L = F(49, 16)
    T = F(194, 100)
    d = F(18, 100)
    r = F(1633, 1000)
    assert r**2 > F(8, 3)
    assert F(358, 1000)**2 > F(35, 1000)+F(145, 1000)*T/L
    maximum = F(0)
    for j in range(850):
        a, b = F(j, 2000), F(j+1, 2000)
        p, q = L*b/2, L*a*a/4
        h3, h4 = F(91, 100), F(184, 100)
        if a > d:
            s = d/a
            u = root(1-s*s)
            if s*s <= F(4, 5):
                h3 = min(h3, (218*u**3+300*u*u*s+735*u*s*s+910*s**3)/1000)
            if s*s <= F(1, 2):
                h4 = min(h4, (343*u**4+524*u**3*s+1266*u*u*s*s
                              +7360*u*s**3+1840*s**4)/1000)
        base = (379*T+27*L)*(1-q)/1000
        base += T*p*h3*(F(3, 2)-q)/6 + T*p*p*h4*(2-q)/24
        for k in range(5, 11):
            c = F(358, 1000) if k <= 6 else F(46, 100)
            base += c*L*r**k*p**(k-2)*(F(k, 2)-q)/fac(k)
        # Drop -q starting at k=11. Successive ratios at most rp/11.
        assert r*p < 11
        base += F(46, 100)*L*r**11*p**9/(2*fac(10))/(1-r*p/11)
        maximum = max(maximum, base)
    print("Stationarity upper bound", 1+maximum*10**6//1, "/ 1000000")
    assert maximum < F(998, 1000)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O or -OO")
    A2 = (1, -1)
    A3 = (-1, -1, 2)
    B2 = ((0, 1), (1, -1))
    B3 = ((0, -1), (1, -1), (2, 2))
    off = ((1, 1), (0, 1))
    variance(3, 2, A3, B3, F(64, 225*6), F(245, 1000))
    variance(4, 1, A2, B2, F(144, 1225), F(131, 1000))
    variance(4, 2, A2, B2, F(144, 1225), F(211, 1000))
    variance(4, 2, A3, B2, F(16, 1225), F(211, 1000))
    variance(4, 2, A2, off, F(16, 1225), F(211, 1000))
    tail(10)
    tail(12)
    closing()
    print("All checks passed")


if __name__ == "__main__":
    main()
