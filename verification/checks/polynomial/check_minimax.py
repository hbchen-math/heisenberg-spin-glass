"""Exact checks of the polynomial moment table in Chapter 10.
Uses only Python 3's standard library. Site counts do not enter the evaluator W.
"""
from collections import defaultdict
from fractions import Fraction as R
from itertools import product
from math import factorial
from functools import lru_cache


def b(j):
    return R(factorial(2*j), 4**j*factorial(j))


def pairings(indices):
    if not indices:
        yield ()
    for i in range(1, len(indices)):
        for rest in pairings(indices[1:i]+indices[i+1:]):
            yield ((indices[0], indices[i]),) + rest


def vertices(k, word=()):
    if len(word) == 2*k:
        yield word
        return
    for a in range(max(word, default=-1)+2):
        if len(word) % 2 == 0 or a != word[-1]:
            yield from vertices(k, word+(a,))


def trace_product(labels, endpoints, axes):
    # Pauli labels 1,2,3 for X,Y,Z. Count phase mod four.
    phase = 0
    state = defaultdict(int)
    for i, j in enumerate(labels):
        a = axes[i]
        for x in endpoints[i]:
            key = j, x
            h = state[key]
            if h and h != a:
                phase += 1 if (a-h) % 3 == 1 else -1
            state[key] = h ^ a
    if any(state.values()):
        return 0
    assert phase % 2 == 0
    return 1 if phase % 4 == 0 else -1


@lru_cache(None)
def wick(words):
    labels = [j for j, d in enumerate(words) for _ in range(d)]
    k = len(labels)//2
    if len(labels) % 2:
        return {}
    result = defaultdict(int)
    for pairing in pairings(tuple(range(2*k))):
        for vertices_used in vertices(k):
            endpoints = [None]*(2*k)
            for i, (p, q) in enumerate(pairing):
                endpoints[p] = endpoints[q] = vertices_used[2*i:2*i+2]
            v = len(set(vertices_used))
            for axes in product((1, 2, 3), repeat=2*k):
                result[v] += trace_product(labels, endpoints, axes)
    return {v: R(x, 32**k) for v, x in result.items() if x}


def W(d, *words):
    if d % 2:
        return R(0)
    return sum((c*b(v+d//2) for v, c in wick(words).items()), R(0))


def run():
    # Independent Gaussian radial computations. Conditional on count n,
    # m_2 = 3/16 times chi-square with n(n-1)/2 degrees of freedom.
    for d in range(0, 12, 2):
        h = d//2
        assert W(d) == b(h)
        assert W(d, 2) == R(3, 32)*b(h+2)
        assert W(d, 2, 2) == R(9, 1024)*(b(h+4)+4*b(h+3)+6*b(h+2))
        assert W(d, 1, 1) == W(d, 3) == W(d+1, 2) == 0
    # One edge. Its eigenvalues are 1/4 (3-fold) and -3/4 (simple).
    assert 2*wick((4,))[2] == 3*R(3+81, 4*4**4)
    for words in [(), (2,), (2, 2), (4,), (3, 1)]:
        print("words", words, "conditional coefficients", wick(words),
              "W =", W(0, *words))

    # Zero-temperature-parameter identity for q=T^l, F=1, H=0 in (5.1).
    for l in range(5):
        A, B = W(4*l+4), W(4*l+2)
        K2 = R(9, 64)*(W(8*l+10)+4*W(8*l+8)+2*W(8*l+6))
        assert B/A == R(2, 4*l+3)
        print("l", l, "B/A", B/A, "K^2", K2)
    # Cost derivative identity and examples for the rational entropy family.
    from math import log
    for j in [1, 2, 3]:
        for k in [1, 3, 10, 24]:
            a = (1+R(1, k))**(j*k)
            for z in [0, 0.1, 1, float(a)/2, float(a), float(a)*1.7]:
                cost = 1-z+z*(j-sum((1-z/float(a))**i/i for i in range(1, 2*k+2)))
                phi = 1 if z == 0 else z*log(z)-z+1
                assert cost >= phi-1e-11
                if z <= float(a):
                    assert cost-phi <= z*j/(2*k)+float(a)/(2*k+2)+1e-11
    print("All exact trace checks and 72 floating-point entropy checks passed.")


if __name__ == "__main__":
    run()
