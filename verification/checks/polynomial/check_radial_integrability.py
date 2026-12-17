"""Independent small-order checks for radial integrability in Chapter 14.

Run python check_radial_integrability.py with NumPy and SciPy. The finite spin matrices
below are only a cross-check of the combinatorics. They are not used to define
the scalar moment test in Chapter 14.
"""
import itertools as it
import math
from collections import defaultdict
from functools import lru_cache

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_hermitenorm

SIGMA = (
    np.array([[0, 1], [1, 0]], dtype=complex),
    np.array([[0, -1j], [1j, 0]], dtype=complex),
    np.array([[1, 0], [0, -1]], dtype=complex),
)


def pairs(labels):
    if not labels:
        yield ()
        return
    i = labels[0]
    for k in range(1, len(labels)):
        for remainder in pairs(labels[1:k] + labels[k + 1:]):
            yield ((i, labels[k]),) + remainder


def marked_partitions(k, parts=()):
    if len(parts) == 2 * k:
        yield parts
        return
    for a in range(max(parts, default=-1) + 2):
        if len(parts) % 2 and a == parts[-1]:
            continue
        yield from marked_partitions(k, parts + (a,))


@lru_cache(None)
def trace_word(word):
    x = np.eye(2)
    for a in word:
        x = x @ SIGMA[a]
    return x.trace() / 2


def table(k, t):
    totals = defaultdict(complex)
    for pairing in pairs(tuple(range(2 * k))):
        for ends in marked_partitions(k):
            vertex = {}
            for edge, (i, h) in enumerate(pairing):
                vertex[i] = vertex[h] = ends[2*edge:2*edge + 2]
            for labels in it.product(range(len(t)), repeat=2*k):
                incidence = defaultdict(list)
                for i, label in enumerate(labels):
                    for v in vertex[i]:
                        incidence[(label, v)].append(i)
                if any(len(ids) == 1 for ids in incidence.values()):
                    continue
                weight = math.prod(t[i] for i in labels)
                for axes in it.product(range(3), repeat=2*k):
                    totals[len(set(ends))] += weight * math.prod(
                        trace_word(tuple(axes[i] for i in ids))
                        for ids in incidence.values())
    return totals


def wick_coefficient(k, t, n):
    x = sum(math.perm(n, v) * a for v, a in table(k, t).items())
    return (-1)**k * x / ((32*n**3)**k * math.factorial(2*k))


def dense_coefficients(t, n, kmax):
    bonds = []
    for i, h in it.combinations(range(n), 2):
        x = 0.
        for sigma in SIGMA:
            u = np.array([1.])
            for j in range(n):
                u = np.kron(u, sigma if j in (i, h) else np.eye(2))
            x = x + u
        bonds.append(x / (4*n**1.5))
    nodes, weights = roots_hermitenorm(kmax+1)
    weights = weights / math.sqrt(2*math.pi)
    result = np.zeros(kmax+1)
    for ids in it.product(range(len(nodes)), repeat=len(bonds)):
        h = sum(nodes[i]*b for i, b in zip(ids, bonds))
        vals = np.linalg.eigvalsh(h)
        total = np.array([0.])
        for x in t:
            total = np.add.outer(total, x*vals).ravel()
        w = math.prod(weights[i] for i in ids)
        for k in range(kmax+1):
            result[k] += w * (-1)**k * np.mean(total**(2*k))/math.factorial(2*k)
    return result


def integral(func, low, high):
    return quad(lambda s: func(s).real, low, high, epsabs=1e-12)[0] + 1j*quad(
        lambda s: func(s).imag, low, high, epsabs=1e-12)[0]


def triangle(x):
    return x if abs(x) <= 1 else np.sign(x)*(2-abs(x))


def over_period(func):
    return sum(integral(func, a, b) for a, b in ((-2,-1),(-1,1),(1,2))) / 4


def check_quadrature(beta, t):
    # k=1, v=2 and j=1, without the common factor -3t^2/64.
    def w(z):
        return np.expm1(z/(4*(1-z)))

    def direct(x):
        z = np.exp(-(1+beta)+beta*triangle(x))
        return np.exp(-1j*t*x)*integral(lambda u: (1-u)*w(z*np.exp(-u)), 0, np.inf)

    def scalar(z):
        a = t/beta
        def inv_laplace(s):
            return ((np.cos(s*a)-1)/a**2 + np.sin(s*a)/a)/beta
        return integral(lambda s: inv_laplace(s)*w(z*np.exp(-s)), 0, np.inf)

    answer = (np.exp(-1j*t)*scalar(np.exp(-1))
              - np.exp(1j*t)*scalar(np.exp(-1-2*beta)))/2
    return abs(over_period(direct)-answer)


if __name__ == "__main__":
    t = (np.pi/2, -np.pi)
    dense = dense_coefficients(t, 3, 2)
    for k in range(3):
        wick = wick_coefficient(k, t, 3)
        print(f"k={k}, Wick {wick.real:.13g}, direct {dense[k]:.13g}, absolute error {abs(wick-dense[k]):.3g}")
        assert abs(wick-dense[k]) < 1e-12
    errors = []
    for ell in range(-5, 6):
        angle = ell*np.pi/2
        s = 1.7
        direct = over_period(lambda x: np.exp(s*triangle(x)-1j*angle*x))
        formula = s*(np.exp(s-1j*angle)-np.exp(-s+1j*angle))/(2*(s*s+angle*angle))
        errors.append(abs(direct-formula))
    print(f"Fourier coefficient, largest absolute error {max(errors):.3g}")
    assert max(errors) < 1e-12
    discrepancy = check_quadrature(1.3, np.pi/2)
    print(f"Partial fraction quadrature, absolute error {discrepancy:.3g}")
    assert discrepancy < 1e-10
