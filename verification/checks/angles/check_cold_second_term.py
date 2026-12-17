"""Diagnostic for the trial B_0 in T047.
Run OPENBLAS_NUM_THREADS=1 python check_cold_second_term.py.
Finite occupation and quadrature are numerical checks only.
"""
from functools import lru_cache
import numpy as np
from scipy.special import logsumexp, roots_hermitenorm


@lru_cache(None)
def oscillator_parts(cutoff):
    # Circular bosons make the Pauli x/y coupling real in this basis.
    n = cutoff + 1
    a = np.diag(np.sqrt(np.arange(1, n)), k=1)
    u, v = np.kron(a, np.eye(n)), np.kron(np.eye(n), a)
    numbers = np.diag(u.T @ u + v.T @ v)
    coupling = np.sqrt(2) * (u + v.T)
    zeros = np.zeros_like(coupling)
    offdiagonal = np.block([[zeros, coupling], [coupling.T, zeros]])
    return np.tile(numbers, 2), np.repeat([1., -1.], n * n), offdiagonal


def phi_minus_y(r, y, s=1., cutoff=5):
    numbers, spin, coupling = oscillator_parts(cutoff)
    matrix = np.sqrt(-s * np.expm1(-2 * r)) * coupling
    matrix += np.diag(-2 * r * numbers + y * (spin - 1.))
    values = np.linalg.eigvalsh(matrix)
    oscillator_norm = 2 * (np.log(-np.expm1(-2 * r * (cutoff + 1)))
                           - np.log(-np.expm1(-2 * r)))
    return logsumexp(values) - oscillator_norm


def rate_trial(g, t, cutoff, quadrature):
    z, weights = roots_hermitenorm(quadrature)
    weights /= np.sqrt(2 * np.pi)
    s, p, r = g**2, t / g, t * g
    lam = 1 - .5 / t**2
    y = r * lam + g * np.sqrt(lam) * z
    logweight = [p * phi_minus_y(r, h, s, cutoff) if h >= 0
                 else -np.inf for h in y]
    logmean = logsumexp(logweight, b=weights)
    thermal_cost = (1 - np.exp(-4*r)) / 4 + r*np.exp(-2*r)
    return t**2 * (logmean - t**2 / 4 * (1-lam)**2 - thermal_cost - 1/4)


def main():
    print("Diagnostic only. 7/32 =", 7 / 32)
    print("t, trial t^2 coefficient for (cutoff,quadrature)=(4,36),(6,56), g=1")
    for t in [8, 12, 16, 24, 32, 48, 64]:
        print(t, *(f"{rate_trial(1., t, n, q):.8f}"
                   for n, q in [(4, 36), (6, 56)]))
    print("Off-shell r^3 times the second and higher terms, s=1")
    print("y/r, r=12,24,48,96, predicted limit")
    for ratio in [.5, 1., 2.]:
        print(ratio, *(f"{r**3 * (phi_minus_y(r, ratio*r)-1/(r*(1+ratio))):.8f}"
                       for r in [12, 24, 48, 96]),
              f"{(ratio-1)/(4*(1+ratio)**3):.8f}")


if __name__ == "__main__":
    main()
