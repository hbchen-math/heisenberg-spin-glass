"""One-vector pressure calculation. Requires Python 3.10+, numpy and scipy.

Example:
    OPENBLAS_NUM_THREADS=1 python heisenberg_lanczos.py --n 10 --beta 8.2 --check

The one-spectrum formula is asymptotic. It may have substantial finite-size
bias. The weighted formula uses Gaussian quadrature and is often preferable
for small sizes. No estimate here bounds the error to infinite volume.
This small implementation stores the Lanczos basis for reorthogonalization.
"""
from argparse import ArgumentParser
from math import ceil, log, log2, pi, sqrt
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import logsumexp


def spin_matrix(n, seed):
    rng = np.random.default_rng(seed)
    w = np.triu(rng.normal(size=(n, n)), 1)
    return (w + w.T) / sqrt(n)


def block_start(n, width, seed):
    rng = np.random.default_rng(seed)
    v = np.ones(1, dtype=np.complex128)
    for offset in range(0, n, width):
        d = 1 << min(width, n - offset)
        u = rng.normal(size=d) + 1j * rng.normal(size=d)
        v = np.kron(v, u / np.linalg.norm(u))
    return v


def action(w):
    n = len(w)
    # sigma_i.sigma_j = 2 Swap_ij - I. Apply one unordered bond once.
    eye = np.sum(np.triu(w, 1)) / n
    def apply(v):
        x = v.reshape((2,) * n)
        result = -eye * x
        for i in range(n):
            for j in range(i):
                result += 2 * w[i, j] / n * np.swapaxes(x, i, j)
        return result.reshape(-1)
    return apply


def lanczos(apply, v, depth):
    q = v / np.linalg.norm(v)
    basis = np.empty((depth, len(q)), dtype=q.dtype)
    diagonal, off = [], []
    for j in range(depth):
        basis[j] = q
        y = apply(q)
        d = np.vdot(q, y)
        if abs(d.imag) > 5e-11:
            raise ArithmeticError("action is not Hermitian to working accuracy")
        diagonal.append(d.real)
        if j + 1 == depth:
            break
        # Double reorthogonalization to suppress spurious duplicate nodes.
        for _ in range(2):
            a = basis[:j+1]
            y -= (a @ y.conj()).conj() @ a
        norm = np.linalg.norm(y)
        if norm < 2e-13:
            break
        off.append(norm)
        q = y / norm
    return eigh_tridiagonal(diagonal, off, lapack_driver="stev")


def quadrature(lam, weights, g, n):
    logweights = np.full_like(lam, -np.inf)
    np.log(weights, where=weights > 0, out=logweights)
    return log(2) + logsumexp(logweights + g*n*lam) / n


def barycentric(lam, g, n):
    gaps = abs(lam[:, None] - lam[None, :])
    np.fill_diagonal(gaps, 1.0)
    if gaps.min() < 5e-13:
        raise ArithmeticError("nearly repeated nodes, increase precision")
    a = -2.0 * np.log(gaps).sum(axis=1)
    return log(2) + (logsumexp(a + g*n*lam) - logsumexp(a)) / n


def run(n, beta, seed, delta, check):
    g = beta / 4
    width = max(1, ceil(log2(n)))
    w = spin_matrix(n, seed)
    apply = action(w)
    v = block_start(n, width, seed+1)
    edge_bound = 1.5 * np.linalg.norm(w, ord=2)
    k = max(1, ceil(2*n*g*edge_bound))
    lam, mat = lanczos(apply, v, k)
    weighted = quadrature(lam, mat[0]**2, g, n)
    error = (ceil(n/width)*log(pi) + 2*log(2/delta) + log(2))/n
    print(f"n={n} beta={beta:g} seed={seed} blocks={ceil(n/width)}")
    print(f"  ordinary trace probe depth={len(lam)} pressure={weighted:.10f}")
    print(f"  exact arithmetic single-sample error bound={error:.8f} at confidence {1-delta:.3f}")
    def pair(t):
        return np.r_[apply(t[:len(v)]), -apply(t[len(v):])]
    tmin = sqrt(2*g*(3*sqrt(log(2)))*log(2))/pi
    ks = max(1, ceil(n*(tmin+0.25)))
    ls, vs = lanczos(pair, np.r_[v, v]/sqrt(2), ks)
    print(f"  symmetrized probe depth={len(ls)} quadrature={quadrature(ls, vs[0]**2,g,n):.10f}"
          f" barycentric={barycentric(ls,g,n):.10f}")
    if check:
        if n > 11:
            raise ValueError("Dense verification is for n<=11")
        dense = np.stack([apply(u) for u in np.eye(len(v))], axis=1)
        np.testing.assert_allclose(dense, dense.T, atol=1e-13)
        np.testing.assert_allclose(np.trace(dense @ dense)/len(v), 1.5*np.sum(w*w)/n**2,
                                   rtol=1e-11, atol=1e-14)
        e, ev = np.linalg.eigh(dense)
        truth = logsumexp(n*g*e)/n
        symtruth = (logsumexp(n*g*np.r_[e,-e])-log(2))/n
        probe = quadrature(e, abs(ev.T@v)**2, g, n)
        print(f"  direct trace={truth:.10f} symmetrized trace={symtruth:.10f}")
        print(f"  direct vector pressure={probe:.10f} quadrature difference={abs(probe-weighted):.2e}")
        if abs(probe-weighted) > log(2)/n + 1e-8:
            raise ArithmeticError("Quadrature error outside finite arithmetic check")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=8)
    parser.add_argument("--beta", type=float, default=8.2)
    parser.add_argument("--seed", type=int, default=427)
    parser.add_argument("--delta", type=float, default=0.05)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.n < 2 or args.beta < 0 or not 0 < args.delta < 1 or args.seed < 0:
        parser.error("Require n >= 2, beta >= 0, seed >= 0 and delta in (0,1)")
    run(args.n, args.beta, args.seed, args.delta, args.check)
