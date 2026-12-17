"""Finite tests for the scalar-sector split and the Jacobi cofactor.

No data are read. The last reported barycentric error is a finite-size
quantity and is not asserted to vanish at this size.
"""
from itertools import combinations
import numpy as np

rng = np.random.default_rng(74391)


def exchange_sum(n, bonds):
    basis = np.arange(1 << n)
    matrix = np.zeros((1 << n, 1 << n))
    for (i, j), w in zip(combinations(range(n), 2), bonds):
        unequal = ((basis >> i) ^ (basis >> j)) & 1
        swapped = basis ^ ((unequal << i) | (unequal << j))
        matrix[swapped, basis] += 2 * w
        matrix[basis, basis] -= w
    return matrix / n ** 1.5


def test(n, k):
    m = n * (n - 1) // 2
    g = rng.standard_normal(m)
    z = g.sum() / np.sqrt(m)
    x = exchange_sum(n, g)
    x0 = exchange_sum(n, g - z / np.sqrt(m))
    difference = np.linalg.eigvalsh(x - x0)
    j = np.arange(n % 2, n + 1, 2) / 2
    c = (2 * j * (j + 1) - 1.5 * n) / (n ** 1.5 * np.sqrt(m))
    residual = np.abs(difference[:, None] - z * c)
    assert residual.min(1).max() < 1e-12
    assert residual.min(0).max() < 1e-12
    assert np.abs(x @ x0 - x0 @ x).max() < 1e-12
    nodes = np.linalg.eigvalsh(x)
    nodes = np.concatenate((nodes, -nodes))
    vector = np.ones_like(nodes) / np.sqrt(len(nodes))
    previous = np.zeros_like(vector)
    b = [0.0]
    for i in range(k - 1):
        nxt = nodes * vector - b[-1] * previous
        b.append(np.linalg.norm(nxt))
        previous, vector = vector, nxt / b[-1]
    jac = np.diag(b[1:], 1) + np.diag(b[1:], -1)
    eigen, u = np.linalg.eigh(jac)
    dist = np.abs(eigen[:, None] - eigen)
    np.fill_diagonal(dist, 1)
    bary = dist.prod(1) ** (-2)
    w, last = u[0] ** 2, u[-1] ** 2
    corner_error = np.max(np.abs(np.log(bary) + 2 * np.log(b[1:]).sum()
                                 - np.log(w) - np.log(last)))
    assert corner_error < 1e-9
    deviation = abs(np.log((bary / bary.sum()) / w)).max() / n
    print(f"n={n}, k={k}, largest log cofactor error {corner_error:.3g}, "
          f"normalized log barycentric error {deviation:.4f}")


if __name__ == "__main__":
    for n in (5, 6, 7, 8):
        test(n, n)

