"""Independent finite checks of the Bell normalization and color regression.

Run with Python 3 and NumPy. No file accesses or random inputs.
"""
from itertools import product, combinations, permutations
import math
import numpy as np

SWAP = np.eye(4)[[0, 2, 1, 3]]
BOND = 2 * SWAP - np.eye(4)
EDGES = [(0, 1), (1, 2), (1, 2), (0, 1)]
N = len(EDGES)
D = 2
L = 1


def gate(g, sign):
    alpha = g * sign / (2 * L * math.sqrt(D))
    w, u = np.linalg.eigh(BOND)
    return (u * np.exp(w * alpha)) @ u.T


def place(m, edge):
    return np.kron(m, np.eye(2)) if edge == (0, 1) else np.kron(np.eye(2), m)


def build_bell():
    # Legs 0,1 at each vertex are outputs. Legs 2,3 are inputs.
    wires = []
    for spin in range(3):
        uses = [(v, edge.index(spin)) for v, edge in enumerate(EDGES) if spin in edge]
        for (v, i), (w, j) in zip(uses, uses[1:] + uses[:1]):
            wires.append((4 * v + i, 4 * w + 2 + j))
    assert sorted(sum(([i, j] for i, j in wires), [])) == list(range(4 * N))
    state = np.zeros([2] * (4 * N))
    for word in product((0, 1), repeat=len(wires)):
        index = [0] * (4 * N)
        for bit, (i, j) in zip(word, wires):
            index[i] = index[j] = bit
        state[tuple(index)] = 2 ** (-len(wires) / 2)
    return state.reshape([16] * N), wires


def joint(psi, matrices):
    p = {(): psi}
    for i, m in enumerate(matrices):
        v = m.ravel() / np.linalg.norm(m)
        q = {}
        for labels, x in p.items():
            a = np.moveaxis(x, i, 0)
            yes = np.moveaxis((np.outer(v, v) @ a.reshape(16, -1)).reshape(a.shape), 0, i)
            q[labels + (1,)] = yes
            q[labels + (0,)] = x - yes
        p = q
    return {ys: np.sum(x * x) for ys, x in p.items()}


def test_bell():
    psi, wires = build_bell()
    err = 0.0
    for g, signs in product((0.0, 0.7, 2.5), product((-1, 1), repeat=2)):
        matrices = [gate(g, x) for x in (*signs, *signs[::-1])]
        p = joint(psi, matrices)
        err = max(err, abs(sum(p.values()) - 1), max(-v for v in p.values()))
        T = np.eye(8)
        for edge, m in zip(EDGES, matrices):
            T = T @ place(m, edge)
        log_amplitude = math.log(np.trace(T)) - N * math.log(2)
        log_q = 2 * log_amplitude - sum(math.log(np.sum(m * m)) for m in matrices)
        err = max(err, abs(log_q - math.log(p[(1,) * N])))
        if g == 0:
            err = max(err, abs(log_q - 3 * math.log(4) + N * math.log(16)))
        for i, j in combinations(range(N), 2):
            multiplicity = sum({a // 4, b // 4} == {i, j} for a, b in wires)
            if multiplicity <= 1:
                p11 = sum(v for ys, v in p.items() if ys[i] and ys[j])
                err = max(err, abs(p11 - 1 / 256))
        z = 0.31
        soft = sum(v * z ** (N - sum(ys)) for ys, v in p.items())
        by_erasure = 0.0
        for mask in product((0, 1), repeat=N):
            p_required = sum(v for ys, v in p.items() if all(x or y for x, y in zip(mask, ys)))
            by_erasure += z ** sum(mask) * (1 - z) ** (N - sum(mask)) * p_required
        err = max(err, abs(soft - by_erasure))
    assert err < 1e-11
    print(f"Bell wire, forest and erasure checks. Maximum absolute error {err:.3g}")


def test_regression():
    n = 5
    a = np.array([[0,1,2,-1,-2], [1,0,-3,1,1], [2,-3,0,0,1],
                  [-1,1,0,0,0], [-2,1,1,0,0]], dtype=int)
    assert not np.any(a.sum(1))
    for p in permutations(range(n)):
        b = a[np.ix_(p,p)]
        x = int(np.sum(a*b) // 2)
        diff = 0
        for i, j in combinations(range(n),2):
            q = list(p)
            q[i], q[j] = q[j], q[i]
            diff += x - int(np.sum(a*a[np.ix_(q,q)]) // 2)
        assert n * diff == 4 * math.comb(n,2) * x
    print("Permutation regression 4/n. All 120 permutations passed by integer arithmetic.")


if __name__ == "__main__":
    test_bell()
    test_regression()
