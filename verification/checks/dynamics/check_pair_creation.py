"""Independent small-matrix checks of the normal-ordering identity."""
import numpy as np
from functools import reduce
rng = np.random.default_rng(311)
for n in (2, 3, 4):
    J = np.triu(rng.normal(size=(n,n)), 1)/np.sqrt(n)
    J += J.T.copy()
    d = 4**n
    zero = np.zeros((d,d))
    def atsite(r, s, i):
        op = np.zeros((4,4))
        op[r,s] = 1.0
        return reduce(np.kron, [op if j == i else np.eye(4) for j in range(n)])
    t = [[atsite(0,a+1,i) for a in range(3)] for i in range(n)]
    N = sum(m.T @ m for row in t for m in row)
    L = sum(J[i,j]*t[i][a].T @ t[j][a].T
            for i in range(n) for j in range(i+1,n) for a in range(3))
    D = [[sum(J[i,j]*t[j][a] for j in range(n)) for a in range(3)]
         for i in range(n)]
    rhs = zero.copy()
    for a in range(3):
        for b in range(3):
            C = [t[i][a] @ t[i][b].T - t[i][b].T @ t[i][a] for i in range(n)]
            for i in range(n):
                rhs += D[i][b].T @ C[i] @ D[i][a]
                for j in range(i+1,n):
                    rhs += J[i,j]**2 * (C[i] @ C[j])
    error = np.max(np.abs(L.T @ L - L @ L.T - rhs))
    gap = np.linalg.eigvalsh(1.5*np.sum(J**2)*np.eye(d)
                             + np.linalg.norm(J,2)**2*N-rhs)[0]
    assert error < 1e-10 and gap > -1e-10
    print(f"{n} sites, commutator residual {error:.3g}, min slack {gap:.3g}")

