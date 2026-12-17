"""Gaussian quadrature of two-jump identities. Run with Python 3 and numpy."""
import numpy as np

p, b = 0.34, 0.72
A = np.array([[0.21, 0.035], [0.035, 0.085]])
D = np.array([[0.065, -0.045], [-0.045, 0.19]])
K = A + D
axes = np.array([[0.7, 0.2], [0.4, -0.6], [-0.7, -0.2], [-0.4, 0.6]])
probe = np.array([0.31, -0.23])


def gaussian(order, covariance):
    points, weights = np.polynomial.hermite.hermgauss(order)
    x, y = np.meshgrid(points, points)
    mean = np.stack([x.flatten(), y.flatten()], axis=-1)
    values = np.sqrt(2) * mean @ np.linalg.cholesky(covariance).T
    return values, np.outer(weights, weights).flatten() / np.pi


def check(order):
    x, pi = gaussian(order, A)
    z, pj = gaussian(order, D)
    h = x[:, None, :] + z[None, :, :]
    un = np.exp(h @ axes.T)
    rho = un / un.sum(axis=-1, keepdims=True)
    m = rho @ axes
    hessian = np.einsum("ijq,qa,qb->ijab", rho, axes, axes)
    hessian -= m[..., :, None] * m[..., None, :]
    wj = un.sum(axis=-1) ** b * pj[None, :]
    wi = pi * wj.sum(axis=1) ** (p / b)
    wi /= wi.sum()
    wj /= wj.sum(axis=1, keepdims=True)

    def child(f):
        return np.einsum("ij,ij...->i...", wj, f)

    def root(f):
        return np.einsum("i,i...->...", wi, f)

    def cov(f, g):
        joint = np.einsum("ij,ija,ijb->iab", wj, f, g)
        return joint - child(f)[:, :, None] * child(g)[:, None, :]

    def test(h):
        return np.exp(h @ probe)[..., None]

    hbar, mbar = child(h), child(m)
    shifted = hbar - b * mbar @ D
    dm = child(hessian) + b * cov(m, m)
    cancellation = b * (cov(h, m) - D @ dm)
    initial = root((x - (probe + p * mbar) @ A) * test(x))
    step = child((h - x[:, None, :] - (probe + b * m) @ D) * test(h))
    both = root(child((h - (probe + b * m) @ K
                       + (b - p) * mbar[:, None, :] @ A) * test(h)))

    def rms(array):
        return np.sqrt(root((array.reshape(len(wi), -1) ** 2).sum(axis=1)))

    return (rms(shifted - x), rms(cancellation), np.linalg.norm(initial),
            rms(step), np.linalg.norm(both))


if __name__ == "__main__":
    print("commutator norm", np.linalg.norm(A @ D - D @ A))
    print("order | prediction  cancellation  initial  step  both")
    for n in (6, 10, 14, 18, 22):
        errors = check(n)
        print(n, *(f"{error:.3e}" for error in errors))
    assert max(errors) < 1e-9

