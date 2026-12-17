"""Diagnostic for the compensated covariance derivative in P228.

Two tilted-field coordinates of a single qubit with a fixed y field.
The terminal kernel is static and integrated as an independent Gaussian.
Only the finite difference calculation and the terminal evaluation use
Gauss-Hermite quadrature. This is a floating-point check, not a proof.
"""
import numpy as np
from scipy.special import roots_hermitenorm

U = np.array([0., .43, 1.])
A = np.array([[[.18, .07], [.07, .25]], [[.42, .04], [.04, .59]]])
B = np.array([[[-.4, .22], [.22, .1]], [[.16, .12], [.12, -.32]]])
T = np.array([[.88, -.1], [-.1, 1.1]])
H = np.array([[.24, -.12], [-.12, .55]])
FIELD = np.array([.71, -.61])
X = np.array([.12, -.11])
YFIELD = .31
assert np.linalg.norm(B[0] @ B[1] - B[1] @ B[0]) > .05


def gaussian(order):
    x, w = roots_hermitenorm(order)
    z = np.array(np.meshgrid(x, x)).reshape(2, -1).T
    return z, np.outer(w, w).ravel()/(2*np.pi)


def quadrature(order, b=0., h=0., full=False):
    z, w = gaussian(order)
    a, thermal = A + b*B, T + h*H
    root = FIELD + z @ np.linalg.cholesky(a[0]).T
    nodes = root[:, None, :] + z[None] @ np.linalg.cholesky(a[1]-a[0]).T
    residual = thermal - a[1]
    y = z @ np.linalg.cholesky(residual).T
    inv = np.linalg.inv(residual)
    iy = y @ inv
    score = .5 * (((iy @ H)*iy).sum(axis=-1) - np.trace(inv @ H))
    score2 = score**2 - (((iy @ H @ inv @ H)*iy).sum(axis=-1)) + .5*np.trace(inv @ H @ inv @ H)
    values = []
    for row in nodes:
        u = row[:, None, :] + y[None]
        r = np.sqrt((u*u).sum(axis=-1)/4 + YFIELD**2)
        weight = 2*np.exp(-(u*X).sum(axis=-1))*np.cosh(r)*w
        total = weight.sum(axis=1)
        f = np.log(total)
        if not full:
            values.append(f)
            continue
        p = weight / total[:, None]
        t = np.tanh(r)
        rawm = t[..., None]*u/(4*r[..., None]) - X
        rawc = np.eye(2)*(t/(4*r))[..., None, None]
        rawc += ((1-t*t-t/r)/(16*r*r))[..., None, None]*u[..., None]*u[..., None, :]
        m = np.einsum('ij,ijx->ix', p, rawm)
        chi = np.einsum('ij,ijxy->ixy', p, rawc + rawm[..., None]*rawm[..., None, :])
        chi -= m[..., None]*m[..., None, :]
        phi = p @ score
        gradphi = np.einsum('ij,ijx->ix', p*score, rawm) - m*phi[..., None]
        second = p @ score2 - phi**2
        values.append((f, m, chi, phi, gradphi, second))
    if not full:
        return np.log(np.exp(U[1]*np.array(values)) @ w) @ w / U[1]

    f, m, chi, phi, gradphi, tt = [np.asarray(e) for e in zip(*values)]
    psi, cross, bb = np.zeros((3,) + f.shape)
    gradpsi = np.zeros_like(m)
    for l in (1, 0):
        mass, width = U[l], U[l+1]-U[l]
        weighted = w * np.exp(mass*f)
        p = weighted / weighted.sum(axis=-1, keepdims=True)
        def avg(v):
            axes = v.ndim - p.ndim
            return np.sum(p.reshape(p.shape+(1,)*axes)*v, axis=p.ndim-1)
        def dot(a, b):
            return np.sum(a*b, axis=-1)
        v = m @ B[l]
        g = psi - .5*width*dot(m, v)
        gradg = gradpsi - width*np.einsum('...ij,...j->...i', chi, v)
        chiB = chi @ B[l]
        trace = np.einsum('...ij,...ji->...', chiB, chiB)
        q = np.einsum('...i,...ij,...j->...', v, chi, v)
        bb = avg(bb - 2*width*dot(v, gradpsi) - .5*width*trace + width**2*q)
        bb += mass * (avg(g*g) - avg(g)**2)
        cross = avg(cross - width*dot(v, gradphi)) + mass*(avg(g*phi)-avg(g)*avg(phi))
        tt = avg(tt) + mass*(avg(phi**2)-avg(phi)**2)
        gradpsi = avg(gradg) + mass*(avg(m*g[..., None])-avg(m)*avg(g)[..., None])
        gradphi = avg(gradphi) + mass*(avg(m*phi[..., None])-avg(m)*avg(phi)[..., None])
        chi = avg(chi + mass*m[..., None]*m[..., None, :]) - mass*avg(m)[..., None]*avg(m)[..., None, :]
        m, phi, psi = avg(m), avg(phi), avg(g)
        f = np.log(weighted.sum(axis=-1))/mass if mass else avg(f)
    return np.array([psi, phi, bb, cross, tt])


def verify(order):
    eps = .003
    f0 = quadrature(order)
    def derivatives(b, h):
        x1, x2, x3, x4 = [quadrature(order, eps*j*b, eps*j*h) for j in (1, 2, -1, -2)]
        return ((8*(x1-x3)-(x2-x4))/(12*eps),
                (16*(x1+x3-2*f0)-(x2+x4-2*f0))/(12*eps**2))
    b, bb = derivatives(1, 0)
    h, hh = derivatives(0, 1)
    bh = (derivatives(1, 1)[1]-derivatives(1, -1)[1])/4
    reference = np.array([b, h, bb, bh, hh])
    recurrence = quadrature(order, full=True)
    error = np.max(np.abs(reference - recurrence))
    print('Order', order, 'recurrence', recurrence, 'max error', f'{error:.3g}')
    return error


if __name__ == '__main__':
    verify(7)
    assert verify(11) < 5.e-7

