"""Checks repeated-site and distinct-site contributions in Chapter 13."""
import itertools
import numpy as np
from fractions import Fraction as R

I = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
A = sum(np.kron(S, S) for S in (X, Y, Z))/4
read = [((I+s*M)/6, 3*s*np.eye(3)[i])
        for i, M in enumerate([X, Y, Z]) for s in [-1, 1]]
out = [(np.kron(E, H), np.stack([x, y]))
       for (E, x), (H, y) in itertools.product(read, repeat=2)]
W = np.array([[np.linalg.norm(a.T@b)**2 for _, b in out] for _, a in out])
for h in [-3, -0.6, 0, 0.125, 0.5, 1, 2.25, 4]:
    F = np.eye(4)+h*A
    P = np.array([np.trace((F@F)@E).real/4 for E, _ in out])
    U = 1+3*h*h/16
    c = h/2-h*h/8
    assert abs(P.sum()-U)<1e-12
    exact = 162*U**2+18*c**2
    err = abs(P@W@P-exact)
    print("h, observed, expected, absolute difference", h, P@W@P, exact, err)
    assert err<1e-9
# At beta=0 and density 1, q=(1+T)^2. The unperturbed observable
# for the squared Frobenius norm is 81 E[(1+T)^2 T^3]/E[(1+T)^4 T^2].
b = [R(1)]
for i in range(1, 7):
    b.append(b[-1]*R(2*i-1, 2))
value = 81*(b[3]+2*b[4]+b[5])/(b[2]+4*b[3]+6*b[4]+4*b[5]+b[6])
print("Exact q=(1+T)^2 value at beta zero", value)

