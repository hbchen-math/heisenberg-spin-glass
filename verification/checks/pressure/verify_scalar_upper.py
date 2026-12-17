#!/usr/bin/env python3
"""Rational exclusion of a scalar crossing on [139/80, 7/4]. Uses only the standard library."""
from fractions import Fraction as F
from math import isqrt
from verify_scalar_crossing import TLOW, THIGH, CAP, root, check, check_pi

N = 48
MODES = range(1, N+1)
q = sum(F(1, n*n) for n in MODES)
S1LO, S1HI = F(1, 24)-q/TLOW, F(1, 24)-q/THIGH
S2HI = F(1, 3)/(TLOW**2*(N+F(1, 2))**3)
U = sum(1/(TLOW*n*n+40) for n in MODES)+S1HI


def lower_root(t, g, x, V, z):
    return root(t+t*V/(t+z), x, g)[0]


def upper_root(t, g, x, V, z):
    return root(t+t*V/(t+z), x, g)[1]


def positive_sqrt_down(q):
    """Lower bound on sqrt(positive part of q)."""
    return F(isqrt(int(max(F(0), q)*10**24)), 10**12)


def enclose(a, b, x, X):
    # g in [a,b], first moment in [x,X].
    D = max(0, (1-1/a)**2/(2*U)-5*(X-8)/a**2)
    V = b*b*(28+5*X/6)-4*a*a*D/X-2*a*x
    check(V > 0)

    def excess(j):
        z = F(j, 1000)
        w = [upper_root(TLOW*n*n, a, X, V, z) for n in MODES]
        return 2*(sum(w)+X*S1HI)-1+1/a

    # Any z that passes the mass test is valid.
    if excess(0) > 0:
        return 0, None
    lo, hi = 0, 300001
    while lo+1 < hi:
        j = (lo+hi)//2
        if excess(j) <= 0:
            lo = j
        else:
            hi = j
    z = F(lo, 1000)
    high = [upper_root(TLOW*n*n, a, X, V, z) for n in MODES]
    low = [lower_root(THIGH*n*n, b, x, V, z) for n in MODES]
    check(2*(sum(high)+X*S1HI) <= 1-1/a and high[0] <= CAP)
    sum_low = sum(low) + x*(S1LO-(V+2*b*x)*S2HI)
    sq_high = sum(w*w for w in high)+X*X*S2HI
    M = 8+16*b*b*(sq_high+CAP*(1-1/b-2*sum_low))
    if M < x:
        return 1, x-M

    # At the upper corner in x and g, bound the second spectral moment.
    lower_X = [lower_root(THIGH*n*n, b, X, V, z) for n in MODES]
    Y = X+2*sum(X-TLOW*n*n*w for n, w in zip(MODES, lower_X))
    Y += 2*X*(V+2*b*X)*S1HI
    # Bound the first Fourier coefficient below, then the sum of cubes.
    sq_rest = sum(root(TLOW*n*n, X, a)[1]**2 for n in range(2, N+1))+X*X*S2HI
    S = (x-8)/(16*b*b)
    d = positive_sqrt_down(S-sq_rest)
    L = F(1, 40)
    third = max(0, 2*L*S-L*L*(1-1/b)/2+d*max(0, d-L)**2)
    Ylow = 8*a*a+8*a+16*a**4*third
    if Y < Ylow:
        return 2, Ylow-Y
    return 0, None


def verify():
    check_pi()
    boxes = [(F(139, 80), F(7, 4), F(8), F('9.37'), 0)]
    tests = [[], []]
    depth = 0
    while boxes:
        a, b, x, X, j = boxes.pop()
        code, margin = enclose(a, b, x, X)
        if code:
            tests[code-1].append(margin)
            depth = max(depth, j)
            continue
        check(j < 30)
        if 12*(b-a) > X-x:
            h = (a+b)/2
            boxes.extend([(a, h, x, X, j+1), (h, b, x, X, j+1)])
        else:
            h = (x+X)/2
            boxes.extend([(a, b, x, h, j+1), (a, b, h, X, j+1)])
    print("Terminal box counts", [len(v) for v in tests], "maximal depth", depth)
    print("Least margins rounded down in units of 10^-9", [min(v)*10**9//1 for v in tests])
    print("Verified exclusion for 139/80 <= g <= 7/4.")


if __name__ == '__main__':
    verify()
