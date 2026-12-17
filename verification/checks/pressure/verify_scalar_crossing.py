#!/usr/bin/env python3
"""Exact tests for the scalar crossing lower bound. Python 3.9+, standard library."""
from fractions import Fraction as F
from math import isqrt


def check(condition):
    if not condition:
        raise ArithmeticError("certificate failed")


def atan_bounds(n):
    lo = sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(16))
    return lo, lo + F(1, 33*n**33)


def check_pi():
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    p, q = 16*a-4*d, 16*b-4*c
    check(0 < p < q and TLOW < 4*p*p < 4*q*q < THIGH)
    check(F(1, 2)/p < CAP)


def root(t, x, g):
    """Enclose u in [0,1/g] satisfying t*u=x*(1-g*u)^2."""
    D = 10**12
    z = isqrt(int(D*D*t*(t+4*g*x)))
    low = F(int(2*x*D/(t+2*g*x+F(z+1, D))), D)
    high = F(1+int(2*x*D/(t+2*g*x+F(z, D))), D)
    check(0 <= low <= high and g*high <= 1)
    check(t*low <= x*(1-g*low)**2 and t*high >= x*(1-g*high)**2)
    return low, high


def bounds(g, x, k):
    """Lower and upper bounds on sum u, lower bounds on sum u^2 and Y, upper bound on u1."""
    z = range(1, N+1)
    low = [root(THIGH*n*n+k, x, g)[0] for n in z]
    high = [root(TLOW*n*n+k, x, g)[1] for n in z]
    # The exact sum of t_n^{-1} over n >= 1 equals 1/24.
    q = sum(F(1, n*n) for n in z)
    s1lo, s1hi = F(1, 24)-q/TLOW, F(1, 24)-q/THIGH
    s2hi = F(1, 3)/(TLOW**2*(N+F(1, 2))**3)
    A = k+2*g*x
    tail = x*(s1lo-A*s2hi)
    multiplier = A-g*g*x*x/(TLOW*(N+1)**2)
    check(tail >= 0 and multiplier >= 0)
    Y = x + 2*sum((A-g*g*x*v)*u for u, v in zip(low, high)) + 2*multiplier*tail
    return sum(low)+tail, sum(high)+x*s1hi, sum(u*u for u in low), Y, high[0]


TLOW = F('39.4784176043')
THIGH = F('39.4784176044')
CAP = F('.1592')
N = 24
DATA = [
    ('1.5', '1.59', '8.11', '41.9', '44.2'),
    ('1.59', '1.615', '8.27', '36.7', '42.2'),
    ('1.615', '1.622', '8.31', '35.4', '41.5'),
    ('1.622', '1.625', '8.33', '34.8', '41.4'),
]


def verify():
    check_pi()
    previous = F(3, 2)
    print("Floors in millionths for the two excesses, the square bound and the spectral bound")
    for row in DATA:
        a, b, z, k, K = map(F, row)
        check(previous == a < b and 8 < z and 0 < k <= K)
        previous = b
        A = 2*bounds(b, F(8), k)[0]-1+1/b
        B = 2*bounds(b, z, K)[0]-1+1/b
        _, su, ss, _, u1 = bounds(a, z, k)
        excess = 2*su-1+1/a
        check(excess >= 0)
        C = 8+16*a*a*(ss-u1*excess)-z
        D = bounds(a, z, K)[3]-8*b*b*(1+1/b+CAP*(z/8-1))
        margins = [v*10**6//1 for v in (A, B, C, D)]
        print(*row, *margins)
        check(min(margins) > 0)
    check(previous == F(13, 8))
    print("Verified exclusion for 3/2 <= g <= 13/8.")


if __name__ == '__main__':
    verify()
