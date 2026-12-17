"""Rational upper bounds in P201. Standard Python 3."""
from fractions import Fraction as Q
from math import factorial, isqrt


def atan_sum(n, j):
    return sum(Q((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(j+1))


# Machin's identity. The odd final index gives a lower bound.
pi_lo = 16*atan_sum(5, 19) - 4*atan_sum(239, 6)
pi_hi = 16*atan_sum(5, 20) - 4*atan_sum(239, 7)
assert 3 < pi_lo < pi_hi < 4


def sqrt_hi(q):
    mesh = 10**16
    k = isqrt(q.numerator*mesh**2//q.denominator)
    ans = Q(k+1, mesh)
    assert ans**2 > q
    return ans


def bound(rank, d, a):
    v = sqrt_hi(2/pi_lo)
    c = (v, Q(1), v)[rank-1]
    b = (v, sqrt_hi(pi_hi/2), 2*v)[rank-1]
    h2 = a**2*rank/(4*d)
    integral = Q(0)
    for j in range(33):
        k = rank+2*j
        integral += (-h2/2)**j * Q(2, factorial(j)*k*(k+1)*(k+2))
    assert integral > 0
    return (Q(3,20)+(a/2-Q(1,5))*d+b*sqrt_hi(d/rank)/2-a/8
            + a*c*sqrt_hi(h2)**rank*integral/8)


if __name__ == "__main__":
    for r, dd, aa, cap in [(1, "0.1231", "0.744", "0.243006"),
                           (2, "0.118", "0.909", "0.243000"),
                           (3, "0.117", "0.954", "0.243023")]:
        u = bound(r, Q(dd), Q(aa))
        assert u < Q(cap) < Q("0.24303")
        print(f"rank {r}  upper bound < {cap}  PASS")
