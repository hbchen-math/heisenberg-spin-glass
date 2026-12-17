"""Exact rational check for the arc inequality in T061, Lemma 1.1."""
from fractions import Fraction as F
from math import isqrt, factorial
def lower(z, odd):
    return sum((-1)**k * z**(2*k+odd) / factorial(2*k+odd) for k in range(6))
def check(n=256, scale=10**10):
    upper=F(1)
    for i in range(1,n):
        x=F(i,n)
        z=F(11,7)*x
        assert z < F(157,100)
        c,s=lower(z,0),lower(z,1)
        assert 0<c and 0<s
        y=isqrt(scale**2*(n*n-i*i))//n
        upper+=((1-F(y,scale)*c)/s)**2
    D=F(4,27)+F(4,45)+F(1,63)
    assert upper/n<F(382,1000)
    assert F(2152,10000)+2*D+F(8,3)*F(382,1000)<F(7,4)
    print('Arc square upper bound, scaled by 10^8 and rounded up:',-(-upper*10**8//n))
    print('Pair square upper bound:', D)
if __name__=='__main__': check()
