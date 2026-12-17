# A014, Theorem 5.1. Check the two polynomial bounds for the Berry response.
"""Exact checks for the two numerical polynomial bounds in A014, Theorem 5.1."""
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")
from fractions import Fraction as F
c=F(7,16)
a=F(349,1000)
e=6*c*c+15*(c-a)
m=F(3,5)
assert e-15*a*m*m>0
assert 3*e-5*15*a*m*m/2 >0
assert m**3*(e-15*a*m*m/2)<F(333,1000)
assert e+15*a*(1-1/(1-m*m))<0
for z,y in [(F(4,5),F(3,5)),(F(45,53),F(28,53))]:
    assert z*z+y*y==1
    slope=2*z/y/(1+y)**2
    A=F(2,3)*(e+15*a*(1-2/(1+y)+z*slope)); B=10*a*slope
    assert A>0 and B>0
    if z==F(4,5):
        v=A/4*(3*A/4/B)**3
        assert v<F(406,1000)
        print('first bound',v)
    else:
        assert A/(2*B)<m
        t=F(417,500)
        v=t**3*(A-B*t)-1/t
        u=3*t*t*A-4*t**3*B+1/t**2
        assert v < -F(824,1000) and abs(u)<F(1,1000)
        print('second bound and derivative',v,u)
assert F(406,1000)*F(201,100)<F(820,1000)
assert F(333,1000)*(2+F(1001,1000))<1
