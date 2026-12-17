"""Elementary Gaussian bound on the scalar endpoint, Python 3.10+."""
from fractions import Fraction as F
from math import factorial as fac

if not __debug__:
    raise RuntimeError("Assertions required.")


def exp_up(x):
    assert 0<=x<=13
    return sum(x**k/fac(k) for k in range(37))+x**37/fac(37)/(1-x/38)


def cosh_up(x):
    assert 0<=x<=36
    return sum(x**k/fac(2*k) for k in range(17))+x**17/fac(34)/(1-x/(35*36))


def bound(v):
    assert F('.797')**2<F(7,11)
    n=250
    value=0
    for i in range(5*n):
        a=F(i,n)
        b=F(i+1,n)
        term=F('.797')*a*a/(n*exp_up(b*b/2)*cosh_up(v*b*b))
        value+=(term*10**12)//1
    return (1-F(value,10**12)/((1+v)*exp_up(v/2)))/3


if __name__=='__main__':
    for L,values in [(F(500,121),['.31','.305']),(F(31,16)**2,['.305','.30'])]:
        d=F(1,3)
        for target in map(F,values):
            x=bound(L*d)
            print('lambda upper',L,'d from',d,'upper in 1e-6',1+int(10**6*x),flush=True)
            assert x<target
            d=target
    print("All scalar endpoint bounds passed.")
