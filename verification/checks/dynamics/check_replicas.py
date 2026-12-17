"""Exact Bernstein verification. Optionally check the contour numerically."""
from fractions import Fraction as F
from math import comb
import sys


def mul(a, b):
    c = [F(0) for _ in range(len(a) + len(b) - 1)]
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            c[i+j] += ai * bj
    return c


def add(a, b):
    c = [F(0) for _ in range(max(len(a), len(b)))]
    for row in (a, b):
        for i, ai in enumerate(row):
            c[i] += ai
    return c


def bern(row, h):
    n = len(row)-1
    q = [sum(F(comb(k,j)*h**(k-j),2**k)*row[k]
             for k in range(j,n+1)) for j in range(n+1)]
    return [sum(F(comb(i,j),comb(n,j))*q[j]
                for j in range(i+1)) for i in range(n+1)]


def exact_check():
    # phi(m) = m a(m^2).  Construct -P_phi / m^5.
    a = [F(1), -F(5,8), -F(7,40), -F(9,80)]
    b = [(2*i+1)*w for i,w in enumerate(a)]
    c = [i*w for i,w in enumerate(b)]  # m phi'' / 2
    b[0] += 2
    first = mul(b,[0]+[-w for w in a[1:]])
    e = add(first, mul(c,mul(a,a)))
    assert e[:2] == [0,0]
    q = [-w for w in e[2:]]
    t = add(a[1:], [F(2,(2*j-1)*(2*j+1)) for j in range(1,10)])
    for name, row in [('Q',q), ('T',t)]:
        for half in (0,1):
            minimum = min(bern(row,half))
            print(name,half,minimum)
            assert minimum > 0
    m=F(81,125)
    phi=sum(w*m**(2*i+1) for i,w in enumerate(a))
    derivative=sum((2*i+1)*w*m**(2*i) for i,w in enumerate(a))
    assert 0 < derivative < F(1,10000) and phi < F(45255,100000)


def contour_check():
    import mpmath as p
    p.mp.dps=45
    # Law proportional to a central atom c and symmetric signs of magnitude ell.
    ell=p.mpf('2.3')
    c=p.mpf('0.35')
    z=lambda x:c+p.cosh(ell*x)
    m=lambda x:ell*p.sinh(ell*x)/z(x)
    y=p.acos(-c)
    zeros=[v/ell for j in range(4) for v in (2*j*p.pi+y,2*j*p.pi-y)
           if 0 < v < p.pi*ell]
    d=lambda x:p.log(z(x)/abs(z(x+1j*p.pi)))
    qp=lambda x:p.coth(x)-x*p.csch(x)**2 if x else p.mpf(0)
    qpp=lambda x:2*(x*p.coth(x)-1)*p.csch(x)**2 if x else p.mpf(2)/3
    for k in map(p.mpf,('0.27','1.05','2.12')):
        t=p.tanh(k)
        b=1/k-2*t
        a=2*(1+t*t-t/k)
        h=lambda x:(a*x-qp(x-k)-qp(x+k)
                    +b*((x+k)*p.coth(x+k)-(x-k)*p.coth(x-k)))
        hp=lambda x:a-qpp(x-k)-qpp(x+k)+b*(qp(x+k)-qp(x-k))
        left=p.pi**2*(a*ell/2-p.diff(m,k)+b*m(k))
        atoms=p.pi*sum(p.im(h(1j*(p.pi-v))) for v in zeros)
        integral=p.quad(lambda x:hp(x)*d(x), [0,3,10,35])
        error=abs(left-atoms-integral)
        print('k',k,'strip error with finite cutoff',p.nstr(error,5))
        assert error < p.mpf('1e-23')


if __name__ == '__main__':
    exact_check()
    if '--contour' in sys.argv:
        contour_check()
