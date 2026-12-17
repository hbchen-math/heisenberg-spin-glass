"""Exact interval checks for the transport estimate in P100.
Python 3.9+, standard library. Run without -O.
"""
from fractions import Fraction as R
from functools import lru_cache
if not __debug__:
    raise RuntimeError("Run without -O.")

def pi_bounds():
    # Machin identity via tan(2x), 4 atan(1/5)-atan(1/239)=pi/4.
    def a(k):
        return sum(R((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(32))
    p = 16*a(5)-4*a(239)
    return p- R(4,65*239**65),p+R(16,65*5**65)

small=10**25
lo = R(12533141373155002512078826,small)
hi = lo+R(1,small)
u,v=pi_bounds()
assert 2*lo*lo < u < v < 2*hi*hi

@lru_cache(None)
def mills(x):
    """M(x)=sum a_n x^n; a_0=sqrt(pi/2), a_1=-1, n a_n=a_(n-2)."""
    assert abs(x)<=5
    y=x*x
    # Terms through degrees 192 and 193 inclusive. Outward floor/ceiling.
    def series(parity):
        l=h=small
        a,b=y.numerator,y.denominator
        L=H=small
        for j in range(1,97):
            den=(2*j+parity)*b
            l=l*a//den
            h=-(-h*a//den)
            L+=l
            H+=h
        # Subsequent ratio <=25/194 <1/2, so remaining sum <= last term.
        return R(L,small),R(H+h,small)
    a,b=series(0)
    c,d=series(1)
    return lo*a-max(x*c,x*d),hi*b-min(x*c,x*d)

def p0(x,lower):
    # P(x)=1/(1/M(x)-x)
    L,H=mills(x)
    assert 0 < L <= H and H*x < 1
    a=L if lower else H
    return a/(1-x*a)

def check(rho,target):
    todo=[(-R(5,2),R(5,2),0)]
    accepted=depth=0
    while todo:
        l,r,n=todo.pop()
        # w(x)=x+P(-x) is increasing. F(x)=4/w(x).
        u=p0(-l,False)
        a=r+p0(-r,False)
        assert a>0
        def good(t):
            return (2*t>=r and
                    (t*t-target)*a*a+4*a*(t-r/2)+max(0,4-2*u*a)>0)
        left,right=0,4*4096
        while right-left>1:
            j=(left+right)//2
            if good(R(j,4096)):
                right=j
            else:
                left=j
        t=R(right,4096)
        ok=False
        if good(t):
            if rho==0:
                ok=p0(l,True)>=t
            else:
                x=(l+(1-rho*rho)/t)/rho
                if abs(x)<=5:
                    ok=mills(x)[1]<=rho*mills(l)[0]
        if ok:
            accepted+=1
            depth=max(depth,n)
        else:
            assert n<22,(l,r,t)
            m=(l+r)/2
            todo.extend([(l,m,n+1),(m,r,n+1)])
    print("rho",rho,"target",target,"certified intervals",accepted,
          "largest depth",depth)
if __name__=='__main__':
    check(R(0),R(50,9))
    check(R(8,9),R(7))
    check(R(20,21),R(8))
