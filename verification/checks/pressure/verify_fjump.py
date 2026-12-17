"""Rational certificate for P085, Python 3.9+.
Derived in part from verify_jump.py for P100.
Run with assertions enabled.
"""
from fractions import Fraction as r
from functools import lru_cache
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

def atan_inv(k):
    return sum(r((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(32))
S=10**25
a=r(12533141373155002512078826,S)
b=a+r(1,S)
pi0=16*atan_inv(5)-4*atan_inv(239)
assert 2*a*a < pi0-r(4,65*239**65) < pi0+r(16,65*5**65) < 2*b*b

@lru_cache(None)
def mills(x):
    """M(x), using x M(x) - 1 = M'(x)."""
    assert abs(x)<=6
    y=x*x
    def series(parity):
        l=h=L=H=S
        for j in range(1,97):
            den=(2*j+parity)*y.denominator
            l=l*y.numerator//den
            h=-(-h*y.numerator//den)
            L+=l
            H+=h
        # Subsequent ratios <=36/194. Enclose tail by last term.
        return r(L,S),r(H+h,S)
    e,f=series(0)
    g,h=series(1)
    return a*e-max(x*g,x*h), b*f-min(x*g,x*h)

@lru_cache(None)
def P(x):
    l,h=mills(x)
    assert l>0 and h*x<1
    return l/(1-l*x),h/(1-h*x)

@lru_cache(None)
def U(k,x):
    """Upper bound on -dx - M^{-1}(M(-x)/d)."""
    d=1-k
    t=mills(-x)[1]/d
    B=2**14
    lo,hi=-6*B,6*B
    assert mills(r(lo,B))[0]>=t
    while hi-lo>1:
        j=(lo+hi)//2
        if mills(r(j,B))[0]>=t:
            lo=j
        else:
            hi=j
    return -d*x-r(lo,B)

@lru_cache(None)
def A(k):
    v=k/(1-k)
    t=k-r(1,10)
    if t<0:
        return v
    if t<=r(3,10):
        return r(1,9)+r(7,5)*t-r(8,5)*t*t
    return A(r(2,5))+(k-r(2,5))/4

def upperDerivative(l,h):
    if h<=r(1,10):
        return 1/(1-h)**2
    if h<=r(2,5):
        assert l>=r(1,10)
        return r(7,5)-r(16,5)*(l-r(1,10))
    assert l>=r(2,5)
    return r(1,4)

@lru_cache(None)
def R(k):
    d=1-k
    return (sum((4-r(12,j))*k**j for j in range(5,25))
            +2*(A(k)-k*d)*(2*k/d-k*d-A(k)))

def tail(l,h):
    d=1-h
    return 28*d*d+R(l)-6*(1-d*d)-2*upperDerivative(l,h)**2>0

def test(l,h,x,y):
    dl,dh=1-h,1-l
    cl,ch=1-dh*dh,1-dl*dl
    Plo=P(x)[0]
    B=P(-x)[1]
    W=y+P(-y)[1]
    u=U(h,y)
    H=max(2*dl*dl/W, min(dl*ch,dh*cl)/u)
    X=max(0,(cl/u-dh*B)/(dh+B*u))
    G=(dl*Plo)**2+H*(max(2,2*Plo-y)+X)-6*ch-2*upperDerivative(l,h)**2
    if G>=0:
        return True
    z=P(-y)[0]
    L=max(1/h,(x+z/(dh*(dh+z*u)))/u)
    J=H*((1+2*dh)/(dh*(1+dh))+max(0,L-1/l))
    t=min(u,dh/Plo,-2*G/(3*J))
    return R(l)+t*t*(G+J*t)>0

def run():
    assert R(r(4,5))>6+r(1,8)
    count=0
    depth=0
    for l,h in [(r(1,20),r(1,10)),(r(1,10),r(2,5)),(r(2,5),r(4,5))]:
        for i in range(512):
            assert tail(l+(h-l)*i/512,l+(h-l)*(i+1)/512)
        todo=[(l,h,r(-5),r(5),0)]
        while todo:
            L,U,X,Y,n=todo.pop()
            if test(L,U,X,Y):
                count+=1
                depth=max(depth,n)
            else:
                assert n<40,(L,U,X,Y)
                if (U-L)*10>Y-X:
                    v=(L+U)/2
                    todo.extend([(L,v,X,Y,n+1),(v,U,X,Y,n+1)])
                else:
                    v=(X+Y)/2
                    todo.extend([(L,U,X,v,n+1),(L,U,v,Y,n+1)])
        print("k",l,h,"cumulative boxes",count,"depth",depth,flush=True)

if __name__=='__main__':
    run()
