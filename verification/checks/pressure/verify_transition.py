#!/usr/bin/env python3
"""Rational certificate for P221.
Run without -O under Python 3.9 or newer. No external libraries.
"""
from math import isqrt

P = 10**9
assert P%1000==0

def ceil(a,b):
    return -((-a)//b)

def up(a,b):
    return ceil(a*b,P)

def down(a,b):
    return a*b//P

def root(x):
    return isqrt(P*x)+1

def t(c):
    e=P-c
    # numerator over 1000
    return min(504*c,430*c+35*e,350*c+108*e)

def common(a,b,c,d):
    # a<=s<=b, c<=constant<=d, e is the upper bound on 1-constant
    e=P-c
    # h = 3(sc-t)/2. Enclose from both sides.
    lo=(3*(1000*a*c-P*t(d)))//(2000*P)
    hi=ceil(3*(1000*b*d-P*t(c)),2000*P)
    C=up(d,d)
    E=up(e,e)
    CE=up(d,e)
    # lower bound on .326 times squared norm
    aa=max(c,min(d,P//2))
    limit=326*(aa**2+(P-aa)**2)//(1000*P)
    return e,lo,hi,C,E,CE,limit

def small(lo,hi):
    # coordinates s and constant c
    a,c=lo
    b,d=hi
    e,l,h,C,E,CE,limit=common(a,b,c,d)
    H=max(abs(l),abs(h))
    x=max(a,min(b,(P+1)//3))
    # max of G on [a,b], +1 covers rounding of the vertex
    G=ceil(x*(2*P-3*x),3*P)+1
    b2=up(b,b)
    base=ceil(2*H**2,3*P)+ceil(3*E*G,2*P)
    base+=up(C,up(b2,P-down(729*P//1000,a)))
    base+=ceil(E*(729*up(P-a,G)+271*b2),1000*P)
    cross=2*up(e,up(H,root(G)))+ceil(486*CE*b2,1000*P)
    # coefficient of the length variance, rounded up
    V=ceil((-5645*P+2916*b)*(P-d)**2+3804*CE*P**2-2916*a*c*c,2000*P**2)
    extra=up(max(0,V),up(b,P//2-a))
    return base+cross+extra-limit

def large(lo,hi):
    # coordinates x,y,c, where x >= 1/2, s=x^2+(1-x)^2 y
    x,y,c=lo
    X,Y,d=hi
    b=P-x
    a=down(x,x)+down(down(b,b),y)
    A=min(P,up(X,X)+up(up(P-X,P-X),Y))
    e,l,h,C,E,CE,limit=common(a,A,c,d)
    # g=b^3(2/3-b), R=b^3((8/3-2b)y-(b+2/3)y^2)
    g=ceil(b**3*(2*P-3*b),3*P**3)
    # R increases in b. Bound the quadratic at its clipped vertex.
    r=8*P-6*b
    s=3*b+2*P
    z=max(y,min(Y,r*P//(2*s)))
    R=ceil(b**3*z*(r*P-s*z),3*P**5)+1
    q=g+R
    S3=ceil(X**3*P**2+(P-X)**3*Y*root(Y),P**4)
    S4=x**4//P**3
    H=max(abs(l),abs(h))
    base=ceil(2*H**2,3*P)+ceil(3*E*q,2*P)
    base+=ceil(C*(1000*up(A,A)-729*S4),1000*P)
    base+=ceil(E*(729*R+271*S3),1000*P)
    H2=max(H,ceil(729*d*X*X,1000*P**2)-l)
    cross=2*up(e,up(H2,root(q)))+ceil(1416*CE*(S3-down(a,a)),1000*P)
    # 2/3 + .271 = 2813/3000
    arg=c*x*x//P**2-up(e,root(g))-ceil(897*e*X*root(X),2813*P**2)
    loss=2813*max(0,arg)**2//(3000*P)
    return base+cross-loss-limit

def verify(test,dynamic):
    if test==small:
        lo=(0,0)
        hi=(P//2,0 if dynamic else P)
    else:
        lo=(P//2,0,0)
        hi=(P,P,0 if dynamic else P)
    pending=[(lo,hi,0)]
    depth=0
    count=0
    worst=-P
    while pending:
        a,b,j=pending.pop()
        r=test(a,b)
        if dynamic:
            r+=54*P//1000
        if r<=0:
            count+=1
            depth=max(j,depth)
            worst=max(worst,r)
            continue
        assert j<65,(a,b,j,r,count)
        if test==large:
            weights=(8,1 if a[0]<3*P//4 else 0,4)
        else:
            weights=(1,1)
        i=max(range(len(a)),key=lambda i: weights[i]*(b[i]-a[i]))
        m=(a[i]+b[i])//2
        assert a[i]<m<b[i],(a,b,r,count)
        pending.append((a,b[:i]+(m,)+b[i+1:],j+1))
        pending.append((a[:i]+(m,)+a[i+1:],b,j+1))
    print(test.__name__, "dynamic" if dynamic else "general",count,depth,worst,flush=True)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O or -OO")
    for dyn in (True,False):
        for fn in (small,large):
            verify(fn,dyn)

