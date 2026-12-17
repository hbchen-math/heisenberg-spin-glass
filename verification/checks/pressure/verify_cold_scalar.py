#!/usr/bin/env python3
"""Rational verification for P032.
Use ordinary Python 3.9 or later with assertions enabled. No dependencies.
"""
from fractions import Fraction as F
from math import factorial, isqrt
if not __debug__: raise RuntimeError("Use Python with assertions enabled.")
D=F('.271'); K=F('1.464'); G=F('2.5'); H=F('1.5')
GOAL=F('.216'); RATIO=F('.54'); LO=F('.324'); HI=F('.34')
def root(x):
    assert x>=0
    return F(isqrt(int(x*10**24))+1,10**12)
def preliminaries():
    t=F('1.164')
    co=sum((-1)**i*t**(2*i)/factorial(2*i) for i in range(4))
    si=sum((-1)**i*t**(2*i+1)/factorial(2*i+1) for i in range(5))
    assert 2*t*co>si and 4*t<F('.231')*F('3.14')*(1+4*t*t)
    assert H>K*(F('.72')**2+F('.28')**2+1/G)
    assert H*(1-LO)**2*RATIO**2<F('.214')
    assert (H*(1-HI)**2)**2/2 < F('.214')
    assert F(27,256)<F('.106')
    for d,k in [(F('.204'),F('1.4347')),(F('.214'),F('1.4402'))]:
        assert (k-1+d)**2<2*d
    assert 2/F('3.14')**2<F('.203')
    V=lambda q: 16/q*(F(1,3)-12/q)
    assert max(V((2*F(22,7))**2),V((4*F('3.14'))**2))<F('.0263')
def test(A,B,C,lo):
    # Check the homogeneous quadratic on either sector of a,l >= 0.
    a,c=GOAL-A,GOAL-C
    b=-B
    r=RATIO
    d=a*r*r+2*b*r+c
    if lo:
        a,b,c=c,(c+b*r),d
    else:
        a,b,c=a,(a*r+b),d
    return min(a,c)>=0 and (b>=0 or a*c>=b*b)
def wp(s,S):
    t=min(S,max(s,F(1,3)))
    return t*(F(2,3)-t)
def minimum(s):
    if s<=F(1,3): return s*s
    return s-F(2,9)-(3*s-1)*root((3*s-1)/2)/9

def small(s,S,u,U):
    phi=lambda a:a*(F('.5')-a)
    e=u*min(phi(s),phi(S))
    E=U*phi(min(S,max(s,F('.25'))))
    m=max(s*s+e,minimum(s))
    M=S*S+E
    if M<m:return True
    e=max(e,m-S*S)
    W=wp(s,S)-4*e/3
    return minor(s,S,e,E,m,M,W,F('.5'))

def stats(x,X,y,Y):
    b=1-x
    s=x*x+b*b*y
    S=X*X+(1-X)**2*Y
    m=x**3+b**3*max(y*y,(3*y-1)/2)
    M=X**3+(1-X)**3*Y*root(Y)
    e=max(0,m-S*S)
    E=M-s*s
    H0=b**3*(F(2,3)-b)
    a=F(8,3)-2*b
    r=b+F(2,3)
    z=min(Y,max(y,a/(2*r)))
    W=H0+b**3*(a*z-r*z*z)
    return s,S,e,E,m,M,W,H0
def medium(x,X,y,Y):
    s,S,e,E,m,M,W,H0=stats(x,X,y,Y)
    U=wp(s,S)+(2*X-1)**3/3
    for L in (1,4):
        ok=True
        for j in range(L):
            a=m+(M-m)*j/L
            b=m+(M-m)*(j+1)/L
            v=max(0,a-S*S)
            if not minor(s,S,v,b-s*s,a,b,min(W,U-2*v/(3*X)),X):
                ok=False
                break
        if ok:return True
    return False
def minor(s,S,e,E,m,M,W,X):
    if W<0:return True
    r=s+G*e;R=S+G*E
    T=2*S/3-m+(2*X-1)**3/(3*X)
    C=(H-K/G-K*s*s/R)*W+D*M+K*T/G+(1-D)*min(W,M,F('.231')*S)
    for p in (LO,HI):
        A=S*S+H*max((s-p)**2,(S-p)**2)-K*m*m/R
        a=K*S*M/r if r else K*M
        c=H*(s-p)-min(K*M,a)
        c1=H*(S-p)-K*s*m/R
        if c1<=0:
            B=root(W*c*c+E*E*max(0,1+2*c1/S)/2)
        else:
            B=max(abs(c),abs(c1))*root(W)+F('.708')*E
        if not test(A,B,C,p==LO):return False
    return True
def big(x,X,y,Y,mode):
    s,S,e,E,m,M,W,H0=stats(x,X,y,Y)
    b=1-x
    T=b**3*(F(2,3)*Y-b*Y*Y)
    R=F('.106')*b**3*root(b)
    for p in (LO,HI):
        k=K
        C=F('2.229')*W+D*M
        if mode:
            if mode==2 and p==LO:
                d,k=F('.204'),F('1.4347')
            else:
                d,k=F('.214'),F('1.4402')
            C+=(D-d)*(H0-x*x*(x-b))+(F('.0263')/(d-F('.203'))-d)*2*X*b*b
        h=H*(S-p)
        A=S*S+H*(S-p)**2-k*x**4
        v=max(abs(H*(s-p)-k*X*X+(x-b*Y)**2),
              abs(h-k*x*x+(X-(1-X)*y)**2))
        B=v*root(H0)+h*root(T)+2*(X-(1-X)*y)*root(root(H0)*R)+R
        if not test(A,B,C,p==LO):return False
    return True
def large(*a): return big(*a,0)
def rows(*a): return big(*a,1)
def end(*a): return big(*a,2)

def check(fn,a,b,weight):
    stack=[(F(a),F(b),F(0),F(1),0)]
    count=depth=0
    while stack:
        a,b,c,d,j=stack.pop()
        if fn(a,b,c,d):
            count+=1;depth=max(depth,j);continue
        assert j<60,(fn.__name__,j,tuple(float(v) for v in (a,b,c,d)),count)
        if weight*(b-a)>=d-c:
            m=(a+b)/2
            stack.extend([(a,m,c,d,j+1),(m,b,c,d,j+1)])
        else:
            m=(c+d)/2
            stack.extend([(a,b,c,m,j+1),(a,b,m,d,j+1)])
    print(fn.__name__,count,depth,flush=True)
    expected={small:(1123,17),medium:(638,14),large:(41,10),
              rows:(23,6),end:(28,7)}
    assert (count,depth)==expected[fn]

if __name__=='__main__':
    preliminaries()
    check(small,0,'.5',14)
    check(medium,'.5','.72',9)
    check(large,'.72','.9',20)
    check(rows,'.9','.985',100)
    check(end,'.985',1,300)
