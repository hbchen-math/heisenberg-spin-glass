#!/usr/bin/env python3
"""Rational inequalities for P179.
Use Python 3.9 or later with assertions enabled. No external dependencies.
All functions use exact rational arithmetic, including the bisection.
"""
from fractions import Fraction as F
from math import isqrt
if not __debug__: raise RuntimeError('Use Python with assertions enabled.')
P=F('.325'); GOAL=F('.242')
D=F('.271'); K=F('1.464'); G=F('2.5')
H=F('1.5')
assert F('.24')+F('1.4')>F(1,18)/(F('.24')-F('.203'))
assert F('.692')**2<2*F('.24')
assert H>K*(F('.58')+1/G)
assert F('.048')+H*F('.30')**2<H*P
assert F('.7')**2>P
assert (H*(1-P)**2)**2/2<F('.234')

def root(x):
    assert x>=0
    return F(isqrt(int(x*10**24))+1,10**12)
def test(A,B,C):
    return GOAL>=max(A,C) and (GOAL-A)*(GOAL-C)>=B*B

def small(s,S,u,U):
    # For fixed s the loop variance lies between zero and s(1/2-s).
    y=lambda a:a*(F('.5')-a)
    w=lambda a:a*(F(2,3)-a)
    e=u*min(y(s),y(S))
    E=U*y(min(S,max(s,F('.25'))))
    W=w(min(S,max(s,F(1,3))))-4*e/3
    return minor(s,S,e,E,s*s+e,S*S+E,W)

def major_stats(x,X,y,Y):
    # A loop has length in [x,X]. The remaining normalized
    # squared lengths have sum in [y,Y].
    b=1-x
    s=x*x+b*b*y
    S=X*X+(1-X)**2*Y
    m=x**3+b**3*y**2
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
    return minor(*major_stats(x,X,y,Y)[:7])

def minor(s,S,e,E,m,M,W):
    # s <= S2 <= S, e <= sigma <= E, m <= S3 <= M, Q <= W.
    # Bound the cross term by S2*S3/(S2+G*sigma) <= S3
    # as well as by interval division.
    r=s+G*e;R=S+G*E
    h=max(abs(s-P),abs(S-P))
    A=S*S+H*h*h-K*m*m/R
    a=K*S*M/r if r else K*M
    B=max(abs(H*(s-P)-min(K*M,a)),abs(H*(S-P)-K*s*m/R))*root(W)+F('.708')*E
    C=(F('2.229')-K/G-K*s*s/R)*W+D*M+K/(9*G)
    return test(A,B,C)

def big(x,X,y,Y,rows=False):
    s,S,e,E,m,M,W,H0=major_stats(x,X,y,Y)
    b=1-x
    assert b>0
    z=min(Y,max(y,F(1,3)/b))
    T=b**3*(F(2,3)*z-b*z*z)
    k=F('1.452') if rows else K
    h=H*(S-P)
    A=S*S+H*(S-P)**2-k*x**4
    B=root((k*X*X-H*(s-P))**2*H0+h*h*T)+F('.708')*E
    C=F('2.229')*W+D*M
    if rows:
        C+=F('.031')*H0+F('2.8')*X*b*b-F('.031')*x*x*(x-b)
    return test(A,B,C)

def rows(*args): return big(*args,rows=True)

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
    expected={small:(486,14),medium:(3365,20),big:(291,11),rows:(222,11)}
    assert (count,depth)==expected[fn]

if __name__=='__main__':
    check(small,0,'.5',10)
    check(medium,'.5','.7',8)
    check(big,'.7','.93',20)
    check(rows,'.93',1,100)
