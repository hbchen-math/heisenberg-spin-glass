"""Rational proof of the crossing correction for the no-swap bound.
Python 3.10+.  No input files or external packages are required.
"""
from fractions import Fraction as F
from math import factorial as fact

if not __debug__:
    raise ValueError("Run with assertions enabled.")

ROWS=tuple(tuple(F(j,1000) for j in row) for row in [
    (500,150,0),(600,180,0),(700,210,0),(750,225,0),(800,240,0),
    (900,270,0),(1000,294,10),(1100,320,20),(1200,340,30),
    (1300,360,40),(1400,380,50),(1500,400,60),(1600,420,70),
    (1700,440,80)])

def exponential(x,n):
    v=F(1)
    for k in range(n,0,-1): v=1+x*v/k
    return v

def upper(x):
    assert 0<=x<=3
    return exponential(x,18)+x**19/(fact(19)*(1-x/20))

def probabilities(l,J):
    if l==0: return [F(1)]+[F(0)]*(J-1)
    den=upper(2*l)-1
    return [(2*l)**j/(fact(j)*den) for j in range(1,J+1)]

def column(v,l,h,probs,pi):
    w=F(17,4)-v
    t=h/w
    bs=[F(1)]*len(pi)
    result=F(0)
    for j,prob in enumerate(probs,1):
        for k in range(len(bs)): bs[k]*=j/(j+(2*k+j-1)*t)
        g=(1-bs[0])/4+sum(p*(1-b)/2 for p,b in zip(pi,bs))
        result+=prob*g/h
    return result

def verify(n=200,J=12,K=7):
    intervals=[(F(i,n),F(i+1,n),probabilities(F(i,n),J)) for i in range(3*n//2)]
    assert intervals[-1][1]==F(3,2)
    for v,c,d in ROWS:
        a=F(3,2)
        assert 0<=2*a*d<=c<1
        assert 1-c*a+d*a*a>c
        pi=[exponential(-v/2,13)*(1+2*k)*(v/2)**k/(fact(k)*(1+v)) for k in range(K+1)]
        assert min(pi)>0 and sum(pi)<1
        margin,loc=min((column(v,l,h,p,pi)-c+d*l,l) for l,h,p in intervals)
        print(v,c,d,"minimum excess in millionths",margin*10**6//1,"from",loc,flush=True)
        assert margin>0

if __name__=="__main__":
    verify()
