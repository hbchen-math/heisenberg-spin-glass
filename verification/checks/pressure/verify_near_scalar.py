#!/usr/bin/env python3
"""Perturb the certificate in verify_rotation_spectrum.py to an approximate
thermal equation with L2 residual below 1e-8, for 1.69<=g<=1.70.
Use Python 3.9 or later with assertions enabled.
"""
import sys
from fractions import Fraction as F
from math import factorial
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_rotation_spectrum import (constants, scalar_inequalities, D, tL, tU,
    INDEX, N, ceil, tails1, tails2, cap, times, Qstar, Bstar, Zstar, modes, others, PARS)

ERR = 100
assert ERR * 10**8 == D

def inflate(x):
    # x is an upper estimate in units of 1/D before perturbation.
    return ceil((x+30*ERR)*D,D-5*ERR)

def cell(lo,hi,rounds=3):
    g,h=lo[0],hi[0]
    l=g*g//D
    L=ceil(h*h,D)
    a,b=lo[1:],hi[1:]
    low2=[x*x//D for x in a]
    low3=[x**3//D**2 for x in a]
    high2=[ceil(x*x,D) for x in b]
    high3=[ceil(x**3,D**2) for x in b]
    DL=[0,0,0]
    DH=[ceil(cap[0]*(D-x),D) for x in a]
    for cycle in range(rounds):
        xL=[max(0,4*l*y//D-30*ERR) for y in others([low2[i]+DL[i] for i in INDEX])]
        xH=[inflate(ceil(4*L*y,D)) for y in others([high2[i]+DH[i] for i in INDEX])]
        ax=inflate(ceil(4*L*(sum(high2[1:])+sum(DH)),D))
        U=modes(ax,g)
        for i in INDEX:
            V=modes(xH[i],g)
            tail=ceil(xH[i]*tails1,D)
            d=max(0,(D-b[i])//2-tail-sum(V[1:]))
            if d>V[0]:
                return 1
            DL[i]=max(DL[i],2*(d*d+sum(min(d,r)**2 for r in V[1:]))//D)
            p=min(V[0],ceil(304*(D-a[i]),1000))
            DH[i]=min(DH[i],ceil(U[1]*(D-a[i])+2*(U[0]-U[1])*p,D))
            prod=U[0]*p+sum(u*v for u,v in zip(U[1:],V[1:]))
            DH[i]=min(DH[i],ceil(2*(prod*D+tails2*ax*xH[i]),D**2))
            if DL[i]>DH[i]:
                return 2
        bH=[ceil(4*L*(2*D**2+L*y),D**2)+150*ERR for y in
            others([high3[i]+ceil(U[0]*DH[i],D) for i in INDEX])]
        if any(2000*(D-a[i]) < alpha*xL[i]-2*c*bH[i] for i in INDEX for alpha,c in PARS):
            return 3
    # Magnitude of the nonconstant traceless part.
    normD=ceil(2*(sum(u*u for u in U)*D+tails2*ax*ax),D**2)
    xL=[max(0,4*l*(y+max(0,sum(DL)-normD))//D-30*ERR) for y in others(low2)]
    bH=[ceil(4*L*(2*D**2+L*(y+ceil(U[0]*sum(DH),D))),D**2)+150*ERR for y in others(high3)]
    loss=0
    for n,u in enumerate(U,1):
        H=11 if n==1 else 7*n
        pre=(tL*n*n+3*H*H*D)
        w=max(0,min((pre*x-4*H*D*y)*D//(tU*n*n+H*H*D)**2 for x,y in zip(xL,bH)))
        if w>u:
            return 4
        loss+=(u-w)**2
    dyn=ceil(4*(loss*D+tails2*ax*ax),3*D)
    if dyn>Bstar**2:
        return -1
    constant=ceil(sum((b[j]-a[i])**2 for i,j in [(0,1),(0,2),(1,2)]),3)
    if dyn+constant>Zstar**2:
        return -2
    # Bound at the angular average. Test lambda M >= Qstar.
    m=sum(a)//3
    r=max(0,(3*D-sum(b))//6-ceil(1634*sum(xH),3*100000))
    # Lower bound on the first output coefficient, then on V.
    k=max(0,8*(339*Qstar*m*D**2-40*L*(D**3+Qstar*m*m))//(140**2*D**3))
    V=2*r*k//D
    # 1-Qstar/L < .596 Qstar m - .056 L(1+Qstar m^2)
    #             + (.596-.056 L*.16) l V
    rhs=596*Qstar*m*D**2-56*L*(D**3+Qstar*m*m)+(596*D-ceil(56*16*L,100))*l*V*D
    if 1000*(L-Qstar)*D**4>=rhs*L:
        return -3
    return 0

def boxes():
    pending=[((169*D//100,0,0,0),(17*D//10,D,D,D),0)]
    count=[0]*5
    deepest=0
    while pending:
        lo,hi,dep=pending.pop()
        lo=(lo[0],lo[1],max(lo[1:3]),max(lo[1:]))
        hi=(hi[0],min(hi[1:]),min(hi[2:]),hi[3])
        if any(x>y for x,y in zip(lo,hi)):
            continue
        result=cell(lo,hi)
        if result>=0:
            count[result]+=1
            deepest=max(deepest,dep)
            continue
        assert dep<60,(lo,hi,result,count)
        i=max(range(4),key=lambda i: (hi[i]-lo[i])*(27 if i==0 else 20))
        mid=(lo[i]+hi[i])//2
        assert lo[i]<mid<hi[i]
        pending.extend([(lo,hi[:i]+(mid,)+hi[i+1:],dep+1),
                        (lo[:i]+(mid,)+lo[i+1:],hi,dep+1)])
    assert count==[65,93,0,172,0] and deepest==22
    print("Terminal boxes by test",count,"maximal depth",deepest)

def elementary():
    def upper_exp(x):
        return sum(x**i/factorial(i) for i in range(61))+x**61/factorial(61)/(1-x/62)
    l,L=F("1.69")**2,F("1.70")**2
    s,t=l/2,L/2
    a=3*t
    assert L/5+3*t<5 and upper_exp(F(5))<150 and upper_exp(4*L)<110000
    assert F(".09")/(4*150*220000*9)>F("5e-11")
    assert 50*t*a*a<1500 and 6*a**3<500 and 2*a*a+t<40
    assert 4*L*2<30 and 8*L**2*2<150 and 8*L+30*F("1e-8")<25
    assert 8*L*(1+L)<100 and 2*L*25<5*39
    assert s/32-F(20,32**2)>F(1,50)
    assert (1-F(".027")*L-F(".379")*F("1.965"))*s>F(".25")
    assert F(".447")**2*L/4<F(".15")
    assert F(".007291")*l/4*(1-F(".15"))>F(".003")
    assert F("1.5")+6*L/(1-F(".326")*L)<320
    print("Elementary estimates checked")

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O or -OO")
    elementary()
    constants()
    scalar_inequalities()
    boxes()
    print("All checks passed")
