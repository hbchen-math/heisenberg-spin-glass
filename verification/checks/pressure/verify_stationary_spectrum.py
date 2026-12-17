#!/usr/bin/env python3
"""Verify the spectral bounds of P208
Derived from verify_rotation_spectrum.py of P163.
Python 3.9 or newer, without -O. All tests use integers or fractions.
"""
from fractions import Fraction as F
from math import factorial as fac, comb, isqrt

# The pairs (alpha,c) in thousandths.
PARS = ((129,5),(149,7),(165,9),(178,11),(188,13),(195,15))

def constants():
    def atan(t):
        z=sum(F((-1)**i,(2*i+1)*t**(2*i+1)) for i in range(12))
        return z,z+F(1,25*t**25)
    a,b=atan(5)
    c,d=atan(239)
    low,high=16*a-4*d,16*b-4*c
    assert F(tL,D)<4*low**2<4*high**2<F(tU,D)
    assert low>F(314159,100000) and F(1,2)/low < F(1592,10000)
    assert 3/low**2 < F(304,1000) and 4/low**2 < F(406,1000)
    assert F(1,24)-F(D,tU)<F(1634,100000)

def scalar_inequalities():
    # x=omega/2, y=x^2. Divide by x^3 after multiplication
    # by x cosh(x). Keep j=1,...,27. Shift y over unit intervals.
    for a,c in PARS:
        def numerator(j):
            return 2000*j + (4*c*(2*j-1)-2*a)*(2*j)*(2*j+1)
        assert 4*c*(2*28-1) >= 2*a
        # y >= 100 follows from the quadratic with tanh replaced by 1.
        assert 900-20*a+400*c >= 0 and 40*c >= a
        P = [numerator(j)*(fac(55)//fac(2*j+1)) for j in range(1,28)]
        # On y in [m,m+1] write y=m+u. The sum of the
        # negative nonconstant coefficients bounds the loss.
        for m in range(100):
            Q=[sum(P[i]*comb(i,j)*m**(i-j) for i in range(j,len(P))) for j in range(len(P))]
            assert Q[0]+sum(min(0,q) for q in Q[1:]) > 0,(a,c,m)
    print("Scalar spectral inequalities checked")

D = 10**10
tL = 394784176043
tU = tL+1
INDEX = range(3)
N = 9
def ceil(a,b):
    assert b>0
    return -((-a)//b)

tails1 = ceil(2*D**2,(2*N+1)*tL)
tails2 = ceil(8*D**3,3*(2*N+1)**3*tL*tL)
cap = [ceil(1592*D,10000*n) for n in range(1,N+1)]
times = [tL*n*n for n in range(1,N+1)]
Qstar=1940*D//1000
Bstar=180*D//1000
Zstar=425*D//1000

def modes(a,g,m=D):
    # h(0+) >= a (1-gm)_+^2 / m
    if not m: return [0]*N
    shift=a*max(0,D*D-g*m)**2//(D**3*m)
    effective=(u+shift for u in times)
    # min(0.1592/n, 2a/(t+2ga+sqrt(t(t+4ga))))
    return [min(u, ceil(2*a*D**2,t*D+2*g*a+isqrt(t*D*(t*D+4*g*a))))
            for u,t in zip(cap,effective)]

def others(v):
    s=sum(v)
    return [s-x for x in v]

def cell(lo,hi,rounds=4):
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
        xL=[4*l*y//D for y in others([low2[i]+DL[i] for i in INDEX])]
        xH=[ceil(4*L*y,D) for y in others([high2[i]+DH[i] for i in INDEX])]
        ax=ceil(4*L*(sum(high2[1:])+sum(DH)),D)
        # For a unit direction e, m=e^t R_0 e and e^t R_0^2 e >= m^2.
        grid=(0,34,38,42,46,51,57,67,100)
        allm=[]
        for u,v in zip(grid,grid[1:]):
            u=max(a[0],u*D//100)
            v=min(b[2],v*D//100)
            if u>v:
                continue
            x=min(ax,ceil(4*L*(sum(high2)+sum(DH)-u*u//D),D))
            allm.append(modes(x,g,v))
        U=list(map(max,zip(*allm)))
        lower1=[]
        for i in INDEX:
            V=modes(xH[i],g,b[i])
            tail=ceil(xH[i]*tails1,D)
            d=max(0,(D-b[i])//2-tail-sum(V[1:]))
            lower1.append(d)
            if d>V[0]:
                return 1
            DL[i]=max(DL[i],2*(d*d+sum(min(d,r)**2 for r in V[1:]))//D)
            p=min(V[0],ceil(304*(D-a[i]),1000))
            DH[i]=min(DH[i],ceil(U[1]*(D-a[i])+2*(U[0]-U[1])*p,D))
            prod=U[0]*p+sum(u*v for u,v in zip(U[1:],V[1:]))
            DH[i]=min(DH[i],ceil(2*(prod*D+tails2*ax*xH[i]),D**2))
            if DL[i]>DH[i]:
                return 2
        bH=[ceil(4*L*(2*D**2+L*y),D**2) for y in
            others([high3[i]+ceil(U[0]*DH[i],D) for i in INDEX])]
        if any(2000*(D-a[i]) < alpha*xL[i]-2*c*bH[i] for i in INDEX for alpha,c in PARS):
            return 3
    bHdiag=bH
    # Magnitude of the nonconstant traceless part.
    normD=ceil(2*(sum(u*u for u in U)*D+tails2*ax*ax),D**2)
    xL=[4*l*(y+max(0,sum(DL)-normD))//D for y in others(low2)]
    bH=[ceil(4*L*(2*D**2+L*(y+ceil(U[0]*sum(DH),D))),D**2) for y in others(high3)]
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
    # Lower bounds r_n of the scalar input.
    XL=[4*l*y//D for y in others([low2[i]+DL[i] for i in INDEX])]
    rn=[]
    for n in range(1,N+1):
        H=10 if n==1 else 7*n
        f=tL*n*n+3*H*H*D
        d=(tU*n*n+H*H*D)**2
        r=[max(0,(f*x-4*H*D*y)*D//d) for x,y in zip(XL,bHdiag)]
        if n==1:
            r=list(map(max,r,lower1))
        rn.append(sum(r)//3)
    V=0
    for cycle in range(3):
        out=0
        for n,r in enumerate(rn,1):
            H=10 if n==1 else 7*n
            f=tL*n*n+3*H*H*D
            d=(tU*n*n+H*H*D)**2
            # k_n >= 8 (f (Q m + lambda V) - 4h lambda(1+Q m^2+.16 lambda V))/d
            num=f*(Qstar*m+l*V)*D-4*H*L*(D**3+Qstar*m*m+ceil(16*L*V*D,100))
            k=max(0,8*num//(d*D))
            out+=2*k*r
        V=max(V,out//D)
    rhs=596*Qstar*m*D**2-56*L*(D**3+Qstar*m*m)+(596*D-ceil(56*16*L,100))*l*V*D
    if 1000*(L-Qstar)*D**4>=rhs*L:
        return -3
    return 0

def boxes():
    pending=[((3*D//2,0,0,0),(7*D//4,D,D,D),0)]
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
    print("Terminal boxes by test",count,"maximal depth",deepest)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O or -OO")
    constants()
    scalar_inequalities()
    boxes()
    print("All checks passed")
