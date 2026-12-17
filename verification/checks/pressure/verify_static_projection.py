"""Rational proof of upper bounds on the static scalar Hessian.
No input files or external packages. Python 3.10 or later.
"""
from fractions import Fraction as F
from math import factorial as fact, comb, isqrt, lcm

if not __debug__:
    raise ValueError("Keep assertions enabled.")

# v and the upper bound in units 1e-3
ROWS=((500,150),(600,140),(700,133),(800,127),(900,121),
      (1000,114),(1100,108),(1200,103),(1280,100),(1400,96),
      (1500,93),(1600,90),(1700,87))
TESTS=((10,-15,-3),(5,-7),(1,0,-2),(10,-4,-13,-4),(5,0,-5,-3),(10,0,-15,-6))
ORDER=9
N=2*ORDER+3
L=lcm(*range(1,4*N+5))**2
M=[[2*L//((j+1)*(i+j+2)) for j in range(2*N+1)] for i in range(2*N+1)]
PP=[([[(sum(a*b*M[i+2*k][j+2*l] for k,a in enumerate(q) for l,b in enumerate(q))) for j in range(N+1)] for i in range(N+1)],
     sum(F(a*b,1+2*k+2*l) for k,a in enumerate(q) for l,b in enumerate(q))) for q in TESTS]
def upper_root(a):
    assert a>=0
    return F(isqrt((a*10**24)//1)+1,10**12)

def kernel(v):
    # coefficients in u, w on 0<=w<=u<=1, multiplied by 6
    k=[F(0)]*(ORDER+2)
    for i in range(ORDER+1):
        for j in range(i+1):
            r=(v/2)**i*(-1)**(i-j)*comb(i,j)/(fact(i)*(1+v))
            k[j]+=r
            k[j+1]+=v*r
    # 4J = 2(u+w)K(u+w-1)+2(u-w)K(u-w-1)
    t=[sum(k[r]*comb(2*r,i)*(-1)**i for r in range((i+1)//2,ORDER+2))
       for i in range(N)]
    H={(i+1-j,j):4*comb(i+1,j)*a for i,a in enumerate(t) for j in range(0,i+2,2)}
    for i,r in enumerate(k):
        for a,b in ((0,2*i),(2*i,0)):
            H[a+1,b]=H.get((a+1,b),0)+4*r
    return k,H

def projected(v,p,k,H):
    H=H.copy()
    eta=F(1,20) if p==F('.324') else F(0)
    H[0,0]=1-6*p+9*p*p-6*eta
    for i,r in enumerate(k):
        for a,b in ((0,2*i),(2*i,0)):
            H[a,b]=H.get((a,b),0)-(2+6*p)*r
    den=lcm(*(r.denominator for r in H.values()))
    terms=[(i,j,int(r*den)) for (i,j),r in H.items() if r]
    scale=6*den
    hs2=F(sum(a*b*M[i+k][j+l] for i,j,a in terms for k,l,b in terms),L*scale**2)
    ray=min(F(0),*(F(sum(a*tab[i][j] for i,j,a in terms),L*scale)/norm for tab,norm in PP))
    return upper_root(hs2-ray**2)+F('.226')*eta+3*(v/2)**(ORDER+1)/fact(ORDER+1)

def verify():
    assert F('.54')**2<F('.226')*(1+F('.54')**2)
    stat={v:F(0) for v,b in ROWS}
    for j in range(100,341):
        v=F(j,200)
        k,H=kernel(v)
        for p in (F('.324'),F('.340')):
            result=projected(v,p,k,H)
            for lower,target in ROWS:
                if v*1000>=lower:
                    stat[lower]=max(stat[lower],result)
    for lower,target in ROWS:
        print("v>=",F(lower,1000),"HS upper in millionths",-((-stat[lower]*10**6)//1),"target",target,flush=True)
        assert stat[lower]*1000<target

if __name__=='__main__':
    verify()
