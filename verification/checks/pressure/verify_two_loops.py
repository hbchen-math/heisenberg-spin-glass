"""Exact two-loop estimates for the quantum Heisenberg continuation.
Python 3.10+, no packages. Run with assertions enabled.
"""
from fractions import Fraction as F
from math import comb, isqrt, factorial as fac, lcm
from functools import lru_cache

if not __debug__:
    raise ValueError("Run with assertions enabled")

N=10
degree_b=2*N+6
degree_v=N+1
unit=10**10
tol=F(1,10**6)

class Poly(dict):
    def __init__(self,val=0):
        super().__init__(val if isinstance(val,dict) else {(0,0):F(val)})
    def __add__(self,other):
        result=Poly(self)
        for key,v in Poly(other).items():
            result[key]=result.get(key,F(0))+v
        return result
    __radd__=__add__
    def __neg__(self):
        return Poly({k:-v for k,v in self.items()})
    def __sub__(self,other):
        return self+(-Poly(other))
    def __rsub__(self,other):
        return (-self)+other
    def __mul__(self,other):
        result=Poly(0)
        for (k,j),x in self.items():
            for (l,i),y in Poly(other).items():
                if x*y:
                    t=(k+l,j+i)
                    result[t]=result.get(t,F(0))+x*y
        return result
    __rmul__=__mul__
    def __pow__(self,k):
        result=Poly(1)
        for _ in range(k):result=result*self
        return result

def upper_root(x):
    assert x>=0
    if not x:return F(0)
    return F(isqrt((x*unit**2)//1)+1,unit)

def basis(k):
    # x is the shorter lag, h is the difference of lags.
    x=Poly({(1,0):F(1)})
    h=Poly({(0,1):F(1)})
    y=x+h
    K=lambda t:(1-2*t)**(2*k)
    H=lambda t:(1-(1-2*t)**(2*k+1))*F(1,2*(2*k+1))
    A=1-(1-4*x)*(K(x)+K(y))+12*H(x)+(1-x-y)*K(x+y)+h*K(h)+6*(H(x+y)-H(h))
    sq=A*A
    norm2=sum(c*F(8*fac(i)*fac(j),225*2**(i+j+2)*fac(i+j+2)) for (i,j),c in sq.items())
    return upper_root(norm2),upper_root(1-F(2,2*k+1)+F(1,4*k+1))

# Sparse polynomial in a,b,v with a+b=1.
class P(Poly):
    def __init__(self,val=0):
        super().__init__(val if isinstance(val,dict) else {(0,0,0):F(val)})
    def __add__(self,other):
        result=P(self)
        for key,v in P(other).items():
            if v:result[key]=result.get(key,F(0))+v
        return result
    __radd__=__add__
    def __neg__(self):
        return P({k:-v for k,v in self.items()})
    def __sub__(self,other):
        return self+(-P(other))
    def __rsub__(self,other):
        return (-self)+other
    def __mul__(self,other):
        result=P(0)
        for (k,j,n),x in self.items():
            for (l,i,m),y in P(other).items():
                if x and y:
                    t=(k+l,j+i,n+m)
                    result[t]=result.get(t,F(0))+x*y
        return result
    __rmul__=__mul__
    def __pow__(self,k):
        result=P(1)
        for _ in range(k):result=result*self
        return result

a=P({(1,0,0):F(1)})
b=P({(0,1,0):F(1)})
v=P({(0,0,1):F(1)})

@lru_cache(None)
def coefficients():
    ell,fn=zip(*(basis(k) for k in range(N+1)))
    print("Lag norms on scale",unit,[int(x*unit) for x in ell],flush=True)
    X=Y=R=S=T=U=L=M=W=P(0)
    for n in range(N+1):
        h=F(2*n+1,2**n*fac(n))
        for k in range(n+1):
            j=n-k
            t=P({(2*k,2*j,n):h*comb(2*n,2*k)})
            X+=t*ell[k]
            Y+=t*ell[j]
            R+=t*(fn[k]*fn[j]/15)
            if k:
                c=F(2*k+3,30*k)*fn[k]
                S+=P({(2*k-1,2*j+1,n):c*h*comb(2*n,2*k-1)})
            if j:
                c=F(2*j+3,30*j)*fn[j]
                T+=P({(2*k+1,2*j-1,n):c*h*comb(2*n,2*j-1)})
            U+=t*((2+F(3,2*k+1)+F(3,2*j+1)+F(7,(2*k+1)*(2*j+1)))/30)
            L+=t*F(2+3*(not k)+3*(not j)+2*(not n),30)
        M+=v**n*(1+(a-b)**(2*n+2))*F(2*n+3,6*2**n*fac(n))
        W+=v**n*h
    r=F(17,20)
    t=(2*N+3)*r**(N+1)/fac(N+1)
    q=F(2*N+5,2*N+3)*r/(N+2)
    assert t/(1-q)<tol
    return X,Y,R,S,T,U,L,M,W

@lru_cache(None)
def powers_v(v0,v1):
    d=degree_v
    return [[sum(F(comb(n,r)*comb(d-n,j-r),comb(d,j))*v0**(n-r)*v1**r
                 for r in range(max(0,j+n-d),min(n,j)+1))
             for n in range(d+1)] for j in range(d+1)]

@lru_cache(None)
def powers_b(h,k):
    d=degree_b
    assert h+k<=d
    return [(i,F(comb(d-h-k,i-k),comb(d,i))) for i in range(k,d-h+1)]

def bernstein(p,v0,v1):
    bcoeff=[[F(0)]*(degree_v+1) for i in range(degree_b+1)]
    for (h,k,n),x in p.items():
        if x:
            for i,c in powers_b(h,k):
                bcoeff[i][n]+=c*x
    # Round down on a signed scale only after the exact conversion.
    return [[(sum(x*y for x,y in zip(col,row))*unit)//1 for col in bcoeff] for row in powers_v(v0,v1)]

def comparisons(v0,v1):
    X,Y,R,S,T,U,L,M,W=coefficients()
    ov=1+v*F(1,3)
    qv=F('.226')*ov+F('.18')*(1+v*F(1,5))
    # Entries below are multiplied by a to clear the denominator of the third endpoint.
    for u,t,g,e in ((a**4,a*b**3,P(0),P(0)),
            (a**3*(a-b),P(0),4*a*a*b*b,4*a*b**3*F(1,3)),
            (a**3*(a-b)+a*a*b*b*F(1,3),b**4*F(1,3),4*a*a*b*b-4*a*b**3*F(1,3),P(0))):
        main=qv*a*M-ov*(X*u+Y*t+U*g-L*e+a*tol)
        cost=-a*ov*(W+tol)*F(1,2)
        polys=(main,cost,-ov*R*u,-ov*R*t,-ov*S*u,-ov*S*g,-ov*T*t,-ov*T*g)
        yield [bernstein(p,v0,v1) for p in polys]

def half(data):
    res=[]
    for w in data:
        left=[w[0]]
        right=[w[-1]]
        while len(w)>1:
            w=[(a+b)//2 for a,b in zip(w,w[1:])]
            left.append(w[0]);right.append(w[-1])
        res.append((left,right[::-1]))
    return tuple(zip(*res))

def subdivide(data):
    return tuple(zip(*(half(t) for t in data)))

def certified(tables,ratios,goal):
    p,q,r=[F(c,10**6) for c in ratios]
    assert min(p,q,r)>0 and goal>0
    weights=[F(1),goal,p,1/p,q,1/q,r,1/r]
    den=lcm(*(v.denominator for v in weights))
    mul=[int(den*v) for v in weights]
    val=min(sum(v*w for v,w in zip(mul,col)) for rows in zip(*tables) for col in zip(*rows))
    return val>=0

def bparts(tables,j):
    if not j:
        yield tables
        return
    for x in subdivide(tables):
        yield from bparts(x,j-1)

def range_checks(low,high,ratios):
    n=len(ratios)
    assert n==32
    val=[1000]*n
    for ncase,T in enumerate(comparisons(F(low,100),F(high,100))):
        for j,Z in enumerate(bparts(subdivide(T)[0],n.bit_length()-1)):
            lo,hi=0,100
            while hi>lo+1:
                mid=(lo+hi)//2
                if certified(Z,ratios[j],F(mid,1000)):
                    lo=mid
                else:
                    hi=mid
            val[j]=min(val[j],lo)
    print(low,high,'lower bounds on scale 1000',val,flush=True)
    return val

if __name__=='__main__':
    angles=[
        (2151, 1718, 798606),
        (5983, 7337, 1226237),
        (11011, 18465, 1676895),
        (16911, 37644, 2225952),
        (23145, 68899, 2976806),
        (28463, 118405, 4159857),
        (29766, 193091, 6486878),
        (22226, 284036, 12779000),
        (17042, 348489, 20447913),
        (19188, 370086, 19287014),
        (24609, 419927, 17063307),
        (31031, 472487, 15226084),
        (38588, 527988, 13682572),
        (47437, 586681, 12367486),
        (57759, 648842, 11233549),
        (69763, 714779, 10245681),
        (83694, 784833, 9377306),
        (99836, 859388, 8607922),
        (118522, 938870, 7921455),
        (140142, 1023757, 7305127),
        (165155, 1114580, 6748653),
        (194106, 1211935, 6243655),
        (227637, 1316482, 5783245),
        (266511, 1428957, 5361702),
        (311639, 1550166, 4974235),
        (364102, 1680990, 4616803),
        (425194, 1822370, 4285968),
        (496454, 1975287, 3978786),
        (579712, 2140716, 3692721),
        (677125, 2319544, 3425574),
        (791213, 2512436, 3175422),
        (924856, 2719614, 2940580)
    ]
    for v0,k0,k1 in ((90,46,46),(120,48,53)):
        val=range_checks(v0,170,angles)
        # Lower bounds for the integral against any nonnegative decreasing
        # weight, or against one with an extra factor (1-2b)^2.
        linear=cubic=0
        for i,t in enumerate(val):
            linear+=t-k0
            cubic+=(t-k1)*((32-i)**3-(31-i)**3)
            assert linear>=0 and cubic>=0
        print("Uniform gain",k0,"and quadratic-weight gain",k1,"in units of .001.")
    print("All two-loop comparisons passed.")
