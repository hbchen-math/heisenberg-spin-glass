"""Verify the scalar angular bound. Python 3 with assertions. No third party imports."""
from fractions import Fraction as Q
from math import factorial, comb

if not __debug__:
    raise RuntimeError("run without -O")

def mul(x,y):
    out=[Q(0)]*(len(x)+len(y)-1)
    for i,v in enumerate(x):
        for j,w in enumerate(y):
            out[i+j]+=v*w
    return out

h=[Q(70,1000),Q(30,1000),Q(17,1000),Q(12,1000)]
u,v,C=Q(".1632"),Q(".00705"),Q("2.4")
r=[Q("39.48")*i*i for i in range(1,5)]
def prod(skip=None):
    p=[Q(1)]
    for i,a in enumerate(r):
        if i!=skip:
            p=mul(p,[a,Q(1)])
    return p

# y=x^2.  Multiply by P(y) cosh(x/2).
def base(j):
    a=Q(2*j,2*j+1)
    return a+v*4*(2*j)*(2*j-1)-u*4*j
def coefficient(j):
    return Q(1,4**j*factorial(2*j))

# base(j) is nonnegative for all j>=8, by inspecting its last two terms.
assert v*2*(2*8-1)>u
p=prod()
m=40
c=mul(p,[coefficient(j)*base(j) for j in range(m+1)])
for i,w in enumerate(h):
    f=mul(prod(i),[coefficient(j)*8*C*w*4*j for j in range(m+1)])
    for j,x in enumerate(f):
        c[j]+=x
assert c[0]==0
c=c[1:]
n=len(c)-1
print("negative coefficients", [j for j,x in enumerate(c) if x<0])


def certify(a,b,depth=0):
    # Bernstein coefficients on [a,b] by translation and degree elevation
    t=[sum(c[i]*comb(i,j)*a**(i-j) for i in range(j,n+1))*(b-a)**j for j in range(n+1)]
    if all(sum(t[j]*Q(comb(i,j),comb(n,j)) for j in range(i+1))>0 for i in range(n+1)):
        print("Bernstein positive",a,b)
        return
    assert depth<12 and sum(x*a**j for j,x in enumerate(c))>0,(a,b)
    mid=(a+b)/2
    certify(a,mid,depth+1)
    certify(mid,b,depth+1)
certify(Q(0),Q(24**2))
assert v*24>u and v*24**2>u*24+Q(2,24)-1
print("spectral inequality passed")


a=1/Q(".406")
def certify_candidate(u,v,C,s0,s1):
    for y in [a,s1]:
        assert 1+8*u*y-24*v*y*y>4*u*s1/3
    assert 4*u-24*v*a>0
    for s in [s0,s1]:
        assert 4*u*s-8*v*s*s*Q(".16")>=C
    b=(a+4*u*a*a-8*v*a**3)/s1-8*v*s1-1-2*C*sum(t*t for t in h)
    worst=Q(1)
    for i in range(3000):
        l,r=Q(i,9000),Q(i+1,9000)
        H=sum((3*l)**j/Q(2*j-1) for j in range(1,19))
        w=max(Q(0),a*r-H/3)
        test=b-(4*u-24*v*a+16*v*s1*r)*w
        worst=min(worst,test)
    print("lower bound in millionths",int(worst*10**6))
    assert worst>Q(".002")
certify_candidate(Q(".149"),Q(".007"),Q(0),a,Q(4))
certify_candidate(u,v,C,Q(4),Q(500,121))

