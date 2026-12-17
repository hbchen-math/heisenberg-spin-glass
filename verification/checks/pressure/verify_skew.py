"""Exact polynomial integral for P184.  Python 3.9+."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("run with assertions enabled")

def kernel(sign):
    h=F(117,200)
    assert (1-h/2)**2>F(1,2)
    p={(1,0):F(29,24)-1,(1,1):F(7,12)+2*h,(0,1):F(1),(2,0):-h,(0,2):-h}
    for i,c in enumerate((F(1,2),F(-2))):
        for j,d in enumerate((F(1,2),F(-2))):
            for k,l in ((0,0),(0,1),(1,0)):
                m=i+k,j+l
                p[m]=p.get(m,0)+sign*c*d/4
    return p

def triangle(a,b,i,j):
    # a <= x <= y <= b
    return ((b**(i+j+2)-a**(i+j+2))/(i+j+2)-a**(i+1)*(b**(j+1)-a**(j+1))/(j+1))/(i+1)

def rect(a,b,c,d,i,j):
    return (b**(i+1)-a**(i+1))*(d**(j+1)-c**(j+1))/((i+1)*(j+1))

def integral(sign,i,j):
    q=F(1,4)
    if sign==1:
        return triangle(0,q,i,j)+triangle(q,2*q,i,j)
    return rect(0,q,q,2*q,i,j)

ans=0
for sign in (+1,-1):
    p=kernel(sign)
    ans+=sum(8*u*v*integral(sign,i+k,j+l) for (i,j),u in p.items() for (k,l),v in p.items())
print("Squared Hilbert-Schmidt bound",ans)
assert ans<F(435,1000)**2
print("All checks passed.")
