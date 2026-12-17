"""Bernstein check for the traceless two-pair bound with the fourth moment.
The bivariate polynomials are generated over exact fractions.
"""
from fractions import Fraction as R
from math import comb

if not __debug__:
    raise RuntimeError("Assertions required.")


class P(dict):
    """Bivariate polynomial, with keys equal to pairs of powers."""
    def __init__(self,v=0):
        super().__init__(v if isinstance(v,dict) else {(0,0):R(v)})
    def __add__(self,other):
        q=P(self)
        for key,v in P(other).items():
            q[key]=q.get(key,R(0))+v
        return q
    __radd__=__add__
    def __neg__(self):
        return P({key:-v for key,v in self.items()})
    def __sub__(self,other):
        return self+(-P(other))
    def __rsub__(self,other):
        return P(other)+(-self)
    def __mul__(self,other):
        q=P()
        for (i,j),a in self.items():
            for (k,l),b in P(other).items():
                key=(i+k,j+l)
                q[key]=q.get(key,R(0))+a*b
        return q
    __rmul__=__mul__
    def __pow__(self,n):
        p=P(1)
        for _ in range(n):
            p=p*self
        return p


def bernstein(p):
    nx=max(i for i,j in p)
    ny=max(j for i,j in p)
    return [[sum(c*R(comb(i,k)*comb(j,l),comb(nx,k)*comb(ny,l))
                 for (k,l),c in p.items() if k<=i and l<=j)
             for j in range(ny+1)] for i in range(nx+1)]


def half(w):
    a,b=[w[0]],[w[-1]]
    while len(w)>1:
        w=[(u+v)/2 for u,v in zip(w,w[1:])]
        a.append(w[0])
        b.append(w[-1])
    return a,b[::-1]


def certify(B,depth=0):
    if min(map(min,B))>=0:
        return 1,depth
    assert depth<22
    left,right=zip(*(half(row) for row in B))
    n,d=certify(list(zip(*left)),depth+1)
    m,e=certify(list(zip(*right)),depth+1)
    return n+m,max(d,e)


def main():
    c=R('.406')
    b=R('.18')
    assert 24*b*(c-b)*(1+c*c)>1
    r=P({(1,0):R(1)})
    v=P({(0,1):R(1)})
    p=(c-b)*(1+r*r)
    q=b*(1+6*r*r+r**4)
    for k in (P(0),2*r-c*(1+r*r)):
        a=c*(1+r**3)+r*(1-R(1,3)*r)*k
        # The basic expression after division by x^2 is p-x*a+x^2*q.
        d=1+r
        basic=p*d*d-v*d*a+v*v*q
        # In case I x=v/(1+2r), tail mass f/d, t=r.
        d=1+2*r
        f=d-v*(1+r)
        first=v*(p*d*d-v*d*a+v*v*q)
        first+=f*r*((c-b)*d*d+6*b*v*v*(1+r*r))-f*v*d*(2*r-c)
        # In case II x=1/(1+r+t), tail mass t/d, t=r*v.
        t=r*v
        d=1+r+t
        second=p*d*d-d*a+q
        second+=t*t*((c-b)*d*d+6*b*(1+r*r))-t*d*(2*t-c)
        for name,poly in [('basic',basic),('case I',first),('case II',second)]:
            count,depth=certify(bernstein(poly))
            print(name, 'number of boxes',count, 'largest depth',depth)
    print('Fourth moment gain verified.')


if __name__=='__main__':
    main()
