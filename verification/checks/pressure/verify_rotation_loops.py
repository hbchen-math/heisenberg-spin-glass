#!/usr/bin/env python3
"""Exact checks for the loop bounds in P163.
Run with Python 3.9 or newer and optimization off. No external libraries.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import factorial as fac, comb, prod, isqrt, lcm

def partitions(n,top=100):
    if not n:
        yield ()
    for j in range(min(n,top),0,-1):
        for p in partitions(n-j,j):
            yield (j,)+p

def matchings(v):
    if not v:
        yield ()
    for j in range(1,len(v)):
        for tail in matchings(v[1:j]+v[j+1:]):
            yield ((v[0],v[j]),)+tail

def canonical(p,m):
    word={x:j for j,pair in enumerate(m) for x in pair}
    cycles=[]
    for i,d in enumerate(p):
        seq=tuple(word[sum(p[:i])+j] for j in range(d))
        if any(a==b for a,b in zip(seq,seq[1:]+seq[:1])):
            return None
        cycles.append(seq)
    # One relabeling, arbitrary rotations and reversals, sorted loops.
    def rotate(c,r):
        w=tuple(r[a] for a in c)
        return min(l[i:]+l[:i] for l in (w,w[::-1]) for i in range(len(w)))
    return min(tuple(sorted(rotate(c,r) for c in cycles)) for r in permutations(range(len(m))))

# Two nonzero entries (axis,axis,sign) per basis matrix. Axes 1,2,3.
B=[((1,1,1),(2,2,-1)),((2,2,1),(3,3,-1))]
B+=[((a,b,1),(b,a,1)) for a,b in ((1,2),(1,3),(2,3))]

def contractions(pattern,k):
    positions=[[] for _ in range(k)]
    flat=sum(pattern,())
    for j,r in enumerate(flat):
        positions[r].append(j)
    # Normalized traces are 0 or powers of i. XOR multiplies the
    # Pauli labels modulo phase, with 0 denoting the identity.
    for matrices in product(B,repeat=k):
        value=0
        for entries in product(*matrices):
            cols=[0]*(2*k)
            sign=1
            for (i,j),(a,b,s) in zip(positions,entries):
                cols[i],cols[j]=a,b
                sign*=s
            phase=t=0
            for cycle in pattern:
                a=0
                for _ in cycle:
                    b=cols[t]
                    t+=1
                    if a and a!=b:
                        phase+=1 if (b-a)%3==1 else -1
                    a=a^b
                if a:
                    break
            else:
                assert phase%2==0
                value+=sign if phase%4==0 else -sign
        yield value

@lru_cache(None)
def trace(mats):
    return sum(prod(e[2] for e in a) for a in product(*mats)
               if all(a[i][1]==a[(i+1)%len(a)][0] for i in range(len(a))))

def candidates(k):
    if k==3:
        yield tuple(trace(t) for t in product(B,repeat=3)),F(1,6)
        return
    # P, Q, J, K and their squared upper bounds
    for r in permutations([1,2,3]):
        rows=[]
        for mats in product(B,repeat=4):
            a,b,c,d=[mats[i] for i in (0,)+r]
            p=trace((a,b))*trace((c,d))
            q=trace((a,b,c,d))
            s=trace((a,b,d,c))
            rows.append((p,q,p+q-s,p-q-s))
        yield from zip(zip(*rows),(F(1),F(1,4),F(1),F(4,9)))

def tensor_table(k):
    ans={}
    test=list(candidates(k))
    for p in partitions(2*k):
        if 1 in p:
            continue
        count=Counter(canonical(p,m) for m in matchings(tuple(range(2*k))))
        tot=sum(count.values())
        assert tot==prod(range(1,2*k,2))
        sq=F(0)
        for pattern,n in count.items():
            if pattern is None:
                continue
            tensor=tuple(contractions(pattern,k))
            hits=[]
            for base,weight in test:
                i=next(j for j,x in enumerate(base) if x)
                scale=F(tensor[i],base[i])
                if all(x*scale.denominator==y*scale.numerator for x,y in zip(tensor,base)):
                    hits.append(scale*scale*weight)
            assert hits,(p,pattern)
            sq+=n*min(hits)
        ans[p]=sq/tot
    print("Averaged squared contraction bounds for",k,"pairs",ans)
    return ans

def variance_base():
    # E W_1^2, expanded into products of power sums S_j. Obtain its
    # coefficient divided by the corresponding multinomial coefficient.
    a,b,c=F(1,30),F(2,3)*(F(1,30)+F(1,140)),F(4,9)*(F(1,30)+F(2,140)+F(1,630))
    terms=[(256*a-64,(6,2,2)),(-512*b+F(512,3),(8,2)),(256*c-F(1024,9),(10,)),
           (F(64),(3,3,2,2)),(-F(512,3),(5,3,2)),(F(512,9),(7,3)),(F(512,9),(5,5))]
    def mon(q,p):
        if not q:
            return int(not p)
        return sum(mon(q[1:],p[:j]+((d-q[0],) if d>q[0] else ())+p[j+1:])
                   for j,d in enumerate(p) if d>=q[0])
    return {p:sum(k*mon(q,p) for k,q in terms)*prod(fac(x) for x in p)/fac(10)
            for p in partitions(10)}

def mean_sq(p):
    # The square of (8/15) E (sum x_i sign_i)^6 at degree 12.
    if any(d%2 for d in p):
        return F(0)
    good=sum(prod(comb(d,a) for d,a in zip(p,u))
             for u in product(*(range(0,d+1,2) for d in p)) if sum(u)==6)
    return F(64*good,225*comb(12,6))

def elevate(values,n):
    def coeff(p):
        z=0
        for j,x in enumerate(p):
            q=p[:j]+((x-1,) if x>1 else ())+p[j+1:]
            z+=x*values.get(tuple(sorted(q,reverse=True)),0)
        return z
    return {p:coeff(p) for p in partitions(n)}

def compare(n0,V,nmax,target,variance=False):
    # Degree elevation. At degree n, compare with the probability
    # that four sampled positions have equal labels in both pairs.
    if variance:
        for n in [11,12]:
            V={p:z/n for p,z in elevate(V,n).items()}
        V={p:z-mean_sq(p) for p,z in V.items()}
        n0=12
    den=lcm(*(z.denominator for z in V.values()))
    V={p:int(z*den) for p,z in V.items()}
    for n in range(n0+1,nmax+1):
        V=elevate(V,n)
        den*=n
    worst=F(0)
    for p,z in V.items():
        P=sum(d*(d-1) for d in p)**2-sum(d*(d-1)*(4*d-6) for d in p)
        assert P>=0
        if P==0:
            assert z<=0
        else:
            worst=max(worst,F(z*fac(nmax),P*den*fac(nmax-4)))
    print("At degree",nmax,"largest ratio",worst,"<=",target)
    assert worst<=target

def quadratic():
    # The function of x is affine, for x in [y,1-y].
    c=F(406,1000)
    for j in range(2000):
        a,b=F(j,4000),F(j+1,4000)
        # sin(pi y)/(pi y) is decreasing. Use 3.14159<pi
        # in the argument followed by the alternating series.
        t=F(314159,100000)*a
        s=sum((-1)**k*t**(2*k)/fac(2*k+1) for k in range(5))
        assert 0<s<=1
        for x in [b,1-a]:
            assert (1-c)*(x*b+b*(1-x)*s*s)-c*(x+a-F(1,4000))/2 < F(27,1000)
    print("Two-loop quadratic inequality checked")

def closing():
    # v = g z / (7/4). Upper bounds at the right endpoint,
    # lower bounds at the left. Both sides divided by lambda z^2/4.
    L=F(49,16)
    T=F(1965,1000)
    W=F(193,1000)
    margin=F(1)
    def root(x):
        return F(isqrt(10**16*x.numerator//x.denominator)+1,10**8)
    assert F(1633,1000)**2>F(8,3)
    for j in range(447):
        a,b=F(j,1000),F(j+1,1000)
        base=F(379,1000)*T+F(27,1000)*L
        cubic=F(91,100)
        if a>W:
            u=1-(W/a)**2
            if u>=F(49,100):
                cubic=min(cubic,F(218,1000)*u*root(u)+F(3,10)*u*W/a+
                          F(91,100)*(1-u)*root(1+2*u))
        cost=base+L*T*b*cubic/12+L*L*T*b*b*F(184,100)/96
        w=L*b*F(1633,2000)
        assert w<2
        tail=sum(w**k/fac(k) for k in range(5,11))+w**11/fac(11)/(1-w/12)
        cost+=F(46,100)*tail/(L*b*b/4)
        q=L*a*a/4
        margin=min(margin,1+q/2+q*q/6-cost)
    assert margin>0
    print("Lower bound on normalized margin",margin*10**6//1,"/ 1000000")

def main():
    if not __debug__:
        raise RuntimeError("Run without -O or -OO")
    quadratic()
    compare(6,tensor_table(3),28,F(91,100)**2)
    compare(8,tensor_table(4),24,F(184,100)**2)
    compare(10,variance_base(),20,F(6,100),True)
    closing()
    print("All checks passed")

if __name__=="__main__":
    main()
