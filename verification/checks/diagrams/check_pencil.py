#!/usr/bin/env python3
"""Exact two- and three-site checks for the reflected Gaussian pencil."""
import csv
from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product
from functools import cache
from math import comb, factorial, gcd, prod
from pathlib import Path

PLACES = 13
SCALE = 10**PLACES
OUT = Path(__file__).resolve().parent


@cache
def gauss(i):
    return prod(range(1, 2*i, 2))


def index_set(n, d):
    if n == 2:
        return [(i, 0) for i in range(d//2+1)]
    return [(s-j, j) for s in range(d//2+1) for j in range(s+1)]


def weighted_moments(n, r, beta, d):
    """Scaled E[Y_r X^(2I) T^J], X normal, T independent mean-one exponential."""
    if n == 2:
        denominator = 4 * 32**r * factorial(2*r)
        coeff = [(3+9**k)*beta**(2*k)*32**(r-k)*(factorial(2*r)//factorial(2*k))
                 for k in range(r+1)]
        return denominator, {(i,0):sum(a*gauss(i+k) for k,a in enumerate(coeff))
                             for i in range(d+1)}
    assert n == 3
    denominator = 2 * 16**r * factorial(2*r)
    powers = [beta**(2*k) for k in range(r+1)]
    sums = [[0]*(r+1) for _ in range(d+1)]
    for a in range(r+1):
        for b in range(r-a+1):
            divisor = 16**a * 4**b * factorial(2*a) * factorial(2*b) * (2 if b else 1)
            c, rem = divmod(denominator, divisor)
            assert rem == 0
            base = c*powers[a+b]*factorial(b)
            for j in range(d+1):
                sums[j][a] += base
                base *= b+j+1
    return denominator, {(i,j):sum(gauss(i+a)*c for a,c in enumerate(sums[j]))
                         for i,j in index_set(n,2*d)}


def basis(i, j):
    """Integer coefficients of He_(2i)(X) (-1)^j j! L_j(T)."""
    out = {}
    for a in range(i+1):
        he = (-1)**(i-a)*(factorial(2*i)//(2**(i-a)*factorial(i-a)*factorial(2*a)))
        for b in range(j+1):
            lag = (-1)**(b+j)*comb(j,b)*(factorial(j)//factorial(b))
            out[a,b] = he*lag
    return out


def form(u, v, moments):
    return sum(x*y*moments[a+c,b+e] for (a,b),x in u.items() for (c,e),y in v.items())


def build(n, beta, r, d):
    denom, weighted = weighted_moments(n,r,beta,d)
    index = index_set(n,d)
    polys = [basis(i,j) for i,j in index]
    gram = [factorial(2*i)*factorial(j)**2 for i,j in index]
    ordinary = {(i,j):gauss(i)*factorial(j) for i,j in index_set(n,2*d)}
    w = [[0]*len(index) for _ in index]
    for i,u in enumerate(polys):
        for j in range(i+1):
            assert form(u,polys[j],ordinary) == (gram[i] if i==j else 0)
            w[i][j] = w[j][i] = form(u,polys[j],weighted)
    if n == 2:
        # Independent multiplication by X via the infinite Jacobi recurrence.
        for j in range(len(index)):
            v = [0]*(2*j)+[1]
            col = [0]*len(index)
            for k in range(r+1):
                h = (3+9**k)*beta**(2*k)*32**(r-k)*(factorial(2*r)//factorial(2*k))
                for i in range(min(len(index),j+k+1)):
                    col[i] += gram[i]*h*v[2*i]
                for _ in range(2):
                    dest = [0]*(len(v)+1)
                    for a,x in enumerate(v):
                        dest[a+1] += x
                        if a:
                            dest[a-1] += a*x
                    v = dest
            assert col == [row[j] for row in w]
    common = gcd(denom,*(x for row in w for x in row))
    return denom//common, gram, [[x//common for x in row] for row in w]



@cache
def wick_plane(p):
    """Wick moment for the plane covariance 3I-11^T, including repeated indices."""
    if not p:
        return 1
    return sum((3*int(p[0]==p[t])-1)*wick_plane(p[1:t]+p[t+1:]) for t in range(1,len(p)))


@cache
def projected_monomial(u):
    """Conditional expectation of a monomial in the three original bonds given X,T."""
    assert sum(u)%2 == 0
    l = sum(u)//2
    weight = [0]*(l+1)
    for a,b,c in product(*(range(x+1) for x in u)):
        if (a+b+c)%2 == 0:
            h = (a+b+c)//2
            counts = comb(u[0],a)*comb(u[1],b)*comb(u[2],c)
            weight[h] += counts*wick_plane((0,)*a+(1,)*b+(2,)*c)
    return {(l-h,h):Fraction(x,3**l*factorial(h)) for h,x in enumerate(weight) if x}


@cache
def pair_he(u, v):
    a = [0]*(u+v+1)
    for i in range(u//2+1):
        for j in range(v//2+1):
            mul = 2**(i+j)*factorial(i)*factorial(j)*factorial(u-2*i)*factorial(v-2*j)
            a[u+v-2*i-2*j] += (-1)**(i+j)*(factorial(u)*factorial(v)//mul)
    return tuple((p,x) for p,x in enumerate(a) if x)


@cache
def projected_orbit(row, col):
    """Project a fixed representative times a whole Hermite orbit sum."""
    out = defaultdict(Fraction)
    for rep in sorted(set(permutations(col))):
        for terms in product(*(pair_he(x,y) for x,y in zip(row,rep))):
            u = tuple(pair[0] for pair in terms)
            factor = prod(pair[1] for pair in terms)
            for key, value in projected_monomial(u).items():
                out[key] += factor*value
    return {key:x for key,x in out.items() if x}


def orbit_pencil(beta,r,d):
    # For three sites the site group induces the full permutation group of the edges.
    index = sorted((p for p in product(range(d+1),repeat=3)
                    if p[0]>=p[1]>=p[2] and sum(p)<=d and sum(p)%2==0),
                   key=lambda p:(sum(p),p))
    denom,weighted = weighted_moments(3,r,beta,d)
    ordinary = {(i,j):gauss(i)*factorial(j) for i,j in index_set(3,2*d)}
    sizes = [len(set(permutations(p))) for p in index]
    gram = [size*prod(factorial(x) for x in p) for size,p in zip(sizes,index)]
    # Multiply representative-row columns by orbit sizes to recover a symmetric form.
    w = []
    for i,p in enumerate(index):
        entries = []
        for j,q in enumerate(index):
            projected = projected_orbit(p,q)
            ordinary_entry = sizes[i]*sum(c*ordinary[key] for key,c in projected.items())
            assert ordinary_entry == (gram[i] if i==j else 0)
            numerator = sizes[i]*sum(c*weighted[key] for key,c in projected.items())
            assert numerator.denominator == 1
            entries.append(numerator.numerator)
        w.append(entries)
    assert all(w[i][j]==w[j][i] for i in range(len(w)) for j in range(i))
    return denom,gram,w,[sum(p) for p in index]


def pencil_sign(denom, gram, w, m, t):
    """Exact inertia sign with the constant row eliminated last, t in units of 10^-PLACES."""
    order = list(range(1,m))+[0]
    a = [[SCALE*w[i][j] for j in order] for i in order]
    for i,k in enumerate(order):
        a[i][i] += t*denom*gram[k]*(1 if k else -1)
    # Fraction-free symmetric elimination. Every nonconstant pivot is positive.
    previous = 1
    for i in range(m-1):
        pivot = a[i][i]
        assert pivot > 0
        for j in range(i+1,m):
            for k in range(j,m):
                num = pivot*a[j][k]-a[i][j]*a[i][k]
                a[j][k], rem = divmod(num,previous)
                assert not rem
        previous = pivot
    return (a[-1][-1]>0)-(a[-1][-1]<0)


def bracket(denom, gram, w, m):
    lo = 0
    hi = (w[0][0]*SCALE)//denom + 1
    while hi - lo > 1:
        mid = (hi+lo)//2
        if pencil_sign(denom,gram,w,m,mid) >= 0:
            lo = mid
        else:
            hi = mid
    assert pencil_sign(denom,gram,w,m,lo) >= 0
    assert pencil_sign(denom,gram,w,m,hi) == -1
    assert lo >= SCALE and (hi-lo)*10**13 <= lo
    return lo,hi


def decimal(t):
    return f"{t//SCALE}.{t%SCALE:0{PLACES}d}"


def check_three_swaps():
    """Direct 8 by 8 exchange powers, including degenerate directions."""
    perms = []
    for i,j in ((0,1),(0,2),(1,2)):
        mask = (1<<i)|(1<<j)
        perms.append([x^mask if ((x>>i)^(x>>j))&1 else x for x in range(8)])
    for bonds in ((1,1,1),(1,0,0),(1,-1,0),(1,-2,3),(-3,-4,2)):
        s = sum(bonds)
        q = (3*sum(x*x for x in bonds)-s*s)//2
        previous, current = 1,-s
        a = [[int(i==j) for j in range(8)] for i in range(8)]
        for ell in range(1,391):
            a = [[2*sum(g*a[p[i]][j] for g,p in zip(bonds,perms))-s*a[i][j]
                  for j in range(8)] for i in range(8)]
            assert sum(a[i][i] for i in range(8)) == 4*(s**ell+current)
            previous,current = current,-2*s*current-(s*s-4*q)*previous


def main():
    check_three_swaps()
    rows = []
    for n,degrees in [(2,[0,2,4,8,12]),(3,[0,2,4,6])]:
        for beta in (1,4,8):
            r = n*(1+beta**2)
            denom,gram,w = build(n,beta,r,max(degrees))
            if n == 3:
                D,T,W,degs = orbit_pencil(beta,r,max(degrees))
            prior = None
            for d in degrees:
                m = len(index_set(n,d))
                lo,hi = bracket(denom,gram,w,m)
                if d == 0:
                    assert lo*denom <= SCALE*w[0][0] < hi*denom
                if prior is not None:
                    assert hi < prior
                prior = lo
                orbit_dim = m
                if n == 3:
                    orbit_dim = sum(x<=d for x in degs)
                    assert pencil_sign(D,T,W,orbit_dim,lo) >= 0
                    assert pencil_sign(D,T,W,orbit_dim,hi) == -1
                rows.append((n,beta,r,d,m,orbit_dim,decimal(lo),decimal(hi)))
            print(f"n={n}, beta={beta}, r={r}, {len(degrees)} exact brackets",flush=True)
    with (OUT/"pencil_checks.tsv").open("w",encoding="utf-8",newline="") as fp:
        writer = csv.writer(fp,delimiter="\t",lineterminator="\n")
        writer.writerow(["n","beta","r","d","reduced_dimension","orbit_dimension","lambda_lower","lambda_upper"])
        writer.writerows(rows)
    print(f"Certified {len(rows)} intervals of relative width at most 1e-13.")


if __name__ == "__main__":
    main()
