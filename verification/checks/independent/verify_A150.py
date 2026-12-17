"""Check the polynomial and 100 closed boxes in A150, Sections 3 and 5.

Only standard Python integers are needed. Neither SymPy nor the subdivision
search is used. The JSON file supplies untrusted candidate data.
"""
from functools import lru_cache
from itertools import product
import json
from math import comb, factorial
from pathlib import Path


def require(value, message):
    if not value:
        raise ArithmeticError(message)


def polynomial(x, a, r):
    """Direct evaluation, including the indicated directional derivatives."""
    y, z, h = 1-a, 1-2*a, 1+x
    dx, da, dr = x*(1+y), a*(r-y), r*(2-r)
    dz = -2*da
    P = a*a*(12*(r-2)**2 + 24 - 12*x*(y*r*r+2*y+4)) + 6*x*x*(y**4+2)
    u = 20*z*r - 3*(r-1)
    v = 8 + 11*z - 9*z*z
    N = x*a*u + x*x*v
    dN = ((a*dx + x*da)*u + x*a*(20*r*dz + (20*z-3)*dr)
          + 2*x*dx*v + x*x*(11-18*z)*dz)
    J = a*a + x*x*(15-8*z*z)
    dJ = 2*a*da + 2*x*dx*(15-8*z*z) - 16*x*x*z*dz
    M = (64*h*h*P - 16*h*h*(x*x+a*a)
         - 16*h*(dN + (x+2*y-3)*N) + 16*N*dx - x*x*(20*z-3)**2)
    D = 4*h*(dJ + (x+2*y-1)*J) - 8*J*dx - 5*h*h*N
    return 5*h*h*J*M - D*D


def identify(terms):
    # M and D have coordinatewise degrees at most (4,4,2) and (4,3,1).
    # Thus Q has degrees at most (8,6,2), so grid equality is polynomial equality.
    require(len(terms) == 109, "wrong term count")
    seen = set()
    for i,j,k,c in terms:
        require(all(type(u) is int for u in (i,j,k,c)), "noninteger data")
        require(0 <= i <= 8 and 0 <= j <= 6 and 0 <= k <= 2 and 4 <= i+j <= 14,
                "invalid exponents")
        require((i,j,k) not in seen and c != 0, "repeated or zero term")
        seen.add((i,j,k))
    for x,a,r in product(range(9),range(7),range(3)):
        val = sum(c*x**i*a**j*r**k for i,j,k,c in terms)
        require(val == polynomial(x,a,r), "grid identity failed")


def partition(paths):
    require(len(paths) == len(set(paths)), "duplicate leaf")
    # Recursively require BOTH children at every nonleaf, including the root.
    def descend(prefix, keys, intervals):
        require(keys, "gap at "+prefix)
        if prefix in keys:
            require(len(keys) == 1, "nested leaves")
            yield intervals
            return
        axis = len(prefix) % 3
        lo, den = intervals[axis]
        for u in (0,1):
            nxt = prefix + str(u)
            cell = list(intervals)
            cell[axis] = 2*lo+u, 2*den
            yield from descend(nxt, [t for t in keys if t.startswith(nxt)], cell)
    require(all(isinstance(p,str) and set(p) <= {"0","1"} for p in paths),
            "nonbinary address")
    return descend("", paths, [(0,1)]*3)


@lru_cache(None)
def matrix(n, low, den, rho):
    # On this cell t maps to (b + d*t)/den. The power t^j has Bernstein
    # coefficient C(h,j)/C(n,j) at index h in degree n. Multiply each
    # entry by the same positive integer n! den^n.
    b,d = (4*low-den,4) if rho else (low,1)
    return [[den**(n-m) * sum(
        comb(m,j)*b**(m-j)*d**j*comb(h,j)*factorial(j)*factorial(n-j)
        for j in range(min(m,h)+1)) for m in range(n+1)] for h in range(n+1)]


def positive(poly, degrees, cell):
    # Direct affine substitution on a leaf, independent of the other leaves.
    for axis,n in enumerate(degrees):
        mat = matrix(n, *cell[axis], axis==2)
        nxt = {}
        for idx,c in poly.items():
            for h in range(n+1):
                key = idx[:axis]+(h,)+idx[axis+1:]
                nxt[key] = nxt.get(key,0)+c*mat[h][idx[axis]]
        poly = nxt
    nx,ny,nz = degrees
    require(len(poly)==(nx+1)*(ny+1)*(nz+1) and min(poly.values())>0,
            "Bernstein positivity failed at "+repr(cell))


def main():
    cert = json.loads(Path(__file__).with_name("A150.json").read_text())
    terms,trees = cert["terms"],cert["leaves"]
    identify(terms)
    print("A150. Polynomial identity verified on a determining grid of 189 points.")
    require(len(trees)==3, "wrong chart count")
    for row,(deg,leaves,depth) in enumerate([((8,10,2),29,6),((10,6,2),34,9),((8,6,2),37,9)]):
        paths = trees[row]
        require(len(paths)==leaves and max(map(len,paths))==depth, "wrong tree size")
        poly = {}
        for i,j,k,c in terms:
            key = [(i,i+j-4,k),(i+j-4,j,k),(8-i,j,k)][row]
            require(all(0<=v<=n for v,n in zip(key,deg)) and key not in poly,
                    "invalid change of variables")
            poly[key] = c
        for cell in partition(paths):
            positive(poly,deg,cell)
        print(f"Chart {row+1}. {leaves} leaves, depth {depth}, all coefficients positive.")
    print("Complete cover, 100 leaves.")


if __name__ == "__main__":
    main()
