#!/usr/bin/env python3
"""Recover exact b_{n,k} and test finite Hausdorff differences."""
from fractions import Fraction as F
from math import factorial, prod
from check_wick import OUT, falling, write_table


def transform_table(L, n):
    d = n*(n-1)//2
    m = max(j for j,v in L)
    result = [F(0)]*m
    # p encodes atanh(z) / z with index counting the powers of z^2
    p = [F(1,2*j+1) for j in range(m)]
    def conv(a,b):
        return [sum(a[l]*b[j-l] for l in range(j+1)) for j in range(m)]
    a = p
    p2 = conv(p,p)
    for j in range(1,m+1):
        D = sum(falling(n,v)*L.get((j,v),0) for v in range(2,j+2))
        factor = F(D, (8*d)**j * factorial(2*j-1)*prod(d+2*l for l in range(j)))
        for k in range(j,m+1):
            result[k-1] += factor*a[k-j]
        a = conv(a,p2)
    return result


def main():
    L = {}
    with (OUT/"wick_connected.tsv").open(encoding="utf-8") as source:
        next(source)
        for line in source:
            j,v,c = map(int,line.split())
            L[j,v] = c
    rows = []
    checks = 0
    for n in [2,3,4,5,10,100,1000]:
        b = transform_table(L,n)
        assert b[0] == F(3,2*n*(n-1))
        if n == 2:
            assert all(x==F(3,4**k) for k,x in enumerate(b,1))
        assert sum(b) <= 1
        rows.extend((n,k,x.numerator,x.denominator) for k,x in enumerate(b,1))
        while b:
            assert min(b) >= 0
            checks += len(b)
            b = [x-y for x,y in zip(b,b[1:])]
    write_table("wick_positive.tsv",["n","k","numerator","denominator"],rows)
    print(f"Passed {checks} finite-difference checks, including {len(rows)} coefficient tests.")


if __name__ == "__main__":
    main()
