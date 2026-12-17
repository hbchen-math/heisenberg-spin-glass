#!/usr/bin/env python3
"""Exact connected covariance multigraphs for N018."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod
import argparse
from check_wick import literal_diagrams, check_independent, write_table


def canonical(graph):
    """Canonical labelling and the order of the vertex automorphism group."""
    n = max(max(e) for e in graph) + 1
    mult = Counter(graph)
    # Refine the vertex classes by the incident multiplicities.
    classes = defaultdict(list)
    for i in range(n):
        classes[tuple(sorted(t for e,t in mult.items() if i in e))].append(i)
    groups = [classes[p] for p in sorted(classes)]
    best = None
    count = 0
    for parts in product(*(permutations(g) for g in groups)):
        ren = {v: a for a, v in enumerate(sum(parts, ()))}
        key = tuple(sorted(tuple(sorted((ren[i], ren[j]))) for i,j in graph))
        if best is None or key < best:
            best, count = key, 1
        elif key == best:
            count += 1
    return best, count


def extend(graphs):
    out = {}
    for g in graphs:
        v = max(max(e) for e in g) + 1
        for i, j in combinations(range(v+1),2):
            key, aut = canonical(g+((i,j),))
            out[key] = aut
    return out


def graph_series(graph):
    """Return degree (2h_e) derivative of normalized trace, r=0,...,k."""
    k = len(graph)
    v = max(max(e) for e in graph)+1
    mult = Counter(graph)
    bonds = [(1<<i) | (1<<j) for i,j in mult]
    target = tuple(2*t for t in mult.values())

    # X^x Z^z strings, low v bits denote x, high v bits denote z.
    @cache
    def coeff(m):
        if not any(m):
            return {0:1}
        out = defaultdict(int)
        for pos,c in enumerate(m):
            if not c:
                continue
            u = m[:pos]+(c-1,)+m[pos+1:]
            d = bonds[pos]
            z = d << v
            for key,a in coeff(u).items():
                val = -a if (key & d).bit_count() & 1 else a
                out[key^d] += a
                out[key^z] += val
                out[key^d^z] -= val
        return {x:a for x,a in out.items() if a}

    @cache
    def traced(m):
        degree = sum(m)
        if degree <= k:
            return coeff(m).get(0,0)
        answer = 0
        for sub in product(*(range(x+1) for x in m)):
            if sum(sub) != degree//2:
                continue
            left = coeff(sub)
            right = coeff(tuple(x-y for x,y in zip(m,sub)))
            if len(left) > len(right):
                left, right = right, left
            for key,a in left.items():
                sign = -1 if (key & (key >> v)).bit_count() & 1 else 1
                answer += a * right.get(key,0) * sign
        return answer

    @cache
    def blocks(m,b):
        if sum(m) < 2*b:
            return 0
        if b == 1:
            return traced(m)
        degree = sum(m)
        val = 0
        for sub in product(*(range(x+1) for x in m)):
            if sum(sub) < 2 or sum(sub) > degree - 2*(b-1):
                continue
            a = traced(sub)
            if a:
                val += a*comb(degree,sum(sub))*blocks(tuple(x-y for x,y in zip(m,sub)),b-1)
        return val

    weights = [blocks(target,b) for b in range(1,k+1)]
    out = [sum(comb(r,b)*x for b,x in enumerate(weights,1)) for r in range(k+1)]
    for fn in (coeff,traced,blocks):
        fn.cache_clear()
    return out, weights


def connected(limit):
    graphs = {((0,1),):2}
    table = defaultdict(F)
    audit = []
    for k in range(1,limit+1):
        if k > 1:
            graphs = extend(graphs)
        negative = 0
        for graph, aut in graphs.items():
            v = max(max(e) for e in graph)+1
            a, weights = graph_series(graph)
            if min(weights)<0:
                negative += 1
            wick = prod(prod(range(1,2*t,2)) for t in Counter(graph).values())
            # Extend the polynomial in r by the binomial basis.
            for r in range(1,limit+1):
                c = sum(comb(r,b)*x for b,x in enumerate(weights,1))
                table[k,v,r] += F(wick*c,aut*factorial(2*k))
            audit.append((k,v,aut,wick," ".join(f"{i}-{j}" for i,j in graph),
                          " ".join(map(str,weights))))
        print(f"k={k}, {len(graphs)} connected graph types, {negative} with a negative block sum.",flush=True)
    write_table("wick_graph_audit.tsv",["k","v","aut","wick","edges","ordered_block_sums"],audit)
    return table


def coefficients(limit):
    conn = connected(limit)
    all_graphs = defaultdict(F)
    for r in range(limit+1):
        all_graphs[0,0,r] = F(1)
        for k in range(1,limit+1):
            for v in range(2,2*k+1):
                val = F(0)
                for j in range(1,k+1):
                    for l in range(2,min(v,j+1)+1):
                        val += j*conn[j,l,r]*all_graphs[k-j,v-l,r]
                all_graphs[k,v,r] = val/k
    out = {(0,0,0):1}
    for k in range(1,limit+1):
        for v in range(2,2*k+1):
            for b in range(1,k+1):
                delta = sum((-1)**(b-r)*comb(b,r)*all_graphs[k,v,r] for r in range(b+1))
                val = 2**k*factorial(2*k)*delta/factorial(b)
                assert val.denominator == 1
                out[k,v,b] = val.numerator
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order",type=int,default=6)
    limit = parser.parse_args().order
    assert limit >= 3
    table = coefficients(limit)
    for k in range(4):
        old = literal_diagrams(k)
        assert {key:x for key,x in table.items() if key[0]==k and x} == {key:x for key,x in old.items() if x}
    rows = check_independent(table,min(4,limit),min(4,limit),4)
    print(f"Agreed with all literal diagrams through k=3 and passed {len(rows)} direct exchange tests.")
    write_table("wick_extended.tsv",["k","v","b","C"],[(*key,c) for key,c in sorted(table.items()) if c])
    write_table("wick_extended_exchange.tsv",["k","n","r","derivative"],rows)
    L = defaultdict(int)
    for (k,v,b),value in table.items():
        if b:
            L[k,v] += (-1)**(b-1)*factorial(b-1)*value
    assert all(v<=k+1 for (k,v),x in L.items() if x)
    write_table("wick_connected.tsv",["k","v","L"],[(*key,x) for key,x in sorted(L.items()) if x])
    print("Negative aggregated C entries:",sum(c<0 for c in table.values()))


if __name__ == "__main__":
    main()
