#!/usr/bin/env python3
"""Literal Pauli contractions vs independent exchange-matrix derivatives. Pure integer arithmetic."""
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb, factorial, prod
from pathlib import Path

OUT = Path(__file__).resolve().parent


def partitions(n):
    """Set partitions encoded by block indices ordered by first appearance."""
    if n == 0:
        yield ()
        return
    for p in partitions(n - 1):
        for a in range(max(p, default=-1) + 2):
            yield p + (a,)


def pairings(indices):
    if not indices:
        yield ()
        return
    for j in range(1, len(indices)):
        for rest in pairings(indices[1:j] + indices[j + 1:]):
            yield ((indices[0], indices[j]),) + rest


def pauli_trace(edges, axes):
    """Product of normalized traces, using XY=iZ, YZ=iX and ZX=iY."""
    local = [0] * (1 + max(vert for edge in edges for vert in edge))
    phase = 0
    for edge, a in zip(edges, axes):
        for v in edge:
            prev = local[v]
            if prev and prev != a:
                phase += 1 if a == prev % 3 + 1 else -1
            local[v] ^= a  # 1, 2, 3 encode X, Y, Z
    if any(local):
        return 0
    assert phase % 2 == 0
    return (-1) ** ((phase // 2) % 2)


@cache
def traced_word(edges):
    if len(edges) == 1:
        return 0
    if any(x == 1 for x in Counter(v for e in edges for v in e).values()):
        return 0
    return sum(pauli_trace(edges, axes) for axes in product((1, 2, 3), repeat=len(edges)))


def literal_diagrams(k):
    table = Counter()
    if k == 0:
        return Counter({(0, 0, 0): 1})
    eligible = [p for p in partitions(2*k) if min(Counter(p).values()) >= 2]
    replica_groups = [[tuple(i for i, x in enumerate(p) if x == a)
                       for a in range(1 + max(p))] for p in eligible]
    vertex_partitions = [p for p in partitions(2*k)
                         if all(p[2*i] != p[2*i+1] for i in range(k))]
    for matching in pairings(tuple(range(2*k))):
        for p in vertex_partitions:
            edges = [None] * (2*k)
            for i, (s, t) in enumerate(matching):
                edges[s] = edges[t] = tuple(sorted(p[2*i:2*i+2]))
            v = max(p) + 1
            for groups in replica_groups:
                coeff = 1
                for group in groups:
                    coeff *= traced_word(tuple(edges[i] for i in group))
                    if not coeff:
                        break
                table[k, v, len(groups)] += coeff
    return table


def even_targets(k, length):
    """Exponents with nonzero independent Gaussian expectation."""
    if length == 0:
        if k == 0:
            yield ()
        return
    for count in range(k+1):
        for suffix in even_targets(k-count, length-1):
            yield (2*count,) + suffix


def exchange_derivatives(n, max_k, max_r):
    """Integer [x^m] matrices of (sum_e x_e(2 SWAP_e - I))^|m| in the binary basis."""
    dim = 1 << n
    swaps = []
    for i, j in combinations(range(n), 2):
        mask = (1 << i) | (1 << j)
        swaps.append(tuple(x ^ mask if ((x >> i) ^ (x >> j)) & 1 else x
                           for x in range(dim)))

    @cache
    def powers(m):
        if not any(m):
            return tuple(tuple(int(i == j) for j in range(dim)) for i in range(dim))
        out = [[0] * dim for _ in range(dim)]
        for e, c in enumerate(m):
            if c:
                prev = powers(m[:e] + (c-1,) + m[e+1:])
                for i, ii in enumerate(swaps[e]):
                    out[i] = [a + 2*b - d for a, b, d in zip(out[i], prev[ii], prev[i])]
        return tuple(map(tuple, out))

    @cache
    def trace(m):
        mat = powers(m)
        a = sum(row[i] for i, row in enumerate(mat))
        assert a % dim == 0
        return a // dim

    @cache
    def replicas(m, r):
        if r == 1:
            return trace(m)
        degree = sum(m)
        answer = 0
        for sub in product(*(range(x + 1) for x in m)):
            a = trace(sub)
            if a:
                answer += (a * comb(degree, sum(sub))
                           * replicas(tuple(x - y for x, y in zip(m, sub)), r-1))
        return answer

    out = Counter()
    for k in range(max_k+1):
        for m in even_targets(k, len(swaps)):
            wick = prod(prod(range(1, a, 2)) for a in m)
            for r in range(1, max_r+1):
                out[k, r] += replicas(m, r) * wick
    powers.cache_clear()
    trace.cache_clear()
    replicas.cache_clear()
    return out


def falling(x, j):
    return comb(x, j) * factorial(j)


def check_independent(table, max_k, max_r, max_n):
    rows = []
    for n in range(1, max_n+1):
        direct = exchange_derivatives(n, max_k, max_r)
        for k in range(max_k+1):
            for r in range(1, max_r+1):
                right = sum(c * falling(n, v) * falling(r, b)
                            for (t, v, b), c in table.items() if t == k)
                assert right == 2**k * direct[k, r], (k, n, r, right, direct[k,r])
                rows.append((k, n, r, direct[k, r]))
    return rows


def write_table(name, fields, rows):
    path = OUT / name
    with path.open("w", encoding="utf-8", newline="") as f:
        print(*fields, sep="\t", file=f)
        for row in rows:
            print(*row, sep="\t", file=f)


def main():
    cross = ((0,1), (1,2), (0,1), (1,2))
    assert pauli_trace(cross, (1,2,1,2)) == -1 and traced_word(cross) == -3
    assert traced_word(((0,1),)*3) == -6
    table = {}
    for k in range(4):
        table.update(literal_diagrams(k))
    rows = check_independent(table, 3, 3, 4)
    write_table("wick_literal.tsv", ["k", "v", "b", "C"],
                [(*key, c) for key, c in sorted(table.items()) if c])
    write_table("wick_exchange.tsv", ["k", "n", "r", "derivative"], rows)
    print(f"Passed {len(rows)} exchange checks and three signed word checks.")
    print("Omitted coefficients within the stated range are zero.")


if __name__ == "__main__":
    main()
