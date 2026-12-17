"""Finite exact checks for the tree count in P027.

Expand the complete replica genealogies, with no chromatic polynomials.
Project onto the edges of H. Check sign, variation, adjacent-pair mass
and equality to an independently computed quotient chromatic coefficient.
No floating point operations are used.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import factorial, prod


@lru_cache(None)
def partitions(vertices):
    if not vertices:
        return ((),)
    x, tail = vertices[0], vertices[1:]
    result = []
    for pi in partitions(tail):
        result.append(((x,),) + pi)
        for i, part in enumerate(pi):
            result.append(pi[:i] + ((x,) + part,) + pi[i + 1:])
    return tuple(result)


def falling(x, k):
    return prod(x - i for i in range(k))


def genealogies(q, grid):
    edges = tuple(combinations(range(q), 2))
    r = len(grid) - 1

    def visit(parts, labels, weight, i):
        if i == r:
            yield tuple(labels), weight
            return
        from itertools import product
        for split in product(*(partitions(x) for x in parts)):
            if i == 0:
                k = len(split[0])
                factor = Q((-1) ** (k-1) * factorial(k-1), grid[1])
            else:
                factor = prod(falling(grid[i] / grid[i+1], len(x)) for x in split)
            children = tuple(y for x in split for y in x)
            index = {v: j for j, c in enumerate(children) for v in c}
            new = [min(u, i) if index[x] != index[y] else u
                   for u, (x, y) in zip(labels, edges)]
            yield from visit(children, new, weight * factor, i + 1)

    return edges, list(visit((tuple(range(q)),), [r]*len(edges), Q(1), 0))


def components(q, edges):
    roots = list(range(q))
    for x, y in edges:
        a, b = roots[x], roots[y]
        if a != b:
            roots = [b if j == a else j for j in roots]
    labels = {v: j for j, v in enumerate(dict.fromkeys(roots))}
    return tuple(labels[v] for v in roots)


@lru_cache(None)
def linear_chromatic(q, edges):
    # Proper colorings by partitions into independent sets.
    total = 0
    for pi in partitions(tuple(range(q))):
        index = {v: i for i, c in enumerate(pi) for v in c}
        if all(index[x] != index[y] for x, y in edges):
            n = len(pi) - 1
            total += (-1)**n * factorial(n)
    return total


def verify(q, grid, all_graphs=True):
    all_edges, gene = genealogies(q, grid)
    sizes = range(len(all_edges) + 1) if all_graphs else (q-1, q, len(all_edges))
    graphs = patterns = 0
    for size in sizes:
        for index in combinations(range(len(all_edges)), size):
            if not all_graphs and size != len(all_edges) and index[0] != 0:
                continue
            edges = tuple(all_edges[j] for j in index)
            if not all_graphs and edges not in (
                    tuple((j, j+1) for j in range(q-1)),
                    tuple((0, j) for j in range(1, q)),
                    tuple(sorted([(j, j+1) for j in range(q-1)] + [(0, q-1)])),
                    all_edges):
                continue
            counts = defaultdict(Q)
            for labels, mass in gene:
                counts[tuple(labels[j] for j in index)] += mass
            grouped = defaultdict(Q)
            pair = defaultdict(Q)
            for labels, mass in counts.items():
                pi = components(q, (e for e, u in zip(edges, labels) if u == len(grid)-1))
                k = len(set(pi))
                assert (-1)**(k-1) * mass >= 0
                grouped[pi] += mass
                for j, level in enumerate(labels):
                    pair[pi, j, level] += abs(mass)
            for pi, mass in grouped.items():
                k = len(set(pi))
                quotient = tuple(sorted({tuple(sorted((pi[x], pi[y])))
                                         for x, y in edges if pi[x] != pi[y]}))
                assert linear_chromatic(k, quotient) == mass
                for j, (x, y) in enumerate(edges):
                    if pi[x] == pi[y]:
                        continue
                    for i in range(len(grid) - 1):
                        assert pair[pi, j, i] == (grid[i+1] - grid[i]) * abs(mass)
            trees = sum(len(set(components(q, subset))) == 1
                        for subset in combinations(edges, q - 1))
            assert sum(map(abs, counts.values())) <= 2**(q-1) * trees
            graphs += 1
            patterns += len(counts)
    return graphs, patterns


if __name__ == "__main__":
    n_graphs = n_patterns = 0
    for grid in ((Q(0), Q(1)),
                 (Q(0), Q(2, 7), Q(4, 5), Q(1)),
                 (Q(0), Q(1, 23), Q(2, 5), Q(5, 8), Q(15, 16), Q(1))):
        for q in range(1, 6):
            a, b = verify(q, grid, q < 5)
            n_graphs += a
            n_patterns += b
    print("exact checks passed:", n_graphs, "graph-grid pairs and", n_patterns, "patterns")
