# Non-adaptive matching queries in planar graphs of bounded pathwidth
# Marek Gałązka and Hanna Wdowicka

"""Additional experiments. Write one table with --grids or --chains."""
from argparse import ArgumentParser
import csv
from itertools import product
import sys
from ladder import instance, matching_scores, check
from thresholds import solve, mandatory


def grid(rows, columns, W):
    """Use one bag per edge, sorted by larger endpoint, then smaller."""
    pairs = []
    for v in range(rows * columns):
        if v >= rows:
            pairs.append((v-rows, v))
        if v % rows:
            pairs.append((v-1, v))
    edges, bags = [], []
    for i, (u, v) in enumerate(pairs):
        lo = (7*i + i//4 + 1) % W
        edges.append((u, v, lo, lo+1))
        bags.append(list(range(max(0, v-rows), v+1)))
    m = len(edges)
    return edges, (bags, [(j-1, j) for j in range(1, m)], list(range(m)))


def grids(writer):
    from benchmark import timing, graph
    writer.writerow('rows columns W bag_size edges mandatory profiles_ms prices_ms'.split())
    tiny, tree = grid(2, 4, 3)
    assert (tiny, tree) == graph('grid', 4, 3)
    for method in ('profiles', 'prices'):
        solve(tiny, *tree, method=method)
    for rows in (3,):
        for columns in (4, 6, 8, 10):
            edges, tree = grid(rows, columns, 3)
            assert len(edges) == 2*rows*columns-rows-columns
            exact, t1 = timing(lambda: solve(edges, *tree), 3)
            other, t2 = timing(lambda: solve(edges, *tree, method='prices'), 3)
            assert exact == other
            writer.writerow([rows, columns, 3, max(map(len, tree[0])), len(edges),
                             len(mandatory(edges, exact)), round(t1*1000, 3),
                             round(t2*1000, 3)])
            sys.stdout.flush()


def chains(writer):
    """All chain edges checked individually by constrained matching sweeps.

    Perfect matchings take the whole chain or none. Thus other chain
    variables enter the threshold with coefficient -1. Check both extreme
    settings of those variables at every rail corner. Also verify the
    two forcing witnesses for each rail in check().
    """
    writer.writerow('items p edges rail_queries chain_queries total alpha_minus_C beta_minus_C'.split())
    for p in (1, 3, 8, 16, 32):
        for items in ((1, 2, 3), (2, 2, 2)):
            check(items, p)
            edges, order, rails, special, C = instance(items, p)
            bounds = []
            for f in special:
                oracle = matching_scores(edges, order, f)
                tau = []
                for corner in product([0, 1], repeat=len(rails)):
                    for bit in (0, 1):
                        w = [lo for _, _, lo, _ in edges]
                        for b, j in zip(corner, rails):
                            w[j] = edges[j][2+b]
                        for j in special:
                            w[j] = edges[j][2+bit]
                        avoid, take = oracle(w)
                        tau.append(avoid - take + w[f])
                bounds.append((min(tau), max(tau)))
            assert len(set(bounds)) == 1
            q = len(mandatory([edges[j] for j in special], bounds))
            assert q == (p if items == (1, 2, 3) else 0)
            a, b = bounds[0]
            writer.writerow(['-'.join(map(str, items)), p, len(edges), len(rails),
                             q, len(rails)+q, a-C, b-C])
            sys.stdout.flush()


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument('--grids', action='store_true')
    choice.add_argument('--chains', action='store_true')
    options = parser.parse_args()
    (grids if options.grids else chains)(csv.writer(sys.stdout, lineterminator='\n'))

