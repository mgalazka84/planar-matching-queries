# Non-adaptive matching queries in planar graphs of bounded pathwidth
# Marek Gałązka and Hanna Wdowicka

"""Reproduce the finite checks reported in the paper. Python 3.10+."""
from itertools import product, combinations, combinations_with_replacement
from fractions import Fraction
from random import Random
from thresholds import solve, mandatory
from ladder import check
from width import run_layout_checks


def brute(edges):
    """Enumerate all matchings and all endpoint scenarios, independently."""
    matchings = [([], set())]
    for i, (u, v, _, _) in enumerate(edges):
        matchings += [(m+[i], used | {u, v}) for m, used in matchings
                      if u not in used and v not in used]
    all_tau = [[] for _ in edges]
    for w in product(*(sorted({lo, hi}) for _, _, lo, hi in edges)):
        values = [(sum(w[j] for j in m), m, used) for m, used in matchings]
        for i, (u, v, _, _) in enumerate(edges):
            avoid = max(x for x, m, _ in values if i not in m)
            deleted = max(x for x, _, S in values if u not in S and v not in S)
            all_tau[i].append(avoid - deleted)
    # Independent zero-query test. Use doubled midpoints to avoid floats.
    pairs = [(min(vals), max(vals)) for vals in all_tau]
    chosen, _ = max(matchings, key=lambda x: sum(edges[i][2] + edges[i][3]
                                                 for i in x[0]))
    adverse = [lo if i in chosen else hi
               for i, (_, _, lo, hi) in enumerate(edges)]
    holds = (sum(adverse[i] for i in chosen) ==
             max(sum(adverse[i] for i in m) for m, _ in matchings))
    assert holds == (not mandatory(edges, pairs))
    return pairs


def branches(edges, base, links):
    """Provide one host per edge and use it to create a degree-three tree."""
    original = [[] for _ in base]
    for i, j in links:
        original[i].append(j)
        original[j].append(i)
    where = [[] for _ in base]
    for i, (u, v, _, _) in enumerate(edges):
        j = next(j for j, b in enumerate(base) if u in b and v in b)
        where[j].append(i)
    bags, tree, ports = [], [], {}
    hosts = [-1]*len(edges)
    for i, b in enumerate(base):
        k = len(original[i])+len(where[i])
        start = len(bags)
        bags += [b]*max(k, 1)
        tree += [(j-1, j) for j in range(start+1, len(bags))]
        for t, j in enumerate(original[i]):
            ports[i, j] = start+t
        for t, idx in enumerate(where[i]):
            hosts[idx] = start+len(original[i])+t
    for i, j in links:
        tree.append((ports[i, j], ports[j, i]))
    return bags, tree, hosts


def run():
    if not __debug__:
        raise RuntimeError("Run without -O so that all assertions are enabled")
    rng = Random(260186)
    counts = dict(profiles=0, prices=0, fractions=0, threshold_pairs=0)
    def test(g, b, t, bip=False, frac=False):
        decomp = branches(g, b, t)
        expected = brute(g)
        ans = solve(g, *decomp)
        assert ans == expected, (g, expected, ans)
        counts['profiles'] += 1
        counts['threshold_pairs'] += len(g)
        if bip:
            assert solve(g, *decomp, method='prices') == expected
            counts['prices'] += 1
        if frac:
            counts['fractions'] += 1
    # All edge subsets of K4. Include an empty graph and negative endpoints.
    for mask in range(64):
        g = [(i, j, rng.randrange(-2, 1), rng.randrange(4))
             for k, (i, j) in enumerate(combinations(range(4), 2)) if mask >> k & 1]
        test(g, [[2, 0, 3, 1]], [])
    # All four choices (absent, two constants, or uncertain) on the 4-cycle.
    for pattern in product([None, (0, 0), (1, 1), (0, 2)], repeat=4):
        g = [(i, (i+1) % 4, *d) for i, d in enumerate(pattern) if d is not None]
        test(g, [[2, 1, 0], [3, 2, 0]], [(0, 1)], bip=True)
    # A branching decomposition with three arms. Even-to-odd for the price test.
    base = [[0, 1, 2], [1, 0, 3], [4, 1, 2], [2, 5, 0]]
    links = [(0, 1), (0, 2), (0, 3)]
    choices = sorted({tuple(sorted(e)) for b in base for e in combinations(b, 2)})
    for t in range(240):
        bip, frac = t % 2 == 0, t % 4 == 1
        g = []
        for u, v in choices:
            if bip and u % 2 == v % 2 or rng.randrange(5) == 0:
                continue
            lo, hi = sorted((rng.randint(-2, 3), rng.randint(-2, 3)))
            if frac:
                lo, hi = Fraction(lo, 3), Fraction(hi, 3)
            g.append((u, v, lo, hi))
        test(g, base, links, bip=bip, frac=frac)
    print("Graph checks:", counts, flush=True)
    print("Midpoint and adverse-scenario checks:", counts["profiles"])
    # Positive multisets, one canonical ordering for each.
    cases = corners = 0
    for r in range(1, 5):
        for a in combinations_with_replacement(range(1, 7), r):
            if sum(a) % 2:
                continue
            for p, flip in [(1, False), (3, False), (1, True)]:
                n, low, high = check(a, p, flip)
                cases += 1
                corners += n
    print("Reduction checks:", cases, "graphs,", corners, "rail corners")
    # Verify both strict inequalities at a fixed threshold.
    g = [(0, 1, 0, 4), (1, 2, 4, 4), (3, 4, 4, 7), (4, 5, 4, 4)]
    pairs = solve(g, [[0, 1, 2], [3, 4, 5]], [(0, 1)], [0, 0, 1, 1])
    assert mandatory(g, pairs) == []
    print("Endpoint equality check: passed")
    run_layout_checks()


if __name__ == '__main__':
    run()
