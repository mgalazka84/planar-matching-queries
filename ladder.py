# Non-adaptive matching queries in planar graphs of bounded pathwidth
# Marek Gałązka and Hanna Wdowicka

"""Planar reduction from PARTITION. Standard library only."""
from itertools import product


def instance(a, p=1, reverse=False):
    """Return split graph edges, frontier order, rail indices, special indices, C.

    reverse=True replaces the chain by a pair of fixed arcs. The only
    special edge is then the internal diagonal of the pair.
    """
    r = len(a)
    if not r or min(a) <= 0 or sum(a) % 2 or p < 1:
        raise ValueError("use positive integers of even total and p >= 1")
    if reverse:
        p = 2
    H = r + sum(a) // 2
    scale = 2 if reverse else p + 1
    arcs, rails, special = [], [], []
    def add(u, v, lo, hi=None):
        arcs.append((u + '+', v + '-', scale * lo,
                     scale * (lo if hi is None else hi)))
    add("U0", "z", H)
    add("U"+str(r), "z", 0)
    add("z", "V"+str(r), 0)
    add("z", "V0", H)
    order = ['z-', 'z+', 'U0+', 'V0-']
    for i, x in enumerate(a, 1):
        up, vp = 'U'+str(i-1), 'V'+str(i-1)
        u, v, b, d = (s + str(i) for s in 'UVXY')
        add(up, u, 1)
        add(v, vp, 1)
        rails.append(len(arcs))
        add(up, b, 0, x+1)
        add(b, u, 0)
        add(v, d, 0)
        rails.append(len(arcs))
        add(d, vp, 0, x+1)
        add(b, d, 1 + sum(y+2 for y in a[i:]))
        order += [b+'-', u+'-', b+'+', d+'-', d+'+', v+'+', u+'+', v+'-']
    chain = ['U'+str(r)] + ['T'+str(i) for i in range(1, p)] + ['V'+str(r)]
    for u, v in zip(chain, chain[1:]):
        if not reverse:
            special.append(len(arcs))
        arcs.append((u+'+', v+'-', 0, 0 if reverse else 1))
    for u in chain[1:-1]:
        order += [u+'-', u+'+']
    for x in order:
        if x.endswith('-') and x != 'V0-':
            delta = -int(reverse and x == 'T1-')
            if delta:
                special.append(len(arcs))
            arcs.append((x, x[:-1]+'+', delta, 0))
    C = 1 + sum(hi for u, v, lo, hi in arcs)
    edges = [(u, v, lo+C, hi+C) for u, v, lo, hi in arcs]
    return edges, order, rails, special, C


def frontier(edges, order, smooth=False):
    """Size of largest prefix frontier. Optionally suppress degree-two ears."""
    adj = {v: set() for v in order}
    for u, v, _, _ in edges:
        assert u[-1] != v[-1] and u not in adj[v]
        adj[u].add(v)
        adj[v].add(u)
    assert max(map(len, adj.values())) <= 3 and len(adj) == len(order)
    if smooth:
        for v in order:
            if (v[0], v[-1]) in [('X', '-'), ('Y', '+')]:
                x, y = adj.pop(v)
                adj[x].remove(v)
                adj[y].remove(v)
                adj[x].add(y)
                adj[y].add(x)
    left, bound = set(), 0
    for v in order:
        if v in adj:
            left.add(v)
            bound = max(bound, sum(bool(adj[x] - left) for x in left))
    return bound


def matching_scores(edges, order, target):
    """Compile a one-pass maximum matching solver for a fixed order.

    This independent oracle keeps the occupied frontier and a bit for
    whether the target edge was used. It has no interval profiles or LP.
    """
    rank = {v: i for i, v in enumerate(order)}
    last = list(range(len(order)))
    seen = [[] for _ in order]
    for j, (u, v, _, _) in enumerate(edges):
        a, b = sorted([rank[u], rank[v]])
        seen[b].append((1 << a, j))
        last[a] = max(last[a], b)
    steps = []
    states = {(0, False)}
    for t, incoming in enumerate(seen):
        keep = sum(1 << i for i in range(t+1) if last[i] > t)
        nxt = set()
        todo = []
        for state in states:
            m, marked = state
            options = [((m & keep, marked), -1)]
            for bit, j in incoming:
                if not (m & bit):
                    options.append((((m | bit | (1 << t)) & keep,
                                     marked or j == target), j))
            for dest, j in options:
                todo.append((state, dest, j))
                nxt.add(dest)
        steps.append(todo)
        states = nxt

    def scores(weights):
        values = {(0, False): 0}
        w = list(weights) + [0]
        for todo in steps:
            nxt = {}
            for src, dst, j in todo:
                val = values[src] + w[j]
                if dst not in nxt or val > nxt[dst]:
                    nxt[dst] = val
            values = nxt
        return values[(0, False)], values[(0, True)]
    return scores


def possible(a):
    s = 1
    for t in a:
        s |= s << t
    return bool((s >> (sum(a)//2)) & 1)


def check(a, p=1, reverse=False):
    edges, order, rails, special, C = instance(a, p, reverse)
    r = len(a)
    length = 2 if reverse else p
    assert (len(order), len(edges)) == (8*r+2*length+2, 11*r+2*length+4)
    assert frontier(edges, order) <= 6 and frontier(edges, order, True) <= 5
    scale = 2 if reverse else p+1
    weights = [lo for _, _, lo, _ in edges]
    # The upper and lower rails use symmetric witnesses.
    for i, edge in enumerate(rails):
        w = weights.copy()
        for other in rails[i%2::2]:
            w[other] = edges[other][3]
        oracle = matching_scores(edges, order, edge)
        x, y = oracle(w)
        assert x < y
        w[edge] = edges[edge][2]
        x, y = oracle(w)
        assert x > y
    # Hold the other chain edges at baseline. Their effects are additive.
    f = special[0]
    oracle = matching_scores(edges, order, f)
    def gap(bits):
        w = weights.copy()
        w[f] = C
        for bit, j in zip(bits, rails):
            w[j] = edges[j][2 + bit]
        x, y = oracle(w)
        return (y-x if reverse else x-y)
    values = [gap(bits) for bits in product([0, 1], repeat=2*r)]
    assert max(values) == scale * sum(a)
    assert min(values) % scale == 0
    assert (min(values) == 0) == possible(a)
    if not possible(a):
        assert min(values) >= scale
    return len(values), min(values), max(values)


if __name__ == '__main__':
    for a in ((1, 2, 3), (2, 2, 2)):
        print(a, check(a), check(a, reverse=True))
