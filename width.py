# Non-adaptive matching queries in planar graphs of bounded pathwidth
# Marek Gałązka and Hanna Wdowicka

"""Check the layout and the displayed prism minor. Standard library only."""
from itertools import combinations


def verify_layout(edges, order, r, length):
    """Check the layout and return whether the prism minor was checked."""
    rank = {v: i for i, v in enumerate(order)}
    assert len(rank) == len(order)
    adj = {v: set() for v in order}
    for u, v, _, _ in edges:
        assert u[-1] != v[-1] and u not in adj[v]
        adj[u].add(v)
        adj[v].add(u)
    assert max(map(len, adj.values())) == 3
    last = {v: max(rank[w] for w in adj[v]) for v in order}
    front = set()
    sizes = []
    for k, v in enumerate(order):
        # The bag is the previous frontier together with v.
        assert (adj[v] & set(order[:k])) <= front
        front = {w for w in front | {v} if last[w] > k}
        sizes.append(len(front))
        if 4 <= k < 4+8*r:
            stage, j = divmod(k-4, 8)
            local = front - {'z-', 'z+'}
            expected = (3, 3, 3, 3, 3, 2, 2, 2)[j]
            if j == 7 and stage == r-1 and length == 1:
                expected = 0
            assert len(local) == expected
            if j == 4:
                i = str(stage+1)
                assert local == {'U'+i+'-', 'V'+str(stage)+'-', 'Y'+i+'-'}
    assert not front and max(sizes) == 5
    if r >= 4:
        verify_minor(edges, adj, r)
        return True
    return False


def verify_minor(edges, adj, r):
    # Delete the chain and the diagonal of z. Check all branch sets are
    # connected, and compare the simplified quotient with the line graph
    # of the r-prism. Vertices of the prism are (rail, index mod r).
    def label(v):
        if v[0] == 'T':
            return None
        if v[0] == 'z':
            return ('U' if v == 'z-' else 'V', 0)
        return ('P' if v[0] in 'XY' else v[0], int(v[1:-1]) % r)

    def removed(u, v):
        return (u[0] == 'T' or v[0] == 'T' or
                {u, v} in ({'z+', 'z-'}, {'U'+str(r)+'+', 'V'+str(r)+'-'}))

    blocks = {}
    for v in adj:
        key = label(v)
        if key is not None:
            blocks.setdefault(key, set()).add(v)
    for block in blocks.values():
        stack, reached = [next(iter(block))], set()
        while stack:
            v = stack.pop()
            if v not in reached:
                reached.add(v)
                stack.extend(w for w in adj[v] & block if not removed(v, w))
        assert reached == block
    quotient = {frozenset((label(u), label(v))) for u, v, _, _ in edges
                if not removed(u, v) and label(u) != label(v)}
    prism = {}
    for i in range(r):
        for rail in 'UV':
            prism[rail, i] = {(rail, i), (rail, (i+1) % r)}
        prism['P', i] = {('U', i), ('V', i)}
    assert prism.keys() == blocks.keys()
    expected = {frozenset((e, f)) for e, f in combinations(prism, 2)
                if prism[e] & prism[f]}
    assert quotient == expected and len(expected) == 6*r


def run_layout_checks():
    """Test all 20 stage counts and six chain lengths in Section 7.1."""
    from ladder import instance
    if not __debug__:
        raise RuntimeError("Run without -O so that all assertions are enabled")
    graphs = minors = 0
    for r in range(1, 21):
        for p in (1, 2, 3, 4, 16, 32):
            edges, order, *_ = instance([2]*r, p)
            if verify_layout(edges, order, r, p):
                minors += 1
            graphs += 1
    assert (graphs, minors) == (120, 102)
    print(f"Layout checks: {graphs} graphs, including {minors} prism minors")


if __name__ == '__main__':
    run_layout_checks()
