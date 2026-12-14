# Non-adaptive matching queries in planar graphs of bounded pathwidth
# Marek Gałązka and Hanna Wdowicka

"""Exact all-edge thresholds for independent closed intervals.

Nodes are integers. edges[i] = (u, v, lo, hi) is hosted at bags[hosts[i]].
Supply a tree decomposition (bags, tree_edges) of maximum degree at most
three after attaching one leaf per host occurrence. Neither the degree
bound nor bounded bag size is needed for correctness. See README.md.
No external packages. Public functions: solve, mandatory, star.
"""
from collections import defaultdict
from itertools import product


def put(tab, key, value):
    if key not in tab or value > tab[key]:
        tab[key] = value


def masks(bag, other):
    """For each subset of bag, project it onto the ordered set other."""
    bits = {x: 1 << i for i, x in enumerate(other)}
    out = [0]
    for v in bag:
        bit = bits.get(v, 0)
        out += [m | bit for m in out]
    return out


def subsets(m):
    full = m
    while m:
        yield m
        m = (m - 1) & full
    yield 0


class Profiles:
    """A profile is indexed by the set of AVAILABLE vertices."""
    @staticmethod
    def empty(b):
        return {(0, (0,) * (1 << len(b))): 0}

    @staticmethod
    def leaf(lo, hi):
        ans = {}
        for used, weight in [(0, lo), (3, hi)]:
            v = max(0, weight)
            put(ans, (used, (-v, -v, -v, 0)), (hi if used else 0) - v)
        return ans

    @staticmethod
    def move(tab, old, new):
        if old == new:
            return tab
        forward, back = masks(old, new), masks(new, old)
        gone = ((1 << len(old)) - 1) ^ back[-1]
        ans = {}
        for (used, d), score in tab.items():
            put(ans, (forward[used], tuple(d[m | gone] for m in back)), score)
        return ans

    @staticmethod
    def join(left, right):
        ans = {}
        for (a, d), x in left.items():
            for (b, e), y in right.items():
                if a & b:
                    continue
                g = [max(d[t] + e[s ^ t] for t in subsets(s))
                     for s in range(len(d))]
                put(ans, (a | b, tuple(t - g[-1] for t in g)), x + y - g[-1])
        return ans

    @staticmethod
    def read(tab):
        alpha = -max(x for (a, _), x in tab.items() if not a)
        beta = max(x - d[0] for (_, d), x in tab.items())
        return alpha, beta


class Prices:
    """Bipartite only. Charge a vertex price on forgetting it."""
    def __init__(self, W):
        self.W = W
        self.domain = range(W + 1)

    def empty(self, b):
        return {(0, p): 0 for p in product(self.domain, repeat=len(b))}

    def leaf(self, lo, hi):
        ans = {}
        for p in product(self.domain, repeat=2):
            if sum(p) >= lo:
                ans[(0, p)] = 0
            if sum(p) >= hi:
                ans[(3, p)] = hi
        return ans

    def move(self, tab, old, new):
        if old == new:
            return tab
        forward = masks(old, new)
        removed = [i for i, v in enumerate(old) if v not in new]
        added = [v for v in new if v not in old]
        ans = {}
        for (used, p), x in tab.items():
            val = x - sum(p[i] for i in removed)
            y = dict(zip(old, p))
            for q in product(self.domain, repeat=len(added)):
                y.update(zip(added, q))
                put(ans, (forward[used], tuple(y[v] for v in new)), val)
        return ans

    @staticmethod
    def join(left, right):
        ans = {}
        for (a, p), x in left.items():
            for b in subsets(((1 << len(p)) - 1) ^ a):
                if (b, p) in right:
                    put(ans, (a | b, p), x + right[(b, p)])
        return ans

    def read(self, tab):
        alpha = -max(x - sum(p) for (a, p), x in tab.items() if not a)
        beta = max(x for (_, p), x in tab.items() if p == (self.W, self.W))
        return alpha, beta


def check_bipartite(edges):
    nbr = defaultdict(list)
    for u, v, _, _ in edges:
        nbr[u].append(v)
        nbr[v].append(u)
    colour = {}
    for u in nbr:
        if u not in colour:
            colour[u] = 0
            todo = [u]
            while todo:
                a = todo.pop()
                for b in nbr[a]:
                    if b not in colour:
                        colour[b] = 1 - colour[a]
                        todo.append(b)
                    elif colour[b] == colour[a]:
                        raise ValueError("prices require a bipartite graph")


def solve(edges, bags, tree_edges, hosts, method="profiles"):
    """Threshold pairs in input order. Exact integer or Fraction arithmetic."""
    bags = [tuple(b) for b in bags]
    n = len(bags)
    if n < 1 or len(tree_edges) != n - 1 or len(hosts) != len(edges):
        raise ValueError("invalid tree size or hosts")
    adj = [[] for _ in bags]
    for i, j in tree_edges:
        if min(i, j) < 0 or max(i, j) >= n or i == j:
            raise ValueError("invalid decomposition edge")
        adj[i].append(j)
        adj[j].append(i)
    occ = defaultdict(int)
    for b in bags:
        if len(set(b)) != len(b):
            raise ValueError("repeated vertex in bag")
        for v in b:
            occ[v] += 1
    for i, j in tree_edges:
        for v in set(bags[i]).intersection(bags[j]):
            occ[v] -= 1
    if any(t != 1 for t in occ.values()):
        raise ValueError("disconnected occurrence set")
    seen = set()
    for i, (u, v, lo, hi) in enumerate(edges):
        h = hosts[i]
        if (u == v or lo > hi or not (0 <= h < n) or
                u not in bags[h] or v not in bags[h] or frozenset((u, v)) in seen):
            raise ValueError("invalid edge or host")
        seen.add(frozenset((u, v)))
        bags.append((u, v))
        adj[h].append(n + i)
        adj.append([h])
    if method == "profiles":
        alg = Profiles()
    elif method == "prices":
        check_bipartite(edges)
        if any(not isinstance(x, int) for edge in edges for x in edge[2:]):
            raise ValueError("prices require integer endpoints")
        alg = Prices(max([0] + [e[3] for e in edges]))
    else:
        raise ValueError("unknown method")
    parent, order = {0: -1}, [0]
    for u in order:
        for v in adj[u]:
            if v not in parent:
                parent[v] = u
                order.append(v)
    if len(order) != len(bags):
        raise ValueError("disconnected bag tree")
    mail = {}

    def send(u, v):
        if u >= n:
            val = alg.leaf(*edges[u - n][2:])
        else:
            val = None
            for w in adj[u]:
                if w == v:
                    continue
                msg = mail[(w, u)]
                val = msg if val is None else alg.join(val, msg)
            if val is None:
                val = alg.empty(bags[u])
        # Drop vertices before adding others, even when both sets change.
        common = tuple(x for x in bags[u] if x in bags[v])
        val = alg.move(val, bags[u], common)
        mail[(u, v)] = alg.move(val, common, bags[v])

    for v in reversed(order[1:]):
        send(v, parent[v])
    for v in order[1:]:
        send(parent[v], v)
    return [alg.read(mail[(h, n + i)]) for i, h in enumerate(hosts)]


def mandatory(edges, pairs):
    return [i for i, ((_, _, lo, hi), (a, b)) in enumerate(zip(edges, pairs))
            if lo < hi and lo < b and hi > a]


def star(edges):
    """Simple decomposition for tiny examples. Width = number of vertices - 1."""
    return [sorted({v for e in edges for v in e[:2]})], [], [0] * len(edges)


if __name__ == "__main__":
    graph = [(0, 1, 0, 5), (1, 2, 4, 4), (2, 3, 0, 6), (3, 0, 1, 1)]
    tree = ([[0, 1, 2], [0, 2, 3]], [(0, 1)], [0, 0, 1, 1])
    for solver in ("profiles", "prices"):
        pairs = solve(graph, *tree, method=solver)
        print(solver, pairs, mandatory(graph, pairs))
