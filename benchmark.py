# Non-adaptive matching queries in planar graphs of bounded pathwidth
# Marek Gałązka and Hanna Wdowicka

"""Reproducible all-edge comparison. Requires NumPy. Times are process seconds."""
import csv
from itertools import islice
from platform import python_version
from statistics import median
from time import process_time
import sys
import numpy as np
from thresholds import solve, mandatory


def graph(family, r, W):
    if family == "grid":
        # Vertices of a column are 2j,2j+1. Process column by column.
        pairs = [(u, v) for v in range(1, 2*r) for u in range(max(0, v-2), v)
                 if u == v-2 or u % 2 == 0]
    elif family == "square":
        pairs = [(u, v) for v in range(1, r) for u in range(max(0, v-2), v)]
    else:
        raise ValueError(family)
    edges = []
    for i, (u, v) in enumerate(pairs):
        lo = (7*i + i//4 + 1) % W
        hi = lo + 1
        edges.append((u, v, lo, hi))
    bags = [list(range(max(0, v-2), v+1)) for _, v in pairs]
    return edges, (bags, [(j-1, j) for j in range(1, len(bags))], list(range(len(edges))))


def choices(edges, i=0, used=0, chosen=0):
    """Bit masks of all matchings on the uncertain edges."""
    if i == len(edges):
        yield chosen
        return
    yield from choices(edges, i+1, used, chosen)
    u, v, lo, hi = edges[i]
    mask = (1 << u) | (1 << v)
    if lo != hi and not used & mask:
        yield from choices(edges, i+1, used | mask, chosen | (1 << i))


def transitions(edges):
    """Compile the layered frontier graph for deterministic maximum matching."""
    future, active = [0]*len(edges), 0
    for i in reversed(range(len(edges))):
        future[i] = active
        u, v = edges[i][:2]
        active |= (1 << u) | (1 << v)
    states = {0}
    layers = []
    for i, (u, v, _, _) in enumerate(edges):
        ends = (1 << u) | (1 << v)
        arcs, nxt = [], set()
        for m in sorted(states):
            arcs.append((m, m & future[i], False))
            nxt.add(m & future[i])
            if not (ends & m):
                dest = (m | ends) & future[i]
                arcs.append((m, dest, True))
                nxt.add(dest)
        layers.append(arcs)
        states = nxt
    return layers


def relax(tab, k, v):
    tab[k] = np.maximum(tab[k], v) if k in tab else v


def enumerate_corners(edges, batch=8192):
    """All thresholds at once per corner, in vectorized batches."""
    if len(edges) > 62 or sum(max(abs(h), abs(l)) for _, _, l, h in edges) >= 2**59:
        raise ValueError("fixed-width benchmark backend only")
    m = len(edges)
    trans = transitions(edges)
    it = choices(edges)
    lo = np.array([e[2] for e in edges], dtype=np.int64)
    span = np.array([e[3]-e[2] for e in edges], dtype=np.int64)
    amin = np.full(m, 2**61, dtype=np.int64)
    amax = -amin
    count = 0
    while ids := list(islice(it, batch)):
        count += len(ids)
        bits = np.array(ids, dtype=np.int64)[None, :]
        weights = lo[:, None] + ((bits >> np.arange(m)[:, None]) & 1)*span[:, None]
        zero = np.zeros(len(ids), dtype=np.int64)
        fwd = [{0: zero}]
        for i, arcs in enumerate(trans):
            nxt = {}
            for pre, dest, take in arcs:
                x = fwd[i][pre]
                relax(nxt, dest, x + weights[i] if take else x)
            fwd.append(nxt)
        back = {0: zero}
        for i in reversed(range(m)):
            before, best = {}, {}
            for pre, dest, take in trans[i]:
                tail = back[dest]
                relax(before, pre, tail + weights[i] if take else tail)
                relax(best, take, fwd[i][pre] + tail)
            tau = best[False] - best[True]
            amin[i] = min(amin[i], tau.min())
            amax[i] = max(amax[i], tau.max())
            back = before
    return list(zip(amin.tolist(), amax.tolist())), count


def timing(fn, reps):
    times = []
    for _ in range(reps):
        t = process_time()
        out = fn()
        times.append(process_time()-t)
    return out, median(times)


def run(reps=3):
    print("Python", python_version(), "NumPy", np.__version__, "reps", reps, file=sys.stderr)
    # Small untimed warm-up in each implementation.
    tiny, tree = graph('grid', 4, 3)
    _ = enumerate_corners(tiny), solve(tiny, *tree), solve(tiny, *tree, method='prices')
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("family r W m mandatory corners enum_ms profiles_ms prices_ms".split())
    cases = [('grid', r, 3) for r in (4, 8, 10, 12, 32, 64, 128)]
    cases += [('square', r, 3) for r in (8, 14, 18, 20, 64, 128, 256)]
    cases += [('grid', 16, w) for w in (1, 2, 4, 6, 8)]
    for family, r, W in cases:
        edges, tree = graph(family, r, W)
        ns, s1, s3 = '', '', ''
        if r <= (12 if family == 'grid' else 20):
            (ref, ns), t1 = timing(lambda: enumerate_corners(edges), reps)
            s1 = round(1000*t1, 3)
        out, t2 = timing(lambda: solve(edges, *tree), reps)
        if ns:
            assert ref == out
        if family == "grid":
            alt, t3 = timing(lambda: solve(edges, *tree, method='prices'), reps)
            assert alt == out
            s3 = round(1000*t3, 3)
        writer.writerow([family, r, W, len(edges), len(mandatory(edges, out)), ns,
                         s1, round(1000*t2, 3), s3])
        sys.stdout.flush()


if __name__ == '__main__':
    run()
