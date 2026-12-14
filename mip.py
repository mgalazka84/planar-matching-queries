# Non-adaptive matching queries in planar graphs of bounded pathwidth
# Marek Gałązka and Hanna Wdowicka

"""Alternative bipartite MILP baseline, independent of any decomposition.

Run with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. All variables x are
binary. The y variables are continuous. Computed values in the test
family are compared against both exact message solvers without rounding.
"""
import csv
import sys
import numpy as np
from scipy import __version__ as scipy_version
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix
from benchmark import graph, timing
from thresholds import check_bipartite, solve


def mip_thresholds(edges):
    check_bipartite(edges)
    n = 1 + max(max(u, v) for u, v, _, _ in edges)
    m = len(edges)
    # Column order: all binary edge variables, then continuous vertex prices.
    matrix = lil_matrix((n+m, m+n), dtype=float)
    rhs = np.ones(n+m)
    obj = np.ones(m+n)
    integrality = np.r_[np.ones(m), np.zeros(n)]
    upper = np.r_[np.ones(m), np.full(n, np.inf)]
    lower = np.zeros(m+n)
    for i, (u, v, lo, hi) in enumerate(edges):
        matrix[u, i] = matrix[v, i] = 1
        matrix[n+i, i] = hi-lo
        matrix[n+i, m+u] = matrix[n+i, m+v] = -1
        rhs[n+i] = -lo
        obj[i] = -hi
    lhs = matrix.tocsc()
    out = []
    for e, (u, v, lo, hi) in enumerate(edges):
        ub = upper.copy()
        ub[e] = 0
        # The target edge belongs to neither class.
        a = rhs.copy()
        a[n+e] = np.inf
        a[u] = a[v] = 0
        b = rhs.copy()
        for i, (x, y, _, _) in enumerate(edges):
            if x in (u, v) or y in (u, v):
                b[n+i] = np.inf
        # For beta, unconstrained prices at deleted vertices minimize at zero.
        vals = []
        for right in (a, b):
            res = milp(obj, integrality=integrality, bounds=Bounds(lower, ub),
                       constraints=LinearConstraint(lhs, -np.inf, right),
                       options={"mip_rel_gap": 0.0})
            if not res.success:
                raise RuntimeError(res.message)
            vals.append(res.fun)
        out.append((vals[0], -vals[1]))
    return out


if __name__ == '__main__':
    print("SciPy", scipy_version, "NumPy", np.__version__, file=sys.stderr)
    mip_thresholds(graph("grid", 3, 3)[0])
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["r", "m", "models", "mip_ms", "max_error"])
    for r in (4, 8, 10, 12):
        edges, tree = graph("grid", r, 3)
        exact = solve(edges, *tree)
        assert exact == solve(edges, *tree, method="prices")
        errors = []
        def run():
            ans = mip_thresholds(edges)
            errors.append(max(abs(x-y) for a, b in zip(ans, exact)
                              for x, y in zip(a, b)))
            return ans
        ans, t = timing(run, 3)
        if max(errors) > 1e-6:
            raise RuntimeError("MILP objective mismatch")
        writer.writerow([r, len(edges), 2*len(edges), round(t*1000, 3), max(errors)])
        sys.stdout.flush()

