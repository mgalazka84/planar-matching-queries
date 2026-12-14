# Non-adaptive matching queries in planar graphs of bounded pathwidth

**Marek Gałązka and Hanna Wdowicka**

Which edge weights must be revealed before a planner can select a maximum-weight matching that remains optimal under every completion of the unknown intervals?

This repository accompanies the manuscript of the same title. It contains two exact algorithms, tests of the planar construction, benchmarking code and the data behind the numerical comparison (Table 2). All instances are generated locally.

## Reproduce the checks

Use Python 3.12.16 or a compatible version. The checks below need only the standard library. Run them from the repository root with assertions enabled.

```sh
git clone https://github.com/mgalazka84/planar-matching-queries.git
cd planar-matching-queries
python thresholds.py
python ladder.py
python verify.py
python extra.py --chains > rerun_chains.csv
```

Compare the complete output of `python verify.py` with [verify_output.txt](verify_output.txt). The final line reports the layout checks. Run `python width.py` to reproduce just that line.

The deterministic small-graph checks compare 2,411 pairs of thresholds on 560 instances. The same 560 instances also test whether the midpoint solution survives its adverse scenario, comparing the result to emptiness of the mandatory set. A separate set of tests uses 327 reduction graphs and 56,676 endpoint assignments of the rail variables. This finite check is independent of the mathematical proof. It does not certify every graph or every implementation detail.

The two chain examples have three items. For lengths 1, 3, 8, 16 and 32 the optima are 7, 9, 14, 22 and 38 on (1, 2, 3) and always 6 on (2, 2, 2). Compare rerun_chains.csv with [chains.csv](chains.csv). The last two columns subtract the translation C from the thresholds of a chain edge. Every chain edge is checked.

## Reproduce the timings

For the timings, install the two packages listed in requirements.txt in a clean virtual environment and run the following commands. The recorded CSV files are kept separate from the new output.

```sh
python -m pip install -r requirements.txt
python benchmark.py > rerun.csv
python mip.py > rerun_mip.csv
OPENBLAS_NUM_THREADS=1 python extra.py --grids > rerun_grids.csv
```

The measured CPU times in milliseconds depend on the machine, solver and system load. The graph parameters, scenario counts and optimum query counts should agree with [results.csv](results.csv) and [grids.csv](grids.csv). The last command uses POSIX shell syntax. On Windows set OPENBLAS_NUM_THREADS to 1 in the environment first, then run the Python part. The supplied bags and edge locations are built before timing. Timed runs include message creation and both passes. The integer algorithms compare all thresholds with each other for every case where both apply. In mip.py all objective values are compared to exact integer answers within 1e-6. HiGHS runs in floating point. Its answers do not enter any proof.

## Using the reference solver

```python
from thresholds import solve, mandatory

edges = [(0, 1, 0, 5), (1, 2, 4, 4), (2, 3, 0, 6), (3, 0, 1, 1)]
bags = [[0, 1, 2], [0, 2, 3]]
links = [(0, 1)]
hosts = [0, 0, 1, 1]
pairs = solve(edges, bags, links, hosts, method="profiles")
assert pairs == [(0, 5), (0, 10), (0, 5), (0, 7)]
assert pairs == solve(edges, bags, links, hosts, method="prices")
assert mandatory(edges, pairs) == [0, 2]
```

Use one tuple (u, v, lower, upper) per undirected edge. Vertices may be integer or string identifiers. The graph must be simple. The bags are lists of distinct vertices. Each link joins two zero-based bag indices and each edge has a host containing both ends. The bags containing a given vertex must induce a connected subtree. For the linear dependence on input size at fixed width and weight range, supply a decomposition of maximum degree three after the edge leaves are attached. The function branches in verify.py shows how to distribute incidences over duplicate bags. A single bag via star(edges) is intended only for tiny examples.

The profiles method accepts integers and exact fractions (fractions.Fraction). The prices method requires an integer-weight bipartite graph. It explicitly enumerates prices up to the largest positive endpoint. Large weights can make this method impractical. The solver returns pairs (alpha, beta) in input order for maximum-weight matching with the empty matching allowed. The function mandatory returns zero-based indices. Sum the query costs at those indices for a minimum total cost.

## Files and scope

- [thresholds.py](thresholds.py) implements the two message algorithms in Sections 5 and 6. One implementation uses normalized matching values, the other uses vertex prices for bipartite graphs.
- [ladder.py](ladder.py) builds the paired-rail reduction and the reverse test of Corollary 4.3. An independent constrained matching sweep checks the numerical gap and rail witnesses. Planarity is justified by the embedding in the article.
- [width.py](width.py) verifies the size-five frontier bound, including the three local vertices after inserting the output copy of Y. It also checks branch-set connectivity and the exact quotient for the line graph of the prism when there are at least four stages. The 120 graphs have all items equal to 2, with 1 through 20 stages and chain lengths 1, 2, 3, 4, 16 and 32. The 17 stage counts from 4 through 20 give 102 minor checks. The proof of the width lower bound in Lemma 4.2 is independent of these checks.
- [extra.py](extra.py) checks every individual chain threshold using all 64 rail corners and the two common extremes of the other chain profits. For three-row grids of 4, 6, 8 and 10 columns it times both message algorithms after checking the grid generator against the two-row implementation. We report only completed series. An exploratory grid run was stopped at 3 by 12 before three repetitions were recorded for that size.
- [verify.py](verify.py) compares against direct enumeration and tests the reduction. The seed used for small graph data is 260186. The rail cases use all nondecreasing positive sequences of length 1 through 4 with entries at most 6 and even total.
- [benchmark.py](benchmark.py) constructs the grids and path squares and times the message algorithms and a vectorized matching-corner enumeration. The enumeration backend is only for the small reported cases and uses checked limits on bit masks and integer ranges. Empty cells in results.csv mean that a method was not run. The last five lines vary the endpoint bound W.
- [mip.py](mip.py) solves the two mixed-integer models per grid edge in equation (17). mip.csv records the four completed grid sizes. A separate exploratory run at 32 columns was stopped before the three repetitions finished. It is excluded from the script's default cases and from the timing data.
- [results.csv](results.csv) and mip.csv contain medians of three process CPU times in milliseconds after warm-up. The recorded machine reported an AMD EPYC 9V74 CPU. The measurements are specific to these inputs and this machine.
- [verify_output.txt](verify_output.txt) is the reference transcript. Run `sha256sum -c SHA256SUMS` from the repository root to verify the source and data files.

## License

The code, documentation and example data in this repository are provided under the [MIT License](LICENSE).

## Disclosure

Generative AI assisted with development of the code and tests, as described in the manuscript.
