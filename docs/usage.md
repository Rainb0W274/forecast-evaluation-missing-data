# Python API and reproducibility

[Project overview](../README.md) · [Mathematical guide](method.md) · [How to cite](../CITATION.md)

Run all commands in the repository root containing `recovery.py` and `expected.json`.

## Run the demonstration and checks

Extract the archive and run these commands from its top-level directory with CPython 3.11 or later. The package needs only the standard library. It does not download data, call a service or require trained parameters.

~~~sh
python -I -B -S -X utf8 demo.py
python -I -B -S -X utf8 verify.py
~~~

The demo shows the seven-site selection trap and the forty-site threshold. The verifier checks all 18 Python source fingerprints, then runs fourteen constructed suites and the demo in separate isolated processes. It checks every output against `expected.json`, without rewriting that file. Success ends with `Verified 14 constructed suites and the demonstration` followed by the Python version. The internal manifest covers Python files. For the full archive, documentation and matching report, verify the separately distributed SHA-256 sums. Preserve LF line endings. If verification fails, check the extracted version before editing a source file or a reference value. These are consistency checks on finite examples. Proofs and model assumptions are in the report.

For a short check of the worked examples alone, run `python -I -B -S -X utf8 check_examples.py`. For the exhaustive exchange checks, run `python -I -B -S -X utf8 check_strict.py`. The latter compares two independent evaluation routes that share the finite-level theorem. The tests use integers and exact rational arithmetic without random sampling.

## Use as a module

Run the following example from this directory in a normal interpreter, or place `recovery.py` beside your own script. There is no installation step.

~~~python
from fractions import Fraction
from recovery import Comparison

b = [0] * 7
f = [0, 14, 17, 18, 23, 24, 43]
g = [0, -29, None, None, None, 24, 0]
model = Comparison(b, f, g)

one = model.best(1)
two = model.minimum(Fraction(0))
assert one.selected == (4,)
assert two is not None and two.selected == (2, 3)
assert two.score == Fraction(2, 21)
print(two.requested)
print(two.readings)
~~~

Use zero-based site IDs. The paper's values 17, 18 and 23 are **differences between forecasts**, corresponding to IDs 2, 3 and 4 in this example. The single record with the best score gives a negative guarantee. Only the first two of these three records can certify the designated direction with budget two.

### New observations and restrictions

The numerical inputs `b`, `f` and `g` are ordered by station ID. Lists, tuples and ordered generators work. Passing a dictionary directly would iterate its keys. Passing a set would lose positional meaning. Both are rejected, as are string and byte buffers. Do not hide these containers behind `iter()` or `list()`. If your source is a keyed mapping, first align it to a validated common ID list. The solver cannot detect misalignment once values have been materialized.

A `Comparison` is a **read-only snapshot**. Construct a new object when you receive an actual observation or change the acquisition rules. A fresh observation can overturn a hypothetical certificate.

~~~python
from recovery import Comparison

b, f = (0, 0), (0, 1)
before = Comparison(b, f, (0, None), required={1})
assert before.minimum().selected == (1,)

# Real observation arrives. Rebuild the vector in known station order.
observations = {0: 0, 1: 0}
ids = range(len(b))
if set(observations) != set(ids):
    raise ValueError("missing or unexpected station IDs")
updated_g = tuple(observations[i] for i in ids)
# Site 1 is known now, so remove it from the required set.
after = Comparison(b, f, updated_g)
assert after.best(0).score == -1
assert after.minimum() is None
assert after.reverse().best(0).score == 1
~~~

If only a restriction changes, keep the readings and reconstruct with the new sets. For example, `Comparison(b, f, (0, None), blocked={1}).minimum()` returns `None`. The ID arguments `required`, `blocked` and `fixed(ids)` may be sets. They are not numerical vectors.

### Domain and output

- All three vectors have the same length, at least two. Supply exact integers or `fractions.Fraction`, including for the threshold. For an exact decimal, use `Fraction("0.1")`. Floats and booleans are rejected. Use `None` for missing references only.
- The score is the complete-pair mean absolute error of differences for `b` minus that for `f`. Larger is better for `f`. No pair or missing site is removed from the denominator.
- `Comparison(b, f, g, required=(...), blocked=(...))` accepts disjoint subsets of missing IDs. A required ID consumes one budget unit and its reading is optimized anew for each group. A blocked ID remains in the worst completion. Every other missing ID may be selected at cost one.
- `fixed(ids)` optimizes a prescribed legal set including all required IDs. `best(total)` returns one maximizing group of exactly that size. If two groups tie, the routine may return either. A larger group can always hold its extra readings fixed, so the value for that size also solves the at-most version.
- `minimum(threshold=0)` returns a certificate at the least cost with score **strictly above** the threshold. It chooses a largest guarantee at that cost and returns `None` if no admissible group succeeds. A zero score does not pass a zero threshold.
- `reverse()` exchanges the forecasts and retains the actual known readings. Reoptimize this separate problem for the opposite direction. Its witness can differ.
- A certificate contains `selected` in difference order, `requested` as pairs of IDs and hypothetical readings, `readings` for a complete simultaneous worst case, and `score` in the input units. `path` gives the intermediate grid calculation in integer-scaled units. Use `Fraction(path.cost, scale)` and `Fraction(height, scale)` to recover exact input units. Values returned by the separate `solve_path` function are already in the supplied list units.

### Checking one request without rounding

Use the default `engine="auto"`. If a total group size of one is feasible, `model.best(1).score > tau` decides whether a budget of at most one is sufficient. To distinguish zero from one, also test `model.best(0)` when zero is feasible. The full search `minimum(tau)` starts with all eligible records. Its running time need not equal the single-request bound even if it returns one site.

~~~python
from fractions import Fraction
from recovery import Comparison

tau = Fraction(1, 3)
trial = Comparison((0, 0), (0, tau), (0, None))
cert = trial.best(1)
assert cert.score == tau
assert not (cert.score > tau)
assert trial.minimum(tau) is None
physical_height = Fraction(cert.path.heights[-1], cert.scale)
physical_cost = Fraction(cert.path.cost, cert.scale)
assert physical_height == tau
~~~

The API rejects floating-point thresholds. A comparison written outside the API uses Python's own rules. For instance, `1/3` evaluates to a float slightly below the exact value. Comparing the exact score with that float would wrongly declare a strict win. Use `Fraction(1, 3)` or an exact decimal string, such as `Fraction("0.125")`. Avoid dividing two integer path quantities with `/`, which can round, underflow or overflow.

### Interpreting a result

A positive answer means that **some** readings at the chosen sites would guarantee the stated advantage against **every** completion elsewhere. These are mathematical witnesses. They are not measured values, imputations, recommendations to discard data or estimates of success probability. A negative budget decision rules out certification in that direction under the model. A strict win could still occur in the complete archive.

The selection theorem assumes a complete, equally weighted graph, fixed forecasts, unrestricted individual missing scalars and no coupling across windows. The manuscript supplies counterexamples for changed domains, graphs and weights. No arbitrary graph or per-site cost option is implemented in `Comparison`.

## Algorithms

`engine="auto"` uses a forced order, a single-insertion stack scan, a grid recursion without peaks, a one-threshold heap merge or the local sweep, in that order of applicability. `engine="sweep"` forces the local sweep with bend pruning. `engine="all"` uses the same area sweep with all endpoints. The comparison path is rechecked against separate ordered residuals and the final pairwise dispersion. A checking routine separately substitutes the returned references in the unsorted loss.

For a prescribed group of size r and a known set of size a, the grid has N=(a+1)(r+1) cells. The local algorithm uses O(N+n) stored scalars and indices. It performs O((HN+n) log(n+2)) arithmetic operations and comparisons when H candidate bend endpoints are retained. H can be of order N. Under the default `auto` dispatch the single-request algorithm takes O(n log n) operations including selection. Forced `sweep` and `all` are for algorithm comparisons and can process quadratically many events even with one request. The single-record decision bound counts preprocessing on unsorted input. These bounds count scalar operations and storage cells. Fraction reduction, Python object overhead and bit lengths affect actual resources.

## Verification map

| Script | Question checked |
|---|---|
| `check_grids.py` | Do ascending run merges, independent descending splits in `descending.py` and a rectangular recurrence agree on every arc? Do recovered paths attain the original objective? |
| `check_insertion.py` | Do all single-insertion positions match direct peak evaluation, including ties and sign reversal? |
| `check_continuous.py` | Do the finite reduction and both witnesses agree with a continuous order-by-order linear program with exact primal and dual checks? |
| `check_budget.py` | Do mandatory, optional and blocked identities, the best split and the least sufficient budget agree with exhaustive choices? |
| `check_lower.py` | Are the constructed boundary signs and minimum-gap mappings correct on finite inputs? |
| `check_dag.py` | Does the shared-coordinate graph algorithm match every source-to-target path, including unreachable cases and ties? |
| `check_caps.py` | Are the one- and two-threshold algorithms exact on small lists? |
| `check_boxes.py` | Does a signed-orthant formulation reproduce the optimum and its positions for small fixed numbers of thresholds? |
| `check_peaks.py` | Are all optimal orders preserved by constant-peak screening? Does a separate height-limited recurrence reproduce the forty-site example? |
| `check_interfaces.py` | Do simple-tree costs, tied positions, rerooting and scheduling comparisons match enumeration? |
| `check_examples.py` | Do both five-site cases, the two six-site reconstruction rules, all 15 eight-site paths and the row-merge case agree with direct calculations? |
| `check_strict.py` | Do raw scores and all interleavings agree for 195,825 distinct requests, and do the exchange and tie conditions hold? |
| `check_api.py` | Are snapshots read-only, ambiguous vectors rejected and exact units preserved across solver modes? |
| `check_forty.py` | Does a separate peak-state recursion agree with all 18 omissions at 36 rational scales, including the breakpoints? |

The descending sweep, graph checks, constant-term screening and the higher-dimensional alternatives are research verification tools. They are separate from the default dispatch. The box checker implements coverage priority by a sufficient scalar bonus. The proof uses an equivalent lexicographic pair. Each covered step contributes one winning term. Twice the sum of the largest absolute position cost per step, plus the sum of the weighted threshold ranges, bounds any change in secondary score. The bonus exceeds that bound by one, so coverage takes priority. The checkers may keep whole tables or enumerate exponentially many small examples. Their memory and run times do not measure the production complexity of the mathematical algorithm.

## Reading the exchange result

Write `m = n*(n-1)//2`. The sharp coefficient 2 applies to **m times the score**. For the returned mean score the slope bound is `2/m`. There must be at least one known or other requested site. For an interior candidate, one entire side satisfies the bound. This need not be true of both sides. The extreme-rank statement for **every** full-budget optimum requires at least two known and requested sites combined (a + r ≥ 2) and allows the reordering of tied identities. With no known site and a single request, all choices tie.

The fixed five-site input is `b = [0]*5`, `f = [-3,3,-1,0,1]`, `g = [-2,3,None,None,None]`. Calling `fixed((i,))` for IDs 2, 3 and 4 yields mean scores 1/5, 0 and 1/5. If the first two become required requests instead, set all entries of `g` to `None`, pass `required=(0,1)`, and call `fixed((0,1,i))`. The scores become 3/5, 2/5 and 3/5.

## Replaying the forty-site boundary

Run `python -I -B -S -X utf8 check_forty.py`. The script uses integer-scaled arithmetic and exact fractions. Its reference calculation keeps the minimum area for each pair of peak values on the full grid, independently of the production sweep. It uses the interleaving theorem. It does not enumerate billions of paths one at a time. The two explicit completions are also evaluated from the original pairwise loss.

For the report's symmetric family only, the best score sum at budget 17 equals `3030 - 1410*h - max(90*h + 26, 152)` for h ≥ 1. At h = 1, setting all remaining residuals to zero gives 1504, but the guaranteed sum is 1468. Divide by 780 for the reported mean. The strict minimum budget is 18 exactly when `Fraction(751,375) <= h < Fraction(101,47)`.
