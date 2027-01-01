"""Continuous checks of prescribed recovery groups on constructed rationals.

This file adapts the project's earlier check_clip._lp, check_recovery.continuous
and 27 constructed cases. The oracle uses only the two absolute errors and
rational linear programming. The adjacent recovery module supplies the answers
under test. No data files, accounts, external solvers or random inputs are used.

Write d = f - b and u = g - b. If at least one u is fixed by a known
or requested reading, clipping the other u to the range of fixed levels
contracts each difference without reversing it.
This cannot increase |t| - |t-D|. Within a fixed ordering of all u the first
term is linear and the second, with its minus sign, is concave. A minimum
exists at a vertex, where each tied block meets a fixed level. Otherwise the
block could move in both directions. This justifies the inner enumeration.
The requested values in the outer optimization range over the real line.

Counts distinguish cases from orders, LP solves, and repeated evaluations.
An LP completion score is one assignment to labeled levels at one solve.
The witness check uses distinct numerical levels for each engine separately.
"""
from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
from math import comb
from pathlib import Path
import sys

if __package__:
    from .recovery import Comparison
else:
    # Isolated mode omits the script directory from the import search path.
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    try:
        from recovery import Comparison
    finally:
        del sys.path[0]


def require(ok, *context):
    if not ok:
        raise AssertionError(context)


def _lp(rows):
    """Maximize the last nonnegative variable, Ax <= b, b >= 0.

    Start at the slack basis. Use Bland's pivot rule and verify the primal
    and dual certificates against the original rows before accepting.
    """
    n, m = len(rows[0][0]), len(rows)
    tab = []
    for i, (a, b) in enumerate(rows):
        require(len(a) == n and b >= 0, "invalid LP row")
        tab.append(list(map(F, a)) + [F(i == j) for j in range(m)] + [F(b)])
    tab.append([F(0)] * (n - 1) + [F(-1)] + [F(0)] * (m + 1))
    basis = list(range(n, n + m))
    while True:
        j = next((k for k, x in enumerate(tab[-1][:-1]) if x < 0), None)
        if j is None:
            break
        _, _, i = min((tab[k][-1] / tab[k][j], basis[k], k)
                      for k in range(m) if tab[k][j] > 0)
        scale = tab[i][j]
        tab[i] = [x / scale for x in tab[i]]
        basis[i] = j
        for k, row in enumerate(tab):
            if k != i and row[j]:
                tab[k] = [x - row[j] * y for x, y in zip(row, tab[i])]
    x = [F(0)] * n
    for i, j in enumerate(basis):
        if j < n:
            x[j] = tab[i][-1]
    dual = tab[-1][n:-1]
    require(min(x + dual) >= 0, "negative primal or dual variable")
    for a, b in rows:
        require(sum(s * t for s, t in zip(a, x)) <= b, "primal infeasible")
    for j in range(n):
        bound = sum(y * a[j] for y, (a, _) in zip(dual, rows))
        require(bound >= int(j == n - 1), "dual infeasible")
    require(x[-1] == sum(y * b for y, (_, b) in zip(dual, rows)),
            "nonzero duality gap")
    return x[:-1], x[-1]


def score(d, u):
    """Raw numerator in residual coordinates for the continuous oracle."""
    return sum(abs(u[i] - u[j]) - abs(u[i] - d[i] - u[j] + d[j])
               for i, j in combinations(range(len(d)), 2))


def continuous(d, u, ids, count):
    """Maximize the raw lower endpoint over unrestricted requested readings.

    Fix an order of all known and recovered u. For each assignment of the
    remaining u to these levels the first absolute difference is linear,
    the subtracted absolute difference concave. Its supporting affine
    functions are valid upper bounds on the minimum over all assignments.
    A violated support gives a new row. The finite row pool and exact dual
    checks imply optimality at termination. Signed, unbounded movements
    are represented by a difference of nonnegative LP variables.
    """
    n = len(d)
    preset = sorted((i for i, t in enumerate(u) if t is not None),
                    key=lambda i: (u[i], i))
    fixed = set(preset)
    orderables = tuple(preset) + tuple(ids)
    missing = [i for i in range(n) if i not in orderables]
    maxabs = sum(abs(x - y) for x, y in combinations(d, 2))
    if not orderables:
        # Setting all u to zero reaches the sum of pairwise lower bounds.
        count["empty_control_cases"] += 1
        return -maxabs
    count["cases_with_lp"] += 1
    ans = None
    r = len(ids)
    dim = 2 * r
    movement = {}
    for i in orderables:
        movement[i] = tuple(int(i == k) * sign for sign in (1, -1) for k in ids)
    # The preset order breaks ties by identity. The requested levels may
    # lie on either side of, or coincide with, any preset level.
    for order in permutations(orderables):
        if [i for i in order if i in fixed] != preset:
            continue
        count["orders"] += 1
        rank = {i: j for j, i in enumerate(order)}
        # An origin satisfying this order so that every row has nonnegative RHS.
        start = {}
        at = u[preset[0]] if preset else 0
        for i in order:
            if i in fixed:
                at = u[i]
            start[i] = at
        # The last variable bounds the shifted score S + maxabs in [0, 2 maxabs].
        rows = [((0,) * dim + (1,), 2 * maxabs)]
        for i, j in zip(order, order[1:]):
            net = tuple(a - b for a, b in zip(movement[i], movement[j]))
            rows.append((net + (0,), start[j] - start[i]))
        while True:
            move, upper = _lp(rows)
            count["primal_dual_checks"] += 1
            truth = {i: start[i] + sum(x * y for x, y in zip(movement[i], move))
                     for i in orderables}
            loc = list(range(n))
            minimum = None
            for assign in product(order, repeat=len(missing)):
                count["lp_completion_scores"] += 1
                for i, k in zip(missing, assign):
                    loc[i] = k
                val = maxabs + score(d, [truth[k] for k in loc])
                if minimum is None or val < minimum:
                    minimum, worst = val, loc.copy()
            require(minimum <= upper, "LP bound", order, minimum, upper)
            if upper == minimum:
                break
            # Supporting line for the active assignment, computed from the
            # original loss. On a tie of the second abs, either sign works.
            coef = [0] * dim
            for i, j in combinations(range(n), 2):
                k, h = worst[i], worst[j]
                s = 1 if rank[k] >= rank[h] else -1
                t = 1 if truth[k] - d[i] >= truth[h] - d[j] else -1
                for b in range(dim):
                    coef[b] += (s - t) * (movement[k][b] - movement[h][b])
            constant = minimum - sum(a * b for a, b in zip(coef, move))
            row = (tuple(-a for a in coef) + (1,), constant)
            require(row not in rows, "repeated LP row", row)
            rows.append(row)
        ans = minimum if ans is None else max(ans, minimum)
    return ans - maxabs


def raw_score(b, f, g):
    """Substitute forecast and reference differences into both losses."""
    return sum(abs((g[i] - g[j]) - (b[i] - b[j]))
               - abs((g[i] - g[j]) - (f[i] - f[j]))
               for i, j in combinations(range(len(g)), 2))


def worst_for_readings(b, f, g, ids, readings):
    """Hold the specific requested values fixed and minimize over the rest."""
    fixed = [i for i, t in enumerate(g) if t is not None or i in ids]
    gaps = [i for i in range(len(g)) if i not in fixed]
    levels = sorted({readings[i] - b[i] for i in fixed}) or [0]
    complete = list(readings)
    minimum, evaluations = None, 0
    for assignment in product(levels, repeat=len(gaps)):
        for i, h in zip(gaps, assignment):
            complete[i] = b[i] + h
        value = raw_score(b, f, complete)
        minimum = value if minimum is None else min(minimum, value)
        evaluations += 1
    return minimum, evaluations


def check(d, v, ids, blocked, count, *, expected=None, reverse=False):
    """The earlier examples specify d = f - b and the fixed v = g - f."""
    b, f = (0,) * len(d), d
    g = tuple(None if t is None else t + x for t, x in zip(v, f))
    if reverse:
        b, f = f, b
    differences = tuple(y - x for x, y in zip(b, f))
    u = tuple(None if t is None else t - x for t, x in zip(g, b))
    optimum = continuous(differences, u, ids, count)
    if expected is not None:
        require(optimum == expected, "hand calculation", d, ids, optimum, expected)
        count["hand_values"] += 1

    for engine in ("auto", "sweep", "all"):
        cert = Comparison(b, f, g, blocked=blocked, engine=engine).fixed(reversed(ids))
        answer = cert.readings
        context = (d, v, ids, reverse, engine)
        require(len(cert.selected) == len(ids) and set(cert.selected) == set(ids),
                "wrong group", context)
        require(len(answer) == len(g) and all(type(x) in (F, int) for x in answer),
                "inexact or incomplete readings", context)
        require(all(t is None or t == answer[i] for i, t in enumerate(g)),
                "changed fixed reference", context)
        require(isinstance(cert.score, F) and cert.score * comb(len(g), 2) == optimum,
                "wrong normalized optimum", context, cert.score, optimum)
        require(raw_score(b, f, answer) == optimum, "wrong full score", context)
        worst, evaluations = worst_for_readings(b, f, g, ids, answer)
        require(worst == optimum, "completion is not worst", context, worst, optimum)
        count["witness_completion_scores"] += evaluations
        count["certificates"] += 1
    count["cases"] += 1
    return optimum


def original_cases(count):
    seven_d = (0, 14, 17, 18, 23, 24, 43)
    seven_v = (0, -43, None, None, None, 0, -43)
    for ids, val in (((2,), -58), ((3,), -64), ((4,), -56),
                     ((2, 3), 2), ((2, 4), -2), ((3, 4), -6)):
        check(seven_d, seven_v, ids, (), count, expected=val)
    check((10, -10, 1, 4), (0, 21, None, None), (2,), (3,), count,
           expected=-39)
    check((0, 1, 2), (None, 0, None), (0,), (), count, expected=-2)
    check((0, 2, 1), (0, None, None), (2,), (), count, expected=-2)
    check((0, 0, 0), (-2, 0, None), (2,), (), count, expected=0)
    # Exactly zero, then one rational step on each side.
    for eps in (0, F(1, 10**12), F(-1, 10**12)):
        check((0, 2), (0, -1 + eps), (), (), count, expected=2 * eps)
    for d, v, ids in (
        ((3, -2, 0), (None,) * 3, (0, 1)),
        ((3, -2, 0), (None,) * 3, ()),
        ((0, 5, 2, 7), (6, None, None, -1), (1, 2)),
        ((1, 1, -1, 0, 0), (None, None, 1, -1, None), (1, 4)),
        ((F(-2, 3), 0, F(1, 2), F(5, 3), 1), (F(1, 7), None, None, -2, None), (1, 2)),
        ((0, -2, 1, 2, 4, -1), (2, 8, None, None, None, None), (2, 3, 4)),
        ((-1, 2, -3, 0, 2), (1, -1, 3, None, None), ()),
    ):
        check(d, v, ids, (), count)
        check(d, v, ids, (), count, reverse=True)


def additional_cases(count):
    # The six-site prefix example and the three equally spaced candidates.
    check((10, -10, 22, 1, 4, 13), (0, 21, 22, None, None, None),
          (3,), (4, 5), count, expected=2)
    values = [check((0, 2, 3, 6, 9), (0, None, None, None, None),
                    (i,), (), count, expected=value)
              for i, value in ((2, -36), (3, -22), (4, -10))]
    require(values[0] + values[2] < 2 * values[1] <= 2 * max(values[0], values[2]),
            "convexity counterexample", values)

    # One full vector can match the optimal value with a suboptimal request.
    d = (0, 0, 1, 0)
    g = (0, 2, None, None)
    # Here v equals g at both fixed sites because their forecast is zero.
    optimum = check(d, g, (2,), (3,), count, expected=1)
    b = (0,) * len(d)
    wrong = (0, 2, 1, 0)
    worst, _ = worst_for_readings(b, d, g, (2,), wrong)
    require(raw_score(b, d, wrong) == optimum and worst == -1,
            "misleading completion", worst)
    count["misleading_completions"] = 1


def run():
    names = ("cases cases_with_lp empty_control_cases hand_values orders "
             "primal_dual_checks lp_completion_scores certificates "
             "witness_completion_scores")
    original = dict.fromkeys(names.split(), 0)
    additional = dict.fromkeys(names.split(), 0)
    original_cases(original)
    additional_cases(additional)
    require(original["cases"] == 27 and additional["cases"] == 5, "case coverage")
    return {"status": "pass", "original": original, "additional": additional}


if __name__ == "__main__":
    print(json.dumps(run(), sort_keys=True))
