"""Exact regressions for the paper examples and the one-cap row merge.

Run with python -I -B -S -X utf8 check_examples.py in the software directory.
All baselines are zero, so f = d and g = u. The independent max-min below
uses the finite-level reductions, but scores pairs directly without paths.
"""
from fractions import Fraction
from itertools import accumulate, combinations, product
import json
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
try:
    import recovery
finally:
    del sys.path[0]


def equal(actual, expected, case):
    if actual != expected:
        raise AssertionError((case, actual, expected))


def distance(values):
    return sum(abs(a-b) for a, b in combinations(values, 2))


def score(d, u):
    return distance(u) - distance(tuple(t-x for t, x in zip(u, d, strict=True)))


def worst(d, fixed):
    """Enumerate every assignment of fixed u levels to the remaining sites."""
    missing = [i for i in range(len(d)) if i not in fixed]
    levels = sorted(set(fixed.values())) or [0]
    results = []
    for response in product(levels, repeat=len(missing)):
        full = {**fixed, **dict(zip(missing, response))}
        results.append(score(d, tuple(full[i] for i in range(len(d)))))
    return min(results)


def certify(d, known, chosen, *, required=(), blocked=()):
    """Known u values are a prefix. Chosen sites are zero-based indices."""
    fixed = dict(enumerate(known))
    levels = sorted({u-d[i] for i, u in fixed.items()}) or [0]
    values = []
    for v in product(levels, repeat=len(chosen)):
        supplied = {i: d[i]+t for i, t in zip(chosen, v)}
        values.append(worst(d, {**fixed, **supplied}))
    optimum = max(values)
    g = known + (None,)*(len(d)-len(known))
    model = recovery.Comparison((0,)*len(d), d, g, required=required, blocked=blocked)
    cert = model.fixed(chosen)
    equal(sorted(cert.selected), sorted(chosen), "requested identities")
    equal(cert.readings[:len(known)], known, "fixed readings")
    equal(cert.score, Fraction(optimum, comb(len(d), 2)), "normalized optimum")
    equal(score(d, cert.readings), optimum, "certificate pair sum")
    equal(worst(d, {**fixed, **dict(cert.requested)}), optimum, "worst completion")
    return optimum, cert


def triples():
    def values(d, known, expected, required=()):
        answers = []
        for i in range(len(d)-3, len(d)):
            value, _ = certify(d, known, required+(i,), required=required)
            answers.append(value)
        equal(answers, expected, (d, known, required))
        return answers

    d = (-3, 3, -1, 0, 1)
    fixed = values(d, (-2, 3), [2, 0, 2])
    released = values(d, (), [6, 4, 6], required=(0, 1))
    for x, value in zip((-1, 0, 1), fixed):
        equal(worst(d, {0: -2, 1: 3, x+3: x}), value, "explicit five-site witness")
    aligned = values((-2, 2, -1, 0, 1), (-2, 2), [2, 0, 2])
    groups = [(-2, 2, x) for x in (-1, 0, 1)]
    equal([distance(g) for g in groups], [8, 8, 8], "selected distances")
    equal([sum((a-b)**2 for a in g for b in g) for g in groups],
          [52, 48, 52], "selected ordered squared distances")
    return dict(fixed=fixed, released=released, aligned=aligned,
                no_anchor=values((-1, 0, 1), (), [-4, -4, -4]),
                tied=values((1, 0, 0, 1), (1,), [-2, -2, -4]),
                one_anchor=values((0, -1, 0, 1), (0,), [-4, -6, -4]))


def interleavings(c, x):
    """Map insertion slots to heights by spelling out every labeled shuffle."""
    n = len(c)+len(x)
    for indices in combinations(range(n), len(x)):
        old, new = iter(c), iter(x)
        word = (next(new) if i in indices else next(old) for i in range(n))
        slots = tuple(i-j for j, i in enumerate(indices))
        yield slots, tuple(accumulate(word, initial=0))


def components(z, gaps):
    peaks = tuple(max(h-k*y for k, h in enumerate(z)) for y in gaps)
    return (sum(z[1:-1]),) + peaks


def check_path(c, x, gaps, paths, mode):
    costs = {p: sum(components(z, gaps)) for p, z in paths.items()}
    low = min(costs.values())
    winners = [p for p in costs if costs[p] == low]
    path = recovery.solve_path(c, x, gaps)
    equal((path.engine, path.cost), (mode, low), "automatic solver")
    slots = tuple(i for (i, j), (_, k) in zip(path.vertices, path.vertices[1:]) if j < k)
    equal(winners, [slots], "unique optimum")
    equal(path.heights, paths[slots], "winning heights")
    return slots, path


def default_readings(d, known, slots):
    """Reconstruct left neighbors in the sorted v column."""
    levels = sorted(t-d[i] for i, t in enumerate(known))
    return tuple(d[len(known)+j]+levels[max(0, k-1)] for j, k in enumerate(slots))


def check_orders(d, known, requested, slots, heights):
    """Verify that BOTH columns admit the stated slot order, including ties."""
    u = list(known)
    v = [t-d[i] for i, t in enumerate(known)]
    for j, (t, k) in enumerate(zip(requested, slots, strict=True)):
        u.insert(k+j, t)
        v.insert(k+j, t-d[len(known)+j])
    equal(u, sorted(u), ("u order", slots))
    equal(v, sorted(v), ("v order", slots))
    z = tuple(accumulate((a-b for a, b in zip(u, v)), initial=0))
    equal(z, heights, ("realized heights", slots))


def single_insertion():
    c, x, gaps = (10, -10, 22), (1,), (4, 13)
    d, known = c+x+gaps, (10, 11, 44)
    paths = dict(interleavings(c, x))
    costs = [sum(components(paths[(i,)], gaps)) for i in range(4)]
    equal(costs, [20, 29, 18, 42], "insertion costs")
    equal(recovery.insertion_costs(c, x[0], gaps), tuple(costs), "all solver costs")
    exact_t = [1, 10, 22, 44]
    default_t, actual, path_scores = [], [], []
    for i, t in enumerate(exact_t):
        check_orders(d, known, (t,), (i,), paths[(i,)])
        value = worst(d, dict(enumerate(known+(t,))))
        equal(value, 38-2*costs[i], "realized path score")
        path_scores.append(value)
        default, = default_readings(d, known, (i,))
        default_t.append(default)
        actual.append(worst(d, dict(enumerate(known+(default,)))))
    equal(path_scores, [-2, -20, 2, -46], "path scores")
    equal(default_t, [1, 1, 22, 23], "default requests")
    equal(actual, [-2, -2, 2, 2], "default worst scores")
    equal([a-b for a, b in zip(actual, path_scores)], [0, 18, 0, 48], "improvement")
    _, path = check_path(c, x, gaps, paths, "single")
    value, cert = certify(d, known, (3,), blocked=(4, 5))
    equal((value, cert.readings[3], cert.path), (2, 22, path), "optimal request")
    return dict(path_scores=path_scores, exact_t=exact_t, default_t=default_t,
                default_scores=actual)


def eight_sites():
    c, x, gaps = (6, -14, 14, -6), (-3, 3), (-1, 1)
    d, known = c+x+gaps, (6, 7, 36, 37)
    paths = dict(interleavings(c, x))
    equal(len(paths), 15, "eight-site paths")
    # Entries give area, H(+1) and H(-1), in that order.
    retained = {(0, 0): (1, 3, 11), (0, 2): (-13, 1, 11),
                (0, 4): (-11, 1, 7), (2, 2): (-15, 5, 11),
                (2, 4): (-13, 5, 7), (4, 4): (1, 5, 9)}
    scores = {}
    for slots, z in paths.items():
        parts = components(z, (1, -1))
        scores[slots] = -2-2*sum(parts)
        requested = default_readings(d, known, slots)
        if slots in retained:
            equal(parts, retained[slots], ("retained path", slots))
            check_orders(d, known, requested, slots, z)
            equal(worst(d, dict(enumerate(known+requested))), scores[slots], slots)
        else:
            equal(scores[slots] <= -2, True, ("dominated path", slots))
    equal(default_readings(d, known, (1, 4)), (-3, 46), "same readings as LR")
    choices, rescored, solutions = [], [], {}
    for ys, mode in (((), "area"), ((1,), "one-cap"), ((-1,), "one-cap"), (gaps, "sweep")):
        slots, solutions[ys] = check_path(c, x, ys, paths, mode)
        choices.append("".join({0: "L", 2: "M", 4: "R"}[i] for i in slots))
        rescored.append(scores[slots])
    equal(choices, ["MM", "LM", "MR", "LR"], "four objective winners")
    equal(rescored, [-4, 0, 0, 4], "rescored under both peaks")
    value, cert = certify(d, known, (4, 5), blocked=(6, 7))
    equal((value, cert.path, cert.score), (4, solutions[gaps], Fraction(1, 7)), "full optimum")
    equal(cert.readings, known+(-3, 46, 37, 7), "complete worst witness")
    equal(distance(cert.readings), 617, "baseline distance")
    equal(distance([u-xi for u, xi in zip(cert.readings, d)]), 613, "other distance")
    return dict(paths=len(paths), winners=choices, full_scores=rescored,
                witness=[int(t) for t in cert.readings])


def one_cap_rows():
    c, x, gaps = (10, -10), (1,)*6+(9,), (4,)
    # Both row streams are nonempty. A shorter x would select column streams.
    equal(len(x) > 2*(len(c)+1) and x[0] < gaps[0] < x[-1], True, "row merge")
    paths = dict(interleavings(c, x))
    equal(len(paths), 36, "one-cap paths")
    slots, path = check_path(c, x, gaps, paths, "one-cap")
    equal(slots, (0, 0, 2, 2, 2, 2, 2), "row merge insertions")
    word = tuple(b-a for a, b in zip(path.heights, path.heights[1:]))
    equal(word, (1, 1, 10, -10, 1, 1, 1, 1, 9), "row merge word")
    equal((path.area, path.penalty, path.cost), (35, 0, 35), "row merge cost")
    value, cert = certify(c+x+gaps, (10, 11), tuple(range(2, 9)), blocked=(9,))
    equal((value, cert.path, cert.score), (29, path, Fraction(29, 45)), "row merge score")
    return dict(paths=len(paths), word=word, cost=path.cost, mQ=value)


if __name__ == "__main__":
    print(json.dumps(dict(status="pass", triples=triples(), insertion=single_insertion(),
                          eight=eight_sites(), one_cap=one_cap_rows()),
                     sort_keys=True, separators=(",", ":")))
