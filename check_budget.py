"""Exact arithmetic and finite order checks for the budget rules. No external input.

Use only constructed numbers. Optional subsets use a direct finite-level
max-min, conditional on the two level lemmas. Abstract staircases do not
require the score reduction. This file implements no empirical evaluation.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
try:
    import recovery
finally:
    del sys.path[0]


def require(test, *details):
    if not test:
        raise AssertionError(details)


def staircase(e, score, tau):
    i, j, best = 0, e, None
    seen = set()
    while True:
        require(0 <= i <= i+j <= e and (i, j) not in seen, e, i, j)
        seen.add((i, j))
        val = score(i, j)
        if val > tau:
            ans = (i+j, -val, i, j)
            if best is None or ans < best:
                best = ans
            if j == 0:
                break
            j -= 1
        elif i+j == e:
            require((i, j) == (0, e), 'inconsistent full group')
            break
        else:
            i += 1
    require(len(seen) <= 2*e+1, 'probe bound', e)
    return best, seen


def boundaries(e, cuts=()):
    # Success in row i starts at j=cuts[i]. All full groups succeed.
    i = len(cuts)
    if i > e:
        yield cuts
        return
    limit = min(e-i, cuts[-1] if cuts else e)
    for j in range(limit+1):
        yield from boundaries(e, cuts+(j,))


def check_orders():
    tested, peak = 0, 0
    for e in range(9):
        for cuts in (None, *boundaries(e)):
            # With one tied full diagonal, any monotone success region
            # either contains that diagonal or is empty.
            def score(i, j):
                return int(cuts is not None and j >= cuts[i])

            best, seen = staircase(e, score, 0)
            winners = [(i+j, i, j) for i in range(e+1)
                       for j in range(e+1-i) if score(i, j)]
            if winners:
                cost = min(winners)[0]
                require(best and best[0] == cost, e, cuts)
                # Visiting ALL cheapest splits suffices even with a secondary score.
                require(all((i, j) in seen for k, i, j in winners if k == cost), e, cuts)
            else:
                require(best is None and len(seen) == 1, e)
            tested += 1
            peak = max(peak, len(seen))
    return tested, peak


def subsets(items):
    return [frozenset(t) for k in range(len(items)+1) for t in combinations(items, k)]


def score_v(d, v):
    u = [v[i]+x for i, x in enumerate(d)]
    return sum(abs(u[i]-u[j])-abs(v[i]-v[j])
               for i in range(len(d)) for j in range(i))


def direct(d, known, chosen):
    # Each chosen v may independently equal any known v. For every such
    # vector the remaining u range independently over the enlarged u levels.
    val, certificate = None, None
    v_levels = tuple(sorted(set(known.values()))) or (0,)
    order = sorted(chosen)
    for values in product(v_levels, repeat=len(order)):
        fixed = {**known, **dict(zip(order, values))}
        gaps = sorted(set(range(len(d)))-fixed.keys())
        u_levels = tuple(sorted({x+d[i] for i, x in fixed.items()})) or (0,)
        responses = []
        for missing in product(u_levels, repeat=len(gaps)):
            v = {**fixed, **{i:x-d[i] for i, x in zip(gaps, missing)}}
            responses.append((score_v(d, v), tuple(v[i] for i in range(len(d)))))
        worst, trace = min(responses)
        if val is None or val < worst:
            val, certificate = worst, trace
    return F(val, comb(len(d), 2)), certificate


def check_records():
    # Each item specifies prediction differences, known v and blocked identities.
    inputs = (
        ((0, 14, 17, 18, 23, 24, 43), {0:0, 1:-43, 5:0, 6:-43}, ()),
        ((10, -10, 22, 1, 4, 13), {0:0, 1:21, 2:22}, (4, 5)),
        ((0, 0, 1, 0), {0:0, 1:2}, (3,)),
        ((0, -4, 1, 2), {0:6}, ()),
        ((0, 1, 1, 2, 2), {}, (4,)),
        ((3, 0, 1, 1, -2, F(1, 3)), {0:0, 1:F(2, 3)}, ()),
        ((2, -1, 0), {0:1, 1:2, 2:0}, ()),
    )
    total, group_count, targets, splits, triples = 0, 0, 0, 0, 0
    for idx, (diffs, anchors, blocked) in enumerate(inputs):
        for reverse in (False, True):
            d = tuple(-x for x in diffs) if reverse else diffs
            known = {i:x+diffs[i] for i, x in anchors.items()} if reverse else anchors
            eligible = sorted(set(range(len(d)))-known.keys()-set(blocked))
            baseline = tuple(F(i-2, 7) for i in range(len(diffs)))
            other = tuple(x+y for x, y in zip(baseline, diffs))
            refs = tuple(other[i]+anchors[i] if i in anchors else None
                         for i in range(len(diffs)))

            def instance(required):
                model = recovery.Comparison(baseline, other, refs,
                                            required=required, blocked=blocked)
                return model.reverse() if reverse else model

            groups = subsets(eligible)
            results = {J:direct(d, known, J) for J in groups}
            if not reverse and idx == 3:
                require([results[frozenset([i])][0]*6 for i in eligible] == [-11,-17,-13])
            total += 1
            group_count += len(results)
            model = instance(())
            for J, (value, _) in results.items():
                sol = model.fixed(J)
                require(value == sol.score and frozenset(sol.selected) == J, 'group', idx, J)
                require(all(g is None or s == g for s, g in zip(sol.readings, refs)), 'observed')
                trace_v = tuple(h-fi for h, fi in zip(sol.readings, model.f))
                require(score_v(d, trace_v) == sol.score*model.m, 'witness')
                actual = dict(known)
                actual.update({i:trace_v[i] for i in J})
                require(direct(d, actual, ())[0] == value, 'inner minimum', idx, J)
            for M in groups:
                model = instance(M)
                opt = sorted(set(eligible)-M, key=lambda i: (d[i], i))
                e = len(opt)

                def select(i, j):
                    return M.union(opt[:i], opt[e-j:])

                def split_score(i, j):
                    return results[select(i, j)][0]

                values = {J:q for J, (q, _) in results.items() if M <= J}
                for s1, s2, s3 in combinations(opt, 3):
                    ends = [results[M.union([s])][0] for s in (s1, s3)]
                    require(results[M.union([s2])][0] <= max(ends), 'quasiconvexity', M)
                    triples += 1
                for k in range(e+1):
                    exhaustive = max(q for J, q in values.items() if len(J) == k+len(M))
                    require(exhaustive == max(split_score(i, k-i) for i in range(k+1)), idx, M, k)
                    chosen = model.best(k+len(M))
                    require(chosen.score == exhaustive and len(chosen.selected) == k+len(M)
                            and values[frozenset(chosen.selected)] == exhaustive, 'best')
                    splits += 1
                # Test both sides of every possible strict threshold transition.
                levels = sorted(set(values.values()))
                thresholds = set(levels) | {levels[0]-1, levels[-1]+1, F(0)}
                thresholds.update((a+b)/2 for a, b in zip(levels, levels[1:]))
                for tau in sorted(thresholds):
                    best, _ = staircase(e, split_score, tau)
                    ref = min(((len(J), -q) for J, q in values.items() if q > tau), default=None)
                    got = None if best is None else (len(M)+best[0], best[1])
                    require(ref == got, idx, reverse, M, tau, best, ref)
                    answer = model.minimum(tau)
                    if answer is None:
                        require(ref is None, 'false negative', idx, tau)
                    else:
                        require((len(answer.selected), -answer.score) == ref and
                                values[frozenset(answer.selected)] == answer.score, 'minimum')
                    if best is not None:
                        J = select(*best[2:])
                        val, trace = results[J]
                        require(M <= J and not J.intersection(blocked))
                        require(all(trace[i]==known[i] for i in known))
                        require(score_v(d, trace) == val*comb(len(d), 2))
                    targets += 1
    return dict(directed=total, groups=group_count, fixed_budgets=splits,
                strict_thresholds=targets, ordered_triples=triples)


def examples():
    first = recovery.Comparison([0]*7, (0,14,17,18,23,24,43),
                                (0,-29,None,None,None,24,0))
    require(first.best(1).selected == (4,) and first.minimum().selected == (2,3))
    require(first.minimum().score == F(2,21))
    # The raw table in the text uses a denominator of 21.
    all_values = [int(first.fixed(j).score*21) for r in (1,2)
                  for j in combinations((2,3,4), r)]
    require(all_values == [-58,-64,-56,2,-2,-6])
    mid = recovery.Comparison([0]*5, (0,2,3,6,9), (0,None,None,None,None))
    scores = [mid.fixed((i,)).score*10 for i in (2,3,4)]
    require(scores == [-36,-22,-10], 'not convex')
    unknown = recovery.Comparison([0,0], [0,1], [None,None], blocked=(0,1))
    require(unknown.minimum() is None and unknown.best(0).score == -1)

    X = tuple(i for i in range(-9, 10) if i)
    rows = {}
    for h in (F(21,10), F(101,47), F(3)):
        model = recovery.Comparison([0]*40, tuple(h*i for i in X)+X+(0,)*4,
                                    [0]*18+[None]*22, blocked=range(36,40))
        full = model.best(18).score*780
        require(full == 3030-1410*h)
        ans = model.minimum()
        if h == F(21,10):
            alternatives = [model.fixed(set(model.eligible)-{i}).score*780
                            for i in model.eligible]
            require(max(alternatives) == -146 and ans is not None
                    and len(ans.selected) == 18 and ans.score*780 == 69)
            require(model.reverse().best(18).score*780 == 6845)
        else:
            require(ans is None)
        rows[str(h)] = str(full)
    return dict(seven=all_values, forty=rows, reverse_21_over_10=6845,
                leave_one_out=-146, nonconvex=[int(t) for t in scores])


def rejections():
    def make(**kw):
        return recovery.Comparison([0,0,0], [0,1,-1], [0,None,None], **kw)
    obj = make(required=[1], blocked=[2])
    cases = (lambda:make(required=[0]), lambda:make(blocked=[0]),
             lambda:make(required=[1], blocked=[1]), lambda:make(required=[1,1]),
             lambda:make(engine=''), lambda:obj.fixed([1,2]), lambda:obj.fixed([1,1]),
             lambda:obj.fixed([]), lambda:obj.best(0), lambda:obj.best(2),
             lambda:obj.best(True), lambda:obj.minimum(0.0), lambda:obj.minimum(True),
             lambda:recovery.Comparison([1,0], [1,0], [True,None]),
             lambda:recovery.Comparison([0,0], [0,1], [0,float('nan')]),
             lambda:recovery.Comparison([0], [0], [None]))
    for trial in cases:
        try:
            trial()
        except ValueError:
            continue
        raise AssertionError("invalid input accepted")
    return len(cases)


if __name__ == '__main__':
    regions, peak = check_orders()
    print(json.dumps(dict(status='pass', abstract_regions=regions, maximum_visits=peak,
                          records=check_records(), examples=examples(),
                          invalid_requests_rejected=rejections()), sort_keys=True))
