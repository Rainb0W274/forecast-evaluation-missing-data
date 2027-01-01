"""Finite review of the fixed-dimensional alternative, separate from sweep.

The core uses integer ranks and signed upper orthants. Stable filtering
preserves axis order without sorting again at subproblems. The exhaustive
parts never run inside the core. No observed values, input files or timing.
"""
from bisect import bisect_left
from collections import Counter
from fractions import Fraction
from itertools import accumulate, combinations, combinations_with_replacement, groupby, product
import json


def check(test, *context):
    if not test:
        raise AssertionError(context)


def exact(values):
    values = tuple(values)
    if not all(type(z) in (int, Fraction) for z in values):
        raise TypeError("exact numbers required")
    return values


def prefer(a, b):
    # Maximize signed score, then prefer the earliest representative.
    return a if a[0] > b[0] or (a[0] == b[0] and a[1] < b[1]) else b


def depth(terms, prices, stats):
    """Maximize unary rewards plus the weights of all hit upper orthants."""
    prices = tuple(exact(col) for col in prices)
    d = len(prices)
    if d == 0 or any(not axis for axis in prices):
        raise ValueError('nonempty rank axes required')
    # Materialize once so every sorted order sees the same region list.
    terms = tuple((tuple(point), w) for point, w in terms)
    for start, reward in terms:
        if len(start) != d or any(type(i) is not int or not (0 <= i < len(v))
                                  for i, v in zip(start, prices)):
            raise ValueError('corner must be an in-range integer rank vector')
        if type(reward) not in (int, Fraction):
            raise TypeError('exact reward required')
    indices = range(d)
    original = tuple([(i, z, i) for i, z in enumerate(col)] for col in prices)
    lo = (0,)*d
    hi = tuple(len(col)-1 for col in prices)
    orders = tuple(sorted(terms, key=lambda e: e[0][s]) for s in indices)

    def reduce_axis(s, left, right, table, singles, cuts):
        # Every cut and new slab must start at an inherited breakpoint.
        summary = []
        ci = si = 0
        bump = 0
        for start, value, witness in table:
            if start < left or start > right:
                continue
            check(left <= witness <= right, 'representative outside current domain')
            while si < len(singles) and singles[si][0] <= start:
                check(singles[si][0] == start, 'slab splits old segment')
                bump += singles[si][1]
                si += 1
            candidate = (value+bump, witness)
            if ci < len(cuts) and cuts[ci] == start:
                summary.append((start, *candidate))
                ci += 1
            else:
                check(summary, 'no left segment')
                old, previous, rep = summary[-1]
                summary[-1] = (old, *prefer(candidate, (previous, rep)))
        check(ci == len(cuts) and si == len(singles), 'unaligned breakpoints', s)
        return summary

    def visit(L, R, older, stacks, base, stage, F0, budget):
        stats['nodes'] += 1
        active, reduced = [], []
        F = 0
        for s in indices:
            remain, unary, cuts = [], [], [L[s]]
            for point, w in stacks[s]:
                if any(p > h for p, h in zip(point, R)):
                    continue
                J = [i for i in indices if point[i] > L[i]]
                if not J:
                    if s == 0:
                        base += w
                elif len(J) == 1:
                    if J[0] == s:
                        unary.append((point[s], w))
                else:
                    remain.append((point, w))
                    if point[s] > cuts[-1]:
                        cuts.append(point[s])
                    if s == 0:
                        F += len(J)*(len(J)-1)//2
            active.append(remain)
            reduced.append(reduce_axis(s, L[s], R[s], older[s], unary, cuts))
        check(sum(map(len, reduced)) <= d+2*F, 'size after compression')
        if stage == d:
            check(4*F <= F0, 'round contraction', F, F0)
            stage = 0
            stats['round_ends'] += 1
        if not stage:
            F0 = F
            budget = F
        if not F:
            stats['leaves'] += 1
            return base+sum(table[0][1] for table in reduced), tuple(t[0][2] for t in reduced)
        while True:
            # A round can also end with one or more idle axes after
            # the last real split. Restart the cycle in this same node.
            if stage == d:
                check(4*F <= F0, 'contraction after idle axes', F, F0)
                stats['idle_round_ends'] += 1
                stage = 0
                F0 = budget = F
            candidates = []
            potential = 0
            for point, _ in active[stage]:
                J = [i for i in indices if point[i] > L[i]]
                potential += sum(1 << (int(a < stage)+int(b < stage))
                                 for a, b in combinations(J, 2))
                if stage in J:
                    candidates.append((point[stage], sum(1 << int(i < stage)
                                                         for i in J if i != stage)))
            check(potential <= budget, 'potential increase', stage, potential, budget)
            if candidates:
                break
            stage += 1
        target = sum(w for _, w in candidates)
        partial = 0
        for q, w in candidates:
            partial += w
            if 2*partial >= target:
                break
        check(L[stage] < q <= R[stage], 'bad partition')
        low_cut = R[:stage]+(q-1,)+R[stage+1:]
        high_cut = L[:stage]+(q,)+L[stage+1:]
        first = visit(L, low_cut, reduced, active, base, stage+1, F0, potential)
        second = visit(high_cut, R, reduced, active, base, stage+1, F0, potential)
        return prefer(first, second)
    return visit(lo, hi, original, orders, 0, 0, 0, 0)


def neighbours(cost):
    def scan(order):
        stack = []
        answer = [None]*len(cost)
        for t in order:
            while stack and (cost[stack[-1]], stack[-1]) >= (cost[t], t):
                stack.pop()
            if stack:
                answer[t] = stack[-1]
            stack.append(t)
        return answer
    return scan(range(len(cost))), scan(reversed(range(len(cost))))


def path_value(c, x, positions, slopes, weights):
    """Follow a path directly without evaluating any regions."""
    a = 0
    walk = [0]
    for t, val in zip(positions, x, strict=True):
        check(a <= t <= len(c), 'positions out of order')
        for i in range(a, t):
            walk.append(walk[-1]+c[i])
        a = t
        walk.append(walk[-1]+val)
    for i in range(a, len(c)):
        walk.append(walk[-1]+c[i])
    peaks = tuple(max(z-i*y for i, z in enumerate(walk)) for y in slopes)
    return sum(walk[1:-1])+sum(q*m for q, m in zip(peaks, weights)), peaks, tuple(positions)


def by_boxes(c, x, slopes, weights, stats):
    c, x, slopes = map(exact, (c, x, slopes))
    weights = tuple(weights)
    if not slopes or len(weights) != len(slopes) or any(type(m) is not int or m <= 0 for m in weights):
        raise ValueError('one positive multiplicity per slope')
    if any(i >= j for i, j in zip(slopes, slopes[1:])) or any(i > j for i, j in zip(x, x[1:])):
        raise ValueError('incorrect order')
    a, r, d = len(c), len(x), len(slopes)
    C = tuple(accumulate(c, initial=0))
    offset = sum(tuple(accumulate(x+c, initial=0))[1:-1])
    H = [[C[t]-t*b for t in range(a+1)] for b in x]
    # Compute extrema separately per axis. No imported insertion solver.
    levels = []
    corners = [[[] for _ in C] for _ in x]
    for y in slopes:
        G = [v-i*y for i, v in enumerate(C)]
        D = tuple(accumulate((v-y for v in x), initial=0))
        floor = max(0, G[-1]+D[-1], max(G)+min(D))
        P, S = list(accumulate(G, max)), list(accumulate(G[::-1], max))[::-1]
        vals = [floor]
        for j, b in enumerate(x):
            for t in range(a+1):
                z = max(floor, P[t]+D[j] if b <= y else S[t]+D[j+1])
                corners[j][t].append(z)
                vals.append(z)
        levels.append([v for v, _ in groupby(sorted(vals))])
    bonus = (1+2*sum(max(map(abs, h)) for h in H)
             +sum(m*(v[-1]-v[0]) for v, m in zip(levels, weights)))
    terms = []
    for j, h in enumerate(H):
        points = [tuple(bisect_left(v, p) for v, p in zip(levels, b)) for b in corners[j]]
        left, right = neighbours(h)
        for t, w in enumerate(h):
            pp = points[t]
            reward = bonus-w
            terms.append((pp, reward))
            for neighbour in (left[t], right[t]):
                if neighbour is not None:
                    terms.append((tuple(map(max, pp, points[neighbour])), -reward))
            if left[t] is not None and right[t] is not None:
                terms.append((tuple(map(max, pp, points[left[t]], points[right[t]])), reward))
    check(len(terms) <= 4*r*(a+1), 'term count')
    stats['terms'] += len(terms)
    prices = [[-m*v for v in vs] for vs, m in zip(levels, weights)]
    score, ranks = depth(terms, prices, stats)
    selected = tuple(levels[s][i] for s, i in enumerate(ranks))
    pos = []
    for j in range(r):
        legal = (t for t, cr in enumerate(corners[j]) if all(b <= p for b, p in zip(cr, selected)))
        pos.append(min(legal, key=lambda t: (H[j][t], t)))
    value = offset+r*bonus-score
    check(path_value(c, x, pos, slopes, weights) == (value, selected, tuple(pos)),
          'inconsistent recovered path', c, x, slopes, selected, pos, value)
    return value, selected, tuple(pos)


def brute_words(c, x, slopes, weights):
    """Use all possible step words, independent of threshold or neighbor rules."""
    best = None
    count = 0
    for word in combinations(range(len(c)+len(x)), len(c)):
        count += 1
        i = j = 0
        heights, positions = [0], []
        for s in range(len(c)+len(x)):
            if i < len(c) and word[i] == s:
                change = c[i]
                i += 1
            else:
                change = x[j]
                positions.append(i)
                j += 1
            heights.append(heights[-1]+change)
        peaks = tuple(max(v-y*b for b, v in enumerate(heights)) for y in slopes)
        full = sum(heights[1:-1])+sum(v*m for v, m in zip(peaks, weights))
        candidate = (full, peaks, tuple(positions))
        if best is None or candidate < best:
            best = candidate
    return best, count


def small():
    alphabet = (-3, 0, 3)
    for a, r in product(range(4), repeat=2):
        for c in product(alphabet, repeat=a):
            for x in combinations_with_replacement(alphabet, r):
                yield c, x
    yield from (
        ((2, -2), (0,)),
        ((10, -10, 20), (1, 2)),
        ((3, -1), (-8, 0)),
        ((5, -1), (-5, 1)),
        ((7, -7, 3, -4, 6, -9, 11), (-6, -1, 0, 1, 1, 5)),
        ((0, 1, -2, 3), (0, 0, 0)),
        ((1,), (-6, -5, -3, -3, -1, 1, 2, 3, 6)),
        ((Fraction(-3, 5), Fraction(10, 9), -2), (Fraction(-9, 7), 0, Fraction(2, 5))),
        ((2**81, -2**82, 2**81), (-1, 0, 1)),
    )


def check_generic():
    # These synthetic signed terms need not have come from any interleaving.
    # They check that negative weights and ties survive recursive compression.
    tally = Counter()
    for d in (2, 3, 4):
        for m in (1, 3, 8, 27, 57):
            sizes = tuple(3+(i+m)%4 for i in range(d))
            axes = tuple(tuple(((s+3)*j+m)%7-4 for j in range(n))
                         for s, n in enumerate(sizes))
            terms = []
            for i in range(m):
                b = tuple((i**2+(2*s+1)*i+s+m)%k for s, k in enumerate(sizes))
                terms.append((b, ((i*5+1)%17)-9))
            def calculate(x):
                return (sum(w for corner, w in terms if all(i >= t for i, t in zip(x, corner)))
                        +sum(a[i] for a, i in zip(axes, x)))
            points = product(*(range(k) for k in sizes))
            neg, pos = min((-calculate(p), p) for p in points)
            gold = -neg, pos
            count = 1
            for k in sizes:
                count *= k
            tally['grid_points'] += count
            found = depth(iter(terms), axes, tally)
            check(found == gold, 'arbitrary signed boxes', d, m, found, gold)
            tally['instances'] += 1
    axes = ((0, 0), (0, 0))
    check(depth(iter([((1, 1), 1)]), axes, Counter()) == (1, (1, 1)), 'one-shot terms')
    tally['iterator_regression'] += 1
    for pts, cols in (([((-1, 0), 1)], axes), ([((2, 0), 1)], axes),
                      ([((True, 0), 1)], axes), ([((Fraction(1, 2), 0), -2)], axes),
                      ([((0,), 1)], axes), ([], ((),)), ([], ()), ([((1, 1), 1.0)], axes)):
        try:
            depth(pts, cols, Counter())
        except (ValueError, TypeError):
            tally['invalid_rejected'] += 1
        else:
            raise AssertionError('invalid rank input')
    return tally


def main():
    tests = {}
    for slopes, weights in (((0,), (4,)), ((-1, 1), (1, 2)), ((-1, 0, 1), (2, 1, 1)),
                            ((-2, -1, 0, 1), (1, 2, 3, 1))):
        stats = Counter()
        for c, x in small():
            answer = by_boxes(c, x, slopes, weights, stats)
            oracle, count = brute_words(c, x, slopes, weights)
            check(oracle == answer, 'box optimization', c, x, slopes, weights, oracle, answer)
            stats['cases'] += 1
            stats['complete_words'] += count
        tests[str(len(slopes))] = stats
    print(json.dumps(dict(
                          status='pass', scope='finite synthetic checks, not a benchmark',
                          by_dimension=tests, generic_signed=check_generic()),
                     sort_keys=True, indent=2))


if __name__ == '__main__':
    main()
