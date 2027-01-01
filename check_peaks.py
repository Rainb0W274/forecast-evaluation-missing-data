"""Arithmetic tests of dropping constant peak terms and the 40-item example.

The filtering routine uses two extremal merges and monotone upper hulls.
The first oracle enumerates complete words, optionally discarding local
inversions. A second oracle uses ordinary unit grid edges at fixed heights.
No observations, model fitting or timing. No files are written.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import accumulate, combinations, combinations_with_replacement, product
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
try:
    import recovery
    from check_caps import solve_one
    from check_boxes import by_boxes
finally:
    del sys.path[0]


def verify(ok, *context):
    if not ok:
        raise AssertionError(context)


def words(c, x):
    for sequence in combinations(range(len(c)+len(x)), len(c)):
        i = j = 0
        kind = prior = None
        ok = True
        height = [0]
        for t in range(len(c)+len(x)):
            source = i < len(c) and sequence[i] == t
            value = c[i] if source else x[j]
            if prior is not None and kind != source and prior > value:
                ok = False
            i += int(source)
            j += int(not source)
            height.append(height[-1]+value)
            kind, prior = source, value
        yield ok, height


def merges(c, x):
    # Take the next new element as soon as the next old one permits.
    def early(first, second):
        j = 0
        for t in first:
            while j < len(second) and second[j] <= t:
                yield second[j]
                j += 1
            yield t
        yield from second[j:]
    left = tuple(early(c, x))
    reverse = tuple(early(tuple(-v for v in reversed(c)), tuple(-v for v in reversed(x))))
    right = tuple(-v for v in reversed(reverse))
    return left, right


def upper_walk(steps):
    """Given sorted y, the maximizing rank on the upper chain moves left."""
    hull = []
    for t, z in enumerate(accumulate(steps, initial=0)):
        while len(hull) >= 2:
            (i, f), (j, g) = hull[-2:]
            if (g-f)*(t-j) > (z-g)*(j-i):
                break
            hull.pop()
        hull.append((t, z))

    def query(y):
        while len(hull) >= 2:
            (i, f), (j, g) = hull[-2:]
            if g-f > (j-i)*y:
                break
            hull.pop()
        rank, z = hull[-1]
        return z-rank*y
    return query


def bounds(c, x, ys):
    """Sorted x and sorted slopes. Return lower and upper peaks on local optima."""
    c, x, ys = tuple(c), tuple(x), tuple(ys)
    if any(type(v) not in (int, Q) for seq in (c, x, ys) for v in seq):
        raise TypeError('exact inputs required')
    if any(i > j for seq in (x, ys) for i, j in zip(seq, seq[1:])):
        raise ValueError('ordered second list and ordered slopes required')
    left, right = merges(c, x)
    highest = upper_walk(c)
    earliest = upper_walk(left)
    latest = upper_walk(right)
    total = sum(c)+sum(x)
    j = xx = 0
    for y in ys:
        while j < len(x) and x[j] <= y:
            xx += x[j]
            j += 1
        lower = max(0, total-(len(c)+len(x))*y, highest(y)+xx-j*y)
        upper = max(earliest(y), latest(y))
        yield lower, upper


def peak(z, y):
    return max(v-i*y for i, v in enumerate(z))


def filtered_test(c, x, ys, stats):
    limits = list(bounds(c, x, ys))
    keep = tuple(i for i, (lo, hi) in enumerate(limits) if lo < hi)
    fixed = sum(lo for lo, hi in limits if lo == hi)
    low, high = [None]*len(ys), [None]*len(ys)
    full, reduced = [], []
    for allowed, z in words(c, x):
        stats['words'] += 1
        values = [peak(z, y) for y in ys]
        if allowed:
            stats['locally_ordered'] += 1
            for i, p in enumerate(values):
                low[i] = p if low[i] is None else min(p, low[i])
                high[i] = p if high[i] is None else max(p, high[i])
        area = sum(z[1:-1])
        full.append(area+sum(values))
        reduced.append(area+fixed+sum(values[i] for i in keep))
    verify(limits == list(zip(low, high)), 'extremal peaks', c, x, ys, limits, low, high)
    best = min(full)
    verify(best == min(reduced) and [v == best for v in full] == [v == best for v in reduced],
           'all optimal words', c, x, ys)
    stats['grids'] += 1
    stats['peak_pairs'] += len(ys)
    stats['constant_terms'] += len(ys)-len(keep)
    stats['positive_above_endpoints'] += sum(
        int(lo == hi and lo > max(0, sum(c)+sum(x)-(len(c)+len(x))*y))
        for y, (lo, hi) in zip(ys, limits))
    left, right = (tuple(accumulate(s, initial=0)) for s in merges(c, x))
    stats['equal_extremes_but_variable'] += sum(
        int(lo < hi and peak(left, y) == peak(right, y)) for y, (lo, hi) in zip(ys, limits))


def raw_grid(c, x, weight):
    """One zero slope. Minimize separately at each possible height cap."""
    a, r = len(c), len(x)
    Z = [[sum(c[:i])+sum(x[:j]) for j in range(r+1)] for i in range(a+1)]
    caps = sorted({z for row in Z for z in row if z >= 0})
    exact = [[None]*(r+1) for _ in range(a+1)]
    for p in caps:
        current = [[None]*(r+1) for _ in range(a+1)]
        current[0][0] = 0
        for i in range(a+1):
            for j in range(r+1):
                if Z[i][j] > p:
                    continue
                if i+j:
                    costs = []
                    if i and current[i-1][j] is not None:
                        costs.append(current[i-1][j])
                    if j and current[i][j-1] is not None:
                        costs.append(current[i][j-1])
                    if not costs:
                        continue
                    current[i][j] = min(costs)+Z[i][j]
                option = (current[i][j]+weight*p, p)
                if exact[i][j] is None or option < exact[i][j]:
                    exact[i][j] = option
    return exact, len(caps)


def forty():
    # These imports are compared to the DP, never used to compute it.
    X = tuple(i for i in range(-9, 10) if i)
    c = tuple(-21*i for i in X)
    x = tuple(10*i for i in X)
    grid, size = raw_grid(c, x, 4)
    result = recovery.solve_path(c, x, (0,)*4)
    solution = solve_one(c, x, 0, 4)
    second = by_boxes(c, x, (0,), (4,), Counter())
    verify(tuple(solution) == second == (-345, (495,), (0,)*9+(18,)*9), 'positions')
    verify(grid[-1][-1] == (-345, 495) and size == 77 and -2*solution.value == 690, 'forty')
    verify(result.cost == solution.value and max(result.heights) == 495, 'path')
    return {'caps': size, 'scaled_value': grid[-1][-1][0],
            'scaled_peak': grid[-1][-1][1], 'positions': solution.positions,
            'lower_upper_at_zero': list(bounds(c, x, (0,)))[0]}


def controls():
    c, x = (1, -1), (-1, 1)
    u, v = merges(c, x)
    pair = tuple(peak(tuple(accumulate(w, initial=0)), 0) for w in (u, v))
    verify(pair == (1, 1) and list(bounds(c, x, (0,))) == [(0, 1)], 'both extremes')
    verify(list(bounds(c, (-1,), (0,))) == [(0, 1)] and
           list(bounds(c, (1,), (0,))) == [(1, 2)], 'equal values at boundary')
    c, x = (1, 0, -5), (-1,)
    costs = [(sum(z[1:-1]), peak(z, 0)) for _, z in words(c, x)]
    best = min(area+2*p for area, p in costs)
    greedy = min(costs)
    verify(best == -1 and greedy[0]+2*greedy[1] == 0, 'plateau')
    return {'two_extreme_peaks': pair, 'true_min_peak': 0, 'plateau_correct': best,
            'plateau_wrong_path_rescored': greedy[0]+2*greedy[1]}


def main():
    small, extra = Counter(), Counter()
    for a, r in product(range(5), repeat=2):
        for c in product((-2, 0, 2), repeat=a):
            for x in combinations_with_replacement((-2, 0, 2), r):
                filtered_test(c, x, tuple(range(-3, 4)), small)
    for c, x in (((1, 0, -5), (-1,)), ((3, -7, 4), (-5, -5, 2, 3)),
                 ((Q(7, 5), -1, Q(6, 5)), (-1, 0, Q(11, 10))),
                 ((2**95, -2**96, 2**95), (-2**95, -2, 0, 1, 2, 2**95))):
        filtered_test(c, x, (-3, -1, Q(-1, 7), 0, 0, Q(6, 5), 7), extra)
    print(json.dumps(dict(status='pass', scope='constructed only',
                          ternary=small,
                          extra=extra, forty=forty(), controls=controls()), indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
