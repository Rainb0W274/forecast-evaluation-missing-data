"""Exhaustive arithmetic checks for the two local sweeps.

Each endpoint is compared with an independent rectangle recurrence. Short
paths are enumerated without a chord decomposition. Storing complete tables
for comparisons here is deliberately separate from solver working space.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import comb
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
try:
    import recovery
    import descending
finally:
    del sys.path[0]


def require(cond, *details):
    if not cond:
        raise AssertionError(details)


def rectangle(Z, B, E, trace=False):
    """A two-row DP. A predecessor map is created only to reconstruct a path."""
    u, v = B
    h, k = E
    L = h-u+k-v
    z = Z[u][v]
    dz = Z[h][k]-z
    previous = [None]*(k-v+1)
    if trace:
        route = {}
    for i in range(u, h+1):
        current = [None]*(k-v+1)
        for j in range(v, k+1):
            if (i, j) == B:
                current[0] = 0
                continue
            if L*(Z[i][j]-z) > (i-u+j-v)*dz:
                continue
            top = previous[j-v]
            left = current[j-v-1] if j > v else None
            if top is not None and (left is None or top <= left):
                current[j-v] = top + Z[i][j]
                if trace:
                    route[i, j] = i-1, j
            elif left is not None:
                current[j-v] = left + Z[i][j]
                if trace:
                    route[i, j] = i, j-1
        previous = current
    if not trace:
        return previous[-1]
    require(previous[-1] is not None, 'missing segment', B, E)
    pos = E
    reversed_path = []
    while pos != B:
        reversed_path.append(pos)
        pos = route[pos]
    return reversed_path[::-1]


def by_paths(c, x, ys, terminal=None):
    """Every prefix of every interleaving, evaluated from its own steps."""
    best = {}
    paths = Counter()

    def visit(i, j, height, total, peaks, before):
        key = i, j
        costs = total + sum(peaks)
        if key not in best or costs < best[key]:
            best[key] = costs
        paths[key] += 1
        if terminal is not None and (i, j) == (len(c), len(x)):
            terminal.append(before + sum(peaks))
        for di, dj, steps, n in ((1, 0, c, i), (0, 1, x, j)):
            if n == len(steps):
                continue
            z = height+steps[n]
            updated = tuple(max(P, z-y*(i+j+1)) for P, y in zip(peaks, ys))
            visit(i+di, j+dj, z, total+z, updated, total)
    visit(0, 0, 0, 0, (0,)*len(ys), 0)
    require(all(paths[i, j] == comb(i+j, i)
                for i in range(len(c)+1) for j in range(len(x)+1)), 'prefix coverage')
    return best, sum(paths.values()), paths[len(c), len(x)]


def ground(c, x):
    a, r = len(c), len(x)
    Z = [[sum(c[:i])+sum(x[:j]) for j in range(r+1)] for i in range(a+1)]
    expected = {}
    for u in range(a+1):
        for v in range(r+1):
            for h in range(u, a+1):
                for k in range(v+int(u == h), r+1):
                    B, E = (u, v), (h, k)
                    L = h-u+k-v
                    lam = F(Z[h][k]-Z[u][v], L)
                    expected[B, E] = (lam, rectangle(Z, B, E))
    require(len(expected) == comb(a+2, 2)*comb(r+2, 2)-(a+1)*(r+1), 'arcs')
    return Z, expected


def ternary():
    pool = (-1, 0, 1)
    for a, r in product(range(5), repeat=2):
        for c in product(pool, repeat=a):
            for x in combinations_with_replacement(pool, r):
                yield c, x, (0, 2, -2, -1, 0, 1)


def directed():
    tiny = F(1, 10**38+7)
    huge = 2**160
    return (
        ((0, -3, 4), (-1,), (0, 0)),
        ((-4, 3, 0), (1,), (0, 0)),
        ((-4, 1, 2), (1,), (1,)),
        ((5, -1), (-5, 1), (0,)),
        ((1, -4, 3), (-1,), ()),
        ((5, -17), (-5, 17), (-1, 2)),
        ((10, -10, 20), (1, 2), (4,)),
        ((10, -10), (2,), (4,)),
        ((1, 0), (0,), (0,)),
        ((0,)*5, (0,)*6, (0,)*4),
        ((1, -3, 4, -8, 10, -12, 14), (-2, -1, -1, 0, 1, 1), (2, 1, 2)),
        ((-tiny, tiny, 2*tiny), (-tiny, 0, tiny), (tiny, -tiny, tiny)),
        ((1+tiny, 1-tiny, 1), (1-tiny, 1, 1+tiny), (1, 1-tiny)),
        ((huge, -huge+1, huge-2, 0), (-huge, huge-1, huge), (1, -huge+2)),
        ((huge+tiny, -huge, -tiny), (-2*tiny, tiny, 3*tiny), (0, tiny)),
        ((F(-1, 3), F(2, 5), F(3, 11), F(-8, 7)), (F(-7, 11), 0, F(5, 13)),
         (F(1, 41), F(-2, 19), F(1, 41))),
        ((), (), ()),
        ((2, 0, 3, -7, 9), (), (4, -3, 0)),
        ((), (-3, -2, -1, 0, 0, 1), (0, 1, 2, 3)),
    )


def compare(c, x, gaps, stats, full=True):
    Z, expected = ground(c, x)
    a, r = len(c), len(x)
    stats['grids'] += 1
    stats['pairs'] += len(expected)
    stats['infeasible'] += sum(cost is None for _, cost in expected.values())
    observed = set()
    for u in range(a+1):
        for v in range(r+1):
            start = u, v
            L, R = c[u:], x[v:]
            reverse = {}
            for h, k, value in descending.arcs(L, R):
                require((h, k) not in reverse, 'duplicate descending')
                reverse[h, k] = value
            for h, k, slope, area in recovery._arcs(L, R):
                require(reverse.pop((h, k)) == area, 'different sweeps', L, R, h, k)
                stop = u+h, v+k
                pair = start, stop
                require(pair not in observed, 'duplicate ascending')
                observed.add(pair)
                global_area = None if area is None else area+(h+k)*Z[u][v]
                require(expected[pair] == (slope, global_area), 'rectangle', c, x, pair)
            require(not reverse, 'unpaired reverse entries')
    require(observed == set(expected), 'missing chord')
    if full:
        best, _, count = by_paths(c, x, gaps)
        optimum = best[a, r]-Z[a][r]
        stats['complete_orders'] += count
    else:
        # Independent level-limited DP checks this target in check_peaks.py.
        optimum = -345
    for engine in ('auto', 'sweep', 'all'):
        sol = recovery.solve_path(c, x, gaps, engine=engine)
        heights = tuple(Z[i][j] for i, j in sol.vertices)
        val = sum(heights[1:-1])+sum(max(h-j*y for j, h in enumerate(heights)) for y in gaps)
        require(val == optimum == sol.cost and heights == sol.heights, 'trace', c, x, engine)
        stats['recovered_paths'] += 1


def controls():
    # For k < split a high column can be active even outside the slice.
    got = {(h, k):area for h, k, _, area in recovery.arcs((0,), (-3, 1))}
    require(got[1, 0] == 0, 'extraneous high column')
    require(recovery.solve_path((10, -10), (2,), (4,)).cost == 16, 'peak alone')
    # Negative and tied slopes, repeated columns, long shallow plateaus.
    for m in (2, 5, 11):
        C = [F(0)]
        for j in range(1, m+1):
            C.extend((F(j), 8*m-F((2*j+2)*j, m)))
        c = tuple(v-u for u, v in zip(C, C[1:]))
        x = (-8*m, 0)
        stats = Counter()
        compare(c, x, (-1, 0, 1), stats)
    for solver in (recovery.arcs, descending.arcs):
        for case in (((1,), (1, -1)), ((0.0,), (1,)), ((True,), ())):
            try:
                list(solver(*case))
            except ValueError:
                continue
            raise AssertionError(('accepted invalid case', case))


def main():
    small, extra, big = Counter(), Counter(), Counter()
    for args in ternary():
        compare(*args, small)
    for args in directed():
        compare(*args, extra)
    X = tuple(i for i in range(-9, 10) if i)
    compare(tuple(-21*i for i in X), tuple(10*i for i in X), (0,)*4, big, full=False)
    controls()
    counts = small+extra+big
    require(counts['pairs'] == 536098 and counts['complete_orders'] == 149681, 'scope')
    print(json.dumps(dict(status='pass', main=small, extra=extra, forty=big,
                          total=counts, additional_plateau_controls=3), sort_keys=True))


if __name__ == "__main__":
    main()
