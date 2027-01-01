"""Exact synthetic checks for one or two distinct gap differences. No project code or data are imported."""

from bisect import bisect_left, bisect_right
from fractions import Fraction as Q
from heapq import merge
from itertools import (accumulate, combinations, combinations_with_replacement,
                       groupby, pairwise, product)
import json
from operator import itemgetter
from typing import NamedTuple


first = itemgetter(0)


def require_exact(c, x, *slopes):
    for name, values in (("c", c), ("x", x), ("slope", slopes)):
        if any(type(v) not in (int, Q) for v in values):
            raise TypeError(f"{name} entries must be int or Fraction")


def prepare(c, x, *weights):
    if any(type(m) is not int or m <= 0 for m in weights):
        raise ValueError("multiplicities must be positive integers")
    if any(u > v for u, v in pairwise(x)):
        raise ValueError("x must be nondecreasing")
    C = tuple(accumulate(c, initial=0))
    X = tuple(accumulate(x, initial=0))
    base = sum(C) + sum(X) + len(c) * X[-1] - C[-1] - X[-1]
    return C, X, base


class Cap:
    """Zero-based j, and t counts original steps before x[j]."""

    def __init__(self, C, X, y):
        g = [v - i * y for i, v in enumerate(C)]
        self.left = list(accumulate(g, max))
        self.right = list(accumulate(reversed(g), max))[::-1]
        self.f = [v - j * y for j, v in enumerate(X)]
        self.floor = max(0, g[-1] + self.f[-1], self.left[-1] + min(self.f))

    def threshold(self, j, t):
        if self.f[j + 1] <= self.f[j]:
            return max(self.floor, self.left[t] + self.f[j])
        return max(self.floor, self.right[t] + self.f[j + 1])


class Answer(NamedTuple):
    value: int | Q
    caps: tuple
    positions: tuple


def recover(C, x, base, limits, best):
    value, *caps = best
    positions = []
    for j, b in enumerate(x):
        allowed = (t for t in range(len(C))
                   if all(limit.threshold(j, t) <= p
                          for limit, p in zip(limits, caps)))
        positions.append(min(allowed, key=lambda t: C[t] - t * b))
    return Answer(base + value, tuple(caps), tuple(positions))


def solve_one(c, x, y, m):
    require_exact(c, x, y)
    C, X, base = prepare(c, x, m)
    limit = Cap(C, X, y)
    a, r = len(c), len(x)
    split = bisect_right(x, y)

    def step_stream(j):
        rows = range(a + 1) if j < split else range(a, -1, -1)
        return ((limit.threshold(j, t), j, t) for t in rows)

    def row_stream(t, steps):
        return ((limit.threshold(j, t), j, t) for j in steps)

    if r <= 2 * (a + 1):
        streams = [step_stream(j) for j in range(r)]
    else:
        streams = [row_stream(t, steps) for t in range(a + 1)
                   for steps in (range(split - 1, -1, -1), range(split, r))]
    streams.append([(limit.floor, -1, 0)])
    current = [None] * r
    total = 0
    best = None
    for p, batch in groupby(merge(*streams, key=first), key=first):
        for _, j, t in batch:
            if j < 0:
                continue
            h = C[t] - t * x[j]
            old = current[j]
            if old is None or h < old:
                total += h - (0 if old is None else old)
                current[j] = h
        candidate = (total + m * p, p)
        if best is None or candidate < best:
            best = candidate
    return recover(C, x, base, (limit,), best)


class PriceTree:
    """Lexicographic minima of (missing steps, finite price, cap index)."""

    def __init__(self, coords, r, m):
        self.n = n = 1 << (len(coords) - 1).bit_length()
        self.best = [(r + 1, 0, -1)] * (2 * n)
        self.lazy = [(0, 0)] * (2 * n)
        for i, p in enumerate(coords):
            self.best[n + i] = (r, m * p, i)
        for v in range(n - 1, 0, -1):
            self.best[v] = min(self.best[2 * v], self.best[2 * v + 1])

    def replace(self, left, right, old, new):
        if left < right and old != new:
            change = (-1, new) if old is None else (0, new - old)
            self._add(1, 0, self.n, left, right, change)

    def _add(self, v, lo, hi, left, right, change):
        # Each node includes its own lazy offset, excluding all ancestors.
        dm, dc = self.lazy[v]
        if left <= lo and hi <= right:
            dm += change[0]
            dc += change[1]
            self.lazy[v] = dm, dc
            n, price, i = self.best[v]
            self.best[v] = n + change[0], price + change[1], i
            return
        mid = (lo + hi) // 2
        if left < mid:
            self._add(2 * v, lo, mid, left, right, change)
        if right > mid:
            self._add(2 * v + 1, mid, hi, left, right, change)
        n, price, i = min(self.best[2 * v], self.best[2 * v + 1])
        self.best[v] = n + dm, price + dc, i


def solve_two(c, x, y1, m1, y2, m2):
    require_exact(c, x, y1, y2)
    if y1 >= y2:
        raise ValueError("two distinct slopes in increasing order required")
    C, X, base = prepare(c, x, m1, m2)
    low, high = Cap(C, X, y1), Cap(C, X, y2)
    events = [(low.floor, -1, high.floor, 0)]
    for j, b in enumerate(x):
        rows = range(len(C)) if b <= y1 else range(len(c), -1, -1)
        for t in rows:
            events.append((low.threshold(j, t), j, high.threshold(j, t),
                           C[t] - t * b))
    events.sort(key=first)  # Stable ties preserve the chosen row direction.
    coords = [v for v, _ in groupby(sorted(e[2] for e in events))]
    size = len(coords)
    tree = PriceTree(coords, len(x), m2)
    tails = [None] * len(x)
    stacks = [[] for _ in x]
    best = None
    for p, batch in groupby(events, key=first):
        for _, j, beta, h in batch:
            if j < 0:
                continue
            i = bisect_left(coords, beta)
            if not y1 < x[j] <= y2:
                # Increasing beta. All earlier candidates cover this suffix.
                old = tails[j]
                if old is None or h < old:
                    tree.replace(i, size, old, h)
                    tails[j] = h
                continue
            # Decreasing beta. Stack top starts the leftmost finite segment.
            stack = stacks[j]
            if stack and stack[-1][0] == i and stack[-1][1] <= h:
                continue
            tree.replace(i, stack[-1][0] if stack else size, None, h)
            while stack and stack[-1][1] >= h:
                begin, old = stack.pop()
                tree.replace(begin, stack[-1][0] if stack else size, old, h)
            stack.append((i, h))
        missing, price, i = tree.best[1]
        candidate = (price + m1 * p, p, coords[i])
        if missing == 0 and (best is None or candidate < best):
            best = candidate
    return recover(C, x, base, (low, high), best)


def all_paths(c, x):
    """Independent oracle: generate every word and accumulate actual heights."""
    for places in combinations(range(len(c) + len(x)), len(x)):
        heights = [0]
        steps = iter(c)
        j = 0
        for i in range(len(c) + len(x)):
            if j < len(places) and i == places[j]:
                b = x[j]
                j += 1
            else:
                b = next(steps)
            heights.append(heights[-1] + b)
        yield tuple(t - j for j, t in enumerate(places)), heights


def peak(heights, y):
    return max(z - i * y for i, z in enumerate(heights))


def check_grid(c, x, slopes, counts):
    C, X, _ = prepare(c, x)
    limits = [Cap(C, X, y) for y in slopes]
    paths = {}
    for pos, z in all_paths(c, x):
        peaks = tuple(peak(z, y) for y in slopes)
        for limit, actual in zip(limits, peaks):
            implied = max([limit.floor] + [limit.threshold(j, t)
                                          for j, t in enumerate(pos)])
            assert implied == actual, (c, x, pos, implied, actual)
        paths[pos] = sum(z[1:-1]), peaks
    counts["grids"] += 1
    counts["paths"] += len(paths)
    counts["path_peaks"] += len(paths) * len(slopes)

    def compare(answer, indices, weights):
        def score(entry):
            area, peaks = entry
            return area + sum(w * peaks[i] for i, w in zip(indices, weights))

        optimum = min(map(score, paths.values()))
        assert answer.positions in paths, (c, x, answer)
        witness = paths[answer.positions]
        assert score(witness) == answer.value == optimum, (c, x, answer, optimum)
        assert answer.caps == tuple(witness[1][i] for i in indices), answer

    for i, m in enumerate((1, 2, 3)):
        compare(solve_one(c, x, slopes[i], m), (i,), (m,))
        counts["one_value_and_witness"] += 1
    for i, j, m1, m2 in ((0, 1, 1, 2), (0, 2, 2, 1), (1, 2, 1, 3),
                         (0, 2, 1, 1)):
        compare(solve_two(c, x, slopes[i], m1, slopes[j], m2), (i, j), (m1, m2))
        counts["two_value_and_witness"] += 1


def check_conflict():
    c, x = (2, -2), (0,)
    triples = [(sum(z[1:-1]), peak(z, -1), peak(z, 1))
               for _, z in all_paths(c, x)]
    assert triples == [(2, 4, 0), (4, 4, 1), (2, 3, 1)]
    assert sum(map(min, zip(*triples))) == 5
    assert solve_two(c, x, -1, 1, 1, 1).value == min(map(sum, triples)) == 6
    return triples


def check_rejections():
    invalid = ((solve_one, ((), (), 0, 0)), (solve_one, ((), (1, 0), 0, 1)),
               (solve_two, ((), (), 0, 0, 1, 1)), (solve_two, ((), (), 0, 1, 1, -1)),
               (solve_two, ((), (), 0, 1, 0, 1)), (solve_two, ((), (), 1, 1, 0, 1)))
    for solver, args in invalid:
        try:
            solver(*args)
        except ValueError:
            continue
        raise AssertionError(args)
    return len(invalid)


def check_exact_inputs():
    # One original step, no interior height. Peaks are exactly 1 and 0.
    T = 2**54
    c = (T + 1,)
    one = solve_one(c, (), T, 1)
    two = solve_two(c, (), T, 1, T + 4, 1)
    assert one == Answer(1, (1,), ())
    assert two == Answer(1, (1, 0), ())
    rejected = 0
    for v in (True, float(T)):
        invalid = ((solve_one, ((v,), (), T, 1)),
                   (solve_one, (c, (v,), T, 1)),
                   (solve_one, (c, (), v, 1)),
                   (solve_two, ((v,), (), T, 1, T + 4, 1)),
                   (solve_two, (c, (v,), T, 1, T + 4, 1)),
                   (solve_two, (c, (), v, 1, T + 4, 1)),
                   (solve_two, (c, (), -1, 1, v, 1)))
        for solver, args in invalid:
            try:
                solver(*args)
            except TypeError:
                rejected += 1
                continue
            raise AssertionError((solver.__name__, args))
    return dict(targets=[one.value, two.value], rejected_types=rejected)


def main():
    if not __debug__:
        raise RuntimeError("assertions required")
    counts = dict(grids=0, paths=0, path_peaks=0,
                  one_value_and_witness=0, two_value_and_witness=0)
    alphabet = (-3, 0, 3)
    for a, r in product(range(4), repeat=2):
        for c in product(alphabet, repeat=a):
            for x in combinations_with_replacement(alphabet, r):
                check_grid(c, x, (-1, 0, 1), counts)
    for c, x in (((2, -2), (0,)), ((5, -1), (-5, 1)),
                 ((5, -8, 4, -6, 3), (-2, -1, 0, 1, 2)),
                 ((0,), (-3, -1, -1, 0, 1, 2, 4))):
        check_grid(c, x, (-1, 0, 1), counts)
    slopes = (Q(-2, 3), Q(1, 5), Q(3, 2))
    check_grid((Q(7, 3), Q(-11, 4), Q(8, 5)), (Q(-2, 3), 0, Q(3, 2)), slopes, counts)
    check_grid((Q(1, 5), -2, Q(5, 2), -3), (Q(1, 5), Q(1, 5), 1), slopes, counts)
    print(json.dumps(dict(**counts,
                          conflict=check_conflict(), rejected=check_rejections(),
                          exact_inputs=check_exact_inputs(),
                          status="pass"), indent=2))


if __name__ == "__main__":
    main()
