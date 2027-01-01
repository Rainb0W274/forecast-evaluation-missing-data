"""Single-start chord areas by a descending sweep of exact slopes.

The public generator arcs(c, x) works in local coordinates at height zero.
All arithmetic is exact. The local test harness supplies integers or Fractions. With a=len(c),
r=len(x) and N=(a+1)(r+1), the bounds are O(N log(a+r+2)) operations and
O(N) cells. They count arithmetic operations, not bit operations.
"""

from collections.abc import Iterator
from fractions import Fraction
from itertools import accumulate, groupby
from operator import itemgetter


class _Fenwick:
    """Zero-based indices. Use either differences or counts in one tree."""

    def __init__(self, size: int):
        self.size = size
        self.tree = [0] * (size + 1)

    def add(self, i: int, delta: int) -> None:
        i += 1
        while i <= self.size:
            self.tree[i] += delta
            i += i & -i

    def prefix(self, i: int) -> int:
        """Sum through i, inclusive."""
        i += 1
        result = 0
        while i:
            result += self.tree[i]
            i -= i & -i
        return result

    def shift(self, start: int, stop: int, delta: int) -> None:
        """Add delta to each point in [start, stop) in a difference tree."""
        if delta and start < stop:
            self.add(start, delta)
            if stop < self.size:
                self.add(stop, -delta)

    def select(self, rank: int) -> int:
        """Locate a present one-based rank in a nonnegative count tree."""
        i = 0
        bit = 1 << (self.size.bit_length() - 1)
        while bit:
            j = i + bit
            if j <= self.size and self.tree[j] < rank:
                rank -= self.tree[j]
                i = j
            bit >>= 1
        return i


def _next_smaller(values: list[int]) -> list[int]:
    """Index of the next strict decrease from each value, or len(values)."""
    stop = len(values)
    jump = [stop] * stop
    stack = []
    for i in range(stop - 1, -1, -1):
        while stack and values[stack[-1]] >= values[i]:
            stack.pop()
        if stack:
            jump[i] = stack[-1]
        stack.append(i)
    return jump


class _HighColumn:
    """Track strict prefix records within each remaining allowed run."""

    def __init__(self, costs: list[int], forbidden: bytearray, total: _Fenwick):
        self.costs = costs
        self.jump = _next_smaller(costs)
        self.total = total
        size = len(costs)
        self.count = _Fenwick(size + 1)
        self.values = [None] * (size + 1)
        self._mark(size, 0)  # Permanent right sentinel.
        best = None
        for i, cost in enumerate(costs):
            if forbidden[i]:
                self._mark(i, 0)
                best = None
                continue
            if best is None or cost < best:
                best = cost
                self._mark(i, best)
            total.shift(i, i + 1, best)

    def _mark(self, i: int, value: int) -> None:
        if self.values[i] is None:
            self.count.add(i, 1)
        self.values[i] = value

    def forbid(self, i: int) -> None:
        # Row zero always has a mark. The next mark may be the sentinel.
        rank = self.count.prefix(i)
        old = self.values[self.count.select(rank)]
        stop = self.count.select(rank + 1)
        self._mark(i, 0)
        self.total.shift(i, i + 1, -old)

        # The old contribution was constant on [i, stop). Every mark
        # created below survives as a record until its own row is forbidden.
        t = i + 1
        while t < stop:
            end = min(self.jump[t], stop)
            self._mark(t, self.costs[t])
            self.total.shift(t, end, self.costs[t] - old)
            t = end


def arcs(
    c: tuple[int, ...], x: tuple[int, ...]
) -> Iterator[tuple[int, int, int | None]]:
    """Yield (h, k, area) once per endpoint other than (0, 0).

    The steps in c keep their given order and x must be nondecreasing.
    Area includes the endpoint, excludes the origin and has no peak penalty.
    Infeasible chords give None. The output order is descending by slope.
    """
    a, r = len(c), len(x)
    if any(type(value) not in (int, Fraction) for value in (*c, *x)):
        raise ValueError("exact entries required")
    if any(x[i] > x[i + 1] for i in range(r - 1)):
        raise ValueError("x must be nondecreasing")

    C = list(accumulate(c, initial=0))
    X = list(accumulate(x, initial=0))
    sum_C = list(accumulate(C))
    sum_X = list(accumulate(X))
    # P[q][h] is the unrestricted minimum insertion cost for step q
    # through row h. U sums P over the first q steps.
    P = [[0] * (a + 1)]
    U = [[0] * (a + 1)]
    for step in x:
        costs = (height - i * step for i, height in enumerate(C))
        P.append(list(accumulate(costs, min)))
        U.append([s + p for s, p in zip(U[-1], P[-1])])

    events = [
        (Fraction(C[h] + X[k], h + k), h, k)
        for h in range(a + 1)
        for k in range(r + 1)
        if h + k
    ]
    # A negative row denotes a switch. A tie is processed in three phases.
    events.extend((Fraction(step), -1, q) for q, step in enumerate(x, 1))
    events.sort(key=itemgetter(0), reverse=True)
    forbidden = [bytearray(a + 1) for _ in range(r + 1)]
    D = [a] * (r + 1)
    Q = r
    low = _Fenwick(a + 1)
    high = _Fenwick(a + 1)
    columns = [None] * (r + 1)
    for h, value in enumerate(U[r]):
        low.shift(h, h + 1, value)

    for _, group in groupby(events, key=itemgetter(0)):
        cells, switches = [], []
        for _, i, w in group:
            if i < 0:
                switches.append(w)
            else:
                cells.append((i, w))

        # Equality is allowed and x equal to the slope is still low.
        for h, k in cells:
            if D[min(k, Q)] < h:
                yield h, k, None
                continue
            area = sum_C[h] + sum_X[k] + h * X[k] + low.prefix(h)
            if k >= Q:
                # Every high column beyond k is forbidden in row h.
                area += high.prefix(h)
            else:
                # Each extra low column is unrestricted through h.
                area += U[k][h] - U[Q][h]
            yield h, k, area

        for i, w in cells:
            forbidden[w][i] = 1
            if 0 < i <= D[w]:
                if w < Q:
                    # Clipped prefix minima change individually on [i,d]
                    # and by a common amount beyond d. These [i,d] are
                    # disjoint over all boundary drops in column w.
                    d = D[w]
                    minima = P[w + 1]
                    new = minima[i - 1]
                    for h in range(i, d + 1):
                        low.shift(h, h + 1, new - minima[h])
                    low.shift(d + 1, a + 1, new - minima[d])
                D[w] = i - 1
            if w > Q:
                columns[w].forbid(i)  # Includes row zero.

        # Build each high column once, with all equal-key cells forbidden.
        for q in switches:
            d = D[q - 1]
            for h in range(a + 1):
                low.shift(h, h + 1, -P[q][min(h, d)])
            costs = [height - i * x[q - 1] for i, height in enumerate(C)]
            columns[q] = _HighColumn(costs, forbidden[q], high)
        Q -= len(switches)
