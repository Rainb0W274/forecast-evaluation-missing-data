"""Exact search budgets for a fixed, complete, equally weighted comparison.

No file, network, random or clock input. Mathematical witnesses only.
Public station inputs are int or Fraction, with None for a missing reference.
Internal grid coordinates are zero-based. The lists c and x are in step order.
"""
from __future__ import annotations

from bisect import bisect_left
from collections.abc import Mapping, Set
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import accumulate, groupby
from math import comb, lcm
from typing import Iterable

Number = int | F
Node = tuple[int, int]


def _number(x):
    if type(x) not in (int, F):
        raise ValueError("use int or fractions.Fraction, not float or bool")
    return F(x)


_BINARY_OR_TEXT = (str, bytes, bytearray, memoryview)


def _vector(items, name, *, missing=False):
    """Require positionally ordered scalars before consuming any input iterator."""
    if isinstance(items, (Mapping, Set, *_BINARY_OR_TEXT)):
        raise ValueError(f"{name} must be an ordered vector, not a mapping, set or string buffer")
    try:
        values = iter(items)
    except TypeError as exc:
        raise ValueError(f"{name} must be an ordered iterable") from exc
    return tuple(None if missing and item is None else _number(item) for item in values)


def _ids(items, n):
    # Unordered sets of IDs make sense here, unlike positional data vectors.
    if isinstance(items, (Mapping, *_BINARY_OR_TEXT)):
        raise ValueError("pass an iterable of integer station IDs")
    keys = tuple(items)
    if any(type(i) is not int or i < 0 or i >= n for i in keys):
        raise ValueError("indices must be integers in range")
    if len(set(keys)) != len(keys):
        raise ValueError("duplicate station")
    return frozenset(keys)


def _prefix(xs):
    return tuple(accumulate(xs, initial=0))


def _disp(xs):
    ys = sorted(xs)
    return sum((2*i + 1 - len(ys))*v for i, v in enumerate(ys))


class _Steps:
    """Difference array stored in a Fenwick tree. All intervals are half-open."""
    def __init__(self, n):
        self.tree = [0]*(n+1)

    def _add(self, i, amount):
        i += 1
        while i < len(self.tree):
            self.tree[i] += amount
            i += i & -i

    def add(self, lo, hi, amount):
        if amount and lo < hi:
            self._add(lo, amount)
            self._add(hi, -amount)

    def at(self, i):
        total = 0
        i += 1
        while i:
            total += self.tree[i]
            i -= i & -i
        return total


class _Runs:
    """An active column split into contiguous runs, grown by row insertions.

    Only the two endpoints of a run need its opposite endpoint. At the left
    endpoint we also keep the tail of its chain of strict running minima.
    Each row can join this chain at most once and be popped at most once.
    """
    def __init__(self, values, active):
        self.values = values
        self.active = active
        n = len(values)
        self.mate = list(range(n))
        self.tail = list(range(n))
        self.link = [-1]*n

    def insert(self, t, sums):
        e, ok = self.values, self.active
        left = self.mate[t-1] if t and ok[t-1] else t
        right = self.mate[t+1] if t+1 < len(ok) and ok[t+1] else t
        last = self.tail[left]
        if e[t] < e[last]:
            self.link[last] = t
            last = t
        level = e[last]
        sums.add(t, t+1, level)
        if right > t:
            j = t+1
            while j != -1 and e[j] >= level:
                following = self.link[j]
                sums.add(j, right+1 if following == -1 else following, level-e[j])
                j = following
            self.link[last] = j
            if j != -1:
                last = self.tail[t+1]
        self.mate[left], self.mate[right] = right, left
        self.tail[left] = last

    def remove(self, sums):
        # The column switches once. Linear traversal here, no chain searches.
        best = None
        for t, (allowed, value) in enumerate(zip(self.active, self.values)):
            if not allowed:
                best = None
                continue
            if best is None or value < best:
                best = value
            sums.add(t, t+1, -best)


def _arcs(c, x):
    """Yield (row, column, slope, minimum area or None) from one local start.

    The start is (0,0) at height zero and its height is excluded. The end
    is counted. In a global grid translate by the start height times length.
    The sorted integer or rational x list must be nondecreasing.
    """
    a, r = len(c), len(x)
    C, X = _prefix(c), _prefix(x)
    CC, XX = _prefix(C[1:]), _prefix(X[1:])
    # q is the 1-based column after the q-th new step.
    allowed = [bytearray(a+1) for _ in range(r+1)]
    allowed[0][0] = 1
    cut = [0]*(r+1)             # contiguous allowed rows starting at row 1
    low, high = _Steps(a+1), _Steps(a+1)
    totals = [[0]*(r+1) for _ in range(a+1)]
    runs = [None]
    for q, price in enumerate(x, 1):
        values = [v-t*price for t, v in enumerate(C)]
        best = 0
        for t, cost in enumerate(values):
            best = min(best, cost)
            totals[t][q] = totals[t][q-1]+best
        runs.append(_Runs(values, allowed[q]))

    def unrestricted(t, q):
        return totals[t][q]-totals[t][q-1]

    # Advance in slope. A block is activated before switching its tied
    # columns. Queries see both equalities, and all columns are local.
    events = [(F(C[h]+X[k], h+k), h, k)
              for h in range(a+1) for k in range(r+1) if h+k]
    events.extend((price, -1, q) for q, price in enumerate(x, 1))
    events.sort(key=lambda ev: ev[0])
    split = 0
    for slope, batch in groupby(events, key=lambda ev: ev[0]):
        batch = list(batch)
        for _, t, w in batch:
            if t < 0:
                continue
            allowed[w][t] = 1
            if w > split:
                runs[w].insert(t, high)
            d = cut[w]
            while d < a and allowed[w][d+1]:
                d += 1
                if w < split:
                    q = w+1
                    low.add(d, a+1, unrestricted(d, q)-unrestricted(d-1, q))
            cut[w] = d
        for _, t, q in batch:
            if t >= 0:
                continue
            if q != split+1:
                raise ArithmeticError("switches out of order")
            runs[q].remove(high)
            runs[q] = None
            split = q
            for h in range(a+1):
                low.add(h, h+1, unrestricted(min(cut[q-1], h), q))
        for _, h, k in batch:
            if h < 0:
                continue
            if cut[min(k, split)] < h:
                yield h, k, slope, None
                continue
            change = low.at(h)
            if k >= split:
                change += high.at(h)
            else:
                # The extra low columns are unrestricted. Extra high columns
                # need not be blocked when k < split, so ignore the high tree.
                change += totals[h][k]-totals[h][split]
            yield h, k, slope, CC[h]+XX[k]+h*X[k]+change


def arcs(c, x):
    """Local area queries for every nonempty chord, with exact slope."""
    c, x = _vector(c, "c"), _vector(x, "x")
    if any(i > j for i, j in zip(x, x[1:])):
        raise ValueError("the inserted list must be nondecreasing")
    return _arcs(c, x)  # validate now, then iterate the events lazily


def _maxima(z, qs):
    """(peak value, first maximizer) for each nondecreasing argument."""
    hull = []
    for t, v in enumerate(z):
        while len(hull) > 1:
            i, j = hull[-2:]
            if (z[j]-z[i])*(t-j) > (v-z[j])*(j-i):
                break
            hull.pop()
        hull.append(t)
    for y in qs:
        while len(hull) > 1:
            i, j = hull[-2:]
            if z[j]-z[i] > y*(j-i):
                break
            hull.pop()
        k = hull[-1]
        yield z[k]-k*y, k


def _half_insert(C, x, ys):
    """Sum of peaks at all positions for the sorted group y >= x."""
    baseline = tuple(m+x-y for (m, _), y in zip(_maxima(C, ys), ys))
    D, Y = _prefix(baseline), _prefix(ys)

    def price(t, lo, hi):
        return C[t]*(hi-lo)-t*(Y[hi]-Y[lo])

    total = D[-1]
    p = len(ys)
    pieces = []  # [i,j) with winning line s. Leftmost interval on top.
    result = []
    for t, height in enumerate(C):
        old = p
        while p and height-t*ys[p-1] > baseline[p-1]:
            p -= 1
        total -= D[old]-D[p]
        q = old
        while pieces:
            i, j, s = pieces[-1]
            gain = height-C[s]
            if gain <= (t-s)*ys[i]:
                break
            if gain > (t-s)*ys[j-1]:
                q = j
                pieces.pop()
                total -= price(s, i, j)
                continue
            lo, hi = i, j-1
            while hi-lo > 1:
                m = (lo+hi)//2
                if gain > (t-s)*ys[m]:
                    lo = m
                else:
                    hi = m
            q = hi
            pieces[-1] = (q, j, s)
            total -= price(s, i, q)
            break
        if p < q:
            total += price(t, p, q)
            pieces.append((p, q, t))
        result.append(total)
    return result


def insertion_costs(c, x, gaps):
    """All interior-area-plus-peak costs for insertion after t = 0,...,a."""
    c, x, gaps = _vector(c, "c"), _number(x), _vector(gaps, "gaps")
    return _insert(c, x, gaps)


def _insert(c, x, gaps):
    a = len(c)
    C = _prefix(c)
    ys = sorted(y for y in gaps if y >= x)
    rev = sorted(-y for y in gaps if y < x)
    forward = _half_insert(C, x, ys)
    backward = _half_insert(_prefix(-v for v in reversed(c)), -x, rev)
    offset = len(rev)*(C[-1]+x)+(a+1)*sum(rev)
    base_area = sum(C)+a*x-C[-1]
    return tuple(base_area+offset+h-t*x+forward[t]+backward[a-t]
                 for t, h in enumerate(C))


def _positions_path(a, positions):
    i = 0
    out = [(0, 0)]
    for j, t in enumerate(positions):
        if not i <= t <= a:
            raise ArithmeticError("out-of-order insertions")
        while i < t:
            i += 1
            out.append((i, j))
        out.append((i, j+1))
    for h in range(i+1, a+1):
        out.append((h, len(positions)))
    return tuple(out)


def _one_cap(c, x, y, copies):
    """Heap merge of monotone threshold streams, one distinct gap value."""
    from bisect import bisect_right
    from heapq import merge
    from operator import itemgetter

    a, r = len(c), len(x)
    C, X = _prefix(c), _prefix(x)
    G = [z-i*y for i, z in enumerate(C)]
    right = tuple(accumulate(reversed(G), max))[::-1]
    left = tuple(accumulate(G, max))
    side = [z-j*y for j, z in enumerate(X)]
    split = bisect_right(x, y)
    floor = max(0, G[-1]+side[-1], left[-1]+side[split])

    def key(j, t):
        return max(floor, left[t]+side[j] if j < split else right[t]+side[j+1])

    def from_column(j):
        rows = range(a+1) if j < split else range(a, -1, -1)
        return ((key(j, t), j, t) for t in rows)

    def from_row(t, columns):
        return ((key(j, t), j, t) for j in columns)

    if r <= 2*(a+1):
        streams = [from_column(j) for j in range(r)]
    else:
        streams = [from_row(t, js) for t in range(a+1)
                   for js in (range(split-1, -1, -1), range(split, r))]
    streams.append([(floor, -1, 0)])
    minima, cost, best = [None]*r, 0, None
    first = itemgetter(0)
    for level, batch in groupby(merge(*streams, key=first), key=first):
        for _, j, t in batch:
            if j < 0:
                continue
            h = C[t]-t*x[j]
            old = minima[j]
            if old is None or h < old:
                minima[j] = h
                cost += h-(0 if old is None else old)
        choice = cost+copies*level, level
        if best is None or choice < best:
            best = choice
    extra, cap = best
    positions = [min((t for t in range(a+1) if key(j, t) <= cap),
                     key=lambda t: C[t]-t*price)
                 for j, price in enumerate(x)]
    base_area = sum(C)+sum(X)+a*X[-1]-C[-1]-X[-1]
    return _positions_path(a, positions), base_area+extra


def _rectangle(C, X, start, end, bounded=True):
    """Recover one minimum-area subpath by direct dynamic programming."""
    u, v = start
    h, k = end
    initial = C[u]+X[v]
    rise = C[h]+X[k]-initial
    length = h+k-u-v
    # Store one predecessor bit per cell. The current row holds the costs.
    pred = [bytearray(k-v+1) for _ in range(h-u+1)]
    row = [None]*(k-v+1)
    for i in range(u, h+1):
        for j in range(v, k+1):
            w = j-v
            if (i, j) == start:
                row[0] = 0
                continue
            z = C[i]+X[j]
            if bounded and (z-initial)*length > rise*(i+j-u-v):
                row[w] = None
                continue
            up = row[w]
            before = row[w-1] if w else None
            if up is not None and (before is None or up <= before):
                row[w] = up+z
                pred[i-u][w] = 1
            elif before is not None:
                row[w] = before+z
    if row[-1] is None:
        raise ArithmeticError("no path under selected chord")
    i, j = end
    reverse = []
    while (i, j) != start:
        reverse.append((i, j))
        if pred[i-u][j-v]:
            i -= 1
        else:
            j -= 1
    return row[-1], tuple(reversed(reverse))


def _sweep(c, x, ys, prune):
    a, r = len(c), len(x)
    C, X, Y = _prefix(c), _prefix(x), _prefix(ys)
    end = a, r
    dist = [[None]*(r+1) for _ in range(a+1)]
    previous = [[None]*(r+1) for _ in range(a+1)]
    dist[0][0] = 0

    def keep(i, j):
        return (not prune or (i, j) in ((0, 0), end)
                or 0 < i < a and c[i-1] > c[i])

    for u in range(a+1):
        for v in range(r+1):
            if (u, v) == end or dist[u][v] is None:
                continue
            z0 = C[u]+X[v]
            for h, k, slope, area in _arcs(c[u:], x[v:]):
                i, j = u+h, v+k
                if area is None or not keep(i, j):
                    continue
                length = h+k
                b = bisect_left(ys, slope)
                fee = b*(C[i]+X[j]-z0)-length*Y[b]
                new = dist[u][v]+area+length*z0+fee
                if dist[i][j] is None or new < dist[i][j]:
                    dist[i][j] = new
                    previous[i][j] = u, v
    # Adjacent selected rectangles intersect only at their common endpoint.
    points = [end]
    while points[-1] != (0, 0):
        i, j = points[-1]
        pred = previous[i][j]
        if pred is None:
            raise ArithmeticError("missing predecessor")
        points.append(pred)
    points.reverse()
    route = [(0, 0)]
    for p, q in zip(points, points[1:]):
        _, tail = _rectangle(C, X, p, q)
        route.extend(tail)
    return tuple(route), dist[a][r]-C[-1]-X[-1]



@dataclass(frozen=True)
class Path:
    engine: str
    vertices: tuple[Node, ...]
    heights: tuple[Number, ...]
    area: Number
    penalty: Number

    @property
    def cost(self):
        return self.area+self.penalty


def solve_path(c, x, gaps, *, engine="auto"):
    """Compute a minimizing interleaving. Heights are in the input units.

    auto: use the applicable shortcut, otherwise the pruned local sweep.
    sweep: force the local sweep with possible-bend pruning.
    all: use every start and destination, still in topological order.
    """
    c, x = _vector(c, "c"), _vector(x, "x")
    ys = tuple(sorted(_vector(gaps, "gaps")))
    if any(i > j for i, j in zip(x, x[1:])):
        raise ValueError("the inserted list must be nondecreasing")
    if not isinstance(engine, str) or engine not in ("auto", "sweep", "all"):
        raise ValueError("unknown engine")
    # Keep integer exact arithmetic inexpensive when no input needs scaling.
    if all(q.denominator == 1 for q in c+x+ys):
        c, x, ys = tuple(map(int, c)), tuple(map(int, x)), tuple(map(int, ys))
    C, X = _prefix(c), _prefix(x)
    a, r = len(c), len(x)
    expected = None
    if engine == "auto" and (not a or not r):
        mode = "forced"
        vertices = _positions_path(a, (0,)*r)
    elif engine == "auto" and r == 1:
        mode = "single"
        costs = _insert(c, x[0], ys)
        expected, t = min((w, i) for i, w in enumerate(costs))
        vertices = _positions_path(a, (t,))
    elif engine == "auto" and not ys:
        mode = "area"
        value, tail = _rectangle(C, X, (0, 0), (a, r), False)
        vertices = ((0, 0),)+tail
        expected = value-C[-1]-X[-1]
    elif engine == "auto" and ys[0] == ys[-1]:
        mode = "one-cap"
        vertices, expected = _one_cap(c, x, ys[0], len(ys))
    else:
        mode = "all" if engine == "all" else "sweep"
        vertices, expected = _sweep(c, x, ys, mode == "sweep")
    if (vertices[0] != (0, 0) or vertices[-1] != (a, r) or
            any((h-i, k-j) not in ((1, 0), (0, 1))
                for (i, j), (h, k) in zip(vertices, vertices[1:]))):
        raise ArithmeticError("invalid path")
    heights = tuple(C[i]+X[j] for i, j in vertices)
    area = sum(heights[1:-1])
    penalty = sum(z for z, _ in _maxima(heights, ys))
    if expected is not None and area+penalty != expected:
        raise ArithmeticError("path cost does not match objective")
    return Path(mode, vertices, heights, area, penalty)


@dataclass(frozen=True)
class Certificate:
    """Selected station IDs, hypothetical full references, normalized guarantee."""
    selected: tuple[int, ...]
    readings: tuple[F, ...]
    score: F
    path: Path             # integer units, divide by scale for physical units
    scale: int

    @property
    def requested(self):
        return tuple((i, self.readings[i]) for i in self.selected)


class Comparison:
    """Compare forecasts b and f against g. Positive scores favor f.

    All vectors are indexed from zero. None indicates a missing g.
    blocked and required specify disjoint subsets of the missing indices.
    The total unit budget includes required indices. No distribution is fitted.
    This object is a read-only snapshot. Construct a new Comparison for new data.
    """
    __slots__ = ("b", "f", "g", "n", "engine", "required", "blocked", "scale",
                 "m", "_d", "_v", "_V", "_c", "eligible", "optional")

    def __setattr__(self, name, value):
        if hasattr(self, name):
            raise AttributeError("read-only comparison; construct a new Comparison")
        object.__setattr__(self, name, value)

    def __delattr__(self, name):
        raise AttributeError("read-only comparison; construct a new Comparison")

    def __init__(self, b: Iterable[Number], f: Iterable[Number],
                 g: Iterable[Number | None], *, required=(), blocked=(),
                 engine="auto"):
        self.b, self.f = _vector(b, "b"), _vector(f, "f")
        self.g = _vector(g, "g", missing=True)
        self.n = n = len(self.b)
        if n < 2 or len(self.f) != n or len(self.g) != n:
            raise ValueError("need equal lengths of at least two")
        if not isinstance(engine, str) or engine not in ("auto", "sweep", "all"):
            raise ValueError("unknown engine")
        self.engine = engine
        self.required, self.blocked = _ids(required, n), _ids(blocked, n)
        if (self.required & self.blocked or
                any(self.g[i] is not None for i in self.required | self.blocked)):
            raise ValueError("required and blocked sets must be disjoint and missing")
        self.scale = s = lcm(*(z.denominator for z in self.b+self.f+self.g
                              if z is not None))
        self.m = comb(n, 2)
        self._d = tuple(int((fi-bi)*s) for bi, fi in zip(self.b, self.f))
        self._v = tuple(None if gi is None else int((gi-fi)*s)
                        for gi, fi in zip(self.g, self.f))
        known = [i for i, vi in enumerate(self._v) if vi is not None]
        self._V = tuple(sorted(self._v[i] for i in known))
        U = sorted(self._v[i]+self._d[i] for i in known)
        self._c = tuple(u-v for u, v in zip(U, self._V))
        self.eligible = tuple(sorted((i for i, vi in enumerate(self._v)
                                      if vi is None and i not in self.blocked),
                                     key=lambda i: (self._d[i], i)))
        self.optional = tuple(i for i in self.eligible if i not in self.required)

    def reverse(self):
        """Exchange forecasts, keeping references, masks and units fixed."""
        return Comparison(self.f, self.b, self.g, required=self.required,
                          blocked=self.blocked, engine=self.engine)

    def fixed(self, chosen: Iterable[int]):
        """Maximize over this group, minimize over all other missing sites."""
        group = _ids(chosen, self.n)
        if not self.required <= group or not group.issubset(self.eligible):
            raise ValueError("invalid group or missing a required site")
        ids = tuple(i for i in self.eligible if i in group)
        d, v = self._d, list(self._v)
        rest = sorted((di, i) for i, di in enumerate(d)
                      if v[i] is None and i not in group)
        gaps = tuple(y for y, _ in rest)
        path = solve_path(self._c, (d[i] for i in ids), gaps, engine=self.engine)
        for (i, j), (_, k) in zip(path.vertices, path.vertices[1:]):
            if k > j:
                v[ids[j]] = self._V[max(0, i-1)] if self._V else 0
        known = [i for i, vi in enumerate(v) if vi is not None]
        U = sorted(v[i]+d[i] for i in known)
        V = sorted(v[i] for i in known)
        z = _prefix(ui-vi for ui, vi in zip(U, V))
        if z != path.heights:
            raise ArithmeticError("outer witness does not attain the selected path")
        p = len(known)
        for (y, i), (_, k) in zip(rest, _maxima(z, gaps)):
            v[i] = (U[min(k, p-1)] if p else 0)-y
        raw = (self.n-1)*z[-1]-p*sum(gaps)-_disp(gaps)-2*path.cost
        if _disp(vi+di for vi, di in zip(v, d))-_disp(v) != raw:
            raise ArithmeticError("score mismatch after witness recovery")
        refs = tuple(F(vi, self.scale)+fi for vi, fi in zip(v, self.f))
        return Certificate(ids, refs, F(raw, self.scale*self.m), path, self.scale)

    def _ends(self, i, j):
        e = len(self.optional)
        return self.required.union(self.optional[:i], self.optional[e-j:])

    def best(self, total: int):
        """Return an optimal group of the given total size, including mandatory sites."""
        m, e = len(self.required), len(self.optional)
        if type(total) is not int or not m <= total <= m+e:
            raise ValueError("budget outside feasible sizes")
        r = total-m
        if r == e:
            return self.fixed(self.eligible)
        return max((self.fixed(self._ends(i, r-i)) for i in range(r+1)),
                   key=lambda answer: answer.score)

    def minimum(self, threshold: Number = 0):
        """Smallest budget giving score > threshold. Return None if impossible.

        Among the cheapest successful groups return a highest-scoring one.
        The returned certificate always includes all mandatory indices.
        """
        tau = _number(threshold)
        e = len(self.optional)
        i, j, winner = 0, e, None
        while True:
            ans = self.fixed(self._ends(i, j))
            if ans.score > tau:
                if (winner is None or (len(ans.selected), -ans.score) <
                        (len(winner.selected), -winner.score)):
                    winner = ans
                if not j:
                    return winner
                j -= 1
            elif i+j == e:
                if i or j != e:
                    raise ArithmeticError("inconsistent full group")
                return None
            else:
                i += 1
