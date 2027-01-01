"""Exact synthetic checks for the shared-ranks DAG corollary. No file input.

The oracle enumerates actual edge paths and evaluates their vertex maxima.
Only the candidate solver uses chords, slope prefixes and shortest paths.
All identifiers are zero-based. The first and last vertices are s and t.
"""
import json
from bisect import bisect_left
from fractions import Fraction as F
from itertools import accumulate


def require(ok, *details):
    if not ok:
        raise AssertionError(details)


def via_chords(ranks, heights, edges, peaks, *, negative_control=False):
    """Return (value, tuple of edge indices), or None for no path."""
    order = sorted(range(len(ranks)), key=ranks.__getitem__)
    adj = [[] for _ in order]
    for i, (a, b, cost) in enumerate(edges):
        require(ranks[a] < ranks[b], 'nonincreasing rank')
        adj[a].append((b, cost, i))
    require(ranks[0] == heights[0] == 0)
    require(negative_control or all(w >= 0 for y, w in peaks), 'negative weight')
    terms = sorted(peaks)
    slopes = [y for y, w in terms]
    mass = list(accumulate((w for y, w in terms), initial=0))
    moment = list(accumulate((w*y for y, w in terms), initial=0))

    def segment(start, end):
        length = ranks[end] - ranks[start]
        rise = heights[end] - heights[start]
        allowed = [0 <= r-ranks[start] <= length and
                   length*(z-heights[start]) <= (r-ranks[start])*rise
                   for r, z in zip(ranks, heights)]
        label, pred = {start: 0}, {}
        for u in order:
            if u in label:
                for v, cost, i in adj[u]:
                    cand = label[u]+cost
                    if allowed[v] and (v not in label or cand < label[v]):
                        label[v], pred[v] = cand, i
        return label.get(end), pred

    dist, parent = {0: 0}, {}
    for u in order:
        if u not in dist:
            continue
        for v in order:
            length = ranks[v]-ranks[u]
            if length <= 0:
                continue
            cost, _ = segment(u, v)
            if cost is None:
                continue
            rise = heights[v]-heights[u]
            k = bisect_left(slopes, F(rise, length))
            cand = dist[u]+cost+rise*mass[k]-length*moment[k]
            if v not in dist or cand < dist[v]:
                dist[v], parent[v] = cand, u
    t = len(ranks)-1
    if t not in dist:
        return None
    path, v = [], t
    while v:
        u = parent[v]
        _, pred = segment(u, v)
        while v != u:
            i = pred[v]
            path.append(i)
            v = edges[i][0]
    return dist[t], tuple(reversed(path))


def exhaustive(ranks, heights, edges, peaks):
    """Depth-first enumeration, retaining all ties for the witness test."""
    def walk(vertices, path, cost):
        u = vertices[-1]
        if u == len(ranks)-1:
            yield cost + sum(w*max(heights[v]-ranks[v]*y for v in vertices)
                             for y, w in peaks), path
            return
        for i, (a, b, price) in enumerate(edges):
            if u == a:
                yield from walk(vertices+(b,), path+(i,), cost+price)
    return list(walk((0,), (), 0))


def cases():
    # All edge subsets of two small systems. Vertex identifiers are not
    # topological in the first. Vertices 1 and 2 tie in rank in the second.
    terms = ((F(1, 2), 2), (0, 1), (-1, F(1, 3)), (F(1, 2), 1), (2, 0))
    for ranks, heights, pool, lists in (
        ((0, 2, F(1, 2), F(7, 2)), (0, F(5, 3), -1, F(7, 4)),
         ((0, 2, -2), (2, 1, F(2, 3)), (1, 3, F(-1, 3)),
          (0, 1, -1), (2, 3, 1), (0, 3, 0)), ((), terms)),
        ((0, F(2, 3), F(2, 3), 3), (0, -1, 1, 0),
         ((0, 1, -2), (0, 2, -2), (1, 3, 1), (2, 3, 1), (0, 3, -1)),
         (terms, ((0, 0),))),
    ):
        for mask in range(1 << len(pool)):
            edges = tuple(e for i, e in enumerate(pool) if mask & (1 << i))
            for peaks in lists:
                yield ranks, heights, edges, peaks
    yield (0,), (0,), (), terms
    yield (0, 1, 3), (0, 2, 6), ((0, 1, 2), (0, 1, -3), (1, 2, 0)), ((2, 1),)
    yield (0, 1, 2), (0, -3, -1), ((0, 1, 0), (1, 2, 0)), ((0, 1),)


def main():
    reachable = missing = paths = ties = 0
    for args in cases():
        got = via_chords(*args)
        results = exhaustive(*args)
        if not results:
            require(got is None, args, got)
            missing += 1
            continue
        best = min(val for val, path in results)
        winners = [(val, path) for val, path in results if val == best]
        require(got in winners, args, got, winners)
        reachable += 1
        paths += len(results)
        ties += len(winners) > 1

    # Outside the corollary. Force the invalid extension to expose the error.
    bad = ((0, 1, 2), (0, -1, 0), ((0, 1, 0), (1, 2, 0)), ((0, -1),))
    require(exhaustive(*bad) == [(0, (0, 1))])
    require(via_chords(*bad, negative_control=True) == (-1, (0, 1)))
    print(json.dumps(dict(reachable=reachable, unreachable=missing,
                          paths=paths, ties=ties, negative_control=[0, -1],
                          status="pass"), sort_keys=True))


if __name__ == '__main__':
    main()
