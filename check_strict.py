"""Standalone exact checks of the sharp exchange bound and optimal groups.

Use constructed integers only, with no input files or solver imports.
Compare exhaustive pair scoring on the two finite sets of readings with
enumeration of interleavings. Both routes assume the finite reductions.
The separate equality family is checked by interleavings alone.
Run with CPython 3.11+:
python -I -B -S -X utf8 check_strict.py
"""
from collections import Counter
from itertools import accumulate, combinations as choose
from itertools import combinations_with_replacement as nondecreasing, product
import json


def require(test, *case):
    if not test:
        raise AssertionError(case)


def raw(da, va, x, remaining, stats):
    """Direct two-player optimization on finite levels, all unordered pairs."""
    d = da + x + remaining
    edges = [(i, j, d[i]-d[j]) for i, j in choose(range(len(d)), 2)]
    ua = tuple(di+vi for di, vi in zip(da, va))
    scores = []
    for vx in product(sorted(set(va)) or (0,), repeat=len(x)):
        uc = ua + tuple(di+vi for di, vi in zip(x, vx))
        row = []
        for ur in product(sorted(set(uc)) or (0,), repeat=len(remaining)):
            u = uc + ur
            s = 0
            for i, j, diff in edges:
                h = u[i]-u[j]
                s += abs(h)-abs(h-diff)
            row.append(s)
        scores.append(min(row))
        stats["raw"] += len(row)
    stats["outer"] += len(scores)
    stats["unique"] += 1
    return max(scores)


def paths(da, va, x, remaining):
    """Direct enumeration of the path objective in unnormalized units."""
    u = sorted(i+j for i, j in zip(da, va))
    c = [i-j for i, j in zip(u, sorted(va))]
    p = len(c)+len(x)
    n = p+len(remaining)
    pair = sum(abs(i-j) for i, j in choose(remaining, 2))
    base = (n-1)*(sum(c)+sum(x))-p*sum(remaining)-pair
    values = []
    for ids in choose(range(p), len(x)):
        left, right = iter(c), iter(sorted(x))
        z = tuple(accumulate((next(right) if i in ids else next(left)
                              for i in range(p)), initial=0))
        peaks = sum(max(v-i*y for i, v in enumerate(z)) for y in remaining)
        values.append(base-2*(sum(z[1:-1])+peaks))
    return max(values)


def check(da, va, d, stats):
    """Test all eligible identities on a sorted multiset of missing differences."""
    a, q = len(da), len(d)
    ids = tuple(range(q))
    score, cache = {}, {}
    stats["profiles"] += 1
    for r in range(1, q-1):
        for chosen in choose(ids, r):
            x = tuple(d[i] for i in chosen)
            # The multiset x also determines its complement in the same d.
            # Reuse that score while keeping identity choices separate below.
            if x not in cache:
                rem = tuple(d[i] for i in ids if i not in chosen)
                value = raw(da, va, x, rem, stats)
                require(value == paths(da, va, x, rem), da, va, x, rem)
                cache[x] = value
            score[chosen] = cache[x]
            stats["labels"] += 1
    for count in range(q-2):
        for other in choose(ids, count):
            free = tuple(i for i in ids if i not in other)
            def value(subset):
                return score[tuple(sorted(other+subset))]
            v = {i: value((i,)) for i in free}
            p = a+count  # Excludes the current candidate.
            for i, j, k in choose(free, 3):
                left, right = d[j]-d[i], d[k]-d[j]
                if min(left, right) == 0:
                    continue
                if p == 0:
                    capacity = sum(abs(r-s) for r, s in choose(d, 2))
                    require(v[i] == v[j] == v[k] == -capacity, da, va, d, other)
                    stats["p0"] += 1
                    continue
                gap = max(v[i], v[k])-v[j]
                require(gap >= 2*min(left, right), da, va, d, other)
                require(v[i]-v[j] >= 2*left or v[k]-v[j] >= 2*right,
                        da, va, d, other, v)
                stats["triples"] += 1
                if gap == 2*min(left, right):
                    stats["sharp"] += 1
                    require(left == right, da, va, d, other, v)
            if p:
                for j in free:
                    small = [i for i in free if d[i] < d[j]]
                    large = [k for k in free if d[k] > d[j]]
                    if not small or not large:
                        continue
                    goodleft = all(v[i]-v[j] >= 2*(d[j]-d[i]) for i in small)
                    goodright = all(v[k]-v[j] >= 2*(d[k]-d[j]) for k in large)
                    require(goodleft or goodright, da, va, d, other, v)
                    stats["directions"] += 1
                    stats["one_side_only"] += (goodleft != goodright)
            # Treat other as mandatory, with free outside eligible blocked.
            # Leave two or more eligible identities unselected so a selected
            # value can lie strictly between two unselected ones.
            for e in range(3, len(free)+1):
                for eligible in choose(free, e):
                    for t in range(1, e-1):
                        if p+t-1 == 0:
                            continue
                        stats["tasks"] += 1
                        groups = {g: value(g) for g in choose(eligible, t)}
                        best = max(groups.values())
                        for selected, v0 in groups.items():
                            if v0 != best:
                                continue
                            stats["optima"] += 1
                            rest = [i for i in eligible if i not in selected]
                            i, k = rest[0], rest[-1]
                            require(not any(d[i] < d[j] < d[k] for j in selected),
                                    da, va, d, other, eligible, selected)
                            stats["label_break"] += any(i < j < k for j in selected)


def family():
    """Check one equality construction for each admissible (p, n) through n=30."""
    cases = 0
    for n in range(4, 31):
        for p in range(1, n-2):
            big = 4*n
            z = [0, 0] if p == 1 else [0, -big, 0]+[-big//2]*(p-2)
            da = tuple(z[i+1]-z[i] for i in range(p))
            va = (0,) if p == 1 else tuple(3*big*(i+1) for i in range(p))
            d = (-1, 0, 1)+(0,)*(n-p-3)
            base = paths(da, va, (), d)
            if p == 1:
                require(base == -2*len(d), n, p, base)
            for i in range(3):
                x, rem = d[i], d[:i]+d[i+1:]
                extra = 0 if p == 1 else 2*big
                require(paths(da, va, (x,), rem) == base+extra+2*abs(x),
                        n, p, x)
            cases += 1
    return cases


def main():
    stats = Counter()
    for a in range(5):
        for q in range(3, min(5, 7-a)+1):
            for da in product((-1, 0, 1), repeat=a):
                for tail in nondecreasing((0, 1, 2), max(0, a-1)):
                    va = (0,)+tail if a else ()
                    for d in nondecreasing((-2, -1, 0, 1, 2), q):
                        check(da, va, d, stats)
    stats["fixed_p_n"] = family()
    print(json.dumps(dict(stats, status="pass"), sort_keys=True))


if __name__ == "__main__":
    main()
