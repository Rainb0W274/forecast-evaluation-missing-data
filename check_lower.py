"""Finite exact checks of the two decision lower-bound reductions.

These test constructed mappings and boundary signs. They do not establish
asymptotic lower bounds. No empirical inputs or random trials are involved.
"""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
try:
    import recovery
finally:
    del sys.path[0]


def require(ok, *context):
    if not ok:
        raise AssertionError(context)


def capacity(v):
    return sum(abs(a-b) for a, b in combinations(v, 2))


def facets():
    counts = {}
    for k in range(2, 7):
        rhs = 2
        found = set()
        for perm in permutations(range(k)):
            normal = [0]*k
            for j, i in enumerate(perm, 1):
                normal[i] = 2*j-k+1
            found.add(tuple(normal))
            direction = [0]*k
            for j, i in enumerate(perm, 1):
                direction[i] = j*j+1
            unit = F(rhs, 2*sum(direction)+capacity(direction))
            bound = tuple(q*unit for q in direction)
            require(max(bound) < 1 and sum(z*c for z, c in zip(bound, normal)) == 2)
            gap = min(F(1, 3), (1/max(bound)-1)/2)
            for scale in (1-gap, 1, 1+gap):
                w = tuple(v*scale for v in bound)
                require(0 < min(w) and max(w) < 1)
                d = (0, 2)+tuple(1+v for v in w)
                cmp = recovery.Comparison([0]*(k+2), d, (0,)+(None,)*(k+1))
                val = 2-2*sum(w)-capacity(w)
                require(val == 2*(1-scale))
                single = cmp.fixed((1,))
                chosen = cmp.best(1)
                require(single.score*cmp.m == val and chosen.selected == (1,)
                        and chosen.score == single.score and cmp.fixed(()).score < 0)
                if k <= 4:
                    for i in range(1, k+2):
                        x = d[i]
                        ys = d[1:i]+d[i+1:]
                        answer = (k+1)*x-2*sum(ys)-capacity(ys)
                        require(cmp.fixed((i,)).score*cmp.m == answer,
                                'general formula', perm, i)
                        if i != 1:
                            require(answer < val)
        require(len(found) == factorial(k))
        counts[str(k)] = len(found)
    return dict(distinct_per_order=counts, boundary_patches=sum(counts.values()),
                strict_sign_tests=3*sum(counts.values()))


def gap_instance(t, extra):
    """Build the reduction in linear arithmetic work. Only g depends on t."""
    p = len(t)
    h = F(1, 2)
    largest = max(t)
    T = [largest+2*i for i in range(1, p+1)]
    d = [-h, h]*p + [h, -h]*p
    g = [x+b for x in t for b in (-h, h)] + [v for x in T for v in (x, x)]
    d += [0]*(extra+2)
    g += [T[-1]+2]*extra+[None, None]
    return d, g, T


def close_pairs(t, extra):
    # Verification below includes quadratic pair sums outside the reduction.
    d, g, T = gap_instance(t, extra)
    n = 4*len(t)+2+extra
    h = F(1, 2)
    cmp = recovery.Comparison([0]*n, d, g)
    known = sum(abs(g[i]-g[j])-abs(g[i]-d[i]-g[j]+d[j])
                for i, j in combinations(range(n-2), 2))
    expected = 2*sum(max(0, 1-abs(a-b)) for a, b in combinations(t, 2))
    require(known == expected, 'fixed contribution', t, extra)
    # Check every breakpoint of the signed sum of triangular functions.
    trial = sorted({x+b for x in (*t, *T) for b in (-h, 0, h)})

    def contribution(z):
        direct = sum(abs(z-a)-abs(z-a+b) for a, b in zip(g[:-2], d[:-2]))
        positive = sum(max(0, 1-2*abs(z-a)) for a in t)
        negative = sum(max(0, 1-2*abs(z-a)) for a in T)
        require(direct == positive-negative, 'single reading', t, extra, z)
        return direct

    values = [contribution(z) for z in trial]
    require(min(values) == -1 and max(values) >= 1)
    near = min(abs(a-b) for a, b in combinations(t, 2)) < 1
    if not near:
        require(max(values) == 1)
    require(cmp.fixed(()).score*cmp.m == known+2*min(values), 'empty request', t)
    sol = cmp.best(1)
    require(sol.score*cmp.m == known+max(values)-1 and (sol.score > 0) == near, t)
    require(cmp.fixed((n-1,)).score == cmp.fixed((n-2,)).score == sol.score)
    return near


def separated():
    answered = [0, 0]
    for p in (2, 3, 4):
        for t in product((F(-1, 2), 0, 1, F(5, 2)), repeat=p):
            for extra in range(4):
                answered[int(close_pairs(t, extra))] += 1
    require(all(answered))
    return dict(separated=answered[0], close=answered[1], cases=sum(answered))


if __name__ == '__main__':
    print(json.dumps(dict(status='pass', facets=facets(), gaps=separated()), sort_keys=True))
