"""Independent arithmetic checks for the order and graph comparisons.

Run with Python 3.11+ and the standard library. No project imports or input data.
Exhaustive methods below are for checking small constructions only.
"""
from fractions import Fraction
from itertools import accumulate, combinations, combinations_with_replacement, product
from math import comb
import json


def require(ok, msg):
    if not ok:
        raise AssertionError(msg)


def paths(c, x):
    # Generate assignments of the new steps to slots, in chronological order.
    for slots in combinations(range(len(c)+len(x)), len(x)):
        new = set(slots)
        a, b = iter(c), iter(x)
        yield tuple(next(b) if i in new else next(a) for i in range(len(c)+len(x)))


def numerator(w, y, rho):
    z = list(accumulate(w, initial=0))
    return sum(z[1:-1]) + rho*max(val-i*y for i, val in enumerate(z))


def offset_orders():
    counts = 0
    costs_at_six = None
    for length in range(2, 9):
        c = (5-2*length,)+(4,)*(length-1)
        k = Fraction(4*length+1, length)
        # Compute weighted completion costs and the actual requirement at each
        # job start. Compute the area separately from the original step list.
        base = sum(i*(k-w) for i,w in enumerate(c+c, 1))
        optimum = None
        for w in paths(c,c):
            stock = 0
            z = 0
            for i, step in enumerate(w, 1):
                stock -= max(0, step-4)
                require(stock >= 0, "negative stock")
                stock += max(0, 4-step)
                z += i*((4*length+1)-length*step)
            require(z == length*(numerator(w,4,1)+2*length+1), "constant shift")
            optimum = min(optimum,z) if optimum is not None else z
            counts += 1
        require(base == 2*length**2+5*length-1 and optimum == (8*length-2)*length,
                "block or interleaved optimum")
        if length == 6:
            costs_at_six = [int(base), optimum//length]
            require(costs_at_six == [101,46], "chain example")
    return counts, costs_at_six


def graph(c, x, y, rho, shift):
    a,r = len(c),len(x)
    C,X = (list(accumulate(z,initial=0)) for z in (c,x))
    G,F = ([v-i*y for i,v in enumerate(z)] for z in (C,X))
    h0 = max(0,G[-1]+F[-1],max(G)+min(F))
    edges = []
    adjust = sum(list(accumulate(x+c))[:-1])
    data = []
    for j,val in enumerate(x):
        cost = [v-i*val for i,v in enumerate(C)]
        delta = 1-min(cost) if shift else 0
        adjust -= delta
        row = []
        for t in range(a+1):
            tmp = F[j]+max(G[:t+1]) if val<=y else F[j+1]+max(G[t:])
            b = rho*max(h0,tmp)
            z = r+1+j*(a+1)+t
            edges.extend(((j,z,cost[t]+delta,b),(z,j+1,0,0)))
            row.append((cost[t],b))
        data.append(row)
    return r+1+r*(a+1),edges,adjust,data


def tree_costs(n, edges):
    # Test connectivity with exactly n-1 edges, without assuming any structure.
    for selected in combinations(range(len(edges)), n-1):
        components = list(range(n))
        total = 0
        peak = 0
        for e in selected:
            u,v,d,b = edges[e]
            i,j = components[u],components[v]
            if i == j:
                break
            components = [j if k==i else k for k in components]
            total += d
            peak = max(peak,b)
        else:
            yield total,peak,set(selected)


def verify_graph(c, x, y, rho):
    n,edges,adjust,data = graph(c,x,y,rho,True)
    reference = min(numerator(w,y,rho) for w in paths(c,x))
    trees = list(tree_costs(n,edges))
    best = min(d+b for d,b,_ in trees)
    require(reference == best+adjust, "graph objective")
    threshold = min(b+min(d for d,w,_ in trees if w<=b)
                    for b in {e[-1] for e in edges} if any(w<=b for d,w,_ in trees))
    require(threshold == best, "threshold identity")
    tied_inversions = 0
    winners = 0
    for d,b,sel in trees:
        if d+b != best:
            continue
        winners += 1
        require(all(i+1 in sel for i in range(0,len(edges),2)), "charged leaf")
        raw = []
        restored = []
        for j,row in enumerate(data):
            chosen = [t for t in range(len(row)) if 2*(j*len(row)+t) in sel]
            require(len(chosen)==1,"one complete connection")
            raw.append(chosen[0])
            restored.append(min((cost,t) for t,(cost,h) in enumerate(row) if h<=b)[1])
        tied_inversions += int(raw != sorted(raw))
        require(restored == sorted(restored), "order")
        steps = []
        k = 0
        for j,t in enumerate(restored):
            steps.extend(c[k:t])
            steps.append(x[j])
            k = t
        steps.extend(c[k:])
        require(numerator(steps,y,rho) == reference, "path recovery")
    return len(trees),winners,tied_inversions


def tree_path(edges, selected, start, root):
    """Return the edge indices from start to root in a small undirected tree."""
    stack = [(start, ())]
    while stack:
        vertex, path = stack.pop()
        if vertex == root:
            return path
        for i in selected:
            u, v, _, _ = edges[i]
            if i not in path and vertex in (u, v):
                stack.append((v if vertex == u else u, path+(i,)))
    raise AssertionError("disconnected tree")


def triangle_exchange():
    """Contrast two path queries when edge (1, 2) enters at the second cap."""
    # Edges are (endpoint, endpoint, additive cost, bottleneck weight).
    edges = ((0,1,10,1), (0,2,1,1), (1,2,2,2))
    initial = {0, 1}
    incoming = 2
    u, v, cost, cap = edges[incoming]
    def additive(i):
        return edges[i][2]

    first = sum(map(additive, initial)) + max(edges[i][3] for i in initial)

    def update(root):
        path = tree_path(edges, initial, v, root)
        heaviest = max(path, key=additive)
        selected = initial
        if cost < additive(heaviest):
            selected = (initial-{heaviest}) | {incoming}
        return additive(heaviest), min(first, cap+sum(map(additive, selected)))

    # Keeping the old root queries only 2--0. Rerooting at u also sees 0--1.
    wrong_max, fixed = update(0)
    right_max, rerooted = update(u)
    optimum = min(d+b for d,b,_ in tree_costs(3, edges))
    require((wrong_max, right_max) == (1, 10), "queried path maxima")
    require((fixed, rerooted) == (12, 5) and rerooted == optimum, "path swap")
    return [fixed, rerooted]


def witnesses():
    n,edges,delta,_ = graph((0,0),(1,),0,1,False)
    erroneous = min(d+b for d,b,_ in tree_costs(n,edges))+delta
    target = min(numerator(w,0,1) for w in paths((0,0),(1,)))
    require((target,erroneous)==(1,0), "unshifted leaf")
    require(verify_graph((0,),(0,0),0,1)[-1] > 0, "unordered optimal tree")
    # Sum completion times for the two prescribed orders in Li's tight family.
    # This checks the ratio formula, without executing a scheduling algorithm.
    ratio_cases = 0
    for h in range(1,33):
        s = 2*h
        best = sum(range(1, s+1))
        alternating = sum(t for t in range(1,2*s+1) if (t-1)//2%2==0)
        require(Fraction(alternating,best) == 2-Fraction(3,s+1), "ratio")
        ratio_cases += 1
    return [erroneous, target], ratio_cases


def main():
    root_costs = triangle_exchange()
    shifted_costs, ratio_cases = witnesses()
    counts = [0]*3
    examples = 0
    vals = (-1,0,1)
    for a,r in product(range(3),(1,2)):
        for c,x in product(product(vals,repeat=a),combinations_with_replacement(vals,r)):
            for y,rho in product(vals,(1,2)):
                check = verify_graph(c,x,y,rho)
                counts = [a1+a2 for a1,a2 in zip(counts,check)]
                examples += 1
    orders, costs_at_six = offset_orders()
    require(examples==702 and orders==sum(comb(2*j,j) for j in range(2,9)), "coverage")
    print(json.dumps(dict(status="pass",graph_cases=examples,trees=counts[0],
                          optimal_trees=counts[1],inverted_optima=counts[2],
                          labeled_interleavings=orders,weighted_costs_at_six=costs_at_six,
                          ratio_cases=ratio_cases,unshifted_vs_correct=shifted_costs,
                          fixed_root_vs_correct=root_costs),sort_keys=True))


if __name__=="__main__":
    main()
