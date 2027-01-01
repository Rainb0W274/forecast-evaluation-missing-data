"""Check all omissions in the constructed forty-site family using exact arithmetic."""

import json
import sys
from fractions import Fraction as Q
from itertools import accumulate
from math import comb
from pathlib import Path


X = tuple(x for x in range(-9, 10) if x)
PAIRS = comb(40, 2)
REVERSE_H = Q(21, 10)
ROOT_17, ROOT_18 = Q(751, 375), Q(101, 47)
# In increasing order of the magnitude of the omitted difference.
SWITCHES = (Q(7, 5), Q(79, 44), Q(24, 11), Q(113, 44), Q(65, 22),
            Q(147, 44), Q(41, 11), Q(181, 44), Q(9, 2))


def check(condition, *details):
    if not condition:
        raise AssertionError(details)


def reference(h, y, reverse=False):
    """Return the unnormalized value and minimum path cost. Zero y means full.

    Multiply all heights and slopes by the denominator of h. For each pair
    of running peaks store only the least area at that vertex. Every suffix
    adds the same area and updates identical peaks identically. No other
    peak pairs are pruned. The reversed case is used only for a full request.
    """
    num, den = h.numerator, h.denominator
    initial = sorted((num * i for i in X), reverse=not reverse)
    requested = [den * i for i in X if i != y]
    cx = list(accumulate(requested, initial=0))
    slope = den * y
    p = len(initial) + len(requested)
    row = [{} for _ in cx]
    row[0] = {(0, 0): 0}
    for i, a in enumerate(accumulate(initial, initial=0)):
        for j, b in enumerate(cx):
            rank = i + j
            if not rank:
                continue
            height = a + b
            tilted = height - rank * slope
            states = {}
            for previous in (row[j], row[j - 1] if j else {}):
                for (zero_peak, other_peak), area in previous.items():
                    key = (zero_peak if zero_peak > height else height,
                           other_peak if other_peak > tilted else tilted)
                    candidate = area + height
                    if key not in states or candidate < states[key]:
                        states[key] = candidate
            row[j] = states
    # The last height contributes to both peaks but lies outside the area.
    total = sum(initial) + sum(requested)
    cost = min(area + 4 * a + (b if y else 0)
               for (a, b), area in row[-1].items()) - total
    constant = 39 * total - p * slope - 4 * abs(slope)
    return Q(constant - 2 * cost, den), Q(cost, den)


def raw(f, g, reverse=False):
    """Evaluate every unordered pair of actual readings with baseline zero."""
    score = sum(abs(g[i] - g[j]) - abs(g[i] - g[j] - f[i] + f[j])
                for i in range(40) for j in range(i))
    return -score if reverse else score


def completions(h, y):
    """Direct substitution at zero and on the opposite tail, in integer units."""
    num, den = h.numerator, h.denominator
    f = [num * x for x in X] + [den * x for x in X] + [0] * 4
    selected = [x * den + (9 * num if x > 0 else -9 * num) for x in X]
    g = [0] * 18 + selected + [0] * 4
    if not y:
        return (Q(raw(f, g), den),)
    index = 18 + X.index(y)
    g[index] = 0
    zero = Q(raw(f, g), den)
    g[index] = (-1 if y > 0 else 1) * 9 * (num + den)
    return zero, Q(raw(f, g), den)


def sample():
    cases = {Q(1), REVERSE_H, Q(3)}
    for h in SWITCHES:
        cases.update((h - Q(1, 1000), h, h + Q(1, 1000)))
    for h, slope in ((ROOT_17, 1500), (ROOT_18, 1410)):
        cases.update((h - Q(1, slope), h, h + Q(1, slope)))
    return sorted(cases)


def independent():
    results = {}
    for h in sample():
        full = 3030 - 1410 * h
        results[h, 0] = reference(h, 0)
        check(results[h, 0][0] == full == completions(h, 0)[0], h, "full")
        for y in X:
            value, cost = reference(h, y)
            results[h, y] = value, cost
            t = abs(y)
            distance = sum(abs(h * x - t) for x in X)
            base = full - t * (t - 1) - 26 * t
            expected = base - max(distance, 90 + 36 * t)
            zero, tail = completions(h, y)
            check(zero == base - distance and tail == base - 90 - 36 * t,
                  h, y, "completion", zero, tail)
            check(value == expected == min(zero, tail), h, y, value, expected)
            check((zero == tail) == (h == SWITCHES[t - 1]), h, y, "switch")
        best = max(results[h, y][0] for y in X)
        winners = [y for y in X if results[h, y][0] == best]
        check(best == full - max(90 * h + 26, 152) and winners == [-1, 1],
              h, best, winners)
    check(completions(Q(1), 1) == (1504, 1468), "two completions")
    for y, h, slope in ((1, ROOT_17, 1500), (0, ROOT_18, 1410)):
        check([results[h + Q(i, slope), y][0] for i in (-1, 0, 1)] == [1, 0, -1],
              h, "strict threshold")
    rev = reference(REVERSE_H, 0, reverse=True)
    f = [REVERSE_H * x for x in X] + list(X) + [0] * 4
    check(rev[0] == 6845 == raw(f, [0] * 36 + [9 * REVERSE_H] * 4, reverse=True),
          "reverse", rev)
    return results, rev


def production(results, rev):
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    try:
        from recovery import Comparison
    finally:
        sys.path.pop(0)

    count = 0
    for h in sample():
        f = [h * x for x in X] + list(X) + [0] * 4
        model = Comparison([0] * 40, f, [0] * 18 + [None] * 22,
                           blocked=tuple(range(36, 40)))
        requests = [(0, False)]
        if h in (1, SWITCHES[0], ROOT_17, REVERSE_H, ROOT_18, 3):
            requests.append((1, False))
        if h == REVERSE_H:
            requests.extend(((-1, False), (9, False), (0, True)))
        for y, reverse in requests:
            ids = tuple(i for i, x in enumerate(X, 18) if x != y)
            cert = (model.reverse() if reverse else model).fixed(ids)
            value, cost = rev if reverse else results[h, y]
            check(sorted(cert.selected) == list(ids) and cert.readings[:18] == (0,) * 18,
                  h, y, "identities")
            check(cert.path.cost == cost * cert.scale, h, y, "cost")
            check(PAIRS * cert.score == value == raw(f, cert.readings, reverse),
                  h, y, reverse, "score", cert.score, value)
            count += 1
    return count


if __name__ == "__main__":
    results, rev = independent()
    certificates = production(results, rev)
    print(json.dumps({
        "status": "pass", "h_values": len(sample()), "omissions": len(sample()) * len(X),
        "paths_17": comb(35, 17), "paths_18": comb(36, 18),
        "switches": len(SWITCHES), "roots": [str(ROOT_17), str(ROOT_18)],
        "h1_zero_tail": list(map(str, completions(Q(1), 1))),
        "h21_10_best17_full_reverse": [str(results[REVERSE_H, 1][0]),
                                       str(results[REVERSE_H, 0][0]), str(rev[0])],
        "certificates": certificates
    }, sort_keys=True, separators=(",", ":")))
