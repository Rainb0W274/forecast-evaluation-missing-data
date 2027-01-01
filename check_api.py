"""Regression checks for snapshots, vector input, exact thresholds and solver dispatch."""
from collections import UserDict
from collections.abc import Set
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
try:
    import recovery
    from recovery import Comparison
finally:
    sys.path.pop(0)


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def rejects(exc, action, *args, **kwargs):
    try:
        action(*args, **kwargs)
    except exc:
        return
    raise AssertionError(f"missing {exc.__name__}")


def snapshot():
    b, f, g = [0, 0], [0, 1], [0, None]
    unobserved = Comparison(b, f, g)
    check(unobserved.minimum().selected == (1,), "original request")
    # User-owned lists can change after construction.
    b[0] = 8
    f[0] = -3
    g[1] = 0
    check((unobserved.b, unobserved.f, unobserved.g) ==
          ((0, 0), (0, 1), (0, None)), "snapshot aliases caller")
    rejects(AttributeError, setattr, unobserved, "g", (0, 0))
    rejects(AttributeError, setattr, unobserved, "blocked", frozenset({1}))
    rejects(AttributeError, setattr, unobserved, "required", frozenset({1}))
    # Check both assignment and deletion, including all cached fields.
    for field in Comparison.__slots__:
        rejects(AttributeError, setattr, unobserved, field, getattr(unobserved, field))
        rejects(AttributeError, delattr, unobserved, field)
    check(unobserved.minimum().selected == (1,), "failed edit changed state")
    zero, one = (0, 0), (0, 1)
    fixed = Comparison(zero, one, zero)
    rejects(AttributeError, setattr, fixed, "g", one)
    check(fixed.fixed(()).score == -1 and fixed.reverse().fixed(()).score == 1,
          "forward/reverse disagree")
    check(fixed.minimum() is None and Comparison(zero, one, one).minimum().score == 1,
          "fresh observations")
    blocked = {1}
    revised = Comparison(zero, one, (0, None), blocked=blocked)
    blocked.clear()
    check(revised.minimum() is None and revised.blocked == {1}, "new restrictions")
    rejects(ValueError, revised.fixed, {1})
    required = {1}
    mandatory = Comparison(zero, one, (0, None), required=required)
    required.clear()
    check(mandatory.fixed({1}).score == 1 and mandatory.required == {1}, "mandatory IDs")
    rejects(ValueError, mandatory.fixed, [])
    return len(Comparison.__slots__)


def positions():
    b, f = (0, 0), (0, 1)
    rejects(ValueError, Comparison, b, f, {0: 0, 1: 0})
    rejects(ValueError, Comparison, b, f, {0: None, 1: None})
    check(len(Comparison(b, f, (None, None)).minimum().selected) == 2,
          "two unknown readings")
    invalid = ({0: 0, 1: 0}, UserDict({1: None, 0: None}), {0, 1},
               frozenset({1, 0}), {0: 1, 1: 0}.keys(), bytes((0, 1)),
               bytearray((0, 1)), memoryview(bytes((0, 1))), "01")
    n = 0
    for bad in invalid:
        for method, args in ((Comparison, (bad, f, b)), (Comparison, (b, bad, b)),
                             (Comparison, (b, f, bad)), (recovery.solve_path, (bad, f, b)),
                             (recovery.solve_path, (b, bad, b)), (recovery.solve_path, (b, f, bad)),
                             (recovery.insertion_costs, (bad, 0, b)),
                             (recovery.insertion_costs, (b, 0, bad)),
                             (recovery.arcs, (bad, f)), (recovery.arcs, (b, bad))):
            rejects(ValueError, method, *args)
            n += 1
        if not isinstance(bad, Set):
            rejects(ValueError, Comparison, b, f, (None, None), required=bad)
    generated = Comparison(iter(b), (v for v in f), iter((0, None)), required={1})
    check(generated.fixed(iter([1])).score == 1, "ordered input iterator")
    check(tuple(recovery.arcs(iter([0]), iter([1]))) == tuple(recovery.arcs([0], [1])),
          "arc iterator")
    return n


def exact_units_and_thresholds():
    for engine in ("auto", "sweep", "all"):
        for width in (Q(1, 3), Q(1, 10**600), Q(10**600, 3)):
            model = Comparison((0, 0), (0, width), (0, None), engine=engine)
            cert = model.best(1)
            check(cert.score == width and Q(cert.path.heights[-1], cert.scale) == width,
                  "exact scaled height")
            check(model.minimum(width) is None, "threshold equality")
            check(model.minimum(width - width/2).selected == (1,), "strict threshold")
            rejects(ValueError, model.minimum, 1/3)
        m = Comparison([0]*4, [Q(v, 11) for v in (10, -10, 1, 4)],
                       [Q(10, 11), 1, None, None], blocked={3}, engine=engine)
        sol = m.fixed((2,))
        check(Q(sol.path.cost, sol.scale) == Q(15, 11), "path scaling")
        check(sol.score == Q(-39, 66), "mean score already in input units")
    return 3 * 3


def dispatch():
    a = 64
    out = {}
    for mode in ("auto", "sweep", "all"):
        model = Comparison((0,)*(a+1), range(a, -1, -1), (0,)*a+(None,), engine=mode)
        cert = model.best(1)
        check(cert.score == -20, "dispatch score")
        out[mode] = cert.path.engine
    check(out == {"auto":"single", "sweep":"sweep", "all":"all"}, "dispatch")
    return out


if __name__ == "__main__":
    print(json.dumps(dict(status="pass", fields=snapshot(), invalid_vectors=positions(),
                          exact_scale_cases=exact_units_and_thresholds(), dispatch=dispatch()),
                     sort_keys=True, separators=(",", ":")))
