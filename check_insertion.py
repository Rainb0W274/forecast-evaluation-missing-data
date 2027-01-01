"""Input families for the single-record algorithm. Enumerate every position."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
try:
    import recovery
finally:
    del sys.path[0]


def brute(c, x, gaps):
    answers = []
    for t in range(len(c)+1):
        z = [0]
        for change in c[:t]+(x,)+c[t:]:
            z.append(z[-1]+change)
        answers.append(sum(z[1:-1])+sum(max(b-i*y for i, b in enumerate(z)) for y in gaps))
    return tuple(answers)


def main():
    count = Counter()
    def test(c, x, gaps):
        check = brute(c, x, gaps)
        answer = recovery.insertion_costs(c, x, gaps)
        if check != answer:
            raise AssertionError((c, x, gaps, check, answer))
        count['cases'] += 1
        count['positions'] += len(answer)
    for a in range(5):
        for c in product((-2, 0, 2), repeat=a):
            for x in (-2, -1, 0, 1, 2):
                for k in range(4):
                    for gaps in combinations_with_replacement((-2, -1, 0, 1, 2), k):
                        test(c, x, gaps[::-1])
    tiny = Fraction(1, 10**24+7)
    for case in (
        ((1, -3, 4, -8, 12, 2), 2, (0, 2, -1, -4, 1, 1, 7, 8)),
        ((2**123+tiny, -2**124, 2**123), tiny, (0, tiny, -tiny, 0)),
        ((Fraction(-1, 3), 1, Fraction(2, 9)), Fraction(2, 9),
         (Fraction(-2, 9), Fraction(1, 17), Fraction(2, 9), 1)),
        ((0, 3, -1, 5, -2, 6, -9, 0), -1, tuple(Fraction(t, 11) for t in range(-99, 100))),
    ):
        test(*case)
    print(json.dumps(dict(status="pass", counts=count), sort_keys=True))


if __name__ == "__main__":
    main()
