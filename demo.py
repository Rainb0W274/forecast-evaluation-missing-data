"""Constructed examples. No input files, credentials or installed packages."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
try:
    import recovery
finally:
    del sys.path[0]


def show():
    d = [0, 14, 17, 18, 23, 24, 43]
    g = [0, -29, None, None, None, 24, 0]
    model = recovery.Comparison([0]*7, d, g)
    print("1. Seven stations. Labels are forecast differences.")
    print("   Requested      Hypothetical readings       Guarantee")
    for k in (1, 2):
        for group in combinations(model.eligible, k):
            ans = model.fixed(group)
            labels = ", ".join(str(d[j]) for j in ans.selected)
            readings = ", ".join(str(v) for _, v in ans.requested)
            print(f"   {labels:15}{readings:28}{ans.score}")
    answer = model.minimum(0)
    print(f"   Smallest successful budget: {len(answer.selected)}")
    print("   One complete worst case:", ", ".join(map(str, answer.readings)))
    print("   The best single request cannot be in the successful pair.")
    print()
    print("2. Forty stations. The last four records remain inaccessible.")
    x = list(range(-9, 0))+list(range(1, 10))
    for h in (F(21, 10), F(101, 47), F(3)):
        problem = recovery.Comparison([0]*40, [h*i for i in x]+x+[0]*4,
                                      [0]*18+[None]*22, blocked=range(36, 40))
        with17 = problem.best(17)
        with18 = problem.best(18)
        print(f"   h = {str(h):6}   best Q with 17 = {str(with17.score):12}"
              f"  best Q with 18 = {with18.score}")
    print("   A zero score fails the strict inequality.")
    print()
    print("Positive answers describe a possibility, not a retrieval probability.")
    print("Readings are mathematical witnesses, never imputed observations.")


if __name__ == "__main__":
    show()
