# Forecast evaluation with missing reference data

[中文导读](README.zh-CN.md) · [How the method works](docs/method.md) · [Python API and checks](docs/usage.md) · [How to cite](CITATION.md)

**Could recovering just two missing records settle which forecast wins?** This Python package computes the smallest number of records that could establish a specified advantage, even if every remaining gap took its least favorable value.

[Research report](https://doi.org/10.5281/zenodo.25863239) · [PDF](https://zenodo.org/records/25863239/files/record-budgets-1.0.0.pdf) · [Software DOI](https://doi.org/10.5281/zenodo.25863240) · [Download v1.0.0](https://zenodo.org/records/25863240/files/forecast-evaluation-missing-data-1.0.0.zip) · [Release notes](https://github.com/Rainb0W274/forecast-evaluation-missing-data/releases/tag/v1.0.0)

Use it before searching an archive. If a budget fails the test, no set of that size can certify the chosen margin under the model. If it passes, you get a set of records and a concrete example of readings that would suffice. The archive may contain different values.

## Why the best single record can be the wrong first choice

Two models predict changes at seven stations. Four reference readings are known. Three are missing, and you can only check two. A missing station affects six comparisons because the score uses all 21 station pairs.

Call the three missing records **A, B and C**. C is the strongest single request. Even its most favorable guaranteed margin is negative, at −56/21. Both pairs involving C also fail. **Only A and B together can certify a strict win**, with a margin of +2/21.

![Constructed seven-station example. The margins are +2/21 for A and B, −2/21 for A and C, and −6/21 for B and C.](docs/pair-margins.png)

The numbers above come from a constructed example in Section 10.4 of the report. Here A, B and C correspond to forecast differences 17, 18 and 23 and to zero-based station IDs 2, 3 and 4.

## Reproduce the example

Use CPython 3.11 or later in the extracted directory. Only the standard library is needed. There are no external datasets, model weights or network calls.

~~~sh
python -I -B -S -X utf8 demo.py
~~~

To use the solver from your own script, put it next to `recovery.py`.

~~~python
from fractions import Fraction
from recovery import Comparison

b = [0] * 7
f = [0, 14, 17, 18, 23, 24, 43]
g = [0, -29, None, None, None, 24, 0]
case = Comparison(b, f, g)

assert case.best(1).selected == (4,)
answer = case.minimum(Fraction(0))
assert answer is not None
assert answer.selected == (2, 3)
assert answer.score == Fraction(2, 21)
print(answer.requested)  # hypothetical readings for A and B
~~~

Use `case.reverse()` to test the other forecast independently. When actual readings arrive, create a new `Comparison`. Do not insert the solver's hypothetical readings as observations.

## Does this match your problem?

| Check | Required here |
|---|---|
| What is scored? | Mean absolute error in **differences between sites**, using two fixed forecasts. |
| Which observations count? | Every unordered pair, equally weighted. Missing sites stay in the denominator. |
| How can the unknowns vary? | Each gap may take any real value. One value is shared by all pairs incident to that site. |
| What does one request cost? | One unit. You can mark records as mandatory or inaccessible. |

Bounds on readings, different pair weights, partial graphs or unequal costs can invalidate the selection rule. The method supplies a possibility test. It does not estimate recovery probabilities or validate the predictive performance of a real system.

## Check the implementation

~~~sh
python -I -B -S -X utf8 verify.py
~~~

The verifier checks 18 Python source fingerprints and runs 14 deterministic suites plus the demo. See the [verification map](docs/usage.md) for the independent calculations, exact threshold examples, single-request complexity and remaining assumptions.

## Research and reuse

**REN Xiyu** · School of Civil Engineering and Transportation, South China University of Technology

*Exact recovery budgets for pairwise forecast comparisons with missing references* · Research report, version 1.0.0 · No external peer review.

The [method guide](docs/method.md) explains the sharp exchange result, its limitations and the forty-site example. The [citation guide](CITATION.md) distinguishes the report from the software. The code and documentation in this repository use the [MIT license](LICENSE). The separate report and its LaTeX source use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

OpenAI Codex contributed extensively to problem formulation, proofs, counterexamples, literature work, implementation, tests, writing and typesetting. The examples are constructed. The AI-assisted checks were internal. See [how to report a reproducible issue](CONTRIBUTING.md).
