# What can missing observations change?

[Project overview](../README.md) · [Usage and checks](usage.md) · [Citation](../CITATION.md)

## Start with a decision

Two forecasts give a change at each site. All reference readings may share an unknown offset. Comparing site-to-site differences cancels that common offset. What happens when a reference reading is missing?

A single missing value affects several comparisons. Letting it take a different value in each pair can produce a conclusion that no actual archive could support. The solver keeps one value per site.

## What does the score mean?

For sites i and j, the two forecast differences are `b[i] - b[j]` and `f[i] - f[j]`. Compare both with `g[i] - g[j]`. Average their absolute errors over the same complete set of pairs and subtract the error of f from the error of b. Positive scores favor f.

For a proposed request group J, the program computes

$$
Q(J) = \max_{g_J}\min_{g_R}
\bigl(\mathrm{MAE}_{\mathrm{pairs}}(b,g)-\mathrm{MAE}_{\mathrm{pairs}}(f,g)\bigr).
$$

Read the two operations in order.

1. For each possible set of returned readings, find the worst compatible values at all remaining sites R.
2. Choose the hypothetical returned readings that make this worst case as favorable as possible.

If the result is at or below a strict threshold, that request group cannot certify the claim. If even the best group affordable at that budget fails, the entire budget can be ruled out. A positive answer at threshold zero demonstrates possibility. It does not give the probability of finding those readings.

## Check the seven-station example by hand

Here b is zero. A, B and C have zero-based IDs 2, 3 and 4. The fourth column gives one jointly consistent completion.

| Station | Forecast f | Initial reference | One completion | Role |
|---:|---:|---:|---:|---|
| 0 | 0 | 0 | 0 | Known |
| 1 | 14 | −29 | −29 | Known |
| 2 | 17 | Missing | −26 | A, requested |
| 3 | 18 | Missing | −25 | B, requested |
| 4 | 23 | Missing | −29 | C, worst response |
| 5 | 24 | 24 | 24 | Known |
| 6 | 43 | 0 | 0 | Known |

For that completion the two sums of absolute pairwise errors are **486** and **484**. Their difference is 2. Dividing by 21 gives the margin 2/21. Substitution checks this one scenario. Section 10.4 of the report proves why the two optimization steps cannot improve on their respective answers. No missing value in this example is an empirical estimate.

## Where does the mathematics help?

| Reader's question | Report section |
|---|---|
| How can a missing reading affect multiple pairs at once? | Sections 1 and 3 |
| How can the continuous problem be solved exactly? | Sections 4–7 |
| Why can the search concentrate on extreme forecast differences? | Section 8 and Appendix C |
| What does a single request cost computationally? | Section 9 |
| Can a greedy first choice fail? | Section 10.4 |
| When is a full budget of 18 necessary in the symmetric example? | Section 10.5, Proposition 1 |
| What breaks if weights, graphs or reading limits change? | Section 10.6 |
| Which computations can be reproduced? | Section 11 and the [verification map](usage.md) |

With at least one known or other requested site, an interior candidate has a whole side of alternatives whose guaranteed score sums improve by at least twice the distance in forecast difference. The coefficient for mean scores is 2 divided by the number of pairs. The direction depends on the instance. The result allows tied identities to exchange places.

The forty-site formula is specific to a constructed symmetric family. Any use for field data also needs independent checks of measurement comparability, timing, missingness and the actual cost of acquiring a record.
