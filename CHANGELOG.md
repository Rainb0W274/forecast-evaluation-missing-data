# Changes

## 1.0.0

- Start with a seven-station forecast comparison and an exact worked example. Added a Chinese introduction, a short guide to the mathematics, citation instructions and a reproducibility map.
- The 18 Python files, the 14 check suites, the demonstration and the expected answers are byte-identical to 1.0.0-rc.2. Only documentation, citation metadata and presentation changed.

## 1.0.0-rc.2

- Made comparisons read-only snapshots. Rebuild a comparison to change observations, forecasts or restrictions.
- Rejected ambiguous direct vector inputs, including mappings, sets and byte buffers. Sets are still valid for station IDs. Public arc queries validate their inputs immediately.
- Added exact threshold and scaling examples. Limited the single-request time guarantee to automatic dispatch.
- Added API regression checks and a forty-site comparison across 36 rational parameter values. The latter independently checks all 648 omissions against a closed form and two raw-loss completions.
- The verifier now checks 18 Python source files, 14 constructed suites and the demonstration. Solver objectives, budget semantics and the original twelve suites' reference answers are unchanged.

## 1.0.0-rc.1

- Added the one-sided exchange, sharpness and tied-identity checks. The raw-loss and path routes are independent of the selection rule under test.
- Added worked examples for fixed and adjustable readings, alternative path reconstructions and two active peaks. The row merge in the one-threshold solver now has a direct regression case.
- Corrected the triangle diagnostic by executing both tree queries. Removed two numerical comparisons that had no independently reconstructed inputs.
- Computed the maximum in the minimum-gap test fixture once before the loop.
- Unified source fingerprints and expected answers for all twelve suites and the demonstration. Reference checks distinguish JSON booleans from integers.
- The mathematical solver and its independent descending sweep are unchanged from the earlier local comparison package.
