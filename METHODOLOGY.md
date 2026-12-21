# Methodology, limitations, and roadmap

## What this is

A retrospective audit and descriptive reanalysis of **already-published
method-level summary percentages** (Mishra & Lercher 2025,
DOI `10.1093/molbev/msaf166`, Zenodo record `15535009`, v3). It re-plots
the publishers' reported neighbor percentages for Count ML and ALE at
the same reported known-position counts. That is all it does.

## Definitions kept exact

- **Count ML / ALE selection** is explicit by canonical label; there is
  no “first two methods” fallback.
- **max 1 percentage** is shown exactly as the publisher labeled it;
  **max 0** is a separately labeled sensitivity. Neither is derived from
  assumed cumulative bins, and no publication semantics are asserted from
  arithmetic alone.
- The **x-axis** is the literal reported known-position count. Equal
  counts across methods are numeric overlap only, not verified shared
  eligibility.
- The signed contrast is `published Count ML percentage minus published
  ALE percentage (percentage points)` — subtraction of two reported
  percentages, not a percent change, with no tests, p-values, intervals,
  or ranking.

## Conflict rule

Rows are grouped by (method, numeric-equivalent threshold) without
conflating methods. **Every** row in a group of size > 1 is quarantined,
and any comparison point at a known-position count touched by a disputed
group in either arm is withheld. No first/last-row keeping, no pooling,
no interpolation, no synthesized rows. The peak table is provenance and
context only — never a headline source — unless a value comparison is
actually validated.

## What this does not do (definition gaps)

- The published `expected percentage` column is **not** used as a newly
  computed null.
- No fresh observation-level statistics, no dependence-aware
  uncertainty, no gene/strain/replicon/pair-level output.
- The true aggregate key and source definitions (denominator, scale,
  rounding, peak selection) behind duplicate (method, threshold) rows
  remain UNVERIFIED.

## Preserved observation-level goal (not substituted)

The separate, still-open project goal is a fresh retrospective
comparison at matched co-acquisition counts against a within-replicon
random-position null with dependence-aware uncertainty, on eligible
observations with known positions — not on these summary tables. This
release does not complete that goal.

## Limitations

- Descriptive only: points are re-plotted publisher values, not
  observations of a new analysis.
- Unsupported counts (no row in an arm, multiple rows in an arm at one
  count, or withheld disputed counts) are reported, not bridged.
- Redistribution terms for the third-party archive are unverified, so no
  real-derived outputs ship in this candidate.
