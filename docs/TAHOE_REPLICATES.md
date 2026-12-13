# Tahoe-100M with the between-replicate term

This document applies the between-replicate term of the quota (README, "Biological replicates") to Tahoe-100M.
The measurement of a condition on one Tahoe-100M plate is treated as one biological replicate of that condition.
Tahoe-100M has 14 plates, so a condition has at most 14 replicates, and 86.6% of conditions have one replicate.
Every number in sections 1 to 5 is in `fixtures/tahoe_replicates.json`, which
`scripts/applications/tahoe_replicates.py` computes from the committed fixtures. Section 6 uses the public pseudobulk
differential-expression table of Tahoe-100M. The raw Tahoe-100M atlas is not reprocessed.

| Name used in this document | Meaning |
|---|---|
| Condition | One drug × dose × cell line. |
| Plate | One of the 14 Tahoe-100M plates. A plate holds the treated wells of many conditions and 2 to 3 vehicle wells. |
| Replicate | The measurement of one condition on one plate. A condition measured on `k` plates has `k` replicates. |
| Pair of replicates | Two replicates of the same condition, measured on two different plates. |
| Direction, magnitude | The unit vector and the length `m` of the effect of a condition, `v = μ_treated − μ_vehicle`. |
| Existing analysis | The Tahoe-100M analysis already in this repository (`fixtures/unified_spectrum.json`, `fixtures/tahoe_quota_per_condition.csv`). Its error covariance of `v` is cell sampling only, `Σ (1/n_t + 1/n_c)`. |
| Between-replicate term | `Ω / r_t`, added to the error covariance of `v`. `r_t` is the effective number of replicates of the condition. The vehicle cells come from the same plates as the treated cells, so `r_c = ∞`. |
| `Ω` | The between-replicate covariance of the effect of a condition, as estimated in Supplementary Table S12 (`fixtures/revision/tahoe_cross_plate.json`). |
| `Ω/3` | `Ω` divided by three, used as a lower value of the between-replicate covariance. Section 5 gives the reason for one third. |
| Acquired cells | The cells that Tahoe-100M contains for a condition. |
| Angular tolerance `θ★` | The root-mean-square angle allowed between the estimated direction and the true direction of a condition. `θ★ = 0.1` rad corresponds to a cosine similarity of 0.995 between the estimated direction and the true direction, and `θ★ = 0.3` rad to a cosine similarity of 0.955. |
| Cosine similarity | The cosine of the angle between two directions. It is 1 when the two directions are identical, 0 when the two directions are unrelated, and negative when the two directions point away from each other. |

## What the between-replicate term adds to the existing analysis

The existing analysis estimates `Ω` and shows that two replicates of a condition differ by more than cell sampling
predicts (Supplementary Table S12). The quota and the regimes of the existing analysis do not use `Ω`. The table
compares the existing analysis with the same analysis after `Ω` is passed to `compute()`.

| | Existing analysis (cell sampling only) | With the between-replicate term |
|---|---|---|
| Sources of the error variance of the direction of a condition measured in one replicate, with its acquired cells | cell sampling: 100% | between-replicate variance: 96%, cell sampling: 4% |
| Regimes that contain most conditions at an angular tolerance `θ★ = 0.1` rad | control-pool-limited (too few vehicle cells): 55.4% of conditions | not detectable: 82.1% of conditions. Replicate-limited (too few replicates): 17.8%. Control-pool-limited: 0.0% |
| Median cosine similarity between the directions measured in two replicates of the same condition (observed median cosine similarity: 0.36) | predicted median cosine similarity: 0.87 | predicted median cosine similarity: 0.25 with `Ω`, 0.46 with `Ω/3` |
| Conditions classified as over-sampled at `θ★ = 0.1` rad: share whose two replicates have a cosine similarity of 0.98 or more (0.98 is the cosine similarity expected between the two replicates of a condition that exactly meets `θ★ = 0.1` rad) | 6.6% of 1,174 conditions | 88.9% of 18 conditions with `Ω`, 91.5% of 71 conditions with `Ω/3` |
| What must increase to reduce the angular error of a condition with the median magnitude | treated cells and vehicle cells | replicates: 129 replicates for `θ★ = 0.1` rad and 15 replicates for `θ★ = 0.3` rad, with the acquired cells per replicate |

## 1. Inputs

| Quantity | Value |
|---|--:|
| Conditions | 56,827 |
| Plates in Tahoe-100M (the largest number of replicates that a condition can have) | 14 |
| Conditions with one replicate | 86.6% |
| Conditions with two replicates | 7,356 (12.9%) |
| Conditions with three to 14 replicates | 200 (0.4%) |
| Pairs of replicates of the same condition, with a non-zero magnitude (Supplementary Table S12 has 12,356 pairs) | 12,350 |
| Median acquired cells per replicate (vehicle cells: those of the same cell line on the same plate) | 1,208 treated cells, 2,874 vehicle cells |
| `tr Ω` (95% bootstrap interval), against `tr Σ` | 1.53 (1.45 to 1.59), against 47.8 |
| `tr Σ / tr Ω`: number of cells per replicate at which the cell-sampling variance of a centroid equals the between-replicate variance | 31 |
| Median acquired treated cells per replicate (1,208) ÷ `tr Σ / tr Ω` (31) | 39 |
| Signal-to-noise ratio of a single replicate: median magnitude ÷ between-replicate deviation, `m / √tr Ω` | 0.89 |
| Check of the inputs: conditions for which `compute()` without `Ω` returns the regime stored in `fixtures/tahoe_quota_per_condition.csv` | 56,826 of 56,827 |

Another 85 conditions (0.1%) were measured on two or more plates but have no usable pair of replicates. This
document treats these 85 conditions as conditions with one replicate.

The one condition whose regime differs has a stored quota of 50,141 cells, next to the ghost threshold of 50,000
cells. Its regime differs because `fixtures/tahoe_quota_per_condition.csv` stores `m_raw` and `m_min` to four
decimals. The regime percentages of the existing analysis are reproduced exactly.

## 2. Regimes

Each number is a percentage of the 56,827 conditions. A condition is over-sampled when its acquired treated cells
exceed its quota, and under-sampled when its quota is finite and above its acquired treated cells.

| Regime and angular tolerance | Existing analysis | With the between-replicate term, `Ω` | With the between-replicate term, `Ω/3` |
|---|--:|--:|--:|
| over-sampled, `θ★ = 0.1` rad | 11.4 | 0.0 | 0.3 |
| under-sampled, `θ★ = 0.1` rad | 25.2 | 0.0 | 0.1 |
| ghost (quota above 50,000 cells), `θ★ = 0.1` rad | 2.4 | 0.0 | 0.0 |
| control-pool-limited (quota infinite because of the number of vehicle cells), `θ★ = 0.1` rad | 55.4 | 0.0 | 0.1 |
| replicate-limited (quota infinite because of the number of replicates), `θ★ = 0.1` rad | not defined | 17.8 | 48.7 |
| not detectable (`m_raw` below the detection floor `1.5 √tr(S)`), any `θ★` | 5.6 | 82.1 | 50.9 |
| over-sampled, `θ★ = 0.2` rad | 44.8 | 0.5 | 2.1 |
| over-sampled, `θ★ = 0.3` rad | 68.1 | 1.5 | 6.9 |

With `Ω`, the median detection floor of a condition measured in one replicate rises from 0.36 to 1.89. The median
`m_raw` of a condition measured in one replicate is 1.17, so most conditions measured in one replicate fall below
the detection floor. With `Ω` and `θ★ = 0.1` rad, 17.9% of conditions remain detectable, and 17.8% of conditions are
replicate-limited. The quota of a replicate-limited condition is infinite at any number of treated cells or vehicle
cells, and becomes finite when the condition is measured in more replicates.

## 3. Agreement between replicates

Two checks compare the two noise models (cell sampling only, and cell sampling with the between-replicate term)
with the 12,350 pairs of replicates. Both checks use the cosine similarity between the two directions of a pair of
replicates.

**Check 1: the cosine similarity between the two directions of a pair of replicates.** For every pair of
replicates, the cosine similarity between the two directions is simulated 400 times under each noise model, from the
magnitude and the cell counts of that pair, without the small-angle approximation. Under a calibrated noise model, 5%
of the pairs of replicates have an observed cosine similarity below the 5th percentile of their simulated cosine
similarities, and 5% have an observed cosine similarity above the 95th percentile.

| Noise model | Median cosine similarity between the two directions of a pair of replicates | Pairs with an observed cosine similarity below the 5th percentile of their simulated cosine similarities | Pairs with an observed cosine similarity above the 95th percentile of their simulated cosine similarities |
|---|--:|--:|--:|
| Observed | 0.36 | | |
| Simulated, cell sampling only (existing analysis) | 0.87 | 86.5% | 3.8% |
| Simulated, with the between-replicate term, `Ω` | 0.25 | 28.7% | 42.0% |
| Simulated, with the between-replicate term, `Ω/3` | 0.46 | 44.9% | 24.8% |
| Simulated, with the between-replicate term, `Ω` confined to 3 of the 50 dimensions | 0.33 | 10.6% | 3.3% |

The observed median cosine similarity of 0.36 is the cosine of the median angle of 68.7° in Supplementary Table S12.
The between-replicate term moves the simulated median cosine similarity from 0.87 to between 0.25 (`Ω`) and 0.46
(`Ω/3`). The observed median cosine similarity, 0.36, lies between 0.25 and 0.46. With `Ω` and with `Ω/3`, the
percentages in the last two columns are far from 5%, so a single isotropic between-replicate covariance does not
describe every pair of replicates (section 5).

**Check 2: the conditions classified as over-sampled.** Suppose that a condition with two replicates exactly meets
an angular tolerance `θ★`. Under either noise model, the expected root-mean-square angle between the directions
measured in its two replicates is then `2θ★`. The corresponding cosine similarity, `cos(2θ★)`, is 0.98 for
`θ★ = 0.1` rad and 0.83 for `θ★ = 0.3` rad. For an over-sampled condition, the expected cosine similarity between its
two replicates is higher than `cos(2θ★)`. The table takes the conditions classified as over-sampled that have at
least one pair of replicates, and gives the share whose observed cosine similarity between replicates is `cos(2θ★)`
or more. For a condition with several pairs of replicates, the observed cosine similarity is the median over its
pairs.

| Angular tolerance, and noise model used to classify the conditions | Conditions classified as over-sampled that have a pair of replicates | Median observed cosine similarity between the replicates of these conditions | Share of these conditions with an observed cosine similarity of `cos(2θ★)` or more |
|---|--:|--:|--:|
| `θ★ = 0.1` rad (`cos(2θ★)` = 0.98), existing analysis | 1,174 | 0.83 | 6.6% |
| `θ★ = 0.1` rad, with the between-replicate term, `Ω` | 18 | 0.99 | 88.9% |
| `θ★ = 0.1` rad, with the between-replicate term, `Ω/3` | 71 | 0.99 | 91.5% |
| `θ★ = 0.3` rad (`cos(2θ★)` = 0.83), existing analysis | 6,066 | 0.57 | 19.1% |
| `θ★ = 0.3` rad, with the between-replicate term, `Ω` | 143 | 0.98 | 91.6% |
| `θ★ = 0.3` rad, with the between-replicate term, `Ω/3` | 668 | 0.89 | 65.6% |

## 4. Replicates required

With the between-replicate term, the engine function `replicates_two_arm()` returns the number of replicates at which
the root-mean-square angular error of a direction equals a chosen angular tolerance `θ★`. The table gives that number
of replicates for a condition with the median magnitude, when every replicate contributes a fixed number of cells.

| Between-replicate covariance, and cells per replicate | Replicates required for `θ★ = 0.1` rad | Replicates required for `θ★ = 0.3` rad |
|---|--:|--:|
| `Ω`, median acquired cells per replicate (1,208 treated cells, 2,874 vehicle cells) | 129 | 15 |
| `Ω`, unlimited cells per replicate | 124 | 14 |
| `Ω/3`, median acquired cells per replicate | 46 | 6 |

These numbers of replicates are high compared with Tahoe-100M as collected, in which 86.6% of conditions have
one replicate and the 14 plates limit a condition to 14 replicates. With `Ω`, unlimited cells per replicate lower
the number of replicates required for `θ★ = 0.1` rad from 129 to 124. This reduction is small because cell sampling
accounts for 4% of the error variance of a direction measured in one replicate.

## 5. Composition and heterogeneity of `Ω`

Supplementary Table S12 splits `tr Ω` into two components. Each Tahoe-100M plate has 2 to 3 vehicle wells, and
the pooled cells of these vehicle wells are the reference for every condition measured on that plate. An error in
this vehicle reference is therefore common to all replicates measured on that plate.

| Component of `tr Ω` | Share of `tr Ω` | What reduces the component |
|---|--:|---|
| Component common to all conditions measured on the same pair of plates in the same cell line (errors of the vehicle references of the two plates, and effects that act on a whole plate) | 38% | More replicates. More vehicle wells per plate reduce the part of this component that is due to the vehicle reference. |
| Component specific to one condition | 58% | More replicates of that condition. |

Supplementary Table S12 estimates the two components separately from `tr Ω`, on 214 groups that each hold one pair
of plates and one cell line, so the two shares sum to 96%.

The common component is 34.5 times the cell-sampling variance of the vehicle centroid of one plate and cell line
(2,874 vehicle cells). Adding vehicle cells to the same vehicle wells could therefore remove at most 3% of the common
component. The existing analysis finds that the number of vehicle cells limits 55.4% of conditions at
`θ★ = 0.1` rad (the control-pool-limited regime). To the extent that the common component comes from the vehicle
reference, the common component is a second limitation of the same vehicle reference, and this second limitation
does not decrease when vehicle cells are added. Section 6 measures the effect of the common component directly on
plate 6 and plate 14.

`Ω` is a single covariance pooled over all pairs of replicates. The table compares the observed median cosine
similarity between the two directions of a pair of replicates with the simulated median cosine similarities of
section 3, in four subsets of the pairs of replicates.

| Subset of the pairs of replicates | Pairs of replicates | Drugs | Observed median cosine similarity | Simulated median cosine similarity, cell sampling only | Simulated median cosine similarity, with the between-replicate term, `Ω` | Simulated median cosine similarity, with the between-replicate term, `Ω/3` |
|---|--:|--:|--:|--:|--:|--:|
| Adagrasib, the one drug measured on all 14 plates | 4,550 | 1 | 0.24 | 0.68 | 0.06 | 0.15 |
| All other drugs: pairs of replicates measured on plate 6 and plate 14 | 4,641 | 93 | 0.66 | 0.95 | 0.42 | 0.66 |
| All other drugs: pairs in which one of the two replicates was measured on plate 13 | 2,709 | 30 | -0.03 | 0.88 | 0.27 | 0.47 |
| All other drugs: all remaining pairs | 450 | 3 | 0.58 | 0.97 | 0.60 | 0.79 |

In all four subsets, the median cosine similarity simulated from cell sampling alone is higher than the observed
median cosine similarity. The median cosine similarity simulated with `Ω/3` (0.66) equals the observed median cosine
similarity of the pairs of replicates measured on plate 6 and plate 14 (0.66). This agreement is the reason for using
one third of `Ω` as the lower value of the between-replicate covariance. The median cosine similarity simulated with
`Ω` (0.60) is close to the observed median cosine similarity of the remaining pairs (0.58). In the pairs in which
one replicate was measured on plate 13, the two directions are unrelated: the observed median cosine similarity is
-0.03, and 52.2% of these pairs have a cosine similarity of zero or less. Neither `Ω` nor `Ω/3` predicts a cosine
similarity that low. A between-replicate covariance estimated separately for each plate, or for each condition, would
be the next refinement of the between-replicate term.

## 6. Direct check of the common component on plate 6 and plate 14

Section 5 infers from Supplementary Table S12 that all conditions measured on one plate share an error. This section
measures a consequence of that shared error directly: two different conditions are more similar when they were
measured on the same plate. The data are not committed fixtures. They are the public pseudobulk
differential-expression table of Tahoe-100M (Hugging Face dataset `tahoebio/Tahoe-100M`,
`metadata/pseudobulk_differential_expression`). For each plate, cell line, drug and concentration, that table gives
the log2 fold change of every gene against the vehicle of the same plate. Plate 6 and plate 14 carry the same 94
conditions, so every pair of different conditions can be compared within a plate and across the two plates. The
effect vector of a condition on a plate is its log2 fold change over the 5,000 most expressed genes of the cell line.
The numbers are in `fixtures/tahoe_same_plate_similarity.json`, written by the scripts in
`scripts/applications/tahoe_same_plate/`.

| Pair of effect vectors (47 cell lines, 4,299 conditions with at least 100 treated cells on both plates) | Mean cosine similarity |
|---|--:|
| Two different conditions measured on different plates | 0.281 |
| Two different conditions measured on the same plate | 0.406 |
| The same condition measured on different plates (a pair of replicates) | 0.473 |

Measuring two different conditions on the same plate adds 0.125 to their cosine similarity. This excess is positive
in all 47 cell lines (0.089 to 0.165) and in 97.2% of the 195,272 pairs of different conditions. For comparison,
being the same condition adds 0.192 to the cosine similarity of two effect vectors measured on different plates. For
87.4% of the effect vectors, the most similar other effect vector in the same cell line is a different condition on
the same plate. For 12.5% of the effect vectors, it is the same condition on the other plate.

The excess changes little with the number of vehicle cells. It is 0.141 in the 16 cell lines with the fewest vehicle
cells (284 to 2,470 per plate) and 0.112 in the 16 cell lines with the most vehicle cells (3,551 to 9,536 per
plate). Cell sampling of the vehicle is therefore a small part of the excess, in agreement with section 5.

This check is in gene space, not in the 50-component embedding of the quota, and it covers plate 6 and plate 14
only. The check cannot separate an error of the vehicle reference from other effects that act on a whole plate. The
excess is 0.114 with the 2,000 most expressed genes, 0.131 with the 10,000 most expressed genes, and 0.104 when every
log2 fold change is divided by its standard error.

## 7. Limitations

| Limitation | Consequence |
|---|---|
| A single `Ω` is applied to all 56,827 conditions. `Ω` was estimated from the 13% of conditions that were measured in two or more replicates, and 37% of the pairs of replicates used to estimate `Ω` come from one drug (adagrasib). | The regime that the between-replicate term assigns to an individual condition is approximate. Every result with the between-replicate term is therefore given for `Ω` and for `Ω/3`. |
| For each condition, the committed fixtures hold `m_raw`, `m_min` and the cell counts. The committed fixtures do not hold the treated centroid and the vehicle centroid. | `scripts/applications/tahoe_replicates.py` passes each condition to `compute()` as a pair of centroids with the same `m_raw` and the same `tr(PΣP)` as that condition. For every condition, `tr(PΩP)` is set to 0.971 × `tr Ω`. The value 0.971 is the median of `tr(PΩP) / tr Ω` over the pairs of replicates (10th to 90th percentile: 0.956 to 0.982). |
| The two checks of section 3 use the same pairs of replicates from which `Ω` was estimated. | The two checks of section 3 are not out-of-sample tests of the between-replicate term. With the between-replicate term, the groups of over-sampled conditions in check 2 are small (18 to 668 conditions). |
| The simulated cosine similarities of sections 3 and 5 and the numbers of replicates of section 4 take the bias-corrected magnitude of the existing analysis (`m_corr`) as the true magnitude. `m_corr` is corrected for cell sampling and not for between-replicate variance. | On average, the true magnitude of a condition is smaller than `m_corr`, so the numbers of replicates of section 4 are lower bounds. |
