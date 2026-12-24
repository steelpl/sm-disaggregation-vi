# Do different stations agree on which cell is wetter today?

**At 3 km, agreement was 65.35% on the same morning and 64.64% after permuting dates.** Four regions qualified. Only Texas had a comparable set of model estimates at all three resolutions. Treat that result as a single development case.

![Date control and same-station model comparison](results/split_evidence.png)

## What the ground observations support

[ISMN](https://doi.org/10.5194/hess-25-5749-2021) provided 2,709 nominal 5 cm records at 1,727 distinct network locations in 906 parent cells. The three strict tests used 21 distinct 36 km cells from 13 networks in total. Each estimate gives equal weight to 36 km cells. Repeated observations of one pair do not make additional regional replicates.

| Child inside block | 36 km cells | Pair-days | Same date | Permuted dates | Difference in percentage points [95% interval] |
|---|---:|---:|---:|---:|---:|
| 9 km inside 36 km | 14 | 26,663 | 54.78% | 54.75% | +0.03 [−0.77, +0.74] |
| 3 km inside 9 km | 4 | 5,419 | 65.35% | 64.64% | +0.72 |
| 1 km inside 3 km | 7 | 2,776 | 54.82% | 55.61% | −0.79 [−4.41, +1.79] |

[Reference estimates](results/split_reference.csv) · [Regions and coverage](results/split_reference_sites.csv) · [Selection checks](results/split_checks.csv) · [First 30 mornings as the reference](results/split_timing.csv)

For each disjoint assignment let a and b be the daily signs of the two contrasts. Same-day agreement is (1 + mean(ab))/2. Its exact expectation under permutation within the quartet and summer is (1 + mean(a) mean(b))/2. A tie receives half credit. This comparison cannot detect a change in magnitude if a sample always ranks the same cell wetter. The date control is descriptive.

The 3 km test outside the M1 archive covered Berlin and MySMNet, with 483 pair-days. FMI had no qualifying common morning. The `new` subset excludes M1 plus parents listed in the earlier soil-offset, radar holdout, physical order, station split and independent-recovery panels. This is a panel-membership check. A site can appear in earlier inventories. MySMNet in 2015 supplied the only 3 km case outside these panels and had no overlapping M1 reconstruction. No geographically new model validation was possible.

## What the maps support

[Paired model errors](results/split_model.csv) · [Individual regions](results/split_model_sites.csv) · [Same locations and dates](results/split_common.csv)

In each of three 9 km regions, daily M1 outperformed the preceding summer's pattern. Only two also beat a uniform field. At 3 km both regions favoured the preceding summer's pattern. At 1 km the preferred model varied with the chosen positions. Model comparisons use the archived morning overpass clock. The ground-only analysis uses the nearest hour to 06:00 local solar time. Counts can differ.

In Texas the [common comparison](results/split_common.csv) takes the union of qualifying 1 km pixels across the three bands. It requires all 18 stations in those 16 pixels to report on the same mornings. On 118 such mornings in 2022, the 9 km map reduced spatial MSE by 9.85% relative to uniform. The 3 km and 1 km maps increased it by 11.83% and 21.12%. This compares daily fields centred over the same reporting pixels across the whole parent. The nested tests evaluate only one spatial band at a time.

## Reproduction

Use the existing NumPy, pandas and Matplotlib environment at the repository root. The command uses the private `physical_order`, `scale_support`, `simple_offsets`, `s1_holdout`, `independent_recovery`, `m2_transfer` and `texas_m1` archives. [Raw station audit](../scale_support/raw_check.py) and [input construction](../scale_support/METHODS.md) document the upstream files.

```powershell
$py = 'C:\Users\WBD1\Documents\WD\sm-disaggregation-vi\.venv\Scripts\python.exe'
$env:OPENBLAS_NUM_THREADS = '1'
& $py -B m1_resolution\check_support.py 'Z:\Data_mat\SM_Disaggregation_VI'
```

[check_support.py](check_support.py) runs the [analysis](support.py), enumerates candidate intersections, tests the date expectation against all pairings of days, and creates the figure. [plot_support.py](plot_support.py) only needs the tables. All seven CSV files and the PNG reproduced byte for byte. No gridded inputs, station readings or location identifiers of individual stations are committed.

The following design was recorded at commit `8215df8`. The station-level 1 km model test was added after matching all station coordinates. The common Texas comparison, alternative station choices and chronological baseline were also exploratory. The chronological baseline subtracts each position's first 30 valid common mornings and scores the remaining mornings. In the tables, `agreement` and `varying` are the normalised products before and after summer centring. The four `gain_view` columns use individual combinations of station positions, with the daily model compared to the previous summer. The `pooled` columns average the two sampled contrasts before scoring. The `prior_skill` and `daily_skill` columns instead average their losses. All model skills are fractions.

## Original design

Design recorded on 24 December 2026 after inspecting the network geometry and earlier M1 results, before computing the new comparisons. This is a retrospective study. The files derive from a common project archive.

1. **Target.** Test the sign and magnitude of simultaneous differences between two 3 km cells in one 9 km tile. Repeat for 1 km cells inside 3 km and 9 km cells inside 36 km. These bands need different samples. Do not select a resolution from their ranking.
2. **Location screen.** Use the [5 cm ISMN catalogue and morning arrays](../scale_support/METHODS.md) in 2015 through 2025. Count a coordinate once per network. Use two fixed coordinates per child, in separate next-finer cells where possible by design (different 3 km cells for 9 km, different 1 km cells for 3 km, distinct coordinates for 1 km). Never pool networks. Use the same four coordinates on all qualifying mornings of a summer. For each child pair and summer, retain the quartet with the largest number of common good mornings, breaking ties by the first sorted coordinate indices. Require at least 60 days. Report a separate coordinate-only sensitivity at 3 km. Report summer 2025 separately.
3. **Independence.** Distinguish cells outside the 24 M1 parents from those also outside the previous soil-offset, radar holdout, physical order, and split-reference panels. Screen all prior panel memberships by 36 km parent. Repeated sites are descriptive. Eligibility outside the M1 archive alone does not establish a new model validation. Check whether archived M1 fields and matched station data actually overlap.
4. **Two measurements.** For each quartet use both disjoint pairings, each of which gives two estimates A and B of the same oriented contrast. Give half credit to sign ties. Compare agreement on the same morning with the exact expectation for independently paired mornings within that same quartet and summer. Also report the RMS disagreement and the normalised product 2 E[AB] / E[A² + B²] on levels and after each series loses its summer mean. This measures agreement between samples. It does not identify true area means.
5. **Model comparison.** On the original [M1 observation clock](METHODS.md), use the qualifying monitored pixels and the same density rule at 3 and 9 km. The archive supports pixel identities consistently across Texas and the transfer sites. Keep 1 km for the location study. Compare a uniform contrast of zero, prior-summer mean M1 and current M1. Each prediction is scored against both independent sets of measured positions on identical mornings. Report gains from paired squared errors for each observer and for the two observers pooled. Texas 2022 is a development example, separate from 2023 and 2024. Its 2021 prior overlaps model spin-up. A test of geography requires a new parent. No new model fitting.
6. **Weighting and limits.** Pairings then dates receive equal weight within a child pair and summer. Average pairs within a block, blocks within a parent-summer, summers within a parent and lastly parents. No extra sample size from repeated dates or pairings. Report individual parents. With fewer than six parents in a comparison, withhold inferential claims. Otherwise show paired percentile intervals from 5,000 whole-parent resamples, conditional on independent parents. Do not claim a validated resolution without repeatable ground contrast and lower error than both baselines across independent sites.

The [older location experiment](../scale_support/README.md) compared seasonal means in different summers across a 36 km parent. This test compares same-day differences inside the next larger block and evaluates whether matching dates adds information beyond persistent wetness order.
