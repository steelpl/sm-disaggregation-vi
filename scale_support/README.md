# Does wetness order persist when monitoring locations change?

**At 1 km, the wetter cell stayed the same in 82.3% of comparisons when the monitoring locations were held fixed. Agreement fell to 33.9% when the second summer used different locations in both cells.** The difference was 48.4 percentage points. Its 95% interval was 10.6 to 71.7 points after resampling the six 36 km regions. These observations support persistence at specific locations. They give limited evidence of a reproducible 1 km area-mean order.

![Same-location persistence, agreement between groups and agreement after changing both locations and summer](results/comparison.png)

## What was compared

We used [ISMN](https://doi.org/10.5194/hess-25-5749-2021) near-surface records from 2015 to 2025. For each pair of grid cells, we split monitoring locations in each cell into two disjoint groups of equal or nearly equal size. The groups kept their membership across two consecutive summers. Every location had to report on the same 30 or more calendar dates in both summers. The seasonal order came from the sign of the difference between two cell means.

For each pair, we averaged over every balanced split and both relative group assignments. Each distinct cell pair then received one vote. Percentages are average agreement probabilities. Repeated splits create no extra field observations. The primary sample uses the latest qualifying adjacent summers per pair. [Analysis plan](PROTOCOL.md) · [Methods and reproduction](METHODS.md)

| Nominal cell size | Pairs | 36 km regions | Same locations, consecutive summers | Different locations, same summer | Different locations, consecutive summers |
|---|---:|---:|---:|---:|---:|
| 1 km | 15 | 6 | 82.3% | 40.5% | 33.9% |
| 3 km | 35 | 8 | 86.8% | 66.0% | 66.4% |
| 9 km | 54 | 16 | 83.3% | 48.8% | 46.5% |

Sampling both groups in the same summer holds the calendar fixed. Comparing across summers changes time as well. In the 1 km sample, the mean absolute difference between groups inside a cell was 0.0446 m³/m³. The mean absolute difference between the two cells after pooling the locations was 0.0386 m³/m³. Both summaries are descriptive and give each pair equal weight.

## How much comes from the Texas network?

TxSON supplied 6 of the 15 local pairs. For three of those six, every possible split gave opposite wetness orders between groups in both years, yet each group repeated its own order. Outside TxSON the nine remaining pairs gave 76.0% persistence with fixed locations and 49.1% with different locations. Giving each of the six regions equal weight gave 82.0% and 44.9%, respectively. Across all 48 eligible 1 km windows, averaging within pair first, the corresponding results were 78.4% and 38.3%.

Restricting both 1 km pixels to a common 9 km tile left eight pairs in four regions. The three agreement measures were 84.4%, 53.1% and 40.6%. Only one of the 15 primary pairs also belonged to the [earlier 60-pair physical ranking comparison](../physical_order/README.md). These samples answer different questions.

## Does increasing the cell size help?

Different locations and time periods qualify at each scale. In particular, TxSON supplied 28 of the 35 pairs at 3 km. The matched analysis follows seven original 1 km pairs in four regions that remain distinct at all three resolutions. All scales use the same 487 matched pair-dates per summer. Enlarging the cell can include additional monitoring locations.

| Agreement after changing locations and summer | 1 km | 3 km | 9 km |
|---|---:|---:|---:|
| Seven matched pairs, all eligible locations | 30.9% | 44.0% | 45.6% |
| Same pairs, two locations per cell | 35.4% | 44.4% | 43.9% |

Only five distinct coarser cell-pair and year combinations remain at 3 and 9 km. Counting each of those once gave 39.9% and 45.0%. The matched comparison offers little basis for preferring 3 km over 9 km. It also cannot separate increased spatial extent from changes in sensor placement.

## Implication for downscaling

Keep temporal performance at a fixed station separate from spatial order across cells. Report the reproducibility of the ground reference alongside any 1 km ranking result. A point comparison alone cannot attribute disagreement to the downscaling method. These results establish neither the true ordering of area means nor a ceiling on model accuracy. Before selecting a production grid, test a denser reference with geographically dispersed locations and separate validation groups.

[All scores and intervals](results/scores.csv) · [Support](results/support.csv) · [Networks and omissions](results/networks.csv) · [Matched changes](results/matched_changes.csv) · [Sampling controls](results/controls.csv) · [Raw data checks](results/raw_checks.csv) · [Partition audit](results/checks.csv)
