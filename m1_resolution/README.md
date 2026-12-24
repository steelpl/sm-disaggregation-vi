# What does a 3 km soil moisture map add?

**Keep the 36 km reference for moisture levels.** Adding 3 km detail to a daily 9 km background reduced error within tiles but increased error between tiles at the sampled locations. Across those locations, spatial RMSE rose from 0.05866 to 0.06017 m³/m³. The evidence leaves the true size and sign of the effect uncertain.

[Station splits and date control](SUPPORT.md) · [Original protocol](PROTOCOL.md) · [Methods and reproduction](METHODS.md) · [Summary tables](results)

## Does a finer grid help at the same places?

We averaged one daily water balance field (M1) driven by 1 km MRMS rainfall. All maps preserve the same 36 km mean from PGMN gap-filled SMAP. The comparison below keeps the same dates and reporting pixels across at least two occupied 9 km tiles per day in 12 non-Texas 36 km cells, with 2,623 parent-days and 12,931 station-days in June to September 2023 and 2024. Spatial RMSE (m³/m³) removes each day's mean error over reporting pixels in the parent.

| Map | Spatial RMSE | Spatial MSE reduction vs uniform |
|---|---:|---:|
| Uniform 36 km | 0.05964 | Reference |
| M1 at 9 km | 0.06101 | −4.63% |
| M1 at 3 km | 0.06134 | −5.78% |
| M1 at 1 km | 0.06165 | −6.84% |
| Daily L4 at 9 km, shifted to the parent mean | 0.05866 | +3.26% |
| Same L4 background plus M1 detail at 3 km | 0.06017 | −1.77% |

The [first four maps](results/matched.csv) come from the original study. The [L4 comparisons](results/backgrounds.csv) are exploratory. Relative to uniform, L4 alone gave a 95% interval of −10.83% to +12.80% for spatial MSE reduction. When retaining the mean error, RMSE was 0.08957 m³/m³ for uniform, 0.08987 for L4 alone and 0.09008 for the combination.

**Adding 3 km detail to L4 increased spatial MSE by 5.20%** (95% interval for the increase −1.10% to +12.31%). It helped in six of 12 parents. MSE rose 11.08% in 2023 and fell 0.86% in 2024. Excluding SNOTEL left three SOILSCAPE parents and reversed the sign.

The M1 increment is the 3 km value minus the enclosing 9 km value. It averages to zero over every complete 9 km tile. It need not average to zero over the few pixels with stations. On that sampled support, the increment reduced within-tile error by 1.30 percentage points of reference MSE and increased between-tile error by 6.50 points. The two contributions explain the net increase.

The [unclipped combination](results/bounds.csv) gave 500 negative values among 793,152 grid-days. Excluding entire parent-days where either L4-based map crossed the original water balance bounds left 2,484 parent-days. The MSE increase was 5.44%. These additive maps are diagnostic.

## Where is the local signal?

The [original tests](results/primary.csv) compare reporting children inside a larger block on the same morning. Here the 3 km step requires two reporting children inside a 9 km tile. This selects a different sample from the whole-map comparison above. Positive MSE reduction favours the finer grid. The two p-values test, respectively, positive association and lower error. Each family uses a separate Holm adjustment across three scales.

| Step | Parents | Block-days | Spatial r | Adjusted p | MSE reduction [95% interval] | Adjusted p |
|---|---:|---:|---:|---:|---:|---:|
| 36 to 9 km | 12 | 2,623 | 0.076 | 0.2871 | −5.60% [−13.32%, +3.38%] | 1.0000 |
| 9 to 3 km | 18 | 3,988 | 0.224 | 0.0076 | +5.04% [−1.17%, +9.81%] | 0.2360 |
| 3 to 1 km | 6 | 1,325 | −0.112 | 0.7188 | −13.52% [−58.41%, +1.67%] | 1.0000 |

Only [two parents](results/overlap.csv) supported all three steps on common dates. In the [3 km sample](results/sampling.csv), 7,419 of 8,092 reporting child-days relied on one station. The separate [Texas test](results/contrasts.csv) covered one parent in 2022. Compare the [original forcing experiment](../texas_m1/README.md) for changes to rainfall resolution.

## Does the day matter?

On the same 3,988 block-days inside 9 km tiles, [last summer's mean M1 pattern](results/timing.csv) reduced spatial MSE by 5.24% relative to a uniform tile. The daily pattern reduced it by 5.04%. Daily M1 beat the fixed pattern in eight of 18 parents. The paired reduction relative to the fixed pattern was −0.22% [−6.10%, +6.01%]. This interval allows both improvement and deterioration.

Daily M1 placed a child on the correct side of the reporting mean 57.6% of the time, versus 52.1% for the prior pattern. The 95% interval for this difference spans −4.7 to +15.5 percentage points. Under the original weights, 64.6% of the model-observation cross product persisted in expectation after shuffling model dates within each summer and identical station set. This share describes the cross product only.

Requiring at least two occupied 1 km pixels per reporting 3 km child for 60 days left one block-summer. In those 118 days the fixed pattern got the order right 117 times and daily M1 79 times. One example cannot identify an effective resolution elsewhere.

<details>
<summary>Uncertainty and verification</summary>

Intervals resample whole 36 km parents 5,000 times. [Neighbouring-parent groups](results/regional.csv) changed the adjusted 9 km association p-value from 0.2871 to 0.0088 and the 3 km p-value to 0.0183. The 9 km inference depends on the grouping. [Time blocks](results/blocks.csv), [years and networks](results/subsets.csv), [parent omissions](results/omissions.csv), [alternative samples](results/sensitivity.csv) and [cell averages](results/area.csv) document other sensitivities.

The [audit](results/audit.csv) checks all [24 map archives](results/coverage.csv), 71 block-summers, six historical scores and the original sign-flip probabilities. Raw observations and maps stay on the research drive.

![Original nested spatial tests and uncertainty](results/comparison.png)

</details>
