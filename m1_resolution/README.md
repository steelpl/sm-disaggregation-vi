# Spatial detail in one M1 soil moisture field

**The 3 km aggregates captured a weak, reproducible pattern within 9 km blocks.** The 1 km field supplied no detectable additional detail inside 3 km blocks in the sampled regions. None of the three refinements significantly lowered spatial mean squared error (MSE) in the primary tests. These results support studying the 3 km component. They do not establish 3 km as an accurate resolution for absolute moisture maps.

[Analysis plan](PROTOCOL.md) · [Methods and reproduction](METHODS.md) · [Primary results](results/primary.csv)

![Spatial contrast correlations and spatial error reductions for 9, 3 and 1 km cells inside successively smaller blocks](results/comparison.png)

## What each scale adds

We averaged the same archived M1 map driven by 1 km MRMS over all 9 or 81 equal-area pixels per 3 or 9 km cell. The [original rainfall-resolution comparison](../texas_m1/README.md) changed the forcing before running the WBM. The present calculation changes only the output resolution. It retains the 36 km PGMN-filled SMAP mean.

We compared morning moisture with quality-controlled 5 cm ISMN observations in June to September 2023 and 2024 outside Texas. Each row tests contrasts among at least two reporting children in the same larger block on the same day. Each block needs 60 eligible days per summer. Estimates and observations are centred separately within that block. Parent counts refer to distinct 36 km cells.

| Refinement | Parents | Block-days | Contrast r [95% interval] | Adjusted p for positive association | MSE reduction [95% interval] | Adjusted p for lower MSE |
|---|---:|---:|---:|---:|---:|---:|
| 36 to 9 km | 12 | 2,623 | 0.076 [−0.050, 0.217] | 0.2871 | −5.60% [−13.32, +3.38] | 1.0000 |
| 9 to 3 km | 18 | 3,988 | **0.224 [0.110, 0.348]** | **0.0076** | +5.04% [−1.17, +9.81] | 0.2360 |
| 3 to 1 km | 6 | 1,325 | −0.112 [−0.456, 0.142] | 0.7188 | −13.52% [−58.41, +1.67] | 1.0000 |

Positive skill means a smaller spatial MSE on identical children. The [parent-level estimates](results/parents.csv) receive equal weight. Intervals use 5,000 whole-parent resamples. One-sided sign-flip tests adjust for the three scales by Holm separately for association and error reduction. Dates within each parent are kept together. The three steps test different spatial bands and partly different sites. A weak coarse-scale result can coexist with a local association.

## How stable is the 3 km result?

- [Years and networks](results/subsets.csv). The contrast correlations were 0.163 in 2023 and 0.264 in 2024. Thirteen of 18 parents were in SNOTEL. [Excluding SNOTEL](results/sensitivity.csv) left five parents with r = 0.266 and an MSE reduction of −0.89%.
- [Influence](results/omissions.csv). Omitting one parent at a time gave correlations of 0.189 to 0.248. Thirteen parents had a positive cross product and twelve had lower MSE. [Resampling parents and 30-day blocks](results/blocks.csv) gave an interval of 0.076 to 0.391 for the correlation and −2.61% to +12.42% for the MSE reduction.
- [Spatial dependence](results/regional.csv). Giving connected neighbouring parents the same sign changed the adjusted 3 km p-value to 0.0183. The 9 km p-value changed from 0.2871 to 0.0088 under this alternative grouping, so the evidence for 9 km depends on the assumed independent units. The 1 km result remained inconclusive.
- [Ground coverage](results/sampling.csv). At 3 km, 7,419 of 8,092 observed cell-days (91.7%) relied on one station. On 97.1% of evaluated 9 km block-days, only two 3 km cells reported. The three-child sensitivity left a single 36 km parent. At 1 km every qualifying block-day had two children. These data cannot verify full area means or rule out local information in other landscapes.

## All maps at the same stations and dates

This comparison centres over the entire 36 km parent and samples every map at the same 1 km reporting pixels. Requiring at least two occupied 9 km blocks left 12 parents, 2,623 parent-days and 12,931 station-days.

| Output | Spatial RMSE (m³/m³) | MSE reduction vs uniform |
|---|---:|---:|
| Uniform 36 km | 0.05964 | Reference |
| 9 km | 0.06101 | −4.63% |
| 3 km | 0.06134 | −5.78% |
| 1 km | 0.06165 | −6.84% |

The [matched comparisons](results/matched.csv) measure performance across the whole parent. The 3 km association in the first table measures only differences inside a 9 km block. A local pattern cannot by itself correct an error in the larger block's mean. The wider matched sample of 22 parents also showed no improvement over uniform. [Direct comparisons at each grid size](results/area.csv) likewise gave no clear MSE improvement. Only two parents supplied [common days for all three nested steps](results/overlap.csv) under the 60-day rule.

## Other targets and Texas

[Secondary contrasts](results/contrasts.csv) at 3 km gave r = 0.164 for anomalies relative to the previous summer and 0.289 for daily changes. MSE reductions were −0.44% and +3.11%. Inside 3 km blocks, the 1 km daily-change correlation was 0.122, with a 30-day block interval of −0.044 to 0.294. These checks do not establish a finer resolution.

In the separate Texas TxSON parent, summer 2022 showed a strong 9 km result (r = 0.541, MSE reduction 23.29%). The finer steps increased MSE by 17.03% at 3 km and 7.93% at 1 km. Texas describes one parent and does not enter the external tests.

## Verification

The [aggregation audit](results/audit.csv) independently recomputed block means from all M1 pixels and the primary scores from pairwise station-derived differences in 71 block-summers. It reproduced all raw p-values and six earlier M1 comparisons. The [archived maps](results/coverage.csv) cover 5,508 valid external parent-days plus 122 Texas days. Rerunning the complete analysis reproduced all 24 map files and 15 aggregate result files byte for byte. Grids and station records remain on the remote research drive.
