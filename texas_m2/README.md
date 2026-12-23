# Can SoilGrids improve a 1 km water balance in Texas?

**M2 reduced spatial error across the sampled 36 km cell. The improvement did not hold consistently within 9 km tiles.** With 9 km MRMS, the depth map reduced parent-wide spatial mean squared error (MSE) by 2.16% relative to M1 and increased within-tile MSE by 0.86%. With 1 km MRMS, the corresponding reductions were 3.27% and 0.38%. Both local 95% intervals include zero.

![Spatial MSE reductions relative to M1 for two rainfall resolutions, the full and post-fit periods, and two sampling densities](results/comparison.png)

## A single change to M1

[M1](../texas_m1/README.md) used the same effective depth of 200 mm everywhere. M2 uses the surface water retention map at 33 kPa from SoilGrids to set the depth of each 1 km cell. Greater reference pore deficit gives a shallower response and a larger moisture increment for the same rain. The harmonic mean stays at 200 mm. The resulting range is **142 to 325 mm**. These are model assumptions. No effective depths were measured or fitted to TxSON.

Both models use the existing 36 km drydown curve, porosity, bounds and daily SMAP AM mean with PGMN fills. For each comparison, rainfall and all station observations are identical. [Plan fixed before scoring](PROTOCOL.md) · [Equations, inputs and reproduction](METHODS.md)

## Paired TxSON results

The 2022 evaluation covers 1 January to 7 November after a full year of spin-up. ISMN supplied 9,599 valid station-days at 36 TxSON stations in 32 nominal 1 km pixels. Ten 9 km tiles had a measurement. Four supported within-tile contrasts, with 1,232 eligible tile-days. Results use 24 h MRMS totals ending at 11 UTC. Positive percentages indicate lower MSE for M2. All RMSE values are volumetric fractions (m³/m³).

| Spatial comparison | MRMS | M1 RMSE | M2 RMSE | MSE reduction vs M1 (95% interval) | M2 vs uniform |
|---|---:|---:|---:|---:|---:|
| Within 9 km tiles | 9 km | 0.04118 | 0.04135 | −0.86% [−2.39, +0.37] | −0.86% |
| Within 9 km tiles | 1 km | 0.04215 | 0.04207 | +0.38% [−1.21, +2.15] | −4.39% |
| Across 36 km | 9 km | 0.04670 | 0.04619 | +2.16% [+0.51, +4.14] | +6.31% |
| Across 36 km | 1 km | 0.04772 | 0.04693 | +3.27% [+1.35, +5.57] | +3.28% |

Uniform assigns the parent moisture to all pixels. M1 with 9 km rain also has zero contrast inside each tile. **The lowest parent-wide RMSE was 0.04619 with M2 and 9 km rainfall.** Switching M2 to 1 km rain increased MSE by 3.24% across the parent and 3.49% within tiles. Both intervals for the direct rainfall comparison span zero.

The WBM fitting record ends on 31 May 2022. Over the subsequent 160 days (4,814 matches, 33 stations), gains against M1 across the parent were +0.91% and +3.44% for 9 and 1 km rain. Within tiles they were −2.76% and −0.11%. This shorter period covers different weather and overlaps PGMN validation. TxSON was held out of the fit, but had been used in earlier evaluations.

## What explains the difference?

**Sampling matters.** The parent score gives each reporting pixel equal weight each day. The local score gives each eligible tile equal weight. Under parent weighting the within-tile term contributed 1.59 and 2.58 percentage points to the respective 2.16% and 3.27% gains. Thus most of the gain arose within heavily sampled tiles. In an exploratory split, the two tiles with 11 sampled pixels each improved by 3.92% and 5.10%. The two with two pixels each deteriorated by 6.46% and 5.91%. With only four tiles, sampling density and location are confounded. Leaving out one tile at a time changed the sign of both local comparisons.

**Time-mean errors account for much of the parent-wide gain.** A separate decomposition attributes 1.93 and 2.28 percentage points to smaller time-mean spatial errors, and 0.23 and 0.99 points to their time-varying component. Within tiles with 1 km rain the varying component improved by 0.97 points, while the time-mean component deteriorated by 0.58 points. The two decompositions use different axes and cannot be added together.

**Daily changes remain uncertain.** With 1 km rain, M2 reduced within-tile MSE for daily changes by 5.53% relative to M1 (−5.49 to +10.41%). On 19 wet days the reduction was 8.71% (−0.07 to +12.97%). Even after that improvement, all-day change MSE remained 53.39% higher than for zero local contrast. For departures from the 2021 reference, local gains were −1.95% and +0.79% with 9 and 1 km rain, respectively.

| Station medians | RMSE | ubRMSE | Temporal R |
|---|---:|---:|---:|
| Uniform parent | 0.06456 | 0.04412 | 0.708 |
| M1, 9 km rain | 0.06499 | 0.04670 | 0.703 |
| M2, 9 km rain | 0.06239 | 0.04658 | 0.707 |
| M1, 1 km rain | 0.06349 | 0.04701 | 0.707 |
| M2, 1 km rain | 0.06178 | 0.04771 | 0.702 |

**Sensitivity.** Halving the reciprocal-depth contrast retained smaller parent-wide gains. Reversing it increased parent-wide MSE by 4.50% and 4.93%. At the alternative 00 UTC rainfall cutoff, local skill with 1 km rain rose to +1.54% against its own M1 control, while its MSE remained 1.99% above uniform. The evidence for resolved local differences depends on the reference, clock and spatial sample.

**Decision.** Retain M2 with 9 km rain as a candidate for the parent-wide pattern. Continue to use a uniform within-tile benchmark when evaluating 1 km detail. Test the unchanged depth rule on geographically separate, well-sampled tiles before adding another spatial parameter. The time-block intervals describe this one Texas cell.

[Spatial scores](results/spatial.csv) · [Matched comparisons](results/paired.csv) · [Station scores](results/temporal.csv) · [Sample size](results/support.csv) · [By tile](results/by_tile.csv) · [Omitted tiles](results/omit_tile.csv) · [Spatial partition](results/partition.csv) · [Time-mean decomposition](results/persistence.csv) · [Increment diagnostics](results/increment.csv) · [Sensitivity](results/sensitivity.csv) · [Depth distribution](results/depth.csv) · [Conservation](results/conservation.csv) · [Independent checks](results/audit.csv)
