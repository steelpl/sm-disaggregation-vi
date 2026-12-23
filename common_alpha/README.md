# Transfer of one spatial amplitude coefficient from Texas

**Keep M1 as the reference for 1 km moisture levels.** A multiplier fitted in Texas reduced errors in day-to-day changes at individual stations. It gave no clear improvement over M1 in the spatial distribution of daily moisture levels within 9 km tiles. Even a coefficient chosen with perfect knowledge of these evaluation contrasts could reduce M1 spatial MSE by at most 0.88% in this sample.

[Protocol recorded before fitting](PROTOCOL.md) · [Methods and reproduction](METHODS.md) · [Previous storm analysis](../event_depth/README.md)

![Primary comparison against M1, M2 and uniform allocation, followed by secondary targets](results/comparison.png)

## What changed

Keep the [M1 water balance](../texas_m1/README.md), 1 km MRMS rainfall and AM PGMN-filled SMAP target $C_t$. Multiply the M1 deviation from its 36 km mean by a single coefficient after the daily water balance calculation.

$$
\widehat\theta_{it}=C_t+\alpha\left(x_{it}^{M1}-\overline x_t^{M1}\right).
$$

The [Texas fit](results/fit.csv) used 30 TxSON stations in 26 distinct 1 km pixels. Four 9 km tiles contributed 486 tile-days during June to September 2022. The estimated **α was 0.2201**. A 30-day block bootstrap gave a 95% interval of 0 to 0.413. [Omitting each tile](results/training_omissions.csv) gave estimates from 0.083 to 0.399. We froze the full Texas estimate before applying it outside Texas.

## External test of daily moisture levels

The primary sample covers 21 non-Texas 36 km cells, 44 tile-summers, 4,865 tile-days and 11,148 station-days in June to September 2023 and 2024. Each day contributes contrasts among at least two reporting 1 km pixels within the same 9 km tile. Each tile-summer requires 60 qualifying days. Test sites were excluded from fitting. The project had previously examined their M1 and M2 scores.

| Reference | Reference RMSE | Corrected RMSE | MSE reduction vs reference [95% interval] | Cells improved |
|---|---:|---:|---:|---:|
| M1, constant depth within each 36 km cell | 0.04644 | 0.04654 | −0.41% [−5.38, +7.02] | 11/21 |
| M2, SoilGrids depth adjustment | 0.04982 | 0.04654 | +12.76% [−5.92, +34.81] | 11/21 |
| Uniform 36 km allocation | 0.04692 | 0.04654 | +1.64% [+0.19, +2.71] | 15/21 |

RMSE is in m³/m³. Positive MSE reductions favour the corrected map. [Summary estimates](results/summary.csv) weight parents equally. Intervals use 5,000 paired draws of test parents conditional on the Texas coefficient. When we [also refitted the coefficient and resampled 30-day blocks](results/joint_bootstrap.csv), the interval was −7.52% to +8.13% against M1 and −0.16% to +4.04% against uniform. The predeclared criterion for replacing M1 was not met.

## Why the correction had little effect

1. **Location matters.** The weighted [correlation of M1 and observed spatial contrasts](results/amplitude.csv) was 0.171. A positive multiplier cannot change this correlation or the ordering of pixels. Its [maximum possible MSE improvement](results/limits.csv) for this sample is 2.91% over uniform allocation. M1 already achieved 2.05% over uniform. The remaining margin relative to M1 is 0.88%.
2. **Two error components moved in opposite directions.** The time-mean component accounted for 60.2% of M1 spatial MSE. The correction reduced the varying error contribution by 1.99 percentage points of M1 MSE and raised the persistent contribution by 2.40 points. The [decomposition](results/decomposition.csv) uses pixel means within each test summer and serves only to explain the score.
3. **The comparison with M2 depended on location.** [Removing SNOTEL cell 89184](results/omissions.csv) changed the apparent 12.76% advantage over M2 to −0.66%. SNOTEL contributed 16 of the 21 test cells. See [network estimates](results/network.csv) and [cell RMSEs](results/parents.csv).

## Secondary checks

| Target | Cells | Matched units | MSE reduction vs M1 [95% interval] |
|---|---:|---:|---:|
| Within-tile anomaly relative to previous summer | 18 | 4,079 tile-days | +4.00% [−4.95, +14.24] |
| Within-tile daily change | 20 | 4,602 tile-days | +6.23% [−1.91, +16.36] |
| Within-tile change over isolated storms | 16 | 67 tile-windows | −7.59% [−19.50, +5.65] |
| Daily change at individual stations | 23 | 17,331 station-days | +19.01% [+8.36, +28.78] |

Station changes retain the parent signal. A uniform parent estimate already had a daily change RMSE of 0.03640, close to the corrected 0.03597. The 19.01% improvement over M1 fell to 2.32% [+0.30, +4.50] over uniform. Station performance alone provides limited evidence about subgrid patterns.

The primary improvement vs M1 was +3.18% in 2023 and −1.01% in 2024. Restricting the sample to 18 complete soil maps gave +0.90%. Requiring at least three pixels per tile left just three parents and gave −7.09%. A fixed coefficient of 0.5 and [earlier data from other networks](results/network_fit.csv) each improved MSE by about 0.73% over M1. Both intervals included zero.

## Data checks

We stored 5,508 eligible daily maps across 23 cells. The [largest mean discrepancy](results/maps.csv) was below $2\times10^{-16}$ m³/m³. [Independent checks](results/audit.csv) used pairwise differences in Texas, direct variances of pixel errors on stored maps elsewhere and 17 comparisons with the existing transfer results plus the archived storm comparison. A full rerun reproduced all 23 map files and all 14 aggregate result files byte for byte.

Daily maps and matched observations remain on the research drive. Only code, documentation, aggregate CSVs and the figure are versioned here.
