# Geographic transfer of the Texas M2 depth rule

**The added soil map did not give a consistent improvement outside Texas.** The primary comparison gave a 3.47% reduction in spatial mean squared error (MSE) with 1 km rain, but it had only two eligible tiles. They favoured different models. The wider sample showed substantial deterioration, concentrated in one SNOTEL parent. The evidence does not support adopting M2 as a general 1 km allocation rule.

![Paired spatial MSE reductions in new areas at 9 km and 1 km rainfall resolution](results/comparison.png)

## What did we transfer?

The [Texas rule](../texas_m2/README.md) makes effective response depth inversely proportional to porosity minus SoilGrids water retention at 33 kPa. Each parent keeps its own archived PGMN depth as the harmonic mean. The regional loss curve, 1 km grid, 36 km mean constraint and MRMS Pass 2 forcing are identical between M1 and M2. ISMN supplies validation only. We transferred the equation without tuning it to the new locations.

The summer windows in 2023 and 2024 follow PGMN training and validation. The inventory screen yielded 23 external parents with archived WBM parameters across SOILSCAPE, SNOTEL, SCAN and USCRN. Nineteen had complete retention maps. Counts below refer to the subsets that also passed the daily station criteria. [Plan](PROTOCOL.md) · [Supplemental checks](SUPPORT.md) · [Methods and reproduction](METHODS.md)

## Primary comparison

Require at least three reporting 1 km pixels in one 9 km tile on at least 60 days of a summer. Only two complete-map tiles qualified, both in SOILSCAPE in 2024. They supplied 238 tile-days and 1,185 station-days. Spatial RMSE in m³/m³ measures errors after centring over the reporting pixels of the tile each day.

| MRMS | M1 RMSE | M2 RMSE | MSE reduction vs M1 (95% interval) | MSE reduction vs uniform |
|---|---:|---:|---:|---:|
| 9 km | 0.03709 | 0.03655 | +2.90% [−1.79, +5.20] | +2.90% |
| 1 km | 0.03574 | 0.03511 | +3.47% [−6.26, +9.68] | +10.41% |

The uniform baseline gives each sampled pixel the parent moisture. For 1 km rain, the 95% interval against uniform was −4.20% to +24.21%. Intervals use 5,000 paired 30-day time-block draws with locations fixed.

| SOILSCAPE parent | Tile-days | M1 RMSE, 1 km rain | M2 RMSE, 1 km rain | MSE reduction |
|---|---:|---:|---:|---:|
| 81199 | 116 | 0.04947 | 0.04767 | +7.16% |
| 94197 | 122 | 0.01032 | 0.01390 | −81.32% |

The first tile's higher baseline MSE explains why the pooled score is positive. We average squared errors with equal parent weights before taking their ratio. The respective contributions were +6.86 and −3.39 percentage points. A mean of the two percentages would answer a different question.

**The primary anomaly comparison was unavailable.** Neither tile retained three distinct pixels with sufficient observations in the immediately preceding summer. Using earlier summers back to 2022 recovered only 67 eligible days in parent 94197. Adding one SNOTEL tile with a single unsampled soil-map gap brought the level result to −0.24% for 9 km and −1.49% for 1 km rain. Both checks are supplementary.

## Wider comparisons

These rows use complete soil maps. Positive values indicate lower spatial MSE relative to M1 at the same rainfall resolution. Each row uses its own eligible support.

| Spatial target | Parents | Unit-days | 9 km rain (95% interval) | 1 km rain (95% interval) |
|---|---:|---:|---:|---:|
| Within tiles, at least two pixels | 18 | 4,072 | −19.07% [−30.15, −8.82] | −17.66% [−29.58, −6.53] |
| Within-tile anomalies, at least two pixels | 16 | 3,403 | −15.49% [−21.95, −9.98] | −15.72% [−25.00, −8.45] |
| Across a 36 km parent, at least three pixels | 10 | 1,952 | +0.46% [−1.78, +3.07] | +0.52% [−2.23, +3.65] |
| Parent-wide anomalies, at least three pixels | 8 | 1,598 | +3.10% [−2.83, +8.97] | −1.14% [−6.70, +4.27] |

Across the ten parents, M2 with 9 and 1 km rain had 5.26% and 6.09% more spatial level MSE than the uniform baseline. In [Texas](../texas_m2/README.md) it had 6.31% and 3.28% less. Locations, months, sampling and fitted parent properties all differ. This is a test of applicability under these conditions.

### Influence of one parent

At 1 km rainfall resolution, nine of the 18 parents improved. Omitting SNOTEL parent 89184 shifted the level result from −17.66% to +1.20% [−4.60, +7.57] and the anomaly result from −15.72% to −2.51% [−12.45, +6.37]. The primary tables retain this parent. Its two sampled depths were about 395 and 1,145 mm, compared with 350 mm for M1. The most extreme response depth in the full map, about 14,213 mm, occurred outside the observed pixels. The denominator of the depth equation can approach zero. The absolute depth is a model proxy, and the influence check cannot establish a physical cause.

Time-only intervals understate uncertainty about new locations. In an exploratory resampling of both parents and dates, the 1 km rain interval for the wider level comparison was −65.86% to +8.07%. Thirteen of its 18 parents are in SNOTEL. Nearby sites can share storms and these networks do not represent all environments.

**Decision.** Keep M1 and uniform allocation as controls. Before adding spatial parameters, test the sign and magnitude of observed wetting per unit rainfall against the fixed M2 gain on independent storms. The main risk is that the assumed depth contrast amplifies the wrong spatial differences.

[Paired scores](results/summary.csv) · [Per parent](results/parents.csv) · [By year](results/by_year.csv) · [By network](results/by_network.csv) · [Omitted parents](results/omit.csv) · [Location resampling](results/location_resampling.csv) · [Contributions](results/influence.csv) · [Mean and varying errors](results/decomposition.csv) · [Block lengths](results/blocks.csv) · [July and August](results/jul_aug.csv) · [Eligibility](results/support.csv) · [Numerical checks](results/audit.csv)
