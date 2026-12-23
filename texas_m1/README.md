# Does a 1 km water balance benefit from 1 km radar rainfall?

**The lowest spatial error across the Texas parent came from averaging MRMS rainfall to 9 km.** Inside the same 9 km tile, replacing that average with 1 km rainfall increased spatial mean squared error (MSE) by 4.79%. The 95% paired interval for the change in error ranged from a 0.37% decrease to an 11.51% increase. This pilot provides little support for using rainfall alone to resolve the local pattern.

![Spatial MSE reductions and paired block intervals across the parent and within 9 km tiles](results/comparison.png)

## What changed in M1?

The [earlier WBM experiment](../wbm_update/README.md) added a filtered rain response to a common trajectory. Here **each 1 km cell advances its own water balance**. It receives local rainfall, loses moisture according to its current state and the existing 36 km loss curve, then carries its corrected state into the next day. All 1,296 cells share the fitted 200 mm effective depth, high-moisture slope of 1.5 and quantile of 0.30. A bounded shift preserves the morning SMAP L3 mean with PGMN fills. No station data enter the simulation.

The four runs aggregate the same MRMS Pass 2 totals ending at 11 UTC. Only rainfall resolution changes. The 36 km run produces a uniform field. The 9 km run produces one value per tile. [Plan](PROTOCOL.md) · [Equations, observation matching and reproduction](METHODS.md)

## TxSON validation

The period from 1 January to 7 November 2022 provides **9,599 matches at 36 stations in 32 sampled pixels**. Four of the sixteen 9 km tiles supported local comparisons, yielding 1,232 tile-days. Spatial scores remove each day's mean error across the sampled pixels of the relevant region. Positive skill means lower MSE than the 36 km rainfall run. Station scores are medians. All moisture errors are in m³/m³.

| MRMS rainfall | Spatial RMSE across parent | MSE reduction across parent | Within-tile RMSE | Within-tile MSE reduction | Station RMSE | Station ubRMSE | Station R |
|---|---:|---:|---:|---:|---:|---:|---:|
| 36 km | 0.04772 | 0.00% | 0.04118 | 0.00% | 0.06456 | 0.04412 | 0.708 |
| 9 km | 0.04670 | +4.25% | 0.04118 | 0.00% | 0.06499 | 0.04670 | 0.703 |
| 3 km | 0.04718 | +2.23% | 0.04259 | −7.00% | 0.06455 | 0.04710 | 0.707 |
| 1 km | 0.04772 | +0.01% | 0.04215 | −4.79% | 0.06349 | 0.04701 | 0.707 |

The 9 km gain across the parent had a 95% interval of −1.82% to +9.29%. At 1 km, the median station RMSE was slightly smaller than the uniform estimate, while only five of 36 stations had smaller ubRMSE. Across the parent, using 1 km in place of 9 km rainfall increased MSE by 4.43%.

**After the WBM fitting period.** The original WBM calibration ended on 31 May 2022. The remaining 160 days supplied 4,814 matches from 33 stations. Spatial skill across the parent was +5.46% for 9 km rainfall, −0.54% for 3 km and −6.78% for 1 km. Within tiles, the 1 km score was −11.20% (−20.67% to −0.82%). These months still overlap the PGMN validation period and represent a different season.

## Did the model locate wetting?

The following comparisons use 1 km versus 9 km rainfall on identical dates within 9 km tiles. Anomalies remove a **one-year** reference from 2021. The daily change is computed at each station before any spatial pooling. A wet day requires more than 5 mm of parent rainfall.

| Target | Days | MSE reduction, 95% interval | Spatial contrast correlation |
|---|---:|---:|---:|
| Morning soil moisture | 311 | −4.79% (−11.51, +0.37) | 0.105 |
| Anomaly | 311 | −9.34% (−44.92, +11.22) | 0.206 |
| Daily change | 310 | −62.37% (−136.00, +4.50) | 0.090 |
| Daily change on wet days | 19 | −66.17% (−145.24, +6.65) | 0.088 |

Station-level daily change correlations rose at 31 of 36 stations, with median R increasing from 0.441 to 0.487. Concurrent changes in nearby pixels were harder to locate. On wet days, the spatial correlation of the rainfall input with observed moisture changes was 0.322 across the parent and 0.051 within tiles. The corresponding WBM values were 0.360 and 0.088. A common regional response can therefore obscure weak local agreement.

![MRMS and three mean-constrained WBM maps for 3 September 2022](results/storm.png)

## Sensitivity and implications

- The five days with the largest within-tile rainfall variance and the following three days contributed strongly to the change score. Omitting those windows from scoring left 295 change dates. The MSE increase fell from 62.37% to 4.29%. For soil moisture levels the increase fell to 2.95%. Removing each eligible tile in turn left level MSE increases of 1.40% to 8.39%.
- Local soil moisture MSE increased by 1.70% on 117 native SMAP days and 6.60% on 194 PGMN fill days. These subsets differ in weather. Excluding the two dates reconstructed from shorter radar accumulations left a 4.77% increase.
- At the alternative 00 UTC cutoff, 1 km rainfall increased within-tile MSE by 3.59% relative to 9 km rainfall. The [earlier empirical MRMS model](../texas_chelsa/README.md) gave a 0.54% increase at that cutoff. Relative to that empirical 1 km model, direct M1 increased local MSE by 3.03%.
- Rescaling the simulated local soil moisture departures with the best single coefficient chosen on the evaluation sample could reduce local MSE by at most 1.10% relative to zero local contrast. This optimistic diagnostic indicates that adjusting amplitude alone has limited potential for this pattern.

Keep the 9 km forcing as a spatial benchmark for subsequent Texas tests. Before adding spatially varying parameters, check whether independent local rain measurements locate wetting better during the most heterogeneous storms. A single 36 km cell and four sampled tiles cannot establish an optimal forcing scale elsewhere or separate rainfall errors, differing soil responses and point sampling effects.

[Spatial scores](results/spatial.csv) · [Paired changes](results/paired.csv) · [Station metrics](results/temporal.csv) · [Support](results/support.csv) · [Diagnostics](results/diagnostics.csv) · [Storm sensitivity](results/storms.csv) · [Omitted tiles](results/omit_tile.csv) · [WBM parameters](results/physics.csv) · [Conservation](results/conservation.csv) · [Source checks](results/sources.csv) · [Independent calculations](results/audit.csv)
