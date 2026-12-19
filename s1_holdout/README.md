# Does the drying contrast recover 1 km wetness order at new sites?

**The retained Sentinel-1 signal ranked 6 of 17 local ISMN pairs correctly in summer 2025.** The previous combined response got 7 right, long-term VV got 9 and SoilGrids got 8. The retained signal extended spatial coverage, but these data do not support its use to assign a wetter or drier 1 km pixel within a 9 km tile.

![Correctly ordered 1 km pixels on identical pairs in the 2025 ISMN holdout](results/comparison.png)

## Independent test

The [earlier pilot](../s1_response/README.md) suggested a simple rule. Predict higher mean soil moisture where the median VV backscatter during drying ($M$) exceeds the dry baseline ($D$) by more. In that pilot, $M-D$ got 14 of 23 local pairs right in 2024. We fixed the sign, meteorological thresholds and historical window before scoring the [new panel](PROTOCOL.md). No threshold, weight or sign was estimated from ISMN.

We excluded all 53 earlier 36 km cells and their stations. The 2025 evaluation uses independent locations relative to that ranking study and a later season. Some stations were catalogued in other work. Of the 17 local pairs scored here, only one was absent from both older comparison inventories. That one pair cannot establish skill on its own.

The primary test used 2022 to 2024 radar and precipitation, followed by June to September 2025 ISMN observations near 5 cm depth. For each pair, we compared seasonal means on the same mornings. We used the hour nearest 06:00 local mean solar time because the PGMN overpass archive ended in 2024. The full-day check gave the same local result. No target-year measurement entered the radar scores.

## Outcomes

| Target and spatial restriction | Parents | Scored / eligible pairs | $M-D$ | $(W+M)/2-D$ | Long-term VV | SoilGrids |
|---|---:|---:|---:|---:|---:|---:|
| **2025, same 9 km tile** | **12** | **17 / 23** | **6 (35.3%)** | 7 (41.2%) | 9 (52.9%) | 8 (47.1%) |
| 2025, same 36 km parent | 40 | 161 / 217 | 80 (49.7%) | 83 (51.6%) | 89 (55.3%) | 78 (48.4%) |
| 2024, same 9 km tile | 13 | 21 / 25 | 8 (38.1%) | 8 (38.1%) | 13 (61.9%) | 12 (57.1%) |
| 2024, same 36 km parent | 42 | 125 / 227 | 71 (56.8%) | 62 (49.6%) | 60 (48.0%) | 70 (56.0%) |

All methods in a row use the same pairs. Both comparisons rank nominal 1 km pixels. The 36 km comparison includes the local pairs and allows different 9 km tiles. The 2024 spatial check and the 2025 test share sites and historical radar observations. Their counts should remain separate.

The 2025 local sample covered 31 pixels and 1,949 pair-days. Each pair contributed one decision. Resampling the 12 parent cells gave a 95% interval of 16.7% to 57.1% for $M-D$. The paired difference from the combined score was −5.9 percentage points (95% interval −38.9 to +21.4). Relative to long-term VV the difference was −17.6 points (−41.2 to +14.3), and relative to SoilGrids it was −11.8 points (−41.2 to +21.4). The uncertainty permits both improvement and deterioration.

## What limited the result?

- **Data availability.** Four of 23 local pairs lacked two drying observations at one or both pixels. A further two lacked recent-wet observations. Dropping the wet-state requirement allowed $M-D$ to rank 19 pairs. It got 7 right, versus 9 each for VV and SoilGrids on those same 19. In all 55 eligible US parents, $M-D$ covered 63,585 of 71,280 grid cells (89.2%) compared with 53,460 (75.0%) for the combined score. These are map availability rates.
- **Persistence of observed order.** Comparing the same calendar dates in 2024 and 2025, 14 of the 17 local pairs retained their observed order. In this exploratory subset, $M-D$ got 4 right, the combined score 6, VV 8 and SoilGrids 7. A change in the ground ranking explains at most part of the discrepancy. A larger radar response after precipitation need not imply a wetter seasonal mean.
- **Spatial support.** SNOTEL supplied 15 of 17 local pairs. Removing it left just two, with one correct for $M-D$. Excluding all parents adjacent to the earlier panel left 2 correct out of 7. The 15 pairs common to both evaluation years yielded 6 correct for $M-D$ in each year. These checks overlap.
- **Other contrasts.** The signed difference $M-W$ got 11/17 locally in 2025, 11/21 locally in 2024 and 88/161 in the broader 2025 sample. It was an exploratory comparator. Selecting it after viewing this panel would require a fresh test.

**Decision.** Leave $M-D$ out of the routine 1 km spatial allocation. Retain the maps as a diagnostic of post-rain backscatter. This experiment evaluated the seasonal order, without estimating daily volumetric soil moisture or calibrating a PGMN correction.

[Methods and reproduction](METHODS.md) · [Scores and paired intervals](results/scores.csv) · [Sample sizes and map coverage](results/support.csv) · [Networks](results/networks.csv) · [Parents](results/parents.csv) · [Verification](results/checks.csv)
