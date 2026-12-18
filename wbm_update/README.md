# Can repeated updates recover local drying and moisture offsets?

**A 36 km observation supplied little information about the 1 km coefficients.** Updating both the offset and decay rate every 30 days reduced spatial mean squared error (MSE) by 0.0052% relative to the same model with fixed coefficients. The paired 95% interval was −0.0002% to +0.0104%. With measurements outside the test area, adjusting the offset alone helped. Adjusting the rate degraded the maps.

This experiment extends the [earlier WBM and vegetation model](../wbm_vi/README.md). It separates persistent differences in soil, terrain and vegetation from the drying response to HLS NDVI, its 30-day change and atmospheric demand. Spatial rainfall differences enter as a separate wetting pulse. All maps preserve the morning SMAP L3 mean with PGMN fills. [Equations, inputs and reproduction](METHODS.md)

![Effect of updating the coefficients using the parent series or other stations](results/updates.png)

## What changed after each update?

The main test uses 15,604 station-days at 53 ISMN stations in 49 nominal 1 km pixels. Texas was evaluated in 2022 and Spain in 2024. The initial training data came from Texas in 2021. For each Texas prediction the entire target 9 km area was excluded from calibration. All station updates use earlier dates outside that same target area. We also tested parent-only updates, which need no local measurements during evaluation. All variants are retrospective.

The table compares each update with **the same new model held fixed**. Positive values denote lower spatial MSE across the sampled pixels of each 36 km parent. We average MSEs across three parents before computing ratios.

| Observations used during evaluation | Coefficients updated | MSE reduction | 95% block interval |
|---|---|---:|---:|
| Native SMAP | Offset and rate | +0.0052% | −0.0002% to +0.0104% |
| SMAP and PGMN fills | Offset and rate | +0.0062% | +0.0016% to +0.0107% |
| Earlier stations outside the target area | Offset only | **+1.65%** | +0.98% to +2.39% |
| Earlier stations outside the target area | Rate only | −8.03% | −13.78% to −2.65% |
| Earlier stations outside the target area | Offset and rate | −5.75% | −10.30% to −1.43% |

The projected parent error is zero by construction. We therefore used the discrepancy **before** the mean correction. Opposing pixel changes largely cancelled in that average. Under this parameterization, the average sensitivity to the rate coefficients ranged from 0.000013 to 0.000033 m³/m³ for the parent signal and from 0.0137 to 0.0211 for neighboring station contrasts. Using 14-day or 60-day blocks instead of 30 days left the parent-only gain below 0.007%. A fivefold weaker penalty gave +0.024%.

[Paired comparisons](results/paired.csv) · [Update magnitudes and sensitivity](results/updates.csv) · [Mean conservation](results/conservation.csv)

## How much spatial information did the maps recover?

Here the reference is **uniform allocation of the daily parent mean**. The last column compares 1 km pixels within each sampled 9 km area. The earlier soil and rain benchmark uses a fixed 9 km pattern and a separate rainfall model trained outside these regions.

| Method | Texas | Spain north | Spain south | Three parents | Within 9 km |
|---|---:|---:|---:|---:|---:|
| [Previous WBM and HLS model](../wbm_vi/README.md) | +2.55% | −0.58% | −4.46% | −1.55% | −5.46% |
| New model, fixed coefficients | +4.40% | +1.92% | −6.35% | −0.84% | −8.06% |
| New model, common decay rate | +6.86% | +2.10% | −5.64% | −0.08% | −6.50% |
| Native SMAP, joint update | +4.41% | +1.92% | −6.34% | −0.84% | −8.04% |
| Other stations, offset only | +4.70% | +1.35% | −1.48% | +0.82% | +0.64% |
| Other stations, joint update | +2.79% | −0.62% | −17.79% | −6.64% | −8.32% |
| [Previous soil and rain benchmark](../fine_recovery/README.md) | +4.93% | +0.92% | +4.08% | **+2.80%** | +0.12% |

Allowing pixel-specific rates increased spatial MSE by 0.76% relative to a refitted common-rate model (0.36% to 1.22%). The new fixed model reduced the MSE of daily change contrasts by 0.46% relative to uniform changes. The earlier soil and rain benchmark increased that error by 5.75%. The performance ranking therefore depends on whether the target is spatial moisture or spatial change.

In ten Texas storm windows with 188 pixel-events, the spatial correlation of modelled rates with observed four-day log drying rates was 0.011 with fixed coefficients, 0.011 with parent updates and 0.063 with joint station updates. The last method reproduced only 2.5% of the observed spatial variation in root mean square terms. A moisture offset can help locate persistently wetter pixels even when drying rates remain poorly resolved.

[Main scores](results/skill.csv) · [Station metrics](results/temporal.csv) · [Storm checks](results/storms.csv) · [Data coverage](results/support.csv) · [Subsets](results/subsets.csv)

## Follow-up with a fixed 9 km pattern

We then imported the earlier soil and elevation pattern, kept the new rain pulse and used a common WBM decay rate. Local observations could only alter the additional offset. The following analysis was motivated by the primary results and is exploratory.

![One and repeated updates in Texas, the two Spanish years and the main sample](results/replication.png)

| Spatial MSE reduction vs. uniform | No local update | Once after 30 days | Every 30 days |
|---|---:|---:|---:|
| Texas 2022 | +1.29% | +3.16% | +2.40% |
| Spain 2024 | +2.33% | +3.41% | +3.34% |
| Original three parents | +2.16% | +3.37% | +3.18% |
| Additional year, Spain 2023 | **+2.19%** | +0.63% | −0.33% |

- Repeated updates increased MSE relative to the one-time correction by 0.19% in the original sample (−0.02% to +0.40%) and by 0.97% in Spain in 2023 (+0.45% to +1.53%). The additional year uses 5,720 station-days at the same 17 Spanish sites. It tests temporal transfer at familiar locations.
- The repeated variant improved by 0.40% over the earlier soil and rain benchmark in the original sample (−0.48% to +1.26%). Excluding southern Spain reversed the comparison to −0.82%.
- Within 9 km, the apparent 7.08% reduction against uniform allocation dropped to 0.41% when southern Spain was excluded. A single pair of pixels represented that parent's within-area test. Intervals resample dates at fixed sites and cannot describe uncertainty about other locations.

**Research decision.** Retain the earlier soil and rainfall benchmark for the spatial pattern. For daily changes, retain the common-rate model and its rain pulse as a separate control. The data provide no consistent case for updating both coefficients or for routinely updating the offset every month. A further test should hold out several new dense networks and measure local rates independently before estimating additional rate parameters.

[Fixed-background comparisons](results/reference.csv) · [One-time and repeated updates](results/additional.csv) · [Additional temporal scores](results/additional_temporal.csv) · [Input checks](results/inputs.csv)
