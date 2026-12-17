# Can a 1 km soil moisture grid resolve variation inside 9 km areas?

**The station test provides little evidence of local recovery.** Keeping the 9 km soil and elevation pattern and using finer rainfall reduced spatial mean squared error (MSE) by **2.80%** across the 36 km parent cells. Averaging the same rainfall to 9 km first retained **2.66%**. Inside 9 km areas the finer rain reduced error by only **0.12%** (95% interval −0.61% to +0.96%). Adding local soil, terrain and cover terms increased local error by **13.67%** relative to uniform allocation.

These are retrospective experiments with [PGMN gap-filled SMAP L3 and HLS](../pilot/README.md). We estimated the persistent spatial pattern and changing rainfall response separately. We fixed all model coefficients using other regions and earlier years before reading the station outcomes in the evaluation program. The same stations were studied in earlier pilots. This is an exploratory comparison, with no station-based recalibration.

![Spatial error reduction across parent cells and inside 9 km areas](results/recovery.png)

## Independent station measurements

We retained 15,604 matched observations at 53 ISMN stations in 49 distinct 1 km cells. TxSON contributed 9,599 matches in 2022 through 7 November. REMEDHUS contributed 6,005 in 2024. The three 36 km parents received equal weights. Only nine 9 km areas had two or more observed 1 km cells on the same day. Four were in Texas, four in the northern Spanish parent and one in the southern Spanish parent.

| Method | Across 36 km | Within 9 km | Within 9 km, 95% interval |
|---|---:|---:|---:|
| Uniform SMAP or PGMN parent | 0.00% | 0.00% | Reference |
| Original HLS inversion | −55.92% | −27.74% | −60.22 to +1.14% |
| Previous soil, elevation and MSWEP lags | +2.12% | +0.02% | −0.39 to +0.39% |
| 9 km static pattern and rainfall aggregated to 9 km | +2.66% | 0.00% | Constant within each area |
| 9 km static pattern and finer rainfall | **+2.80%** | **+0.12%** | **−0.61 to +0.96%** |
| Fine soil, terrain and rainfall | +2.44% | −0.88% | −1.61 to −0.07% |
| Fine soil, terrain, land cover and rainfall | −3.31% | −13.67% | −15.23 to −12.38% |
| Full fine model plus HLS NDVI | −5.69% | −19.74% | −27.65 to −12.90% |

Each entry is the percentage reduction in spatial MSE relative to uniform allocation on the same observations. Parent scores use 1,040 parent-days. Local scores use 3,004 area-days on 1,034 parent-days. Intervals resample calendar blocks at the existing sites. They describe temporal uncertainty conditional on three parent cells. [Spatial estimates](results/spatial.csv) · [Paired comparisons](results/paired.csv) · [Support](results/support.csv) · [Site sensitivity](results/omissions.csv)

### What explains the result?

1. **The gain was mostly between 9 km areas.** Against the previous model, the 9 km static pattern with finer rainfall reduced parent-scale MSE by 0.69% (0.24 to 1.29%). Against the same rain product averaged to 9 km, the incremental reduction was 0.15% (−0.16 to +0.55%). The latter comparison isolates the change in rainfall resolution. The original comparison also changes the rainfall source and model.
2. **The local land-cover adjustment often pointed in the wrong direction.** With other terms fixed, adding cover increased within-area MSE by 12.68%. The correction opposed the residual in Texas and southern Spain, but helped in northern Spain. The transferred coefficients came from coarser MODIS majority classes. Their relationship with 10 m WorldCover fractions may differ across scales and sites. This experiment cannot attribute the loss to the land-cover product alone.
3. **Rainfall explained little of the observed daily spatial change.** The 9 km static pattern with finer rain increased within-area first-difference MSE by 5.42% (0.22 to 10.98%). Even an in-sample choice of a single shrinkage factor for the rainfall increment could reduce that MSE by at most 0.15% relative to uniform allocation. This diagnostic ceiling applies only to rescaling the archived rainfall increment. [Error decomposition](results/decomposition.csv)
4. **Timing matters, with uncertain magnitude.** For the 310 paired Texas dates, ending the 24-hour accumulation at 11 UTC instead of 00 UTC reduced change MSE by 4.57% (−1.70 to +8.79%). The 11 UTC score versus uniform was −0.31%. For 1,422 Spanish matches, the reference time was 06 UTC and the daily rainfall cutoff was uncertain. Allowing an extra full day of lag for all Spanish rain gave +2.79% across parents and +0.10% locally for the 9 km static pattern with finer rainfall. [Texas clock test](results/timing.csv)
5. **The local result persisted across source flags.** With the full fine model, within-area skill was −13.70% on native SMAP dates and −13.68% on PGMN dates. Keeping the 9 km static pattern with finer rainfall gave +0.23% and −0.02%, respectively. On wet dates the latter scored −0.25%. No parent had a local rainfall interval entirely above zero.

Temporal accuracy is a separate endpoint. With the 9 km static pattern and finer rain, median station ubRMSE changed from 0.04412 to 0.04381 m³/m³ in Texas and from 0.04584 to 0.04487 m³/m³ in Spain. Only 15 of 36 Texas stations improved, compared with 12 of 17 in Spain. [Temporal estimates](results/temporal.csv)

## Independent check at 108 to 36 km

The same exponential memory was compared against the previous three rainfall windows using the same [regional protocol](../spatial_transfer/README.md). All donor folds selected an e-folding time of two days. The test used 714,156 complete native SMAP block-days in 2,949 blocks during 2023 and 2024.

| Weighting | Previous static + lags | Static + decay | Paired MSE reduction vs previous model, 95% interval |
|---|---:|---:|---:|
| Equal regional weights | +11.37% | +11.77% | +0.46% (+0.32 to +0.60%) |
| Equal block weights | +11.66% | +11.64% | −0.01% (−0.13 to +0.10%) |

The two model columns use uniform allocation as the reference. The last column compares the models directly. Decay improved five of six regional estimates, with a loss in Africa. On the wet subset the regional score fell from 19.47% to 18.69%. These are SMAP reconstruction scores. Neither the modest average gain nor the selected timescale establishes a 1 km soil moisture response.

## Research decision

Keep rainfall aggregated to 9 km with the existing 9 km soil and elevation pattern as a parsimonious benchmark for these sites. Retain finer rain as a sensitivity test. The output grid has 1 km spacing. Local information at that scale remains unverified. Further testing needs multiple independent areas with dense stations, rainfall measured close to the overpass, and static coefficients learned at a matching spatial support. The existing evidence does not justify a 1 km product claim.

[Methods and reproduction](METHODS.md) · [Inputs](results/inputs.csv) · [Memory selection](results/decay_selection.csv) · [Regional scores](results/transfer.csv) · [Regional intervals](results/transfer_intervals.csv) · [Mean preservation](results/conservation.csv)
