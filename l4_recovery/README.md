# Can a 36 km mean recover the 9 km SMAP L4 soil moisture pattern?

**Separating soil and vegetation by spatial scale reduced spatial MSE by 75.90% against the original VI inversion and by 23.18% against the previous joint correction.** The common WBM reference still had lower error than scale separation in seven of nine parents. With ground observations the ranking depended on how the three networks were weighted. We retain the common WBM as the reference for new sites.

![Paired recovery errors for L4 and ISMN, with parent resampling intervals for the comparisons](results/recovery.png)

## Test design

We used the same nine 36 km parents as in the [previous study](../local_bias/README.md). Six are in SNOTEL, two in SOILSCAPE and one in XMS-CAT. Two additional REMEDHUS parents form a separate repeat test. The sample was chosen for ground coverage. It is geographically narrow and has informed previous development.

- **Controlled recovery.** We averaged the 16 equal-area 9 km SMAP L4 surface moisture cells in each 36 km parent. Each method received that daily mean. We withheld the individual 2024 L4 values for scoring.
- **Practical input.** We replaced the parent mean with morning SMAP L3, including PGMN fills. Both runs used the same dates from June through September 2024. One infeasible L3 mean was excluded for all comparisons, leaving **1,097 parent-days and 17,552 child-days** in the principal test.
- **Ground check.** We evaluated the practical run against shallow ISMN observations aggregated by 9 km cell, with at least two sampled cells per parent-day. The 52 stations in 44 nominal 1 km pixels supplied **32 occupied 9 km cells and 3,777 cell-days**. Station data at held-out networks supplied no labels for their own predictions. Point measurements sample a small part of each cell.

All reported spatial RMSEs are in m³/m³. We remove the daily parent mean of the errors on the available cells and average MSE over days, then equally over parents. Positive skill denotes a reduction in MSE relative to assigning the parent value everywhere. The column for absolute RMSE retains the parent error. [Detailed methods and reproduction](METHODS.md)

| Method | L4 spatial RMSE | L4 skill | Practical input vs L4, absolute RMSE | ISMN spatial RMSE | ISMN skill |
|---|---:|---:|---:|---:|---:|
| Uniform allocation | 0.023852 | 0.00% | 0.043910 | 0.052791 | 0.00% |
| Original VI inversion | 0.047817 | −301.91% | 0.060236 | 0.060697 | −32.19% |
| Joint soil, terrain and VI correction | 0.026780 | −26.07% | 0.045567 | 0.053071 | −1.06% |
| **Scale separation** | **0.023473** | **+3.15%** | **0.043705** | **0.051635** | **+4.33%** |
| Separation at 18 km | 0.023609 | +2.03% | 0.043778 | 0.051894 | +3.37% |
| Common WBM | 0.021844 | +16.13% | 0.042852 | 0.052007 | +2.95% |

The common WBM applies one drying rate, a 9 km soil and elevation pattern and an antecedent rainfall term. The joint correction adds an ISMN-trained offset from three years of HLS NDVI, SoilGrids and terrain. The main scale-separated model adds a soil correction to the 9 km background. It allocates vegetation detail inside each 9 km cell while preserving its mean. Thus **its 9 km score tests the soil correction**. The 18 km variant explicitly lets vegetation distinguish 9 km cells. It increased MSE by 1.16% relative to the main separation. The earlier clipped 1 km implementation, aggregated unchanged, yielded +3.05% L4 skill.

## How stable is the comparison?

The entries below compare scale separation directly with each named model. Each interval uses 5,000 paired resamples of the nine parents. Parents within one network can share conditions, so these intervals are a sensitivity check. They do not establish performance in new regions.

| Comparator | L4 MSE reduction [95% interval] | Improved parents | ISMN MSE reduction [95% interval] | Improved parents |
|---|---:|---:|---:|---:|
| Original VI | +75.90% [71.41, 80.28] | 9/9 | +27.63% [13.96, 48.52] | 7/9 |
| Joint correction | +23.18% [−18.13, 54.48] | 7/9 | +5.34% [0.49, 10.53] | 7/9 |
| Common WBM | −15.47% [−31.69, −6.00] | 2/9 | +1.43% [−5.66, 4.77] | 5/9 |

- **Spatial sampling matters.** With equal network weights, ISMN skill was +0.87% for scale separation and +2.27% for common WBM. The scale-separated result was +6.19% at SNOTEL, −23.20% at SOILSCAPE and −2.93% at XMS-CAT. Requiring three observed cells gave +5.18%, but eliminated both SOILSCAPE parents. At the two repeat REMEDHUS parents L4 skill was +19.34% for separation and +17.50% for common WBM.
- **Changing the reference also matters.** On exactly the same 3,777 cell-days, scale separation scored −9.04% against L4 and +4.33% against ISMN. Common WBM scored +20.20% and +2.95%. The L4 product assimilates SMAP brightness temperatures and shares land parameters with the reference model. It measures recovery of a model analysis. The ISMN comparison provides a separate check with limited spatial support.
- **Input error dominates practical absolute error.** The parent RMSE against L4 was 0.036867, accounting for 71.16% of the scale-separated absolute MSE. With ISMN, scale separation reduced spatial error but its absolute RMSE was 0.085205, compared with 0.084888 for uniform allocation. The L4 spatial skill of separation remained small on native L3 days (+3.29%) and filled days (+3.05%).

## What explains the gains?

The June to September mean spatial pattern accounted for **82.42%** of L4 spatial variance. The original VI inversion produced contrasts 1.68 times as large as the L4 contrasts with weak negative alignment (−0.061). Common WBM had better alignment (0.598) but only 15.50% of the L4 amplitude. Adding the soil correction increased the amplitude to 26.47% and reduced alignment to 0.192. The additional offset placed water in the wrong cells often enough to increase error.

1. **Shared inputs.** The 9 km static pattern alone achieved +16.05% L4 skill. Adding rainfall reduced MSE by 0.095% relative to the static model. Removing the shared static pattern from scale separation yielded −14.63% skill. The common temporal trajectory cancels when the mean constraint is active and no bounds or residuals intervene.
2. **Fitting on other networks.** A secondary test regressed 2023 L4 spatial means on the same soil, terrain and vegetation features at other networks. The joint and 18 km split fits had −50.88% and −53.56% L4 skill. Flexible refitting did not solve the transfer problem.
3. **Amplitude diagnostic, added after the first comparison.** Fitting one multiplier for the common background to other networks' 2023 L4 raised L4 skill to +29.18%. ISMN skill was +7.36% with equal parent weights and −2.57% with equal network weights. Scaling the rain response as well gave +30.06% against L4, but daily-change MSE rose by 1.84% relative to uniform allocation. Both adjustments need new test regions.
4. **Known-location benchmark.** Copying the 2023 summer L4 contrast from the same parent onto each 2024 mean gave +78.11% L4 skill. Its spatial change skill was zero by construction. Adding the rain term gave +78.20%. For ISMN the historical pattern gave +9.19% with equal parent weights and −6.35% with equal network weights. These results describe the persistence of the L4 pattern and cannot establish transfer to ungauged locations.

**Next test.** Freeze the common background and compare it with the single rescaling coefficient on geographically separate blocks. Use dense, replicated ground data to test the vegetation detail below 9 km. Evaluate the change in spatial contrasts separately from their seasonal mean before introducing a local drying coefficient.

A cached repeat from HLS aggregation through MATLAB, all model branches, verification and plotting reproduced all 14 CSV files and the figure byte for byte.

[Scores](results/scores.csv) · [Paired intervals](results/comparisons.csv) · [Networks and parents](results/geography.csv) · [Data subsets](results/subsets.csv) · [Independent checks](results/checks.csv) · [Ground checks](results/ground_checks.csv)
