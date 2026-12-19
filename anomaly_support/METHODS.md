# Sample, estimands and reproduction

## Frozen reference sample

This experiment uses the [original ISMN split-location panel](../scale_support/METHODS.md) at [revision 3a4d53f](https://github.com/steelpl/sm-disaggregation-vi/tree/3a4d53fd98a4f2741d5f2c29ec3cfe0cee1df3ab/scale_support). See [Dorigo et al. (2021)](https://doi.org/10.5194/hess-25-5749-2021) for the network. The inventory covers morning soil moisture at nominal 5 cm depth, in m³/m³, with ISMN flag G and values in [0,1]. We averaged duplicate timestamps, sensors at a station, then stations at identical coordinates within a network. All eligible summers fall in June through September of 2015–2025. Times are the nearest UTC hour to 06:00 local mean solar time at the centre of each 36 km parent.

[panel.py](panel.py) retrieves the latest eligible two-summer window of every original pair of distinct nominal 1, 3 or 9 km cells inside a common 36 km EASE parent. Both cells must belong to the same network. Each location has at least 60 valid mornings per summer and 30 common month-days across both summers. Each cell has at least two locations. At least 30 month-days are common to every retained location in both summers. We verify the original membership, month-days, UTC times and raw summer means before scoring.

Each cell is divided into two groups A and B, with sizes differing by at most one. Membership stays fixed through time. We enumerate all balanced splits and both relative assignments across cells, dropping only the redundant simultaneous A/B swap. A group uses only its own locations to estimate values. All groups share the date masks. Meteorology and network errors can be shared even though monitoring locations are disjoint.

## Reference and daily scores

Write $X_{ig}(t)$ for the mean across locations in cell $i$ and group $g$ on morning $t$. For the later summer $Y$, use earlier summers $h<Y$ with at least 60 valid mornings per participating location and at least 30 mornings $T_h$ observed by all locations in both cells. The main sample requires $|H|\geq3$. The same cell may have different support in different pairs. Within a pair each group estimates one offset using equal weights across summers.

$$
\mu_{ig}=\frac{1}{|H|}\sum_{h\in H}\frac{1}{|T_h|}\sum_{t\in T_h} X_{ig}(t),
\qquad A_{ig}(t)=X_{ig}(t)-\mu_{ig}.
$$

The anomaly retains the seasonal cycle within summer. Subtracting the same regional offset from both cells would cancel in a spatial contrast. Centering by group and cell also removes persistent differences due to location and instrument sampling, along with any real time-invariant spatial gradient. For the separate two-summer comparison we recompute both anomalies using only $h<Y-1$ with at least three eligible summers, holding the offset fixed between $Y-1$ and $Y$.

For either series $Z=X$ or $Z=A$, define $D_g(t)=Z_{ig}(t)-Z_{jg}(t)$. The daily spatial score in [daily.py](daily.py) is

$$
C(t)=\frac{1+\operatorname{sign}(D_A(t))\operatorname{sign}(D_B(t))}{2}.
$$

A tie within $10^{-12}$ earns half credit. The within-cell anomaly score substitutes $A_{iA}$ and $A_{iB}$ for the two contrasts and averages both cells. In both cases average over test days, partitions and pairs in that order. One pair has one vote even if it contains many possible splits. Group disagreement is the square root of the average squared A–B difference using the same weights. The RMS contrast uses the mean of the two groups' squared contrasts. Temporal Pearson correlations use common dates within each split, then average valid correlations within pairs and across pairs. A range at most $10^{-12}$ is treated as constant for correlation. Valid fractions are reported. All spatial contrast correlations were defined.

The independent-day reference pairs each A day with every B day within that partition, including the diagonal. Its expectation is $(1+\bar s_A\bar s_B)/2$, where $s_g$ is the sign of $D_g$. This preserves a tendency to rank one cell higher even when dates are unrelated. The difference from actual agreement is descriptive. No temporal independence test is assumed.

## Comparisons and uncertainty

- [Daily results](results/daily.csv) report fractions with changes computed before rounding. The `all` sample includes pairs with only one or two prior summers. `previous_only` uses the preceding summer on the primary pairs. `five_plus` requires five historical summers. `same_tile9` requires both cells inside a single 9 km tile. `no_txson` omits TxSON. The `available_prior` columns count summers eligible before the later test, regardless of how many were used for a particular sensitivity.
- [Seasonal results](results/seasonal.csv) use the sign after averaging over dates. `later_summer` uses $Y$ only. `within_year` averages A versus B agreement within the two summers. `repeat` compares each group with itself across summers and `replace` compares opposite groups across summers, averaging both directions. `original` reproduces the published raw estimates. `before_both` compares raw and centered orders with the earlier cutoff described above.
- [Nested comparisons](nested.py) follow the original seven 1 km anchors whose endpoints remain distinct at 9 km. Both historical and test dates use the full set of eligible 9 km locations for each anchor. The test dates coincide with the original 487 anchor-days. Each anchor retains equal weight. Some share coarser cells, so the table also reports distinct cell-pair and year combinations. The number and placement of locations may change with scale.
- [tables.py](tables.py) resamples whole 36 km parents with replacement in 20,000 paired draws (seed 361309). It retains all pairs of each drawn parent and recalculates each mean and their paired difference. The 2.5th and 97.5th percentiles are omitted with one parent or an invariant statistic. For just two regions the resampling distribution has at most three distinct values. These intervals describe sensitivity to the observed parents and offer little basis for population inference. The `parent_` columns give each region equal weight.

## Additional checks after examining the main scores

Several nominally good records stayed constant over the test dates. The `no_flat` comparison omits the entire affected pair, preserving membership elsewhere. `aligned` restricts each historical summer to the test month-days and requires at least 30 overlapping days per summer for at least three years. `aligned_subset` uses the unrestricted reference on those same pairs.

[climatology.py](climatology.py) tests removal of a varying seasonal cycle following the general guidance of [Gruber et al. (2020)](https://doi.org/10.1016/j.rse.2020.111806). For each target month-day use a 43-day window centred on it, restricted to June–September. Each contributing prior summer must supply at least 22 common mornings in the window. Average the seasonal window means of at least five earlier summers and keep pairs with at least 30 test days. Compare raw, fixed summer offsets and the moving reference on exactly these dates. These coverage choices are specific to this experiment.

[audit.py](audit.py) rereads the 223 contributing original files, independently rebuilds the point series and checks every reference year, fixed example and constant-record flag. It verifies daily and summer sign scores, within-cell sign scores and spatial mean square errors for raw, fixed and previous-summer estimates across 611,660 partitions. The alternate enumeration places the smaller half first for odd group sizes and explicitly reverses the right-hand assignments. [Audit totals](results/audit.csv) refer to the 104 main pairs. The matched panel is a separate calculation.

## Reproduce on the research computer

First prepare the [earlier private archive](../scale_support/METHODS.md) as a sibling of the output directory. Use the project Python 3.12 environment and set `ISMN_ROOT` to the unpacked original archive. Run from the repository root.

```powershell
$base = 'Z:\Data_mat\SM_Disaggregation_VI\anomaly_support'
$work = 'C:\Users\WBD1\Documents\WD\sm-disaggregation-vi'
$env:OPENBLAS_NUM_THREADS = '1'
if (-not $env:ISMN_ROOT) { throw 'Set ISMN_ROOT to the unpacked ISMN archive' }
foreach ($stage in 'daily','nested','tables','climatology','audit','plot') {
    & "$work\.venv\Scripts\python.exe" -B "anomaly_support\$stage.py" $base
    if ($LASTEXITCODE -ne 0) { throw $stage }
}
```

The private directory holds all pair-level scores, membership, dates, reference masks, point baselines and daily estimates for the original fixed example split. Only aggregate statistics, the plot, source code and documentation are distributed.
