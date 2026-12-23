# At what scale does M1 carry observed spatial information?

This plan follows a geometry-only count and precedes the new multiscale comparisons. These locations have been used in [previous work](../common_alpha/README.md). Only archived M1 daily moisture maps driven by 1 km MRMS enter the analysis. Average all equal-area pixels in aligned 3, 9 and 36 km blocks. Do not use M1 reruns with coarser rainfall, M2, or any fitted rescaling.

## Primary sample

Use the 23 non-Texas 36 km cells of the [transfer archive](../m2_transfer/METHODS.md), summers (June to September) 2023 and 2024, valid morning matches at nominal 5 cm and the existing exclusion calendar. Average stations in each 1 km pixel before averaging reporting pixels within each coarser child. Form three tests of additional spatial information on daily levels.

| Parent block | Child cell | Question |
|---:|---:|---|
| 36 km | 9 km | Does the 9 km map distinguish different parts of the parent? |
| 9 km | 3 km | Does 3 km add information inside a 9 km block? |
| 3 km | 1 km | Does 1 km add information inside a 3 km block? |

Require two or more distinct reporting children in a block on the same day and at least 60 qualifying days per block-summer. Centre observed and predicted values separately across these children. Give equal weight to children within each block-day, days within each block-summer, blocks within each parent-summer, summers within each parent and 36 km parents. The coarser map has zero contrast inside the block. A station mean is a proxy for a child mean.

## Decision rule

1. Test for a positive spatial association via the weighted mean product of centred model and observation contrasts. Report the corresponding correlation. A finer map can identify the pattern even if its amplitude is incorrect.
2. Test whether the finer map lowers spatial MSE against its coarser reference on the same children. Report the fractional reduction. This is a distinct operational question.
3. For each question use one-sided sign flips of the full 36 km parent contributions under a symmetric zero-effect null. Enumerate all assignments for the three planned steps. Adjust the three p-values within each question by Holm at 0.05. Call a scale informative only on the first test, and recommend direct use only if both pass. No inference below six 36 km parents. Report gaps in the chain and limited support explicitly.
4. Report 95% paired bootstrap intervals over whole parents and a separate sensitivity also resampling synchronous 30-day blocks in each summer. Use 5,000 replicates. Show individual years, networks, parent omissions and the effects of requiring three reporting children. Other analyses are descriptive.

## Checks

Compare all maps at identical 1 km reporting pixels and dates, centred across the 36 km parent. Include a strict common sample requiring at least two 9 km blocks, and a broader sample with at least two 1 km pixels. Compare only matched errors. Also check the previous within-9 km 1 km score, previous-summer anomalies, consecutive-day changes and Texas TxSON in summer 2022 separately. These checks do not replace the nested level tests. Save only aggregate data to Git.
