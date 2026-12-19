# How well do ISMN locations reproduce spatial soil moisture anomalies?

Removing each group's historical summer mean reduced disagreement in soil moisture magnitude at all three scales. The evidence for better spatial ordering was mixed. At 1 km the apparent gain fell from **8.2 to 0.5 percentage points** after excluding three pairs that shared one location with a constant test series.

![Agreement on daily anomalies and sensitivity to constant records](results/comparison.png)

## Daily agreement across disjoint groups

We replayed the [earlier experiment](../scale_support/README.md) with the same cells, locations, dates and balanced partitions. Each group estimated its own historical mean from earlier summers. For each day, we asked whether both groups placed the same cell higher. For anomalies this means a larger departure above that cell's historical mean, or a smaller departure below it. The final column asks whether two groups in the same cell agreed that the day was wetter or drier than usual.

| Cell size | Pairs / 36 km regions | Raw spatial order | Anomaly order | Change, pp | Within-cell anomaly sign |
|---|---:|---:|---:|---:|---:|
| 1 km | 9 / 2 | 50.0% | 58.2% | +8.2 | 69.3% |
| 3 km | 29 / 2 | 63.2% | 60.0% | −3.2 | 74.1% |
| 9 km | 22 / 8 | 44.3% | 55.0% | +10.7 | 83.6% |

The main analysis required three or more earlier summers, leaving 60 of the 104 original pairs. All methods used the same dates and splits within each comparison. Six of the original 15 pairs at 1 km had only one preceding summer. Including short histories for coverage gave raw and centered agreement of 48.7% and 58.7% at 1 km, 62.3% and 60.3% at 3 km, and 47.1% and 54.8% at 9 km. Differences use unrounded scores.

## What changed after centering?

- **Magnitude.** At 1 km the root mean square difference between groups within a cell fell from 0.0890 to 0.0470 m³/m³. For spatial contrasts it fell from 0.1259 to 0.0665 m³/m³. The latter still exceeded the RMS size of the observed anomaly contrast itself (0.0520 m³/m³). The same relationship held at 3 and 9 km.
- **Timing.** The mean temporal correlation between the two groups' spatial contrasts was 0.22, 0.29 and 0.25 at 1, 3 and 9 km. Subtracting a constant leaves correlation unchanged. At 1 km, comparing independently paired dates while preserving the frequency of each group's signs gave 55.5% expected agreement. Aligning dates raised this by 2.7 points.
- **Geography.** At 1 km, TxSON rose from 31.7% to 57.9% while FMI fell from 86.5% to 58.8%. Equal weighting of the two regions gave 59.1% to 58.3%. At 3 km, 28 of 29 pairs came from one TxSON region. At 9 km, equal regional weighting also reversed the gain (58.3% to 54.3%). The regional replication is too limited for a general claim about improvement.
- **Constant records.** Removing whole pairs containing any constant location in the test period left 6, 15 and 21 pairs. Raw and anomaly agreement were 56.5% and 57.0%, 64.8% and 53.4%, and 43.8% and 53.7%. This sensitivity cannot distinguish sensor behaviour from site selection.
- **Reference period.** Using only the previous summer on the main pairs gave 61.8%, 64.9% and 58.9%. With at least five prior summers and a moving calendar window, agreement was 57.0%, 57.3% and 55.6%. Fixed means on those exact dates gave 58.4%, 54.8% and 54.0%. A longer reference alone did not consistently improve spatial agreement.

## Direct comparison with the seasonal study

The earlier result ranked **summer means**. The table below repeats the comparison of different groups in the same summer, averaged over two summers. Its last two columns share a single baseline period ending before both evaluation summers. This prevents artificial reversals that could arise from subtracting the average of the two test summers themselves.

| Cell size | Original raw, all pairs | Pairs with 3+ summers before both tests | Raw on that subset | Anomaly on that subset |
|---|---:|---:|---:|---:|
| 1 km | 40.5% | 5 | 43.3% | 52.3% |
| 3 km | 66.0% | 22 | 66.8% | 59.6% |
| 9 km | 48.8% | 21 | 54.1% | 52.5% |

At 1 km, keeping the same groups across summers yielded 80.0% persistence before centering and 40.7% afterwards on those five pairs. Changing both group and summer gave 33.3% and 35.7%. These comparisons are consistent with persistent differences between locations contributing to raw wetness ranks. The available observations cannot separate real soil or landscape differences from sampling and instrument effects.

## Can these data select a grid size?

Only three of the seven original cross-scale anchors had at least three earlier summers on the common reference calendar. All three belonged to one TxSON region. Their daily anomaly agreement was 52.4%, 48.5% and 54.2% at 1, 3 and 9 km. Including the four anchors with one earlier summer gave 57.0%, 55.2% and 56.8%. These samples offer little evidence for a preferred resolution.

Use within-cell anomaly agreement to describe temporal tracking. Evaluate local spatial information separately with simultaneous between-cell contrasts and disjoint groups. Agreement is a property of this ground reference. The experiment estimates neither absolute accuracy against areal truth nor the performance of a downscaling model.

[Plan](PROTOCOL.md) · [Methods and reproduction](METHODS.md) · [Support](results/support.csv) · [Daily comparisons](results/daily.csv) · [Diagnostics](results/diagnostics.csv) · [Seasonal comparisons](results/seasonal.csv) · [Networks](results/networks.csv) · [Matched scales](results/matched.csv) · [Seasonal cycle](results/climatology.csv) · [Independent audit](results/audit.csv)
