# Ideas tried for the new method

Development data only. Every idea is listed, including failures. Numbers are
means; methods are tested with limma-trend and `~ group`.

## 1. Keep each batch's own variation (6 draws per level)

ComBat-refQL and ComBat-ref give every batch the variation of the calmest one.
ComBat-refQL was run with that step removed.

| Level | False discovery rate, now | Variation kept |
|:--|--:|--:|
| Balanced | 0.209 | 0.123 |
| Lopsided | 0.307 | 0.133 |
| Nearly tangled | 0.630 | 0.481 |

It helps but is not enough. Planted fold-change error did not improve (0.21 to
0.25, against 0.12 to 0.19 for limma), so something else in the count mapping
also costs accuracy. Not yet explained.

## 2. Mixed model with the uncertainty carried in the matrix (30 draws)

`prototypes/mixed-model.R`, on the log scale:

1. Estimate all batch effects of a gene together and shrink them toward the
   average batch effect, less so for genes that clearly differ.
2. Subtract them. A plain `~ group` fit then gives close to the mixed-model
   estimate.
3. Rescale each gene's residuals so that the same plain fit also gives close to
   the mixed-model standard error.

| | Balanced | Lopsided | Nearly tangled |
|:--|--:|--:|--:|
| Mixture error: prototype | 0.108 | 0.113 | 0.149 |
| limma | 0.108 | 0.116 | 0.192 |
| Batch in the model | 0.108 | 0.116 | 0.192 |
| Planted error: prototype | 0.119 | 0.124 | 0.181 |
| limma | 0.119 | 0.124 | 0.188 |
| False discovery rate: prototype | 0.034 | 0.040 | 0.084 |
| limma | 0.044 | 0.090 | 0.515 |
| Batch in the model | 0.031 | 0.038 | 0.080 |
| Power: prototype | 0.987 | 0.983 | 0.930 |
| limma | 0.987 | 0.983 | 0.924 |
| Noise calls: prototype | 0 | 0.03 | 52 |
| Batch in the model | 0 | 0 | 48 |

With step 2 but not step 3 (8 draws), the false discovery rate when nearly
tangled stays at 0.463, so step 3 does that work.

Limits:

- The output is on the log scale, not counts.
- The residuals are scaled for the group given to the method. Other comparisons
  are not covered, and the spread in the matrix is no longer the raw spread.
- In balanced designs it only ties with limma, so the "best" rule in DESIGN.md is
  not met there.
- It has been seen on development data only, and its constants were not tuned.

Related work to compare with and cite: Nygaard and others (2016) described the
problem; ComBat+Cor (Li and others, Biostatistics 2023) fixes it by passing the
sample correlations to the later test. Carrying it inside the matrix looks
different, but novelty has not been established.
