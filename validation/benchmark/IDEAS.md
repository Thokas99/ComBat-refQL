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

Decision by the maintainer after idea 2: the method returns counts only.

## 3. Idea 2 as counts, estimated on the log scale (6 to 12 draws)

Each count outside the reference is multiplied by the shrunken batch effect. The
extra spread is added within each batch and group, so group means stay put.

False discoveries reached 0.11 to 0.12 when nearly tangled. Almost all the excess
came from genes averaging under 3 counts in some batch, where log values distort
the batch effect. Aiming at the average of the batches instead of the reference,
or choosing another reference, did not help.

It also explained the accuracy loss of idea 1: a gene that is nearly silent in
the reference loses its counts, and its signal, in all other batches.

## 4. Idea 2 as counts, estimated with the count model (30 draws)

`prototypes/count-model.R`. Same as idea 3, but batch effects, their uncertainty
and the spread come from the negative-binomial fit. Reference counts do not
change. Tested with edgeR quasi-likelihood:

| | Balanced | Lopsided | Nearly tangled |
|:--|--:|--:|--:|
| False discovery rate: new | 0.031 | 0.031 | 0.075 |
| ComBat-refQL 0.7.0 | 0.183 | 0.236 | 0.683 |
| ComBat-seq | 0.042 | 0.073 | 0.551 |
| ComBat-ref | 0.193 | 0.235 | 0.684 |
| DESeq2-MultiBatch | 0.043 | 0.081 | 0.515 |
| Power: new | 0.976 | 0.975 | 0.925 |
| ComBat-refQL 0.7.0 | 0.945 | 0.939 | 0.851 |
| ComBat-seq | 0.977 | 0.972 | 0.822 |
| ComBat-ref | 0.945 | 0.936 | 0.702 |
| DESeq2-MultiBatch | 0.975 | 0.971 | 0.897 |
| Mixture error: new | 0.108 | 0.115 | 0.157 |
| Best other count method | 0.107 | 0.114 | 0.172 |

Where it loses:

- With limma-trend, which is the main analysis of the design, its planted error
  (0.20 to 0.25) is worse than limma (0.12 to 0.19) and its power is lower by
  0.012 to 0.020. The cause is genes that are nearly silent in the reference.
- ComBat-seq has lower planted error in balanced and lopsided designs.
- So the "best" rule in DESIGN.md is not met.

Limits as for idea 2, except that the output is now counts.

## 5. Averaging over the width of the prior (5 draws)

Moving idea 4 into the package showed two faults of the prototype:

- When a batch hardly differs, one gene with a large batch effect was pulled back
  to no effect. The width of the prior was set in a single step from its narrow
  starting value. It is now averaged over all widths (`tail_scale()`).
- A gene without counts in one group got half its batch effect, because the empty
  group counted in full. The estimate is now weighted.

| | Balanced | Lopsided | Nearly tangled |
|:--|--:|--:|--:|
| Planted error: idea 4 | 0.111 | 0.121 | 0.216 |
| Now | 0.137 | 0.142 | 0.213 |
| False discovery rate: idea 4 | 0.076 | 0.039 | 0.052 |
| Now | 0.076 | 0.039 | 0.038 |
| Mixture error: idea 4 | 0.109 | 0.117 | 0.141 |
| Now | 0.109 | 0.115 | 0.139 |

The higher planted error comes from genes averaging under half a count in the
reference (229 genes in the draw examined). They are now corrected in full, which
leaves almost no counts. Kept anyway: leaving a known batch effect in the counts
is the worse mistake.

Two other rules were tried and dropped: keeping every gene that stands out by a
false discovery rate, alone or together with idea 4. Both had higher planted error
in balanced designs (about 0.165). They were measured before the weighting was
fixed, and not again.

Alignment in the GFRN data is worse than with version 0.7.0:

| | Raw | 0.7.0 | New | New, without extra spread |
|:--|--:|--:|--:|--:|
| Batch R² | 0.549 | 0.031 | 0.085 | 0.122 |
| Mean difference | 1.191 | 0.081 | 0.232 | 0.179 |
| Variance difference | 0.270 | 0.178 | 1.064 | 0.572 |

Version 0.7.0 gave all batches the same variation, which these measures reward
and which causes its false discoveries.

## 6. Spreading that keeps counts positive (5 draws)

An independent review found that the added spread pushed 2 to 14% of ordinary
counts below zero in lopsided simulations with high dispersion. They were cut to
0, which also shifted group averages by up to 4%. Now moves down are ratios, each
batch is rescaled to its group averages, and the factor is raised to make up for
the spread this costs. In the same kind of simulations at most 0.2% of counts
above 20 become 0 and group averages are unchanged.

The benchmark measures did not change, except fewer noise calls when nearly tangled
(2.6, was 3.0). False positive rate at 0.05 in simulations without group
differences:

| Design | New counts | Without the spread | Batch in the model |
|:--|--:|--:|--:|
| Three batches of 6, lopsided | 0.04 to 0.05 | 0.10 to 0.11 | 0.04 to 0.06 |
| Two batches of 8, groups 1:7 and 7:1 | 0.05 to 0.08 | 0.19 to 0.21 | 0.05 |
| Batches of 8 and 3, one group missing in the first | 0.13 | 0.21 | 0.05 |

In the last design the small batch cannot carry the spread. The package now warns
about it.

Full development run of this version, now in the package (30 draws, edgeR
quasi-likelihood, all methods in `results-development.tsv`):

| | Balanced | Lopsided | Nearly tangled |
|:--|--:|--:|--:|
| False discovery rate | 0.032 | 0.031 | 0.066 |
| Best other count method | 0.042 | 0.073 | 0.515 |
| Power | 0.977 | 0.976 | 0.929 |
| Best other count method | 0.977 | 0.972 | 0.897 |
| Mixture error | 0.109 | 0.113 | 0.155 |
| Best other count method | 0.107 | 0.116 | 0.205 |
| Planted error | 0.144 | 0.139 | 0.204 |
| Best other count method | 0.090 | 0.103 | 0.211 |

Planted error in balanced and lopsided designs remains the weak point, so the
"best" rule in DESIGN.md is still not met.

## 7. Rounding that keeps group totals (30 draws)

The planted error came mostly from genes nearly silent in the reference: their
adjusted counts are below one half, and rounding each one erased or exaggerated
them. Rounding now keeps the total of each group within a batch. Tested with edgeR
quasi-likelihood:

| | Balanced | Lopsided | Nearly tangled |
|:--|--:|--:|--:|
| Planted error: idea 6 | 0.144 | 0.139 | 0.204 |
| Now | 0.112 | 0.114 | 0.200 |
| Power: idea 6 | 0.977 | 0.976 | 0.929 |
| Now | 0.970 | 0.969 | 0.928 |
| False discovery rate: idea 6 | 0.032 | 0.031 | 0.066 |
| Now | 0.031 | 0.029 | 0.063 |

The loss of power is about 10 genes per draw, nearly all averaging under half a
count in the reference. Plain rounding had turned 0.6 into 1 and 0.4 into 0, which
exaggerated their differences. With limma-trend the planted error is slightly
higher than before (0.214, was 0.207, when balanced).

Against other count methods, ComBat-seq still has the lowest planted error when
balanced or lopsided (0.090 and 0.103) and now slightly more power (0.977 and
0.972). Adjusted counts below one cannot carry more signal without changing the
reference.

## Frozen

The method is frozen in the commit that adds this section, before the final data
is opened. Besides the rule for "best" in `DESIGN.md`, we ask one question, fixed
here in advance: **is ComBat-refQL better than ComBat-ref?**

- Tested with edgeR quasi-likelihood, at each of the first three levels of
  overlap separately, on paired draws.
- Measures: fold-change error on SEQC, and on NASA the fold-change error, real
  false discovery rate, power and false alarms.
- A measure is won or lost when the 95% interval of the paired difference
  excludes zero. Every one is published.
- On the development data ComBat-refQL won 14 of these 15 and lost one: the SEQC
  fold-change error of balanced batches, 0.109 against 0.108.

### Change to the runner during the final run

The first start of the final run stopped making progress after 38 draws. ComBat-seq
did not return on some splits of the NASA controls: a fitted mean near 10^37 sent
R's negative binomial quantile into an endless search. The runner now gives every
method, including ours, 180 seconds per draw. A method that needs longer is
recorded as refused for that draw. This was decided before any final score was
looked at. No method changed, and the new runner gives the same scores on two
draws that had already finished, so those 38 draws were kept.

## 8. One dispersion per batch (30 draws)

Each batch now has one negative-binomial dispersion for all genes, and gene
differences are left to the quasi-likelihood dispersion. ComBat-ref also uses one
dispersion per batch. This takes most of the work out of the method. Tested with
edgeR quasi-likelihood against version 0.8:

| | Balanced | Lopsided | Nearly tangled |
|:--|--:|--:|--:|
| Mixture error: 0.8 | 0.109 | 0.113 | 0.155 |
| Now | 0.109 | 0.114 | 0.155 |
| Planted error: 0.8 | 0.112 | 0.114 | 0.200 |
| Now | 0.111 | 0.114 | 0.204 |
| False discovery rate: 0.8 | 0.031 | 0.029 | 0.063 |
| Now | 0.030 | 0.028 | 0.068 |
| Power: 0.8 | 0.970 | 0.969 | 0.928 |
| Now | 0.971 | 0.971 | 0.925 |
| False alarms, genes: 0.8 | 0.0 | 0.0 | 6.9 |
| Now | 0.0 | 0.0 | 8.4 |

None of the averages over the three levels differs by more than two standard
errors, except the slopes, by less than 0.001, and the batch left, 0.923 against
0.915 (1 is best).

On the whole GFRN and NASA data, one core, median of seven runs in turns: 2.06 and
1.94 seconds, ComBat-ref 2.33 and 2.39.

Limit: in simulations with extreme noise (dispersion 2) the false discovery rate
was 0.17, with 0.8.1 0.11. Both find almost nothing there (power 0.002 and 0.003).

## Second freeze

The method is frozen in the commit that adds this section. Its final test uses data
that no version has been scored on. `DESIGN.md` describes the test under "Second
final test".

## 9. The result of the full model, in the counts

Version 0.8.1 is the base again. A full model with batch, fitted to the raw counts,
showed what was lost:

- **Error bars.** One dispersion per gene was estimated and then taken as known, so
  the quasi-likelihood step saw almost no variation left between genes and trusted
  every estimate too much. Now each batch has one dispersion, the one that already
  scores it as a reference.
- **Estimates.** The joint model had a planted error of 0.080 where the adjusted
  counts had 0.112 (balanced, development data). The mapping now shifts the group means
  of the source batches so that an analysis without batch finds the estimates of the
  joint model, and widens what is left within each batch to match its standard errors.

Twelve draws per level on the data of the earlier tests, edgeR quasi-likelihood, the
frozen code against 0.8.1:

| | Balanced | Lopsided | Nearly tangled |
|:--|--:|--:|--:|
| Planted error, GFRN | 0.090 / 0.112 | 0.099 / 0.118 | 0.201 / 0.206 |
| Planted error, NASA | 0.276 / 0.309 | 0.287 / 0.328 | 0.524 / 0.526 |
| Planted error, blood | 0.171 / 0.176 | 0.182 / 0.187 | 0.294 / 0.294 |
| False discovery rate, GFRN | 0.037 / 0.051 | 0.044 / 0.042 | 0.076 / 0.049 |
| False discovery rate, NASA | 0.050 / 0.043 | 0.038 / 0.031 | 0.178 / 0.187 |
| False discovery rate, blood | 0.044 / 0.048 | 0.044 / 0.046 | 0.062 / 0.117 |

What failed: one dispersion for all batches (false discovery rate of NASA up to 0.27),
matching deviances instead of Pearson residuals, and keeping widened counts above
zero, which makes the noise lopsided (blood, nearly tangled: 0.16 instead of 0.07).

Averaging over the scale of the prior instead of taking one value lowers the nearly
tangled false discovery rate by about 0.01, but adds about two seconds and costs
a little power in balanced designs. It is left out.

Known limits: in simulations, designs that are almost confounded lose power against
0.8.1 (0.48 against 0.67), and the dispersion of very small batches is rough.

## Third freeze

The method is frozen in the commit that adds this section. `DESIGN.md` describes its
test under "Third final test".

## 10. Nearly tangled designs

Where the false discoveries come from, in nearly tangled draws of all earlier data (GFRN,
NASA, blood, muscle; 8 draws each, edgeR quasi-likelihood):

| | False discovery rate |
|:--|--:|
| Version 0.9.1 | 9.8% |
| Full model, before mapping | 10.7% |
| Original counts with batch in the model | 10.7% |
| Only the batch that contains both groups | 5.3% |

The mapping loses nothing. About half of the excess comes from errors in the batch
effects that the model does not know about. The rest is in the data: with so few samples
that separate group and batch, hidden differences between samples sometimes follow the
groups. So about 5% is the floor here, not zero.

Two changes to the uncertainty of the batch effects:

- The result is averaged over the width of the prior, a Student t with one degree of
  freedom, instead of using one width per gene.
- The variance behind the noise factor is multiplied by df / (df - 2), because the gene
  variances are estimates.

Twelve draws per dataset were used to choose, and twelve others, opened once, to check:

| Nearly tangled, 0.9.1 / new | Draws used to choose | Draws used to check |
|:--|--:|--:|
| False discovery rate | 10.0% / 7.6% | 10.7% / 8.7% |
| Power | 72.1% / 71.3% | 69.6% / 68.8% |
| Fold-change error | 0.325 / 0.323 | 0.322 / 0.321 |

In balanced and lopsided designs the false discovery rate falls by 0.5 and 0.9 points and
power by 0.1.

What did not help: a prior that depends on expression, a mixture of normal priors fitted
by EM, a variance per gene and batch (it helped one dataset and hurt another), and tests
taken directly from the full model.

## Fourth freeze

The method is frozen in the commit that adds this section. `DESIGN.md` describes its
test under "Fourth final test".
