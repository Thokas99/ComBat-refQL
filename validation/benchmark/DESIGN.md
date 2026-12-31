# Benchmark design

Written before any correction method was scored. Changes after the first scored
run go in the log at the end, with the reason.

## Why

The goal is the best batch correction for bulk RNA-seq, including a new method
if that is what it takes. Today's validation tests only ComBat-refQL, on data
without a known answer, so it cannot show which method is best or whether a new
idea helps.

Two stages, in this order:

1. **The benchmark** (this document).
2. **The new method.** It gets its own design once stage 1 shows where every
   method, including ours, fails. The rules it must follow are fixed here.

## Goals

- Compare ComBat-refQL with ComBat-seq, ComBat-ref, limma and RUV-III on real
  data where the right answer is known.
- Show where each method breaks as batch and biology become harder to separate.
- Publish every result, including those we lose.

Not goals: single-cell data, unknown batches, a tool for users' own data, a
single overall score.

It has failed if the scoring is changed to suit a result, if a method that
erases biology can score well, or if we call it independent: we are judging our
own method and must say so.

## Approaches considered

1. **Known truth on real data. Chosen by the maintainer.** Real batch effects
   and checkable answers; the most work.
2. **Simulation only.** Fast and exact, but favours methods that share the
   simulator's assumptions, ours included.
3. **Plug into SelectBCM.** Least work, but no known answer.

## Data

| Dataset | Batches | Used for | Role |
|:--|:--|:--|:--|
| SEQC, sites AGR, CNL, MAY | site | fold changes | development |
| GFRN, `gfp` controls: 12, 6, 9 | batch | planted and null | development |
| SEQC, sites BGI, COH, NVS | site | fold changes | final |
| NASA GeneLab, `GC` controls: 7, 6, 4 | mission | planted and null | final |

- **SEQC** is `ILM_refseq_gene_*` from the Bioconductor package `seqc` 1.48.0,
  read from the downloaded source archive (188 MB). Sum lanes and flow cells
  into one column per library. Use library replicates 1 to 4; replicate 5 was
  prepared by the vendor, not the site. Drop ERCC rows. Thin every library to 20
  million counts, because the original depth hides noise that normal studies have.
- **GFRN and NASA** reuse `load_gfrn()` and `load_nasa()`.
- Keep genes with `edgeR::filterByExpr` (grouped by batch) and at least one count
  in every batch. All methods get the same genes.

**Final data is run once, at the end of stage 2.** Until then the runner refuses
it without an explicit flag. Two limits to state in the results: ComBat-refQL
was already checked on GFRN and NASA during earlier development, and SEQC
libraries are technical replicates, so they contain no person-to-person
variation. GFRN and NASA supply that.

## Tests

**1. Fold changes (SEQC).** Groups are samples C and D, which are 3:1 and 1:3
mixtures of A and B, so most differences are below 4-fold. Truth for a gene is
its within-site log2 fold change, averaged over the three sites *not* being
corrected. Within a site there is no batch effect to remove. First check this
truth two ways: against the mixing proportions applied to A and B, and against
the TaqMan measurements in `seqc`. If either correlation is below 0.9, stop and
revise the test.

**2. Planted signals (GFRN, NASA).** Split the controls at random into two fake
groups. For 10% of genes, lower the counts of one group by binomial thinning, to
give log2 differences of 0.5 to 2 in size, half in each direction. Batch effects
and biological variation stay real; the answer is exact.

**3. Pure noise (GFRN, NASA).** The same split with nothing planted. Every
discovery is false.

Each test runs at four levels of overlap. The share of group 1 in the three
batches is:

| Level | Shares |
|:--|:--|
| Balanced | 1/2, 1/2, 1/2 |
| Lopsided | 3/4, 1/4, 1/2 |
| Nearly tangled | all, none, 1/2 |
| Fully tangled | all, none, all |

SEQC uses four libraries per site. GFRN and NASA use all controls, rounded, with
at least one sample of each group in a batch unless the share is all or none.
Rotate which batch takes which share. Use 30 random draws per level, the same
draws for every method.

When fully tangled, no method can know the answer. Refusing is the right result
and is reported as "refused"; methods that return numbers are scored.

## Methods

| Method | Version | Settings |
|:--|:--|:--|
| ComBat-refQL | this commit | defaults, group given |
| ComBat-seq | `sva` | defaults, group given |
| ComBat-ref | authors' repository, commit `f0c6d3f` | defaults, group given |
| limma | `removeBatchEffect` | logCPM, group in the design |
| RUV-III | `ruv` 0.9.7.2 | see below |
| No correction | | baseline |
| Batch in the model | `limma` | baseline: `~ batch + group`, raw counts |

RUV-III needs samples repeated in every batch and stable genes. It gets two
libraries each of samples A and B per site as its replicates, the housekeeping
genes of Eisenberg and Levanon (2013), and `k = 2` (batches minus one). It runs
on SEQC only and is reported apart, because the others do not get this help.

Up to three newer methods may be added, but only before the first scored run.
Third-party code is downloaded at a pinned version, never copied into this
repository. No method is tuned; if one errors, record it and carry on.

## Scoring

All methods are judged by the same analysis: logCPM with TMMwsp factors, then
limma-trend with `~ group`. Log-scale outputs enter directly. As a second view,
methods that return counts are also tested with edgeR quasi-likelihood.

| Measure | Test | Best |
|:--|:--|:--|
| **Fold-change error:** RMSE against the truth | 1, 2 | 0 |
| **Signal kept:** slope of estimated on true fold change | 1, 2 | 1 |
| **Real false discovery rate** at a claimed 5% | 2 | 5% or less |
| **Power:** true signals found when the real rate is 5% | 2 | 100% |
| **False alarms:** genes called at a claimed 5% | 3 | 0 |
| **Batch left:** distance between the same sample at two sites, divided by the distance between replicates at one site | 1 | 1 |
| Seconds per run | all | |

The first, third and fourth are the headline measures. Signal kept is what stops
a method from winning by erasing biology.

**A method is best only if**, at each of the first three levels, it has lower
fold-change error and higher power than every other correction method, with a 95%
interval for the paired difference across draws that excludes zero, and its real
false discovery rate stays at or below 10%. Otherwise we report who wins where.
Batch in the model is not a correction method, but we always show it: if it wins,
readers doing only differential expression should use it instead.

The draws reuse the same samples, so intervals describe these datasets, not all
future ones.

## Rules for the new method

- Ideas are tried on development data only. Every idea tried is listed, with its
  result, including the failures.
- The method is frozen in a commit before the final data is opened.
- If it does not win on the final data, we publish that. Trying again needs new
  final data; the Quartet reference samples are the first choice.

## Output

- `validation/benchmark/run.R`: one command; splits work over cores; caches
  downloads in `validation/.cache/`.
- `validation/benchmark/results.tsv`: one row per dataset, test, level, draw,
  method and measure. Versions go in a session file beside it.
- One figure and one table on the website's validation page, in the style of the
  package's plots.
- A self-check on a small made-up dataset with a perfect method, which must get
  perfect scores, and a method that erases all differences, which must fail.

Nothing is added to the package or its dependencies.

## Left to the builder

File layout inside `validation/benchmark/`, helper functions, the figure's form,
seeds (recorded) and how work is split. The development run should take minutes,
not hours, on four cores.

## Change log

None yet.
