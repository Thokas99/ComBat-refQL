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
mixtures of A and B, so all true differences are below about 4-fold. Truth comes
from A and B, which no scored analysis contains: within each site, apply the
mixing proportions to the mean of A and B (library replicates 1 and 2, full
depth), allowing for their different mRNA content, take the log2 ratio, and
average over the same three sites. Within a site there is no batch effect to
remove. No data crosses from the final sites into development.

First check this truth against the C and D fold changes seen within each site,
and the A and B values against the TaqMan measurements in `seqc`. If either
correlation is below 0.9, stop and revise the test.

**2. Planted signals (GFRN, NASA).** Split the controls at random into two fake
groups. For 10% of genes, lower the counts of one group by binomial thinning, to
give log2 differences of 0.5 to 2 in size, half in each direction. Batch effects
and biological variation stay real, and the truth is the planted ratio.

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

SEQC uses four libraries per site in total, drawn from its four C and four D
libraries. GFRN and NASA use all controls, rounded, with at least one sample of
each group in a batch unless the share is all or none. Rotate which batch takes
which share. Use 30 random draws per level, the same draws for every method, and
thin again in every draw. The fully tangled SEQC level always uses the same
libraries, so it gets three draws, one per rotation, and no interval.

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
| DESeq2-MultiBatch | authors' repository, pinned commit | reference mode |
| No correction | | baseline |
| Batch in the model | `limma` | baseline: `~ batch + group`, raw counts |

RUV-III needs samples repeated in every batch and stable genes. It gets two
libraries each of samples A and B per site as its replicates (library replicates
3 and 4, not the ones behind the truth), the housekeeping genes of Eisenberg and
Levanon (2013), and `k = 2` (batches minus one). The A and B libraries are added
to its input only, after gene filtering, and dropped before scoring. It is not
told which libraries are C and D. It runs on SEQC only and is reported apart,
because the others do not get this help.

DESeq2-MultiBatch (2026) was added after a search for newer methods: it is peer
reviewed, written in R, returns counts and can use a reference batch. Left out:
Caris-ComBat-seq (Python only), reComBat-seq (close to ComBat-seq unless there
are many covariates), RUV-III with pseudo-replicates (needs more groups than our
data has), omicsGMF and USADAE (hidden factors, not known batches). More methods
may be added only before the first scored run.

Third-party code is downloaded at a pinned version, never copied into this
repository. No method is tuned; if one errors, record it and carry on.

## Scoring

All methods are judged by the same analysis: logCPM with TMMwsp factors, then
limma-trend with `~ group`. Log-scale outputs enter directly. As a second view,
methods that return counts are also tested with edgeR quasi-likelihood.

This tests what users get when they analyse a corrected matrix. It is known to
overstate significance, because the analysis does not know that batch effects
were estimated, and the authors of both `removeBatchEffect` and
DESeq2-MultiBatch advise against it. That advice must be shown beside their
scores. Limma
used as its authors advise is the "Batch in the model" row, and the results must
say so.

| Measure | Test | Best |
|:--|:--|:--|
| **Fold-change error:** RMSE against the truth; test 2 uses the planted genes only, or shrinking everything to zero would score well | 1, 2 | 0 |
| **Signal kept:** slope of estimated on true fold change | 1, 2 | 1 |
| **Real false discovery rate** at a claimed 5% | 2 | 5% or less |
| **Power:** true signals found when the real rate is 5% | 2 | 100% |
| **False alarms:** genes called at a claimed 5% | 3 | 0 |
| **Batch left:** distance between the same sample at two sites, divided by the distance between replicates at one site | 1 | 1 |
| Seconds per run | all | |

Fold-change error and signal kept use genes averaging at least 10 counts, since
smaller counts blur fold changes for every method alike. The first, third and
fourth are the headline measures.

**A method is best only if**, on the final data and at each of the first three
levels separately:

- its fold-change error is lower than every other correction method's on both
  SEQC and NASA, and its power is higher on NASA, each with a 95% interval for
  the paired difference across draws that excludes zero;
- its real false discovery rate, averaged over draws, is at most 10%;
- its signal kept is between 0.9 and 1.1.

RUV-III is compared on SEQC only. If no method meets all of this, we report who
wins where and call none of them best.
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

Starting ideas, to be ranked by what stage 1 shows and checked against the
literature before anything is called new:

1. **Carry the uncertainty.** A corrected matrix hides that batch effects were
   estimated. Return that uncertainty with the counts, so later tests stop
   overstating significance. Because batch effects are pooled across genes, this
   could also beat batch in the model when designs are lopsided.
2. **Learn from gene properties.** Lab effects often follow GC content, length
   and expression. Predict each gene's batch effect from them instead of pulling
   every gene toward one average.
3. **Use shared samples.** Let repeated samples anchor the correction, so fully
   tangled designs can be solved when such samples exist.

## Output

- `validation/benchmark/run.R`: one command; splits work over cores; caches
  downloads in `validation/.cache/`.
- `validation/benchmark/results.tsv`: one row per dataset, test, level, draw,
  method and measure. Versions go in a session file beside it.
- One figure and one table on the website's validation page, in the style of the
  package's plots.
- A self-check on a small made-up dataset with high counts: a perfect method
  must score near-perfectly, and one that erases all differences must fail.

Nothing is added to the package or its dependencies.

## Left to the builder

File layout inside `validation/benchmark/`, helper functions, the figure's form,
seeds (recorded) and how work is split. The development run should take minutes,
not hours, on four cores.

## Second final test

Written before the data was opened. Until then only file names, column names,
sample labels and table sizes had been read.

| Dataset | Batches | Used for |
|:--|:--|:--|
| SEQC, SOLiD sites NWU, PSU, SQW | site | fold changes |
| Healthy whole blood: GSE72509 (18), GSE107991 (12), GSE112057 (12) | study | planted and null |

- The SOLiD sites have the same layout as the Illumina sites used before. Loading,
  truth and truth check are unchanged. The other SOLiD site, LIV, has one library
  per sample and is left out.
- The blood samples are all those labelled healthy or control by the three
  studies, in counts that NCBI made with one pipeline.
- The Quartet samples were the first choice, but the count file (OMIX002254) was no
  longer at its address.
- Draws, seeds, levels, methods, scores and time limit are those of the first final
  test. Version 0.8.1 is added as a method.

**Is ComBat-refQL better than ComBat-ref?** The same 15 comparisons as before, with
edgeR quasi-likelihood. Every one is published.

**Is it as good as version 0.8.1?** It replaces 0.8.1 only if, at each of the first
three levels, in averages over draws with edgeR quasi-likelihood:

- both fold-change errors are at most 2% higher;
- the real false discovery rate is at most 1 percentage point higher;
- power is at most 1 percentage point lower;
- false alarms are at most 10% or 5 genes higher, whichever is more;

and it wins more of the 15 comparisons with ComBat-ref than it loses.

**Is it as fast as ComBat-ref?** `time.R` runs both on the blood data, in turns, on
one core. It is as fast if its median time is not higher.

Limits to state: the RNA samples are the same as at the other SEQC sites, and the
libraries are technical replicates.

## Third final test

Written before the data was opened. Until then only file names, labels, gene names
and sizes had been read. The method is the one in `R/` of the commit that adds this
section. All data of the earlier tests was used to develop it.

| Dataset | Batches | Used for |
|:--|:--|:--|
| ABRF study, GSE48035: RNA samples A and B, 4 + 4, 4 + 4 and 3 + 3 libraries | kind of library: `RNA` (poly-A), `RIBO` (ribosome-depleted), `L` | fold changes |
| Resting thigh muscle of healthy men: GSE164471, GSE175495, GSE111016, 20 each | study | planted and null |

- The true fold change is log2 A/B by TaqMan, for genes detected in all eight runs.
  It must correlate at 0.9 or more with the libraries. Only these genes are scored.
- `L`, `R` and `V` have the same layout. `L` was taken because it comes first. `M` and
  `N` lack enough libraries of both samples.
- From each muscle study the first 20 samples with the labels in `data.R` are taken.
  NCBI counted all of them with one pipeline.
- Draws, seeds, levels, methods, scores and time limit are those of the second final
  test. RUV-III has no extra libraries here and is left out. Batch in the model is
  now also tested with edgeR quasi-likelihood.

**Is ComBat-refQL better than ComBat-ref?** The same 15 comparisons, with edgeR
quasi-likelihood. Every one is published.

**Does it replace version 0.8.1?** The limits are those of the second final test. It
must also win more of the 15 comparisons with 0.8.1 than it loses.

**Is it as fast as ComBat-ref?** `time.R` on the muscle data. It is as fast if its
median time is not higher.

Limits to state: samples A and B are the reference RNA of SEQC and differ in most
genes. The men of the three muscle studies differ in age.

## Fourth final test

Written before the data was opened. Until then only file names, labels and sizes had
been read. The method is the one in `R/` of the commit that adds this section. All data
of the earlier tests was used to develop it.

Data: skin of healthy people from GSE121212, GSE54456 and GSE130955, the first 20 samples
of each study with the labels in `data.R`, counted by NCBI with one pipeline. The study is
the batch. There are planted and null draws, and no data with known fold changes. Draws,
seeds, scores and time limit are those of the third final test, for the first three
levels. The methods are ComBat-refQL, its version 0.9.1, ComBat-ref, ComBat-seq and batch
in the model.

**Does it replace version 0.9.1?** Only if, in averages over draws with edgeR
quasi-likelihood:

- the real false discovery rate of nearly tangled designs is lower;
- it stays within the limits of the second final test against 0.8.1, now against 0.9.1,
  at each level.

**Is ComBat-refQL better than ComBat-ref?** The 12 comparisons that these data allow.
Every one is published.

## Change log

Before the first scored run:

- The median difference from the truth is removed before fold-change error is
  computed. It is a normalisation offset shared by all genes, not a batch effect.
- The mRNA content ratio of A to B is one number per site, fitted to that site's
  C and D libraries. This is the only use of scored libraries in the truth.
- Development truth check: 0.998 against C and D within sites, 0.948 against
  TaqMan.

After the second freeze, before any method was scored on the second final data:

- The check against TaqMan stopped because one gene has no counts in one of the
  samples. It now adds 0.001 per million, as the check against C and D does. The
  check gives 0.984 and 0.947.
