# Final benchmark results

Run once, with the method frozen in `c339db6`, on data not used to build it: SEQC
sites BGI, COH and NVS, and the NASA GeneLab ground controls. There are 30 paired
draws per test and level of overlap. The question and the rules were fixed
beforehand in [IDEAS.md](IDEAS.md) and [DESIGN.md](DESIGN.md).

## Is ComBat-refQL better than ComBat-ref?

**Mostly yes: it won 11 of the 15 comparisons, lost 1, and 3 showed no clear
difference.** Tested with edgeR quasi-likelihood. Each cell gives ComBat-refQL,
then ComBat-ref.

| Measure | Balanced | Uneven | Nearly tangled |
|:--|:--|:--|:--|
| SEQC fold-change error | 0.109 / 0.108, **lost** | 0.114 / 0.117, won | 0.132 / 0.205, won |
| NASA fold-change error | 0.322 / 0.381, won | 0.326 / 0.395, won | 0.503 / 0.567, won |
| Real false discovery rate, 5% asked | 5.7% / 30.3%, won | 4.6% / 33.9%, won | 13.5% / 68.2%, won |
| Power | 79.1% / 79.5%, no clear difference | 78.4% / 78.3%, no clear difference | 41.6% / 38.6%, no clear difference |
| False alarms, genes | 0.5 / 273, won | 0.5 / 388, won | 31 / 3877, won |

On the development data it won 14 and lost 1. The gain in power seen there did not
hold up here.

With limma-trend, which was not part of the question, it won 9, lost 5, and 1
showed no clear difference. It lost the NASA fold-change error at all three levels
(0.320 / 0.279, 0.327 / 0.285, 0.526 / 0.489) and power when balanced and uneven
(77.8% / 78.9%, 76.6% / 77.6%).

## Is any method best?

**No method meets the rule for "best".** ComBat-refQL misses it in two ways:

- Its false discovery rate is 13.5% when batch and group are nearly tangled, above
  the limit of 10%.
- It does not beat every other method on fold-change error and power. When groups
  are balanced, ComBat-seq has a lower error on SEQC (0.108 against 0.109) and
  NASA (0.276 against 0.321), and slightly more power (80.2% against 79.5%).

Its strength is few false findings, above all when batch and group are nearly
tangled. There the other count-based corrections reach false discovery rates of
50% to 68%.

## Notes

- ComBat-seq gave no result within 180 seconds on 15 of the 180 NASA draws of these
  three levels. Its comparison above uses only the draws it finished. `IDEAS.md`
  explains the time limit, which was added during the run.
- When batch and group are fully tangled, ComBat-refQL, ComBat-seq, ComBat-ref and
  DESeq2-MultiBatch all refuse, which is the right answer.
- ComBat-refQL took about 7 to 10 seconds per draw and ComBat-ref about 1 to 2,
  with four draws running at a time.
- The draws reuse the same samples, so the intervals describe these datasets, not
  all future ones.

To repeat the comparisons from `results-final.tsv`:

```sh
Rscript validation/benchmark/compare.R final
Rscript validation/benchmark/compare.R final ComBat-ref trend
Rscript validation/benchmark/compare.R final ComBat-seq
```

# Second final test

Run to decide whether one dispersion per batch (frozen in `40cf70d`) replaces
version 0.8.1. Data: SEQC SOLiD sites NWU, PSU and SQW, and healthy blood from three
studies. 30 paired draws per test and level, edgeR quasi-likelihood. The rules were
fixed beforehand in [DESIGN.md](DESIGN.md).

**It does not replace 0.8.1, and it is not as fast as ComBat-ref on these data.**

## Does it replace 0.8.1?

**No: it misses one of the limits.** When batch and group are nearly tangled, false
alarms average 106.0 genes against 91.2. The limit was 100.3. Each cell gives the new
version, then 0.8.1.

| Measure | Balanced | Uneven | Nearly tangled |
|:--|:--|:--|:--|
| SEQC fold-change error | 0.186 / 0.187 | 0.194 / 0.194 | 0.256 / 0.254 |
| Blood fold-change error | 0.174 / 0.175 | 0.186 / 0.187 | 0.302 / 0.302 |
| Real false discovery rate, 5% asked | 4.8% / 4.8% | 5.0% / 4.9% | 14.2% / 13.5% |
| Power | 95.0% / 94.9% | 93.7% / 93.8% | 77.0% / 76.4% |
| False alarms, genes | 0.1 / 0.2 | 0.3 / 0.2 | **106.0 / 91.2** |

One draw (2263 against 1967 genes) makes two thirds of that difference. The medians
are 27 and 23.5, and the 95% interval of the difference includes zero. The limit was
set on averages, so the answer stays no.

## Is it as fast as ComBat-ref?

**No.** On the blood data (18,725 genes, 42 samples, one core, 10 rounds in turns) the
median was 2.56 seconds against 2.47, and it was faster in 1 of 10 rounds. On the
GFRN and NASA data it had been faster: 2.06 against 2.33 and 1.94 against 2.39.

## Is it better than ComBat-ref?

**Mostly yes: it won 10 of the 15 comparisons, lost 2, and 3 showed no clear
difference.** Each cell gives the new version, then ComBat-ref.

| Measure | Balanced | Uneven | Nearly tangled |
|:--|:--|:--|:--|
| SEQC fold-change error | 0.186 / 0.183, **lost** | 0.194 / 0.193, no clear difference | 0.256 / 0.332, won |
| Blood fold-change error | 0.174 / 0.418, won | 0.186 / 0.445, won | 0.302 / 0.628, won |
| Real false discovery rate, 5% asked | 4.8% / 1.3%, **lost** | 5.0% / 17.3%, won | 14.2% / 59.0%, won |
| Power | 95.0% / 91.3%, won | 93.7% / 83.3%, won | 77.0% / 48.3%, won |
| False alarms, genes | 0.1 / 0.1, no clear difference | 0.3 / 56, no clear difference | 106 / 5890, won |

With limma-trend it won 10, lost 3, and 2 showed no clear difference. Against
ComBat-seq, with edgeR quasi-likelihood, it won 10, lost 1, and 4 showed no clear
difference.

The RNA samples are those of the other SEQC sites, and the libraries are technical
replicates. To repeat the comparisons, use `compare.R second`.

# Third final test

Run to decide whether the method frozen in `964dcff` replaces version 0.8.1. Data: the
ABRF reference RNA with TaqMan as truth (690 genes), and resting thigh muscle of healthy
men from three studies. 30 paired draws per test and level, edgeR quasi-likelihood. The
rules were fixed beforehand in [DESIGN.md](DESIGN.md).

**It replaces 0.8.1. It is also better than ComBat-ref in most comparisons, and as fast.**

## Does it replace 0.8.1?

**Yes: it stays within every limit, wins 8 of the 15 comparisons and loses 3; 4 show no
clear difference.** Each cell gives the new version, then 0.8.1.

| Measure | Balanced | Uneven | Nearly tangled |
|:--|:--|:--|:--|
| ABRF fold-change error | 0.942 / 0.974, won | 0.942 / 0.975, won | 1.07 / 1.06, **lost** |
| Muscle fold-change error | 0.142 / 0.175, won | 0.151 / 0.179, won | 0.270 / 0.279, won |
| Real false discovery rate, 5% asked | 2.6% / 3.1%, no clear difference | 3.2% / 3.0%, no clear difference | 7.8% / 8.1%, no clear difference |
| Power | 96.4% / 94.5%, won | 95.5% / 93.9%, won | 77.4% / 73.9%, won |
| False alarms, genes | 0.7 / 0.03, **lost** | 0.7 / 0.3, **lost** | 18.8 / 19.1, no clear difference |

The three losses are small: below 1% in fold-change error, and less than one gene.

## Is it better than ComBat-ref?

**Mostly yes: it won 13 of the 15 comparisons and lost 2.** Each cell gives ComBat-refQL,
then ComBat-ref.

| Measure | Balanced | Uneven | Nearly tangled |
|:--|:--|:--|:--|
| ABRF fold-change error | 0.942 / 0.954, won | 0.942 / 0.948, won | 1.07 / 1.59, won |
| Muscle fold-change error | 0.142 / 0.154, won | 0.151 / 0.164, won | 0.270 / 0.343, won |
| Real false discovery rate, 5% asked | 2.6% / 23.6%, won | 3.2% / 30.5%, won | 7.8% / 69.3%, won |
| Power | 96.4% / 97.0%, **lost** | 95.5% / 96.1%, **lost** | 77.4% / 64.3%, won |
| False alarms, genes | 0.7 / 151, won | 0.7 / 352, won | 18.8 / 5910, won |

Against ComBat-seq it won 11, lost 2, and 2 showed no clear difference. Against the
original counts with batch in the model it won 7, lost 1, and 7 showed no clear
difference.

## Is it as fast as ComBat-ref?

**Yes, by a little.** On the muscle data (20,258 genes, 60 samples, one core, 10 rounds in
turns) the median was 3.26 seconds against 3.33, and it was faster in 9 of 10 rounds.

## Limits

- The error on the ABRF data is mostly the difference between TaqMan and sequencing,
  which no batch correction can remove. Samples A and B are the reference RNA of SEQC.
- When batch and group are nearly tangled, the false discovery rate is still above 5%.
- With limma-trend it won 9 and lost 6 against ComBat-ref. When batch and group are nearly
  tangled, limma-trend gives a false discovery rate of 44% on the adjusted counts (47%
  with 0.8.1). Use edgeR quasi-likelihood.

To repeat the comparisons, use `compare.R third`.

# Fourth final test

Run to decide whether the method frozen in `a5b791e` replaces version 0.9.1. Data: skin
of healthy people from three studies. 30 paired draws per test and level, edgeR
quasi-likelihood. The rules were fixed beforehand in [DESIGN.md](DESIGN.md).

**It replaces 0.9.1. The gain is small, and false discoveries stay above 5% when batch and
group are nearly tangled.**

## Does it replace 0.9.1?

**Yes: the false discovery rate of nearly tangled designs is lower, and every limit
holds.** It wins 3 of the 12 comparisons and loses 5; 4 show no clear difference. The wins
are the three false discovery rates. Each cell gives the new version, then 0.9.1.

| Measure | Balanced | Uneven | Nearly tangled |
|:--|:--|:--|:--|
| Fold-change error | 0.141 / 0.140, **lost** | 0.154 / 0.154, **lost** | 0.272 / 0.272, no clear difference |
| Real false discovery rate, 5% asked | 4.3% / 4.6%, won | 4.7% / 5.2%, won | 10.9% / 12.0%, won |
| Power | 96.6% / 96.7%, **lost** | 95.9% / 96.0%, **lost** | 80.0% / 80.6%, **lost** |
| False alarms, genes | 1.1 / 1.2, no clear difference | 21.3 / 28.0, no clear difference | 47.9 / 67.5, no clear difference |

The losses are below 0.001 in fold-change error and at most 0.7 points of power. The fall
in nearly tangled designs is 1.1 points here. It was 2.0 on the draws in
[IDEAS.md](IDEAS.md) that were used to check the change.

## Is it better than ComBat-ref?

**Mostly yes: it won 9 of the 12 comparisons and lost 1; 2 show no clear difference.** Each
cell gives ComBat-refQL, then ComBat-ref.

| Measure | Balanced | Uneven | Nearly tangled |
|:--|:--|:--|:--|
| Fold-change error | 0.141 / 0.168, won | 0.154 / 0.182, won | 0.272 / 0.441, won |
| Real false discovery rate, 5% asked | 4.3% / 25.3%, won | 4.7% / 34.1%, won | 10.9% / 69.3%, won |
| Power | 96.6% / 97.1%, **lost** | 95.9% / 96.1%, no clear difference | 80.0% / 53.1%, won |
| False alarms, genes | 1.1 / 142, no clear difference | 21.3 / 379, won | 47.9 / 5360, won |

Against ComBat-seq it won 8 and lost none; 4 show no clear difference. Against the original
counts with batch in the model it won 3 and lost 3; 6 show no clear difference. That
analysis has a false discovery rate of 11.5% in nearly tangled designs.

On the skin data (22,964 genes, 60 samples, one core, 10 rounds in turns) the median was
3.762 seconds against 3.759 for ComBat-ref, and ComBat-refQL was faster in 6 of 10 rounds.

## Limits

- There are no data with measured fold changes in this test.
- With limma-trend it won 6 and lost 4 against ComBat-ref. When batch and group are nearly
  tangled, limma-trend gives a false discovery rate of 27% on the adjusted counts.

To repeat the comparisons, use `compare.R fourth`.
