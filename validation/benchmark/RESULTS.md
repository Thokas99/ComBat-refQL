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
