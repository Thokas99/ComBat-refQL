# Newer methods and maths: what was searched, tried and found

Development data only (SEQC sites AGR, CNL, MAY and the GFRN `gfp` controls).
No final, blood, Quartet or NASA data was opened.

## Recommendation

**Keep the method. Do not restart.** One small extension is worth considering:
a floor on how far down a gene may be corrected, limited by how much the change
could leak into the group comparison (`lfloor3` below). It costs nothing
measurable and gains a little in balanced designs.

A larger gain in fold-change error and power exists (`limit003`), but it is
bought by leaving batch signal in the matrix. That is a worse trade for a batch
correction, so it is not recommended as a default.

Nothing found in the 2025 and 2026 literature replaces the count model.

## Sources

The search was not exhaustive. Most entries were read as abstracts or search
summaries only, and this is said in each row. "Use here" is our inference, not
a claim of the paper.

| Source | What it shows (read as) | Use here |
|:--|:--|:--|
| [reComBat-seq, bioRxiv 2026](https://doi.org/10.64898/2026.05.27.728166) | ComBat-seq with elastic net, for rank-deficient designs (abstract) | None: our designs are full rank |
| [DESeq2-MultiBatch, Genome 2026](https://doi.org/10.1139/gen-2025-0049) | Counts corrected from DESeq2 estimates (abstract) | Already in the benchmark |
| [PREFFECT, J Transl Med 2025](https://doi.org/10.1186/s12967-025-07031-y) | Generative NB model with graph attention for FFPE data (abstract) | Not suited to small bulk studies |
| [ComBat+Cor, Biostatistics 2023](https://doi.org/10.1093/biostatistics/kxab039) | Two-step correction misleads tests; pass the sample correlation on (abstract) | Same problem we solve inside the counts |
| [Dividing out uncertainty, NAR 2024](https://doi.org/10.1093/nar/gkad1167) | Scale counts down by an estimated overdispersion (abstract) | Considered: it needs uncertainty that is independent per sample; ours is shared by a whole batch. Not tried |
| [mash, Nat Genet 2019](https://doi.org/10.1038/s41588-018-0268-8) | Mixture prior learned across conditions (abstract) | Idea 1 |
| [Efron and Morris, JASA 1972](https://doi.org/10.1080/01621459.1972.10481215) | Limited translation: cap how far empirical Bayes moves one estimate (search summary) | Idea 3 |
| [Empirical Bayes rebiasing, arXiv 2026](https://arxiv.org/abs/2605.08069) | Start unbiased and learn how much bias to add back (abstract) | Same spirit as idea 3; not reimplemented |
| [EB shrinkage and measurement error, arXiv 2025/26](https://arxiv.org/abs/2503.19095) | Shrunken estimates do not by themselves fix measurement error in regression (abstract) | A warning against plugging shrunk effects in without the uncertainty step |
| [Partially Bayes testing, arXiv 2303.02887](https://arxiv.org/abs/2303.02887) | Nonparametric prior on variances with asymptotic FDR control (search summary) | Concerns the later test, not the matrix. Not tried |
| [Data thinning in post-clustering tests, arXiv 2405.13591](https://arxiv.org/abs/2405.13591) | NB thinning can fail with mixtures and correlation (search summary) | Reason not to try count splitting |
| [NB count splitting, arXiv 2307.12985](https://arxiv.org/abs/2307.12985) | Splitting NB counts into independent parts (search summary) | Not tried: our error is shared across samples |
| [voomByGroup, Genome Biology 2023](https://doi.org/10.1186/s13059-023-02949-2) | Group-specific mean-variance trends (search summary) | Log-scale weights; not a count output |

Not found: a 2025 or 2026 method that returns counts and carries the
uncertainty of the estimated batch effects.

## Ideas and their maths

Notation: for gene g, `delta_g` holds the q batch effects against the reference,
`raw_g ~ N(delta_g, V_g)` is the negative-binomial fit, X is the design without
batch, Z the batch indicators and W the working weights.

### 1. A more flexible prior (`prototypes/prior.R`)

`delta_g ~ sum_k pi_k N(m_k(a_g), c_k T(a_g))`, with a grid of scales `c_k`
including "no effect", weights by maximum marginal likelihood, and optionally
`m` and `T` per abundance group `a`. Posterior mean into the mapping, mixture
posterior variance into the widening.

Could help: genes with and without batch effects, and effects that depend on
expression. **It did not help.** With heavy tails kept (mixture, or abundance
groups with the Student-t step) every measure stayed within noise of the current
method or got slightly worse.

It did show where accuracy is lost: **the Student-t widening**. A plain Gaussian
prior lowers planted error by 0.022 when balanced, but raises the false discovery
rate to 17% when nearly tangled.

### 2. Transport to the reference spread (`prototypes/transport.R`)

Before mapping, move each source count to the same mid-probability quantile of a
negative binomial with the reference dispersion.

Could help: batches would differ less in variance. **It failed**: the false
discovery rate rose by 3.5 to 7 points.

### 3. Limited translation (`prototypes/limited.R`, `floor.R`)

A residual batch effect r that is left in the counts moves the protected
coefficients by `H r`, with `H = (X'WX)^-1 X'WZ`. So a change to the estimate
that helps the counts is harmless as far as `H r` is small. Let `d` be the
change wanted, and take

    delta = delta_current + s d,   s = min(1, c / max_j |H d|_j / se_j)

over the protected coefficients j, and keep the current uncertainty. Two choices
of `d`:

- **`limit`**: toward the Gaussian posterior mean.
- **Floor** (`floor.R`): cap the downward correction at
  `log(mean fitted count of the batch / floor)`, so a gene is not sent below
  `floor` counts and erased. This touches only genes that are nearly silent in
  the reference.

How it could fail: H uses fitted weights, c is a tuning constant, and anything
left uncorrected stays visible to PCA and clustering.

## How it was scored

`prototypes/harness.R` with the seeds of `run.R`, paired with the stored rows.
The `current` variant reproduces the stored ComBat-refQL rows exactly on draws 1
to 3. Constants (`c` = 0.01 to 1, `floor` = 1 to 10) were screened on draws 1 to
3; the numbers below are draws 4 to 13, not used for that choice. They come from
the same samples, so they are not independent data. `lfloor3` was built after
looking at draws 1 to 5 of the balanced level.

## Results

edgeR quasi-likelihood, 10 draws. Means, then paired difference (standard error).

| Measure | Level | Current | `lfloor3` | lfloor3 minus current | `limit003` | limit003 minus current | ComBat-ref | ComBat-seq |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|
| Planted error | balanced | 0.112 | 0.108 | -0.004 (0.000) | 0.095 | -0.017 (0.002) | 0.166 | 0.091 |
| | lopsided | 0.116 | 0.116 | -0.000 (0.000) | 0.113 | -0.003 (0.001) | 0.189 | 0.106 |
| | nearly tangled | 0.196 | 0.197 | +0.001 (0.000) | 0.203 | +0.007 (0.002) | 0.487 | 0.469 |
| Power | balanced | 0.968 | 0.972 | +0.004 (0.000) | 0.975 | +0.007 (0.001) | 0.942 | 0.974 |
| | lopsided | 0.965 | 0.967 | +0.001 (0.000) | 0.970 | +0.005 (0.001) | 0.932 | 0.969 |
| | nearly tangled | 0.927 | 0.928 | +0.000 (0.000) | 0.927 | +0.000 (0.001) | 0.690 | 0.833 |
| False discovery rate | balanced | 0.057 | 0.057 | -0.000 (0.000) | 0.056 | -0.002 (0.001) | 0.209 | 0.069 |
| | lopsided | 0.041 | 0.041 | +0.000 (0.000) | 0.042 | +0.001 (0.001) | 0.255 | 0.094 |
| | nearly tangled | 0.068 | 0.068 | +0.000 (0.000) | 0.073 | +0.005 (0.001) | 0.683 | 0.557 |
| SEQC error | balanced | 0.108 | 0.109 | -0.000 (0.000) | 0.107 | -0.001 (0.000) | 0.107 | 0.107 |
| | lopsided | 0.113 | 0.113 | +0.000 (0.000) | 0.113 | +0.000 (0.000) | 0.115 | 0.115 |
| | nearly tangled | 0.163 | 0.163 | +0.000 (0.000) | 0.163 | -0.000 (0.000) | 0.238 | 0.214 |
| Noise calls | nearly tangled | 11.6 | 11.6 | +0.0 (0.0) | 11.6 | +0.0 (0.4) | 2936 | 1610 |

With limma-trend, planted error changes by -0.009 (`lfloor3`) and -0.041
(`limit003`) when balanced, and `limit003` raises the false discovery rate when
nearly tangled by 0.011 (0.003).

### Batch signal left in the matrix

GFRN, balanced, 5 draws (batch R2 as in `validation/real_data/common.R`).

| | Current | `limit003` | floor 3, no limit | `lfloor3` |
|:--|--:|--:|--:|--:|
| All genes | 0.122 | 0.568 | 0.154 | 0.128 |
| Genes with over 10 reference counts | 0.122 | 0.193 | 0.122 | 0.122 |
| Planted squared error, reference mean under 0.5 (16 genes) | 3.97 | 0.84 | 0.84 | 2.35 |

Raw counts have a batch R2 of about 0.55, so `limit003` leaves as much as no
correction by this measure, mostly in genes nearly silent in the reference.
This rules it out as a default.

### Simulation with known truth

`prototypes/simulate.R`, 2000 genes, 10 repeats: lopsided 3 x 6, strong 2 x 8
(groups 1:7 and 7:1), low counts (median 4), tiny 3 x 4, and batches of 8 and 3
with one group missing in the first. `lfloor3` is equal to the current method in
every design (differences at most 0.0002 in false positive rate, 0.1 genes in
calls). `limit003` differs by at most 0.002 in false positive rate and fold-change
error, except small gains of about 2 calls in the tiny design.

The 8 and 3 design is broken for every variant (false discovery rate 0.55 to
0.56, false positive rate 0.16; batch in the model: 0.43 and 0.13). The package
already warns there. Nothing here fixes it.

### Cost

About the same run time as the current method for `lfloor3` (one extra
information matrix). `limit` adds a loop over genes in R.

## What failed

Screened on 3 draws per level, edgeR quasi-likelihood, against the current
method.

| Variant | Result |
|:--|:--|
| Mixture of scales (`mix`) | All within 0.005; no gain |
| Gaussian prior per abundance group (`bins`) | Planted error -0.020 balanced; false discovery rate +0.06 nearly tangled |
| Same with mixture (`mixbins`) or Student t (`bins_t`, `binmean_t`) | No gain |
| Gaussian, no abundance (`gauss`) | Planted error -0.022 balanced; false discovery rate +0.12 nearly tangled, 41 more noise calls |
| Transport to reference spread | False discovery rate +0.035 to +0.07 |
| Floor 1, 3, 10 without limit | Balanced planted error -0.007 to -0.018; nearly tangled +0.02 to +0.10 |
| `limit` with c = 0.1, 0.3, 1 | Larger c, larger nearly tangled false discovery rate (0.084 to 0.128) |

Abundance groups added nothing over the plain Gaussian: the gain and the harm
both came from dropping the Student t.

## Not tried

Hidden factors beside the known batch, a nonparametric multivariate prior,
Kenward-Roger style correction of the uncertainty (a candidate for the small and
the nearly tangled designs), and any work on speed.

## If `lfloor3` goes into the package

It needs: a full 30-draw development run, the choice of floor and limit frozen
in a commit, and new final data, because the current final data has been used.
The gain is small (about 0.004 planted error and 0.004 power when balanced), so
leaving the package as it is would also be a sound choice.
