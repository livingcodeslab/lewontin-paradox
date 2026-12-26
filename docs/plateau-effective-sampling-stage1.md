# Stage 1 — Sampling observability, effective genomic replication and empirical compression

New dialectic run `d-20261226T173537-aa575a53`, stage 1, on the research branch
following approved Stage 3/4 (49d44ac / a19a318). This is a descriptive baseline
and frozen sampling design. It does not fit or favor a biological mechanism.
`manuscript-content.typ`, `supplement-content.typ`, release tags and public
deposits are unchanged.

## 1. Seed critique and what was examined

The operator critique is that the high-census compression of diversity cannot be
dismissed as a null result because the high-census regime contains few species.
Globally few species dominate enormous biomass, but one sampled individual from
a huge panmictic population carries two haplotypes at every locus across a
recombined genome and therefore observes a very large number of local
genealogical trajectories. Its within-species heterozygosity precision can be
extremely high, in sharp contrast to the between-species species count. The
sharp drop in among-species variance at high census is therefore a strong
empirical signal that must be measured and explained, not treated as an
identifiability failure merely because species-level replication is small.

Stage 1 has three tasks: (i) reconstruct the empirical concentration and
within-species genomic precision under both masks; (ii) quantify how much of
the between-species variance can be attributed to genomic observation error;
and (iii) separate the empirical phenomenon from the specific prior
model/cap/correction and audit rejections. The frozen design is
`analysis/plateau_effective_sampling/stage1_design.json`. Mechanisms, formal
hierarchical inference and phylogenetic null simulations are deferred to later
stages.

## 2. Data and frozen methods

Primary samples are the Stage 3 audited primary frames: legacy `s1.load_primary`
(`n=256`) and matched current-PAF sensitivity (`n=255`; one species absent).
Concentration summaries use `pi_total` and `log10(pi_total)` per species over
the frozen nonoverlapping census bins and cumulative thresholds (1e7, 1e8, 1e9,
1e10).

Genomic precision uses the 1 Mb `.win` files from the legacy and current-PAF
window directories. For each species and mask, candidate files are mapped from
`pi_per_pair_qc.tsv` pair IDs in both alignment directions; the canonical
direction is the file with largest total aligned sites (lexicographic
tie-break). Mismatch counts are `mm=AT+CG+AG+CT+AC+GT`; windows are aggregated
into nonoverlapping 10 Mb blocks (`seq`, `floor(start/10Mb)`), requiring at least
50,000 aligned sites per block, at least 10 blocks and at least 1,000,000
aligned sites per species. Sensitivities use 5 Mb and 20 Mb blocks.

For each species, block heterozygosities `p_b=mm_b/aligned_b` are combined with
weights `w_b=aligned_b/sum(aligned_b)`. The reported precision is the
delete-one-block jackknife SE of pooled `pi=sum(mm)/sum(aligned)`, relative SE,
design effect `DEFF=Var_J/(sigma2_block*sum(w_b^2))`, and
`B_eff=min(B, (1/sum(w_b^2))/max(DEFF,1))`. Approximate log10 variance is
`(SE_J/(pi ln10))^2`. Observed between-species log variance is reduced by the
group mean measurement variance to give a descriptive latent between-species SD
(requiring at least 70% species-level window coverage).

Concentration calibration uses a Gaussian model for `log10(pi_total)` in
`Nc>=1e9` and `Nc>=1e10` groups, reporting the lower-tail probability
`chi2.cdf((n-1)s_obs^2/sigma0^2, n-1)` for frozen null dispersions
`sigma0=0.15,0.25,0.40`, the sigma required for a 0.05 lower-tail boundary,
and species-bootstrap variance ratios against `1e7<=Nc<1e9` (2,000
replicates, seed 20261233). These are exploratory calibration diagnostics,
not confirmatory p-values or mechanism tests.

## 3. Results

### 3.1 Empirical concentration and upper edge

Under both masks, the log10 diversity dispersion contracts sharply in the
high-census regime:

| mask | census group | n | log10 SD | log10 IQR | pi max | exploratory |
|---|---:|---:|---:|---:|---:|---:|
| legacy | `[1e4,1e6)` | 87 | 0.446 | 0.587 | 0.01643 | no |
| legacy | `[1e7,1e8)` | 68 | 0.442 | 0.478 | 0.01185 | no |
| legacy | `[1e8,1e9)` | 32 | 0.384 | 0.285 | 0.01448 | no |
| legacy | `Nc>=1e9` | 9 | 0.133 | 0.189 | 0.01497 | yes |
| legacy | `Nc>=1e10` | 5 | 0.0988 | 0.123 | 0.01497 | yes |
| current-PAF | `[1e7,1e8)` | 68 | 0.572 | 0.478 | 0.01251 | no |
| current-PAF | `[1e8,1e9)` | 32 | 0.316 | 0.270 | 0.01479 | no |
| current-PAF | `Nc>=1e9` | 9 | 0.125 | 0.183 | 0.01453 | yes |
| current-PAF | `Nc>=1e10` | 5 | 0.0804 | 0.122 | 0.01453 | yes |

The nine `Nc>=1e9` taxa are listed individually in
`stage1_high_census_taxa.tsv` (four birds/fish plus the five extreme fish:
Sardina, Sprattus, Protomyctophum, Gymnoscopelus, Electrona). All nine are
tightly clustered at high `pi_total`; the five `>=1e10` taxa have log10 SD
`0.099` legacy / `0.080` current-PAF. The highest values in the overall primary
sample remain at or below the common upper edge (`pi_max` ~0.0164 legacy /
0.0169 current-PAF), with no high-census value exceeding the global maximum.
The extreme tails are flagged exploratory because `n<10`, and thresholds were
chosen from prior inspection.

### 3.2 Within-species genomic precision is high, not the limit

Every primary species mapped to a canonical window direction and passed block
support: 256/256 legacy and 255/255 current-PAF; all block statuses are `ok`.
For all primary species, median relative jackknife SE is 6.0% legacy / 5.2%
current-PAF, and effective independent block count `B_eff` has median 197
legacy / 270 current-PAF (range 34–5080 legacy, 48–8096 current-PAF; 10 Mb
blocks). In the high-census species, median relative SE is 3.7% legacy / 2.6%
current-PAF (range 0.85–7.95% legacy, 0.75–9.22% current-PAF), with `B_eff`
78–2987 legacy and 91–2792 current-PAF across the nine species (individual
values in `stage1_high_census_taxa.tsv`). The very small relative SE values
for the five extreme fish (0.75–5.05%) directly support the operator's point:
their genome-wide heterozygosity estimates are not noisy at the scale of the
between-species spread. The within-species precision is large in effective
block units (`B_eff` hundreds to thousands), while species-level replication
in the extreme tail is necessarily only five to nine taxa.

Block-size sensitivity (5/10/20 Mb) is in
`stage1_window_block_sensitivity.tsv`; all 10 Mb block consistency errors are
`<=3.47e-18` and jackknife identity errors are `0.0`. Window-mapping and
direction-choice diagnostics are in `stage1_window_mapping_coverage.tsv`.

### 3.3 Measurement variance does not explain the compression

Approximate within-species log10 measurement variance is tiny compared with
observed between-species log variance. For `Nc>=1e9`, legacy observed log
variance is `0.01767` (SD `0.133`), mean measurement variance `0.00043`, and
latent between-species SD `0.1313`; current-PAF observed `0.01568` (SD `0.125`),
measurement variance `0.00029`, latent SD `0.1241`. For `Nc>=1e10`, legacy
observed `0.009759` (SD `0.0988`), measurement variance `0.000169`, latent SD
`0.0979`; current-PAF observed `0.006458` (SD `0.0804`), measurement variance
`0.000133`, latent SD `0.0795` (`stage1_measurement_variance.tsv`). Thus the
tightness survives approximate removal of genomic sampling error: it is a
between-species/process signal, not an artifact of finite window sampling.

### 3.4 Exploratory null calibration and variance ratios

Under a Gaussian log-diversity null with `sigma0=0.40` (the approximate
lower-census spread), the lower-tail probability of a sample SD at least as
small as observed is `0.00112` legacy / `0.00072` current-PAF for `Nc>=1e9`,
and `0.00686` / `0.00309` for `Nc>=1e10`. At `sigma0=0.25` the probabilities
are `0.0281`/`0.0192` and `0.0397`/`0.0186`; at `sigma0=0.15` they are
`0.384`/`0.305` and `0.216`/`0.113`. The sigma required for a 0.05 lower-tail
boundary is `0.214–0.234` (legacy) and `0.191–0.214` (current-PAF), far below
the lower-census dispersion ~0.35–0.44.

The variance ratio of the high group to `1e7<=Nc<1e9` is `0.0965` legacy
(`[0.0288,0.210]` bootstrap CI) and `0.0602` current-PAF (`[0.0159,0.185]`)
for `Nc>=1e9`, and `0.0533` (`[0.0063,0.117]`) / `0.0248`
(`[0.0030,0.0756]`) for `Nc>=1e10` (`stage1_null_concentration.tsv`). These
ratios and lower-tail probabilities are exploratory and model-relative—they
depend on the chosen Gaussian null and small group counts—but they quantify
the strength of the compression anomaly without dismissing it as sampling
noise.

### 3.5 What the prior rejection did and did not establish

`stage1_rejection_scope.tsv` records the separation:

* **Empirical high-census concentration/upper edge:** descriptively supported
  here; not falsified by prior model rejections.
* **Stage 3 fitted cap/cap-fraction requirement:** weakly identified; `k=0`
  was within the 1% near-optimal band in 30/30 fixed-parameter fits, and
  bootstrap full-grid near-optimal `k=0` fractions were 0.925/0.975.
* **Stage 4 restricted conditional share-slope correction:** rejected as a
  predictive correction (`overall=negative`, `strict_overall=negative`; high-
  census `pi_co` coverage remained below nominal under held_T/correction).
* **Universal asymptotic ceiling / exact functional form:** not identified.
* **Biological/causal mechanism:** not identified by the model-relative prior
  analyses.
* **Audit rejections:** procedural/reproducibility gates, not biological
  falsification.

Thus the prior rejection does not answer the operator's question; it constrains
particular model parameterizations. The data contain a strong high-census
compression signal whose within-species precision is high and whose origin
requires a mechanism-level stage.

## 4. Validation and limits

`analysis/plateau_effective_sampling_checks.py` passes: all 256/255 primary
species map to a valid canonical window direction with `status=ok`; block
weighted-mean consistency is `<=3.47e-18`; jackknife identity error is `0.0`;
all `B_eff` are positive and no greater than block count; the high-census table
has 18 rows total (9 per mask) with no missing values; null probabilities are
in `[0,1]`, variance-ratio CIs contain their point estimates and exclude one in
all four mask/group comparisons; and the rejection-scope table has six
classified claims.

Limitations:

* Extreme groups have `n=5` (`>=1e10`) and `n=9` (`>=1e9`); group SDs, null
  probabilities and variance ratios are exploratory, and thresholds were
  inspected in earlier stages. The high-census species are phylogenetically
  concentrated (several fish), so species independence is not established.
* Window precision covers the chosen canonical alignment direction and all
  windows; the primary `pi_total` uses the Stage 3 audited core-mask response,
  so window-pooled `pi` can differ slightly from the tabulated `pi_total`.
  Window block size and correlation estimation are simplified; formal spatial
  covariance and phylogenetic models belong to Stage 2.
* The Gaussian lower-tail calculation is a calibration diagnostic, not a
  confirmatory significance test or evidence for a specific mechanism.
* The operator's critique is nevertheless supported at the descriptive level:
  genomic precision is orders of magnitude finer than between-species spread,
  compression survives measurement-error subtraction, and species count alone
  cannot justify calling the pattern a null result.

## 5. Reproducibility and claim boundaries

Run:

```sh
python3 analysis/plateau_effective_sampling.py
python3 analysis/plateau_effective_sampling_checks.py
```

Frozen protocol: `analysis/plateau_effective_sampling/stage1_design.json`.
Outputs and reproducibility notes are in
`analysis/plateau_effective_sampling/`. The dialectic discovery note is
`.pi/dialectic/runs/d-20261226T173537-aa575a53/discoveries/stage-1.md`.
No manuscript, supplement, release tag or public deposit was modified; no
mechanism is favored in Stage 1.
