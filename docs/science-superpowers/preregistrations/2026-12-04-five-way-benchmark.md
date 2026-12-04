# Pre-registration: Five-Way Paired NIPS and Confirmatory Puncture Benchmark (100 kb Matched Grid)

**Frozen at commit:** 1ff85c9e7d216d4fbb7b891cbb4f6693a40946e3
**Analysis plan:** `docs/science-superpowers/plans/2026-12-04-five-way-benchmark-analysis-plan.md` (archived in `masters_dissertation`)
**Benchmark workflow commit:** `matthdsm/ccnv-bench@31e126e`
**Tool containers (digest-pinned):**
- `ghcr.io/matthdsm/ccnv:1.3.0@sha256:f5a7fbf90a8bfb7851b8035779a606210462461fdc58d47f3aa49f3dc2ded522`
- `ghcr.io/centerformedicalgeneticsghent/wisecondorx:1.3.3@sha256:6c09d4005c75a00026fb270ff4467ab47df11ea559fd4d25442ee9ed58a53735`

**Frozen external input manifest & reference SHA-256 checksums:**
- `pairs_manifest.tsv` (`N = 45` primary singletons): `d73318067838cb0ad3e46ddc84f0c788072ee95344602cdfdb0d69bfc16d6754`
- `pairs_manifest_extra.tsv` (`N = 7` sensitivity rows): `d30ef9e9ead5c874b14a1ce769f934a63d83b086b27d92c8a7df9e90e78af0e3`
- `clinical_truth.tsv` (`53` events across `52` pairs): `a775a3b0b3784f4be85f54c61e69d5baf7ddb6e9d6485c9007bb07e6eb43ab28`
- `benchmark_manifest.yaml`: `88676a31a18115590e433c71d6335976c80cccdd29194f99c96001890f2a2842`
- `GRCh38_nips_100kb_ref.ccnv` (`ccnv 1.3.0`, `N = 1,060`): `a2dd0898e87e3afae1e4c217abceebe36f5f13d16599787ecbaf7f579c45e4e7`
- `GRCh38_germline_100kb_ref.ccnv` (`ccnv 1.3.0`, `N = 524`): `74bc27cea0832da003af904f619924d33656484149b63d271ee0a26e733df01e`
- `GRCh38_nips_100kb_ref.npz` (`WisecondorX 1.3.3`): `bef4972d6fdd95f69682907eebde9ef6f4414e73561200df05dc488eefc2ec87`
- `GRCh38_germline_100kb_ref.npz` (`WisecondorX 1.3.3`): `2354ffb568d5b462cce1233c3113d69506d92d4a465647c57ceac5d6382b2140`

## Hypotheses

- **H0 (Calibration & Precision Null):** At a matched `100 kb` bin grid, `ccnv 1.3.0` and `WisecondorX 1.3.3` exhibit zero median paired difference in inflation-adjusted signal-to-noise ratio ($\Delta\text{SNR}_{\text{cal}} = 0$) on matched Tier A constitutional puncture true positives (`C4`) and matched Tier A NIPS plasma true positives (`C2`), and zero difference in secondary calibration endpoints (neutral-autosome $\lvert \lambda_{\text{GC}} - 1 \rvert$, callable span coverage, pre-merge fragmentation $K$, and normal-autosome off-target false-positive burden at `>= 100 kb` and `>= 5 Mb`).
- **H1 (Directional Superiority Conditional on Parity):** Conditional on zero statistically significant sensitivity loss on the unbiased constitutional puncture anchor (`C4`), `ccnv 1.3.0` achieves higher inflation-adjusted $\text{SNR}_{\text{cal}}$ ($\Delta\text{SNR}_{\text{cal}} > 0$) and lower neutral-autosome genomic inflation deviation ($\lvert \lambda_{\text{GC}} - 1 \rvert$) than `WisecondorX 1.3.3` at identical `100 kb` resolution, while maintaining clinical recall parity across all five pairwise contrasts (`C1`–`C5`).

## Primary analysis (exact)

- **Five pre-specified pairwise contrasts (all at matched `100 kb` grid):**
  - `C1`: `ccnv` NIPS vs `ccnv` Puncture
  - `C2`: `ccnv` NIPS vs `WisecondorX` NIPS
  - `C3`: `ccnv` NIPS vs `WisecondorX` Puncture
  - `C4`: `ccnv` Puncture vs `WisecondorX` Puncture (primary unbiased constitutional anchor)
  - `C5`: `WisecondorX` NIPS vs `WisecondorX` Puncture
- **Exact models / tests:**
  1. **Primary continuous superiority test (`C4` & `C2`):** Two-sided paired Wilcoxon signed-rank test ($\alpha = 0.05$) with Hodges–Lehmann median paired difference and 95% CI on inflation-adjusted $\text{SNR}_{\text{cal}} = \lvert Z_{\text{comb}} \rvert / \sqrt{\max(\lambda_{\text{GC}}, 1.0)}$ over Tier A autosomal targets detected by **both** callers (`C4`: confirmed constitutional autosomal targets; `C2`: Tier A autosomal targets expected in NIPS).
  2. **Secondary continuous calibration tests (Holm–Bonferroni adjusted across all 4 tests per tissue):** (i) neutral-autosome $\lvert \lambda_{\text{GC}} - 1 \rvert$ (`N = 45` genomes), (ii) callable whole-chromosome span coverage completeness (`%`), (iii) pre-merge segment fragmentation count $K$, and (iv) normal-autosome off-target FP count per genome at matched `>= 100 kb` floor (paired Wilcoxon, accompanied by exact McNemar on binary `>= 1 FP` genome rate and `>= 5 Mb` floor).
  3. **Binary target detection (`C4`, `C2`):** Exact two-sided McNemar test and paired difference $\Delta\text{Sens} = \text{Sens}_{\text{ccnv}} - \text{Sens}_{\text{WX}}$ with Newcombe hybrid score 95% CI. Because `N = 19` confirmed autosomal targets (`< 30` inferential subgroup floor) is underpowered for small binary sensitivity shifts, binary non-inferiority is pre-classified as precision estimation; binary superiority is confirmatory only if two-sided exact McNemar $p < 0.05$ with `(ccnv+, WX-) > (ccnv-, WX+)`.
  4. **Cross-tissue agreement (`C1`, `C3`, `C5`):** 2×2 autosomal concordance, Cohen's $\kappa$, Tier A cross-tissue recall, focal Jaccard and boundary discrepancy $\Delta_{\text{cross}}$ (kb), Tier B `< 5 Mb` cross-tissue candidate counts (excluded from Tier C FPs), and complete 16-state `{0, 1}^4` autosomal locus decomposition.
- **Variables & operationalizations (locked before viewing any predictions):**
  - Autosomal BED scoring strictly restricted to `chr1`–`chr22`; gonosomes evaluated separately via 7-class `NIPS` SCA (`ccnv` `_predict_qc.json:prenatal.sca.call` vs `WisecondorX` `_statistics.txt` with `chrX <= -5.0` loss, `>= 5.0` gain, `chrY >= 5.0` present, `>= 10.0` gain) and germline puncture binary sex (`_predict_qc.json:sex`).
  - Neutral-autosome $\lambda_{\text{GC}} = \mathrm{median}(Z_i^2) / 0.4549364$ computed identically from `_bins.bed(.gz)` over `chr1`–`chr22`, unmasked, finite bins excluding Tier A affected autosomes (ignoring pre-aggregated `_qc.json:read_metrics.lambda_gc`).
  - Mask-only same-polarity adjacent merge prior to size-floor filtering (`>= 100 kb`, `>= 1 Mb`, `>= 5 Mb`), with callable-bin-weighted Stouffer $Z_{\text{comb}} = (\sum \sqrt{n_k} Z_k) / \sqrt{\sum n_k}$.
  - `WHOLE_CHR` target matched at `>= 50%` callable euchromatin coverage; sub-chromosomal targets (`PAIR_029`, `PAIR_054`) matched at `>= 50%` reciprocal overlap (`25%` and `75%` sensitivity checks).
- **Inclusion / exclusion criteria (locked):**
  - Primary cohort: `pairs_manifest.tsv` (`N = 45` unique singleton pregnancies: `41` `positive_nips`, `4` `inconclusive_nips`; `42` `amniocentesis`, `3` `fetal_biopsy`).
  - Excluded from diploid autosomal CNV sensitivity denominators: `PAIR_017` (`69,XXX` triploidy; audited separately in Table S1).
  - Pre-specified leak-free sensitivity exclusion for NIPS contrasts (`C1`, `C2`, `C3`, `C5`): `6` primary NIPS samples (`PAIR_023`, `PAIR_027`, `PAIR_029`, `PAIR_040`, `PAIR_043`, `PAIR_054`) were detected inside the `1,049`-sample NIPS control archive prior to anonymization. All NIPS analyses will be reported BOTH on the full `N = 45` primary set AND on the strictly disjoint `N = 39` leak-free subset.
  - Extra cohort (`pairs_manifest_extra.tsv`, `N = 7`: vanishing twins `PAIR_011`/`037`, secondary biopsies `PAIR_004`/`018`, repeat draws `PAIR_033`/`034`/`052`): strictly descriptive sensitivity audits, never pooled into primary inferential tests.

## Prediction

- **Direction:** Positive Hodges–Lehmann median paired difference in $\text{SNR}_{\text{cal}}$ (`ccnv > WisecondorX`) on both `C4` (puncture) and `C2` (NIPS), lower neutral-autosome $\lvert \lambda_{\text{GC}} - 1 \rvert$ for `ccnv`, lower or equal off-target normal-autosome FP burden at `>= 100 kb` and `>= 5 Mb`, and equal or higher Tier A target recall (including recovery of focal `19.3 Mb` `PAIR_029` and mosaic `21%` T18 `PAIR_038`).

## Decision rule

- **Confirm H1 if:** On `C4` (constitutional puncture), `ccnv` shows no statistically significant sensitivity loss (`not (McNemar p < 0.05 and (ccnv-, WX+) > (ccnv+, WX-))`) AND two-sided paired Wilcoxon on matched Tier A $\text{SNR}_{\text{cal}}$ yields $p < 0.05$ with Hodges–Lehmann median difference $> 0$ (and identically on `C2` for NIPS plasma, confirmed in the `N = 39` leak-free subset).
- **Disconfirm H1 / accept H0 or inferiority if:** Either (a) `ccnv` suffers statistically significant sensitivity loss on `C4` (`McNemar p < 0.05` with `(ccnv-, WX+) > (ccnv+, WX-)`), OR (b) paired Wilcoxon on matched Tier A $\text{SNR}_{\text{cal}}$ yields $p \ge 0.05$ or a negative Hodges–Lehmann difference (`ccnv <= WisecondorX`).

## Sample size & stopping

- **Fixed N:** `N = 45` primary unique singleton pregnancies (`19` confirmed autosomal fetal targets, `6` confirmed fetal SCAs, `1` triploidy, `16` suspected `CPM` events, `4` Stratum 2 pairs).
- **Power / MDE:** Paired Wilcoxon signed-rank ($\alpha = 0.05$, two-sided) has `80%` power for $d_z \ge 0.69$ (`N = 19` matched Tier A TPs) and $d_z \ge 0.43$ (`N = 45` paired genomes). Binary McNemar requires `>= 6` unidirectional discordant pairs (`p = 0.03125`).
- **Stopping rule:** Fixed cohort; zero optional stopping, zero peeking-and-extending.

## Multiplicity

- **Confirmatory primary continuous tests:** `2` primary tissue-level $\text{SNR}_{\text{cal}}$ tests (`C4` puncture and `C2` NIPS; report raw and Bonferroni-adjusted $p$).
- **Secondary continuous calibration family:** `4` endpoints per tissue (`|lambda_GC - 1|`, span coverage, fragmentation $K$, normal-autosome FP count at `>= 100 kb`) corrected via Holm–Bonferroni.

## Secondary & exploratory (labeled)

- All `N < 30` binary subgroup sensitivity/PPV comparisons (`T21`, `T18`, `T13`, focal CNV, 7-class SCA).
- Layer 3 `ccnv` 5-state `origin_call` confusion matrix (conditional & unconditional), `discordance_reason`, `INFO/MOSAIC_FRAC` correlation, and `LoD_FF` stratification.
- Stratum 2 (`N = 4` < `10` floor) clinical rescue per-event table.
- Blood-to-puncture tissue-type transfer drift audit (`amniocentesis` `N = 42` vs `fetal_biopsy` `N = 3`) and amniocentesis-only (`N = 42`) sensitivity table.
- Extra sensitivity cohort (`pairs_manifest_extra.tsv`, `N = 7`: vanishing twins, secondary biopsies, repeat blood draws).
- Per-event audit in Supplementary Table S1 (`PAIR_017`/`018` triploidy, `PAIR_029`, `PAIR_032` UPD15, `PAIR_038`, `PAIR_041`, `PAIR_048`).

## Planned deviations handling

- Any deviation from this frozen specification will be documented explicitly in the final report and renders the affected analysis exploratory.
