# `Phase2_Report.ijm` — Phase 2 step 2: background correction, derived quantities, group comparison

[Phase2_Report.ijm](./Phase2_Report.ijm) reads the CSVs written by
[Phase2_Measure.ijm](./Phase2_Measure.ijm) and produces the numbers you actually compare. **It never touches a pixel**, so you can
re-run it as often as you like — after excluding an image, after adding `samples.csv`, after changing the background model —
without re-measuring anything.

Design document: [idea.md](./idea.md), §4 *Step 5* and §7 *statistics*.

---

## Prerequisites

A folder produced by `Phase2_Measure.ijm` (it needs `phase2_per_field.csv`, `phase2_per_nucleus.csv`, `phase2_qc.csv`,
`phase2_global.csv`). No plugins required — this is pure arithmetic on CSVs, and it runs headless.

## How to run it

Script Mode again (the `#@` lines): *Plugins > New > Script…*, language **ImageJ Macro**, load the file, set **inDir** to the
**output folder of the measure run**.

## Parameters

| Parameter | Type | Default | Meaning |
|---|---|---|---|
| `inDir` | `File`, `directory` | — | The `outputDir` of `Phase2_Measure.ijm` |
| `outDir` | `File`, `directory` | — | Where the reports go (may be the same folder) |
| `pixelSize` | `Number` | `0.6198` | µm/px — must match the measure run |
| `satCeiling` | `Number` | `4095` | ADC ceiling, used by the QC gate |
| `workCeiling` | `Number` | `3200` | Working ceiling, used by the QC gate and the PI warning |
| `kLoD` | `Number` | `3` | k in `LoD = bg_mean + k·bg_sd` |
| `minNuclei` | `Number` | `10` | Fields with fewer nuclei are flagged |
| `excludeBadQc` | `Boolean` | `true` | `false` → flag but keep, for seeing what the QC gate would do |

## Outputs

| File | Rows | Content |
|---|---|---|
| `phase2_field_report.csv` | one per field | everything, background-corrected, plus the derived quantities |
| `phase2_group_report.csv` | metric × group | n, mean, median, SD, SEM, 95 % CI, CV |
| `phase2_pairwise.csv` | metric × group pair | Welch test in log space → fold-change + 95 % CI + p |
| `phase2_replicate_check.csv` | group × replicate | within-replicate vs pooled spread of the primary readout |
| `phase2_report_log.txt` | text | QC exclusions with reasons, PI-compression warning, headline numbers |

### `phase2_field_report.csv` (32 columns)

| Group | Columns |
|---|---|
| identity | `image, group, condition, replicate, field` |
| QC | `qc_pass, qc_reason, n_nuclei, fov_area_um2` |
| background | `bg_gfp_mean, bg_gfp_sd, bg_pi_mean, bg_pi_sd, gfp_lod_field, gfp_areafraction_global` |
| GFP, net | `gfp_mean_net, gfp_median_net, gfp_intden_net, gfp_intden_net_per_nucleus, gfp_intden_net_per_um2` |
| PI, net | `pi_mean_net, pi_median_net, pi_intden_net, pi_intden_net_per_nucleus, pi_frac_above_lod` |
| whole field | `fov_gfp_intden_net, fov_gfp_intden_net_per_um2, extracellular_gfp_net, extracellular_gfp_net_per_um2, associated_fraction` |
| context | `nuclei_area_fraction, gfp_median_net_per_nucleus` |

`gfp_median_net_per_nucleus` — the median of the per-nucleus net GFP medians — is the **primary readout**, so it is repeated as the
last column: `gfp_median_net` in the GFP block is the *field* median, this one is the median *across nuclei*.

## Step-by-step

### 1. Load the field table

`phase2_per_field.csv` is read line by line and split into one array per column. The column **indices** are hard-coded and must
match `FIELD_HEADER` in `Phase2_Measure.ijm`; they are commented in both files. Rows with fewer than 25 fields are skipped with a
message. `phase2_global.csv` is parsed for the pooled background and the global LoD, and `phase2_qc.csv` for the worst
"fraction above working ceiling" per image.

Before any of that, the five report files are deleted so a re-run never appends to old results, and `outDir` is checked to exist —
`File.append` creates a file but not a directory.

### 2. QC gate

A field is flagged when any of these holds:

| Reason | Test |
|---|---|
| `nuclei<N` | `n_nuclei < minNuclei` |
| `no_background_ROIs` | `n_bg_rois < 1` — without a background the whole phase is meaningless |
| `background_NaN` | background mean unreadable |
| `gfp_saturated` / `pi_saturated` | whole-field max ≥ `satCeiling` |
| `above_working_ceiling` | > 5 % of pixels above `workCeiling` in GFP or PI |

Flagged fields are dropped when `excludeBadQc = true`. **Nothing is dropped silently**: every exclusion is printed with its reason,
and the reason is carried in the `qc_reason` column of the field report even for kept rows.

### 3. Per-nucleus aggregation

One forward pass over `phase2_per_nucleus.csv` with a moving pointer into the field table (both files are written in the same
order). For each nucleus:

```java
gNet = gfp_intden - bg_gfp_mean * nuc_area_px      // never clamped at zero
pNet = pi_intden  - bg_pi_mean  * nuc_area_px
```

`nuc_area_px`, not `nuc_area_um2`: the background is a per-**pixel** quantity. Per field the pass accumulates the sum of net
intensities, the count, a `;`-joined list of net GFP medians and net PI medians (for the exact median later), and the count of
nuclei whose **raw** PI median exceeds that field's own `bg_pi_mean + kLoD·bg_pi_sd`.

Why subtraction is arithmetic and per image, and why negatives survive: clamping at zero adds a positive bias, and that bias is
largest exactly where the signal is weakest — i.e. in the most diluted group, which is the comparison you care about.

### 4. Derived per-field quantities

| Quantity | Formula | Why it exists |
|---|---|---|
| `gfp_median_net_per_nucleus` | median of per-nucleus net GFP medians | **primary readout** — robust to a few very bright nuclei |
| `gfp_mean_net_per_nucleus` | field mean − background mean | secondary, more sensitive, less robust |
| `gfp_intden_net_per_nucleus` | Σ net nucleus intensity / n nuclei | total per cell |
| `gfp_intden_net_per_um2` | field net intensity / field area | normalises away FOV differences |
| `extracellular_gfp_net_per_um2` | (field net − Σ nuclei net) / area | unattached bacteria |
| `associated_fraction` | Σ nuclei net / field net | how much of the signal is on cells |

The last two are reported **together on purpose**. An effect that shows up only in the extracellular fraction is a settling or
adhesion artefact, not more infection — with different dilutions the number of free bacteria in the medium differs by design, so
this is the main way to tell the two apart.

`pi_frac_above_lod` uses the per-field limit of detection (`bg_pi_mean + kLoD·bg_pi_sd`), not the pooled one, because the SD
between background discs is image-specific.

### 5. Group summary

14 metrics × each group found among the kept fields:

`gfp_median_net_per_nucleus, gfp_mean_net_per_nucleus, gfp_intden_net_per_nucleus, gfp_intden_net_per_um2, fov_gfp_intden_net,
fov_gfp_intden_net_per_um2, extracellular_gfp_net_per_um2, associated_fraction, pi_median_net_per_nucleus,
pi_intden_net_per_nucleus, pi_frac_above_lod, nuclei_per_field, nuclei_area_fraction, gfp_areafraction_global`.

For each: `n, mean, median, sd, sem, ci95_low, ci95_high, cv`. The unit of observation here is the **field**; see step 7 for why
that may be too optimistic.

### 6. Pairwise comparisons

Every metric × every unordered group pair, Welch t-test on **log10** of the values:

* **log** because brightness differences are multiplicative and these distributions are right-skewed;
* **Welch** because equal variance between a sparse and a dense group is exactly the assumption you should not make.

Output is back-transformed, so what you get is `ratio_a_over_b` with `ci95_low`/`ci95_high` — a fold-change with a 95 % CI, which
is what should be plotted and quoted. `t`, Welch–Satterthwaite `df` and a two-tailed `p` are also written.

Values ≤ 0 have no logarithm and are dropped from the test. If that leaves fewer than two on either side, no p-value is invented:
the row carries a `note` explaining why. Other notes: `n<3 in one group - treat the p-value as indicative only`, and
`significant but smaller than a 1.4-fold change` when `p < 0.05` but the effect is biologically negligible.

### 7. Replicate check

For each group × replicate: n fields, mean and SD of `gfp_intden_net_per_nucleus`; then one pooled row per group.

Read it this way: if fields **within** one replicate differ about as much as replicates **within** a group, then the field is the
experimental unit and the "n" you thought you had was never real ([idea.md §7](./idea.md)). The macro reports both spreads and
does not decide for you.

### 8. Is the PI channel compressed?

Phase 2 re-opens the red channel as a brightness measurement, which is only legitimate if the dead-nuclei signal is not squashed
against the top of the detector. If any kept field has `fov_pi_max > workCeiling` (3200 ADU), the log says so and tells you to
treat the PI medians as a **lower bound**, not a measurement.

### 9. Headline numbers

The log ends with the median net GFP per nucleus per group (with mean, SD, 95 % CI and n), the whole-field net GFP per group, the
pooled background and global LoD, and an explicit reminder that green and red were not compared with each other.

## Statistics: what is exact and what is approximate

Read this before quoting a p-value.

* **Confidence intervals and the fold-change are the numbers to report.** They come from `tCrit(df)`, a tabulated t distribution
  (df 1…120, then 1.96), which is slightly conservative — i.e. the CI is slightly too wide. Safe direction.
* **The p-value is an approximation.** `pTwoTail()` uses the Abramowitz & Stegun 26.2.17 *normal* approximation to the t
  distribution. For small degrees of freedom it is **optimistic** (reports a smaller p than the true one). It is stated in the
  source at the function. With the 3-dilution design and a handful of replicates per group, df will be small — lean on the CI.
* **No multiple-comparison correction** is applied across the 14 metrics × 3 pairs. If you quote one of 42 p-values as
  "significant", adjust for that yourself.
* **The replicate, not the field, is the unit of inference.** Without `samples.csv` the replicate is guessed from the field letter,
  so the group n may be inflated. Check `phase2_replicate_check.csv` first.

## Caveats and known limitations

* **Column indices are hard-coded** in both macros and must agree. If you change `FIELD_HEADER` in `Phase2_Measure.ijm`, update
  section 1 here.
* **CSV parsing is naive**: it splits on commas and assumes `image`, `group`, `condition` and `replicate` contain no commas. Do not
  put commas in sample names.
* **The nucleus table is assumed to be in the same order as the field table** (true for output of the current
  `Phase2_Measure.ijm`). Rows whose image is not in the field table are skipped.
* **`pi_frac_above_lod` uses raw PI medians** against a raw background-based LoD. It is a detection statement, not the Phase 1
  dead/live call, which uses one fixed threshold decided for the whole experiment.
* **No multiple-testing correction, no non-parametric alternative, no blocking by replicate.** With three groups and few
  replicates, a permutation test or a mixed model is the statistically better tool; this macro deliberately stays inside Fiji so
  the whole pipeline is reproducible from the raw TIFFs without R or Python.
* **No healthy control is subtracted**, because there is none in the dataset. The comparison is purely between the three
  dilutions ([idea.md §5](./idea.md)).
* **Every `*_per_nucleus` column inherits the segmentation.** This macro never sees a pixel, so it cannot detect a systematic
  recall or mask-size difference between groups — and `n_nuclei` is the denominator of the primary readout, so such a difference
  is a bias, not noise. `n_nuclei` and `nuclei_area_fraction` are in the field report precisely so you can check whether the
  groups differ in cell density before attributing anything to the bacteria. Audit procedure: [idea.md §4 Step 2a](./idea.md).
