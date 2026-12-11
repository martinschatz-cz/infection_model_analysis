# Idea of the image analysis

Design note for the infection-model experiment: **4-channel fluorescence microscopy**
(fixed cells + GFP-positive bacteria + propidium iodide).

The work is split into two phases, and the methodological requirements are **not** the same
for both — read §0 before anything else.

* **Phase 1 — now.** Threshold the **red** (PI) channel to decide, per nucleus, whether it is
  *really dead*. A binary dead/live call and a dead fraction per field. No cross-sample
  brightness comparison.
* **Phase 2 — later.** Extract **red and green brightness statistics**, and compare green
  brightness across the three samples that differ only in bacterial dilution.

Everything below is derived from the actual acquisition metadata in
[`metadata.txt`](./metadata.txt) (an OME-style dump of the Olympus `.oib` file), not from
assumptions. **The analysis runs on `.tif` files; the `.oib` is written as well and is the
raw original** — see §2a, which decides which file is authoritative and what the TIFF export
can silently destroy. The methodological choices follow
[**A biologist's guide to planning and performing quantitative bioimaging experiments**](https://www.bioimagingguide.org/)
(Senft, Diaz-Rohrer *et al.*, *PLoS Biol* 21(6):e3002167, 2023 —
[doi:10.1371/journal.pbio.3002167](https://doi.org/10.1371/journal.pbio.3002167)).

---

## 0. Scope: what matters now vs. later

| Concern | Phase 1 (red binary) | Phase 2 (brightness) |
|---|:---:|:---:|
| Identical PMT voltage / laser power across A/B/C | not required | 🔴 **mandatory** |
| Saturation at 4095 ADU | only if it hides the dead/live boundary | 🔴 **mandatory check** |
| Working ceiling ~3200 ADU (70–80 % of 4095) | 🟠 check it — the threshold must not sit in the compressed region | 🔴 **mandatory check** |
| Analog-PMT compressive non-linearity | mostly irrelevant (a binary call survives compression) | 🔴 invalidates raw intensity comparison |
| `Subtract Background rolling=50` before measuring | tolerable (threshold is relative) | 🔴 biases the dilution comparison |
| Per-image Otsu | 🟠 **still wrong — see §6** (bimodality is plausible, but the threshold is not fixed) | 🔴 destroys comparability |
| Flat-field / shading correction | not needed for a ratio-to-background threshold; 🟠 needed if you use a **fixed-ADU** threshold | 🟠 recommended |
| Undersampling (1.6 px bacteria) | irrelevant | 🟠 forces intensity-only metrics |
| Pseudoreplication | 🔴 applies now | 🔴 applies now |

**The point:** Phase 1 is a *classification/validation* problem, so most of the strict
cross-sample intensity rules can wait. But two things apply immediately and are easy to get
wrong: the **threshold provenance** (§6) and the **unit of replication** (§7).

### Standing assumption: every field already contains some dead nuclei

This is a **known, accepted property of the data**, not a problem to be fixed: at the moment
each image contains a nonzero number of PI-positive nuclei (handling, seeding, and the
fixation step all kill a few cells). Two consequences follow, and both are load-bearing:

1. **There is no PI-negative reference population.** No image in this dataset is known to be
   entirely live, so nothing pins down the classifier's *lower* anchor — the false-positive
   rate **cannot be measured from the experimental images**, it needs a control (§5).
   Symmetrically, no image is known to be entirely dead either, so nothing pins down the
   *upper* anchor. The two controls in §5 are the only things that put a scale on `frac_dead`:
   the uninfected control fixes the floor, the killed control fixes the ceiling.
2. **A non-zero `frac_dead` is not by itself a finding.** The interesting quantity is never
   "fraction dead" in absolute terms, but *fraction dead relative to a baseline condition*
   (§7). Report both, and be explicit about which one a figure is showing.

The upside: because every field has a genuine PI-positive subpopulation, the red histogram is
plausibly **bimodal**, which is the premise most threshold-based methods assume. That makes a
data-driven threshold *less* dangerous here than it would be on an all-live dataset — but it
does not make per-image Otsu valid, for the reason given in §6.

---

## 1. Biological question and experimental groups

The experimental design is encoded in the file name
(`metadata.txt` → `[File Info] DataName`):

```text
20261201_beas2b-fixed_Ts-15m_40x_4ch_h-05ugml_gfp-pos_pi-10ugml_br_bact-pos_atb-neg_sample-C_D.oib
```

| Token | Meaning |
|---|---|
| `20261201` | acquisition date 2026-12-01 (metadata: 15:55:16, operator *Denisa*) |
| `beas2b` | cell line: BEAS-2B (human bronchial epithelial) |
| `fixed` | cells are fixed → **single time point, no live-cell kinetics** |
| `Ts-15m` | treatment / infection time ≈ 15 min (**to be confirmed**) |
| `40x` | 40× objective |
| `4ch` | four channels acquired |
| `h-05ugml` | Hoechst 0.5 µg/mL (nuclear counterstain) |
| `gfp-pos` / `br_bact-pos` | GFP-positive bacteria, bacteria-positive sample |
| `pi-10ugml` | propidium iodide 10 µg/mL (membrane-impermeant → dead cells) |
| `atb-neg` | no antibiotic (so extracellular bacteria are *not* killed off) |
| `sample-C` | **the dilution group — the three groups are `sample-A`, `sample-B`, `sample-C`** |
| `_D` (trailing) | **not** the group label; most likely a field / replicate letter within group C (to confirm) |

**Phase 1 question (now).** Can the red channel reliably distinguish dead from live nuclei,
and what fraction of nuclei in each field is dead **relative to the untreated baseline**? This
is a *validation* question — before any biological claim about toxicity, the classifier itself
has to be shown to work. Note the qualifier: every field already contains some dead nuclei
(§0), so an absolute "X % dead" is not interpretable on its own.

**Phase 2 question (later).** Does the amount of bacteria associated with the monolayer
(GFP signal per cell) increase with the bacterial dilution used for infection? And does the
bacterial dose change the fraction — or the PI brightness — of dead nuclei?

**Null hypothesis for the Phase 2 primary readout.** Median background-corrected GFP
intensity per nucleus is the same in all three dilution groups A/B/C.

> ✅ **Confirmed:** all three dilutions were imaged in **one session with identical
> settings**, so acquisition day is *not* confounded with dilution. This matters little for
> Phase 1 (a fixed threshold on a binary call is barely drift-sensitive), but it is the single
> most important requirement for Phase 2
> ([guide: *Common pitfalls in intensity measurements*](https://www.bioimagingguide.org/03_Image_analysis/Intensity.html)).
> Since the data is already acquired, capture the metadata now and assert
> `PMTVoltage`, `ExcitationOutPutLevel`, `ZoomValue` and `IntegrationCount` are identical
> across all files — if they differ, Phase 2 is impossible with this dataset and you
> need to re-image, which is far cheaper to learn now than later. Read these from the
> **`.oib` originals, not the TIFFs**: a plain TIFF export usually drops the PMT voltages and
> laser powers entirely (§2a), so a TIFF-only check would silently "pass" having compared
> nothing.

> ⚠️ **What "one session" does *not* buy you: randomisation.** Identical *settings* do not
> protect against *within-session* drift (laser power and PMT gain/temperature still wander
> over hours). [`imaging_and_processing_strategy.md`](./imaging_and_processing_strategy.md)
> §2C therefore requires a **randomised / interleaved acquisition order** — A, B, C, A, B, C …
> — rather than all of A, then all of B, then all of C. If the groups were acquired in blocks,
> any monotone drift during the session maps straight onto the groups and is statistically
> indistinguishable from biology. This is checkable after the fact: compare the acquisition
> timestamps in the `.oib` metadata against the `sample-[ABC]` label (the plain TIFFs usually
> do not carry usable acquisition timestamps — §2a). For Phase 1 the risk is
> much lower (a binary call is far less drift-sensitive than an intensity), but the check is
> free, so do it.

---

## 2. Channel map — it is 4 channels, not 3

`metadata.txt` reports **`SizeC = 4`**, and the fourth channel is *not* fluorescence:

| Slice | CH | Laser | Emission DM | PMT voltage | Laser transmittance | Confocal | What it is |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|---|
| 1 | CH1 `-0001` | **405 nm** | SDM490 | 490 V | 3.0 % | ON | **Nuclei** — Hoechst (blue) |
| 2 | CH2 `-0002` | **488 nm** | SDM560 | 720 V | 20.0 % | ON | **Bacteria** — GFP (green) |
| 3 | CH3 `-0003` | **561 nm** | Mirror | 530 V | 7.0 % | ON | **Dead nuclei** — PI (red) |
| 4 | CH4 `-0004` | — | — | 120 V | — | **OFF** | **Transmitted light (`TD1`)** — brightfield |

Consequences:

1. **Discard slice 4** from the fluorescence analysis. It is a brightfield channel
   (`LightType = Transmitted Light`, confocal detector off). Keep it only if you want
   morphology / a cell-boundary reference.
2. The existing macros ([`make-composite_measure.ijm`](./make-composite_measure.ijm),
   [`Process_Folder.ijm`](./Process_Folder.ijm)) assume a **3-slice** stack
   (`Stack.toImages` then `getStackName()` for `-0001/-0002/-0003`). With a real 4-channel
   file they leave a fourth window open and `Merge Channels` silently ignores it. The slice
   *order* happens to match CH1/CH2/CH3, but this must be verified once for how the
   `.oib` → `.tif` export splits channels and what it names the slices (see §2a and §9).
3. **All `DyeName` fields are empty** (`Assign Dye Manually 1`) — the dyes are *inferred*
   from the file name and laser lines, not recorded by the microscope. Record them in the
   file name / a sidecar CSV for every acquisition.
4. Acquisition was **line-sequential** (`SequentialMode = Line`). Good: this strongly limits
   spectral bleed-through between channels. Do **not** switch to simultaneous scanning if
   you want to keep cross-sample comparability.

---

## 2a. File format: analysis runs on `.tif`, the `.oib` is the raw original

**Established fact:** the files Fiji opens are **TIFF**; the Olympus `.oib` is saved alongside
them. That is a good arrangement — but only if the roles are assigned explicitly, because the
two files are *not* interchangeable and the difference is invisible on screen.

| | `.oib` (Olympus) | `.tif` (what the macros open) |
|---|---|---|
| Role | **raw original** — the legal record of the measurement | **derived working copy** |
| Bit depth | 12-bit values in a 16-bit container | preserved *only if* exported as 16-bit, non-LUT, uncompressed |
| PMT voltage, laser %, gain/offset, sequential mode | present | **usually lost** unless exported as OME-TIFF |
| Pixel size / calibration | present | usually preserved |
| Channel names | `-0001…-0004` | depends on the exporter — this is what the macros key on |
| Dye names | empty (`Assign Dye Manually 1`) | empty |

**Rules that follow:**

1. **Never edit or re-save the `.oib`.** Keep it read-only. The strategy doc's Golden Rule
   ("never overwrite raw images") applies to it first.
2. **The `.tif` must be a *lossless* copy, or Phase 2 is void.** After export, verify on a
   handful of files that the TIFF is `16-bit unsigned` (`Image › Type`) and that its
   **max pixel value equals the max in the matching `.oib`**. A TIFF that was auto-converted
   to 8-bit, or normalised to 0–4095 by a LUT, looks identical on screen and destroys every
   intensity comparison. This is a 2-minute check that must be done **before** the batch runs.
3. **Metadata lives in the `.oib`, so the QC table must be built from the `.oib`.** The
   settings-equality assertion in §1 and the QC gate in §4 Step 1 (`PMTVoltage`,
   `ExcitationOutPutLevel`, `AnalogPMTGain`/`Offset`) cannot be read out of a plain TIFF.
   Either dump the `.oib` metadata per file (as `metadata.txt` was) or export as **OME-TIFF**,
   which keeps the tags *and* makes the dataset tool-agnostic.
4. **Prefer OME-TIFF as the export target.** It solves points 2 and 3 in one step and is the
   format the guide and every downstream tool expect. If the microscope's own export cannot
   produce it, `File › Import › Bio-Formats` with *save as OME-TIFF* does.
5. **The `-000N` slice names the macros depend on are an artefact of the exporter, not of the
   data.** `make-composit.ijm`, `make-composite_measure.ijm` and `Process_Folder.ijm` all
   hard-code `<base>-0001/-0002/-0003`. That naming is what Bio-Formats produces when it
   splits channels; a different importer (native TIFF open, `Stack › Tools › ...`, a
   different Fiji version) produces `Channel=1`-style or plain names and the macros fail with
   "Image not found". Confirm the convention **once** on the actual export workflow, then
   freeze that workflow — do not let it drift between sessions.
6. **`Process_Folder.ijm`'s suffix filter is `.tif`** — consistent with this workflow, but it
   is a case-sensitive *substring* match: `.TIF`, `.tiff` and `.ome.tif` all behave
   differently (`…ome.tif` happens to match, `.TIF` does not). Set the suffix deliberately per
   batch and check the Fiji Log for the number of files actually processed.
7. **Deposit the `.tif` used for analysis *and* the `.oib`** (or at least the per-file metadata
   dump). A reviewer must be able to reproduce the numbers from the raw record, and the TIFF
   alone may not contain enough provenance to do so.

> ⚠️ **One risk specific to this dataset.** The CH1 hardware offset of −10 ADU (§4 Step 1) is
> recorded in the `.oib`. If the TIFF exporter applies any "display" adjustment on the way
> out, that offset may be applied twice, or clamped differently, or dropped. Compare the CH1
> *minimum* pixel value between the `.oib` and its `.tif` for one field: they must be equal.
> If they are not, the TIFF pipeline is measuring a different image than the one acquired.

---

## 3. What the numbers say about what is measurable

Derived from `metadata.txt`:

| Quantity | Value | Source / derivation |
|---|---|---|
| Objective | `UPLSAPO 40X/0.95` (apochromat) | `ObjectiveName`, `NA:0.95` |
| Optical frame | 317.331 × 317.331 µm | `Axis1/Axis2 EndPosition` |
| Matrix | 512 × 512 px | `SizeX`, `SizeY` |
| **Pixel size** | **0.6198 µm/px** (0.384 µm²/px) | 317.331 / 512 |
| Field of view | 100 700 µm² ≈ 0.10 mm² | 317.331² |
| Bit depth | **12-bit stored in `uint16`** | `BitsPerPixel 12`, `PixelType uint16` |
| **Saturation ceiling** | **4095 ADU** (not 65 535!) | 12-bit |
| **Usable working range** | **≤ ~3200 ADU** (70–80 % of 4095) — the Analog PMT compresses before the ceiling | `PMTDetectingMode Analog` + strategy doc §2A |
| Z / T | `SizeZ = 1`, `SizeT = 1` | single plane, single time point |
| Detector mode | **Analog** (compressive, non-linear near the top) | `PMTDetectingMode Analog` |
| Averaging | 3 frames + Kalman | `IntegrationCount 3`, `IntegrationType Frame Kalman` |
| Shading/flat-field correction | **not applied** | `Corr Bright OnOff 0` |
| Pinhole | 144 µm | `PinholeDiameter 144000` nm |

### Sampling: the acquisition is ~4–5× undersampled

Lateral resolution `d = λ / (2·NA)`
([guide: *Practical considerations*](https://www.bioimagingguide.org/02_Sample_acquisition/Practical_considerations.html)):

| Channel | λ_em | `d` | Nyquist pixel ≤ | Actual pixel | Undersampled by | `d` in pixels |
|---|---|---|---|---|---|---|
| Hoechst | ~460 nm | 242 nm | 121 nm | 620 nm | **5.1×** | 0.39 px |
| GFP | ~510 nm | 268 nm | 134 nm | 620 nm | **4.6×** | 0.43 px |
| PI | ~617 nm | 325 nm | 162 nm | 620 nm | **3.8×** | 0.52 px |

**This is the constraint that decides Phase 2.** A 1 µm bacterium spans
**1.6 pixels**; the diffraction-limited spot is itself sub-pixel. Therefore:

* ❌ **You cannot segment or count individual bacteria.** Any "count the bacteria" pipeline
  on this data is measuring noise, not biology.
* ✅ **Use intensity-based readouts** (mean / median / integrated density / area fraction)
  — exactly what the guide recommends for *intensity measurements* as opposed to
  *object counting*.
* ✅ Nuclei (≈ 10 µm ≈ 16 px) **are** well resolved → segment on the **blue** channel and
  measure green/red inside those masks. This is the correct topology: *nuclei are the
  objects; bacteria and PI are the readouts sampled over them.* **This part is shared by
  both phases** — Phase 1 also needs the nuclear masks to make a per-nucleus dead/live call.
* If a per-bacterium count is genuinely required, it needs a **new acquisition**: 60–100×
  oil, zoom ≈ 3–4 (pixel ≤ 130 nm), or an Airyscan/super-resolution option.

### Other measurement risks visible in the metadata

* **Analog PMT + 12-bit** → the response compresses before 4095 ADU, and the useful ceiling is
  nearer **3200 ADU (70–80 % of full scale)**. *Phase 2:* check that the **median** of the green channel is far
  from that ceiling in *all three* samples. If the brightest sample saturates, its "brightness"
  is artificially low and the dilution comparison is invalid — this is the classic
  non-linearity trap. *Phase 1:* only matters if the dead/live threshold sits in the compressed
  region, or if saturated PI blobs merge neighbouring nuclei.
* **No flat-field/shading correction** (`Corr Bright OnOff 0`) → illumination is not
  uniform across the 100 700 µm² field. *Phase 2:* apply a shading correction or restrict
  measurements to a central region, consistently across samples. *Phase 1:* a mild vignette
  barely moves a threshold decision, but it can make dead nuclei at the field edge score
  negative — worth a look at the PI histogram of one corner vs. the centre.
* **Laser power differs per channel** (488 nm at 20 %, 405 nm at 3 %, 561 nm at 7 %). That
  is normal and harmless for *within-channel* comparisons, but it means **you must never
  compare green intensity to red intensity** — only green-to-green and red-to-red (Phase 2).

---

## 4. Proposed pipeline

Steps 0–3 are **shared by both phases**. Step 4 is the **Phase 1** deliverable; Step 5 is
the **Phase 2** deliverable.

```mermaid
flowchart TD
    A["Load .tif via Bio-Formats<br/>(16-bit, lossless; .oib kept as raw)"] --> B["Drop CH4 transmitted light"]
    B --> C["Set scale 0.6198 um/px<br/>verify 12-bit / 4095 ceiling"]
    C --> D["QC gate: saturation at 4095 +<br/>working ceiling 3200 +<br/>record PMT/laser settings per file"]
    D -->|fail| X["Re-acquire / re-image"]
    D -->|pass| E["Segment nuclei on CH1 (blue)<br/>StarDist 2D"]
    E -.->|once, per batch| SA["Step 2a: segmentation audit<br/>precision / recall PER GROUP<br/>+ probThresh sensitivity check"]
    SA -.-> I
    E --> R1["Export raw per-nucleus PI values<br/>for the WHOLE batch (pass 1)"]
    R1 --> T["Derive ONE fixed threshold<br/>from pooled PI distribution / controls"]
    T --> P1["PHASE 1 (now)<br/>Per nucleus: PI dead/live call<br/>+ frac_dead per field"]
    E -.-> P2["PHASE 2 (implemented)<br/>Phase2_Measure.ijm + Phase2_Report.ijm<br/>per nucleus + per field GFP brightness<br/>+ per-nucleus PI brightness"]
    P1 --> H["Long-format CSV:<br/>one row per nucleus<br/>+ condition column"]
    P2 -.-> H2["Long-format CSV:<br/>per nucleus + per field"]
    H --> I["Aggregate to the sample level<br/>(the experimental unit)"]
    I --> J["Statistics: frac_dead vs the<br/>untreated baseline, not vs zero"]
```

### Step 0 — Load raw, never measure processed pixels

Import the **`.tif` working copies** with Bio-Formats (`File › Import › Bio-Formats (Batch)`,
*show metadata*, *split channels*), and build the QC/provenance table from the **`.oib`
originals** (§2a). Keep the original 12-bit `uint16` values as the image you measure.
Before the first batch run, confirm on a few files that the TIFF export preserved them:
same bit depth (16-bit unsigned), same min/max pixel values as the matching `.oib`, no LUT
applied. The guide is explicit: measure intensity on **raw or illumination-corrected** data with
**minimal processing**
([Intensity](https://www.bioimagingguide.org/03_Image_analysis/Intensity.html)).

> 🔧 **`Subtract Background rolling=50` — how to handle it per phase.**
> `make-composite_measure.ijm` runs `run("Subtract Background...", "rolling=50")` *before*
> thresholding/measuring. `rolling=50` is a **31 µm** rolling ball — comparable to a cell.
> * **Phase 1:** tolerable *for the threshold decision*, because a rolling ball lowers both
>   the nuclear PI peak and the background, so a relative threshold still separates them.
>   But it is not free: it flattens dim, partially-PI-positive nuclei towards zero and can
>   push weakly-dead nuclei below the threshold → **false negatives**. Prefer to threshold on
>   the raw channel and keep the rolling-ball copy for visualisation only.
> * **Phase 2:** unacceptable. It removes genuine biological signal, and it does so
>   differently in a sparse field (low dilution) than in a dense one (high dilution) —
>   biasing exactly the comparison we care about.
>   **Fix:** measure background in cell-free ROIs and subtract the value arithmetically
>   (`F_corrected = F_raw − F_bg`).

### Step 1 — QC gate before any measurement

For each of the three samples record, from the raw channel:

| Check | Rule |
|---|---|
| **TIFF fidelity** | the `.tif` being measured must match its `.oib` original: `Image › Type` = **16-bit unsigned**, and min/max pixel values identical per channel. A 8-bit or LUT-normalised export looks identical on screen and invalidates all intensity data (§2a) |
| **Saturation (hard)** | fraction of pixels ≥ **4095** must be ≈ 0 % (and < 0.1 %) in every sample |
| **Saturation (working ceiling)** | brightest pixels should stay **below 70–80 % of full scale = 2866–3276 ADU** (use **3200** as the round-number limit). With `PMTDetectingMode = Analog` the response already compresses *before* 4095, so "nothing hits 4095" is **not** proof of linearity. This is the limit used in [`imaging_and_processing_strategy.md`](./imaging_and_processing_strategy.md) §2A ("< 70–80 % of max bit depth: < 3200 on 12-bit") — adopt it here too, otherwise the QC gate is too permissive to catch the non-linearity it exists to catch |
| **Hardware clipping** | ⚠️ `metadata.txt` records `AnalogPMTOffset = −1000` for **CH1 only** (CH2/CH3/CH4 are 0; lines 233/261/289/317). With `AnalogPMTGain = 1000` this appears as `Image 0 : AnalogPMTOffset −10` (line 23), i.e. a **−10 ADU baseline offset on the blue channel**. A negative pre-amp offset truncates true zeros at the `uint16` floor, so CH1 is **clipped at the bottom in hardware**. This directly violates the "never clamp negative pixels to 0" rule in §4 Step 3 — for CH1 it has already happened before the file was written. It does not affect a binary PI call (CH3 offset is 0), but it makes any CH1 background estimate a *lower* bound. Record the offset per channel in the QC table and set it to 0 in future acquisitions |
| Linearity | a dilution series must give a monotonic, roughly proportional signal |
| Settings | `PMTVoltage`, `ExcitationOutPutLevel`, `AnalogPMTGain`/`Offset`, zoom, averaging identical across samples |
| Focus | single plane — confirm the monolayer is flat and in focus across the field |
| Drift | no visible x/y shift between channels (sequential scan is on, so shift should be minimal) |

### Step 2 — Segment nuclei on the blue channel

StarDist 2D (already used in the macros), as in
[`make-composite_measure.ijm`](./make-composite_measure.ijm). Current settings in that macro:

```java
modelChoice: 'Versatile (fluorescent nuclei)'
normalizeInput: true, percentileBottom: 1.0, percentileTop: 99.8
probThresh: 0.5, nmsThresh: 0.25
outputType: Both, nTiles: 1, excludeBoundary: 2
```

Notes:

* Feed StarDist the **blue** channel only (it already does), and keep the normalisation
  settings **identical for every image** — per-image percentile normalisation is fine for
  segmentation but must never be used as the intensity scale.
* `probThresh=0.5` / `nmsThresh=0.25` are reasonable starting points. Inspect the ROI overlay
  on a few fields per sample, tune **once**, then apply the same values to all samples — and
  record the values used in the CSV.
* `excludeBoundary: 2` discards nuclei touching the frame edge; that biases the count
  slightly downward but identically for every field, so it is acceptable.
* Filter objects by area (e.g. discard < 20 µm² ≈ 52 px and > 4000 µm² ≈ 10 400 px) to
  remove debris and doublets.
* **Do not** use a per-image Otsu mask as the nucleus source — the nucleus source must be the
  blue-channel segmentation, independent of the red signal being classified (see §6).

### Step 2a — Validating the segmentation

StarDist 2D is the right segmenter and is what both phases use. The claim to be careful about
is *"most reliable"*: that is a statement about the benchmark datasets a pretrained model was
trained and tested on, **not** about these images. Nothing here replaces StarDist — a
threshold + watershed is worse on touching nuclei, Cellpose carries the same
"pretrained but unvalidated on your data" problem, and manual tracing is accurate but neither
consistent nor scalable. What is missing is the evidence that it is reliable **here**, which
only an audit can produce.

Why segmentation error is not harmless in this experiment:

| # | Issue | Consequence |
|---|---|---|
| 1 | **`n_nuclei` is in the denominator** of the primary readout (`gfp_*_net_per_nucleus`) | A systematic 5 % recall loss inflates the per-nucleus value by ~5 %. Benign *only* if identical across A/B/C — which nothing guarantees |
| 2 | **Errors correlate with the class of interest** | Condensed, fragmented and pyknotic nuclei are exactly the PI-bright candidates (§4 Step 4, §9), and are exactly the shapes a generic nuclei model handles worst. Correlated error does not average out |
| 3 | **A nucleus mask is not a cell mask** | Bacteria sit on membranes and in the extracellular space, so per-nucleus GFP mostly measures a region that is *not* where the bacteria are. Mask geometry biases the intensity, not just the area |
| 4 | **`normalizeInput true` with `percentileBottom 1.0` / `percentileTop 99.8`** | Detection depends on each image's own histogram — structurally the same objection as per-image Otsu (§6), only milder. Debris in a field shifts its normalisation |
| 5 | **No per-ROI confidence is exported** | With `probThresh 0.5` fixed, confident and borderline detections are indistinguishable, so the borderline ones cannot be audited selectively |
| 6 | **Background subtraction uses mask area** (`net = intden − bg_mean × nuc_area_px`) | If mask size differs systematically between groups (smaller condensed nuclei), the subtraction is biased per group |
| 7 | **Not bit-reproducible across environments** | TensorFlow / backend versions change results. Freeze and record the Fiji and StarDist versions |

Mitigating fact, so this is not over-stated: at ~67 nuclei per 0.1007 mm² field the nuclei
cover only a few percent of the frame, so crowding is modest and the classic
merged-doublet failure is **not** the dominant risk here. The dominant risks are #1, #2 and #6.

**The audit (do this once, before trusting any group comparison):**

1. Pick ~5 fields per group (15 total), spanning the brightness range.
2. Overlay the ROI outlines on the blue channel and count, by eye: **true positives**,
   **missed nuclei**, **merged objects** (two nuclei, one ROI), **split objects** (one nucleus,
   several ROIs). Precision = TP / (TP + FP), recall = TP / (TP + FN), where merged and split
   objects count as errors of both kinds.
3. Compute them **per group**, not pooled. The question is not "is the segmentation good?" but
   **"is it equally good in A, B and C?"** Unequal recall between groups invalidates the
   per-nucleus readout and must be reported.
4. Record the numbers, the settings used, and the Fiji + StarDist versions in the same place as
   the results.

**Sensitivity check:** re-run the measurement pass at `probThresh` 0.3 and 0.7 (everything else
frozen). If the fold-change between dilutions survives, the conclusion does not depend on the
segmentation boundary. If it flips, it does — and that is the finding to report, not to hide.

**Report segmentation as a covariate, not just as QC.** `n_nuclei` and `nuclei_area_fraction`
are already columns in `phase2_per_field.csv`; if they differ between groups, the per-nucleus
comparison is confounded by cell density and confluence, whatever the bacteria are doing.

### Step 3 — Background estimate *(shared; strict in Phase 2, informational in Phase 1)*

Take 3–5 ROIs per image in cell-free areas of the same field and average them, per channel.

* **Phase 1:** record the PI background — you need it to interpret the threshold — but you do
  not have to subtract it from anything.
* **Phase 2:** subtract that per-image, per-channel value arithmetically from every
  measurement. Report the background values themselves; a change in background between
  dilutions (bacterial debris in the medium!) is itself informative and must not be silently
  absorbed into the signal. Do **not** clamp negative pixels to 0 before computing field
  means — clamping adds a positive bias that is worst in the sparsest group.

### Step 4 — Phase 1: the red channel as a dead/live classifier

**Scope now: threshold the red objects to decide whether a nucleus is really dead.** No
cross-sample PI brightness comparison — that is Phase 2, and it is the part the Analog PMT
makes untrustworthy.

**What to output, per nucleus:**

| Column | Meaning |
|---|---|
| `image`, `group`, `replicate`, `field`, `nucleus_id` | identity / nesting |
| `area_px` | nuclear area (StarDist mask) |
| `pi_mean`, `pi_median`, `pi_max` | measured inside the mask — **kept as raw values so the threshold can be re-chosen later without re-running segmentation** |
| `pi_bg` | the field's background value |
| `pi_positive` | 0/1 — the dead/live call |
| `pi_ratio` | `pi_median / pi_bg` — a scale-free alternative score, useful if fields differ in overall PI |

and per field: `n_nuclei`, `n_dead`, `frac_dead = n_dead / n_nuclei`.

> Since a nonzero `frac_dead` is expected everywhere (§0), the field-level table is only
> meaningful once a **baseline** condition is in the same table. Add a `condition` column
> (`control` / `killed` / `A` / `B` / `C`) at the same time — retrofitting it later means
> re-running the whole batch.

> 💡 **Store the continuous PI value even in Phase 1.** The threshold decision is cheap to
> redo if you keep the per-nucleus `pi_median`; it is expensive to redo if you only saved a
> 0/1 flag. This also means Phase 2 needs no re-segmentation — only a new analysis of the
> same table.

**How to choose the threshold — this is the part that decides whether the answer means
anything** (see §6). In order of preference:

1. **Ratio-to-background**, the practical default: call a nucleus dead if
   `pi_median > k × pi_bg`, with `k` fixed on controls. Typical `k` is 3–5. Robust to
   day-to-day and field-to-field shifts in overall PI, which is exactly what you want while
   the pipeline is still being validated.
   > This is the same construct as the **limit of detection** used in
   > [`imaging_and_processing_strategy.md`](./imaging_and_processing_strategy.md) §5,
   > `LoD = Mean_blank + 3·SD_blank` — a signal is "real" when it clears the blank by a
   > multiple of the blank's own noise. Use that form rather than a bare multiplier: measure
   > `pi_bg` as mean **and SD** over cell-free ROIs, then set the cut-off at
   > `mean_bg + 3·SD_bg` (or `+5·SD_bg` for a deliberately conservative classifier). That
   > gives `k` a statistical meaning — the false-positive rate it implies — instead of
   > picking 3 or 5 by taste.
2. **A fixed ADU threshold** determined from a control with a known dead population
   (e.g. cells deliberately killed with ethanol / Triton, stained alongside healthy ones).
   This is the only way to get a *validated* classifier rather than an arbitrary one.
3. **A global bimodal fit on the pooled per-nucleus PI distribution** — a single fixed cut-off
   derived from the data rather than hand-picked. Legitimate here precisely *because* every
   field contains dead nuclei, so the pooled distribution really is two-component. See §6.
4. **Per-image Otsu** — do **not** use it (see §6).

**Validation — "are they *really* dead?" cannot be answered from the thresholded image
alone.** You need at least:

* a **positive control**: a field where all (or a known fraction of) cells are killed, to
  confirm the classifier scores them positive;
* a **negative control**: uninfected, healthy cells, to measure the **false-positive rate**
  (this is the number that tells you how much of your "dead" signal is noise);
* a **visual audit**: overlay the StarDist mask + the PI-positive call on the composite for
  ~20 nuclei per field, and check the calls by eye — including the borderline ones.
  Fragmented/apoptotic nuclei and condensed chromatin both score PI-bright without being
  "dead" in the sense you mean, and out-of-focus debris scores as a bright blob.
* a **threshold-sensitivity check**: report `frac_dead` at `k = 2, 3, 5, 8`. If the
  biological conclusion changes across that range, the result is a property of the threshold,
  not of the cells.

If you later want "bacteria *inside* dead cells", that is a **colocalization** question —
use object-based colocalization with single-label controls and correct for any channel shift
([Colocalization](https://www.bioimagingguide.org/03_Image_analysis/Colocalization.html)).
With 1.6 px bacteria, pixel-based correlation (Pearson/Manders) is not trustworthy here.

### Step 5 — Phase 2: two levels of GFP measurement

> ✅ **Implemented** as [`Phase2_Measure.ijm`](./Phase2_Measure.ijm) (pixel pass → CSV) and
> [`Phase2_Report.ijm`](./Phase2_Report.ijm) (arithmetic + statistics). Column names below are the
> design names; the macros use `gfp_mean` / `gfp_intden` / `fov_gfp_*` etc. — the mapping is in
> [`Phase2_Measure.md`](./Phase2_Measure.md) and [`Phase2_Report.md`](./Phase2_Report.md).

Because `atb-neg` means no antibiotic kill-off step, the GFP channel contains **both**
bacteria associated with cells and bacteria settled on the glass outside cells. Report
**both** readouts for every field — they answer different questions and their ratio is
itself informative.

**(a) Nucleus-associated GFP** — per nucleus, measured inside the StarDist mask:

* `mean_gfp`, `median_gfp`, `intden_gfp`, `area_px`
* background-corrected versions of the above
* image name, `sample-A/B/C` group label, field/replicate letter, nucleus index

**(b) Whole-field GFP** — per field, over the whole 512 × 512 FOV:

* `fov_mean_gfp`, `fov_median_gfp`, `fov_intden_gfp` (net of background)
* `fov_gfp_areafraction` at one **global** threshold fixed on control images
* `nuclei_area_fraction` — the fraction of the FOV covered by nuclei, needed to normalise
  whole-field signal for cell confluence, which otherwise varies between fields

Derived per field: `extracellular_gfp = fov_intden_gfp − Σ nuclei intden_gfp`, and
`associated_fraction = Σ nuclei intden_gfp / fov_intden_gfp`. Report both — if the dilution
effect appears only in the extracellular fraction, it is a *settling/adhesion* artefact, not
an infection effect.

**Which statistic to use as the primary readout:**

| Metric | Use for | Why |
|---|---|---|
| **median GFP per nucleus** | ✅ **primary** for brightness | robust to a few saturated/hot pixels |
| mean GFP per nucleus | secondary | mean is *not* robust to saturation — the guide warns about this |
| integrated density / area | equivalent to mean | use mean instead, it is interpretable |
| whole-field net GFP / nuclei count | total association per cell | captures everything, incl. extracellular |
| `associated_fraction` | sanity check | separates adhesion artefact from infection |
| GFP area fraction (fixed global threshold) | "how much of the cell is infected" | threshold-based, so needs a fixed threshold |
| count of nuclei | normalisation denominator | gives bacteria-associated signal *per cell* |

**Phase 2 also re-opens the red channel as a brightness measure.** Before doing so, confirm
the PI channel is not compressed: plot the per-nucleus `pi_median` distribution per group and
check nothing piles up near the ceilings — 4095 ADU (ADC) or ~3200 ADU (Analog-PMT working
ceiling, §3). If it does, report PI only as a fraction, even in Phase 2.

---

## 5. Controls

**Phase 1 (needed now — without these the dead/live call is unvalidated):**

| Control | Purpose |
|---|---|
| **Healthy / uninfected cells** (Hoechst + PI) | the **baseline** `frac_dead` and the classifier's **false-positive rate** — the single most important number in Phase 1 |
| **Killed cells** (ethanol / Triton / heat, stained alongside) | the **true-positive rate**; confirms the threshold actually captures dead nuclei |
| **PI-only, no cells** | measures PI background and any PI aggregates that mimic dead nuclei |
| **No-PI cells** | measures 561 nm autofluorescence leaking into the red channel |
| **Dark frame** (image with the laser off / a blank area of the plastic) | the camera pedestal. Needed to interpret `pi_bg` — a "background" measured on cells may still contain the pedestal. Required by strategy doc §2B |
| **Flat-field reference** (a uniform fluorescent slide, or the mean of many fields) | the vignetting map. `Corr Bright OnOff = 0`, so nothing corrects the illumination gradient (§3). A ratio-to-background threshold partly cancels it *locally*, but a **fixed-ADU** threshold does not — if you choose the fixed-ADU option, this control stops being optional |

> ⚠️ **Read "healthy control" as *baseline*, not *zero*.** Since every field already contains
> some dead nuclei (§0), the uninfected control will **not** read `frac_dead = 0`. That is
> expected and correct. Its job is to establish the floor you compare against — a treated
> group is only "more dead" if it exceeds that floor by more than the field-to-field spread
> of the controls. If the control reads, say, 8 % ± 4 %, then a treated group at 10 % is not
> evidence of anything.
>
> This is also why the **killed control is not optional**: with no zero-death population
> anywhere in the dataset, the killed control is the only anchor for the *upper* end of the
> classifier, and the uninfected control the only anchor for the lower end. Without both,
> `frac_dead` is a number with no scale.

**Phase 2 (needed before the brightness comparison):**

| Control | Purpose |
|---|---|
| **GFP bacteria, no cells** | bacterial autofluorescence + bleed-through into CH1/CH3 |
| **Dilution series of bacteria on a slide (no cells)** | proves the GFP signal is linear with dose — this *is* the calibration for the primary question |
| **GFP-only / PI-only single labels** | required before any bleed-through or colocalization claim |
| **Same-field re-imaging** | estimates imaging noise vs biological noise |

The guide lists *inadequate controls* and *mismatched imaging conditions* among the main
pitfalls of intensity work; the dilution-series linearity control is the one that makes the
"brightness ∝ number of bacteria" assumption defensible.

### If the Phase 1 controls do not exist yet — decision tree

Whether a killed-cell control exists is currently **unconfirmed** (§9 item 6), and the repo
contains only one metadata dump, so this cannot be settled from the data. Plan for both
branches — the point is that the *absence* of controls changes what you may claim, not whether
you can start:

| Situation | Threshold you may use | What you may claim |
|---|---|---|
| **Killed + healthy controls available** | fixed ADU, validated on the killed control; report FP rate / TP rate | "X % of nuclei are dead", with an error bar and a stated classifier performance. The full Phase 1 deliverable |
| **Healthy control only** | `mean_bg + k·SD_bg` from cell-free ROIs, `k` chosen so the healthy control's FP rate is acceptable (e.g. ≤ 2–5 %) | "X % of nuclei are **PI-positive above background**, versus Y % in the untreated baseline". Honest, and enough for a *relative* comparison between A/B/C |
| **No controls at all** | global 2-component fit on the **pooled** per-nucleus PI distribution (§6) | `frac_dead` **relative to the other fields in the same dataset only**. No absolute claim, no "are they really dead?" answer. Treat every number as provisional and label it as such in figures |

> In the last row you can still do something genuinely useful: the **visual audit** in §4
> Step 4 (mask + call overlaid on the composite, ~20 nuclei per field, borderline cases
> included) is a manual proxy for the missing positive control. If you can point at nuclei
> that are unambiguously dead by morphology — condensed, fragmented, or pyknotic Hoechst
> staining with a matching strong PI signal — you can score those fields by eye and compare
> the human call against the automatic one. That gives a *precision* estimate without any new
> sample, at the cost of some manual work. It is the cheapest route to a defensible Phase 1
> if no killed control can be produced.

> 🧪 **Cost of making the missing control.** A killed control is one coverslip: seed cells,
> kill half with 70 % ethanol or 0.1 % Triton X-100 for a few minutes, mix the two halves,
> fix, stain with Hoechst + PI exactly as the real samples, image a handful of fields in the
> same session. Because the two populations sit on **one slide** and are **mixed**, it
> controls for staining and imaging variation in a single sample, and it also gives you a
> known-mixture test set (e.g. 0 %, 25 %, 50 %, 100 % dead) to check that `frac_dead` is
> actually linear in the true dead fraction. That last check is what turns the classifier from
> plausible into validated.

---

## 6. Why per-image Otsu is wrong even in Phase 1

`make-composite_measure.ijm` uses `setAutoThreshold("Otsu")` on the red channel, per image.
Otsu picks the threshold that best splits *that image's* histogram into two classes. It has
no notion of "dead" — it only knows "there appear to be two brightness populations here".

**First, the fair point in Otsu's favour.** Since every field genuinely contains some dead
nuclei (§0), the red histogram is expected to be bimodal, so Otsu is not being forced to
invent a split out of a single peak — the premise is reasonable, and this is *not* the main
objection.

**The actual objection: Otsu's threshold is a function of the sample's own composition, so it
is not a fixed classifier.** Concretely:

1. **It moves with the biology.** A field with more dead nuclei has a larger bright component,
   which pulls the Otsu optimum upward. That suppresses exactly the difference you are trying
   to measure — the effect is absorbed into the threshold. Two fields with identical PI
   distributions *per nucleus* but different dead fractions get different thresholds.
2. **It is scale-relative, so it cannot be audited.** The number changes when you crop, when
   debris enters the frame, or when cell density changes. You cannot write "threshold = X ADU"
   in the methods, because X is different for every image.
3. **It fails at the extremes anyway.** If a field happens to be entirely live, Otsu splits
   the single peak near its middle and reports a spurious ~10–30 % "dead"; if entirely dead,
   it reports a large fraction *live*. Given the standing assumption this is rarer than it
   would otherwise be — but it is exactly the case a killed-cell positive control produces,
   so it will occur during validation.

Because of (1) and (2), Otsu cannot be rescued by "just using it consistently": consistent
*procedure* does not give a consistent *classifier*.

**Use instead** — in order of preference:

| Method | Threshold | When it is the right choice |
|---|---|---|
| **Ratio to background** | `pi_median > mean_bg + k·SD_bg` (equivalently `k × pi_bg`), `k` fixed | default while the pipeline is being validated; robust to field-to-field shifts in overall PI; same construct as the strategy doc's LoD |
| **Fixed ADU** | one absolute value for all images | once a killed-cell control defines it; the only fully auditable option |
| **Global bimodal fit** | fit a 2-component mixture (or Gaussian + exponential) to the **pooled** per-nucleus `pi_median` distribution from *all* images, take the crossing point | a data-driven threshold that is still *one* number for the whole experiment — a good compromise while no killed control exists |
| Per-image Otsu | per image | ❌ not for classification |

* ✅ Otsu is fine for: segmenting nuclei within one image, or exploring a histogram.
* ❌ Not fine for: any per-image classification whose result you will compare between images
  — whether that is a dead fraction (Phase 1) or a brightness/area comparison (Phase 2).

> 💡 **The pooled-mixture option is the practical bridge.** It keeps the objectivity of an
> automatic threshold while producing a single fixed cut-off, and it uses the fact that the
> dead subpopulation exists in every field. It assumes the *dead* population's brightness is
> shared across fields (reasonable — same dye, same concentration, same settings) while its
> *proportion* varies (that is the biology). Verify that assumption by plotting the pooled
> histogram per group: if the bright component sits at a different ADU in different groups,
> the pooled fit is invalid and you need the fixed-ADU or ratio route.

> ⚠️ Note the current macro also runs `Invert LUT` after `Convert to Mask`, so check which
> polarity the saved `...-redBinary.csv` is actually measuring — an inverted mask measures
> the *live* nuclei, which would silently flip the interpretation of the whole result.

---

## 7. Statistics and the unit of replication

This is where image analysis most often goes wrong
([Statistics](https://www.bioimagingguide.org/04_Data_presentation/Statistics.html)).

* **The experimental unit is the sample (the dilution group), not the cell.** Nuclei inside
  one field, and fields inside one sample, are *not* independent replicates. Pooling all
  nuclei and running a test on them is **pseudoreplication** — it inflates n and produces
  small p-values for effects that are not reproducible.
* **Report both levels**: per-nucleus distributions (for the effect size and the shape of
  the data) *and* per-sample means (n = number of biological replicates) for inference.
* **Test choice:**
  * n per group small (typical: 3 biological replicates) → **Kruskal–Wallis + Dunn's
    post-hoc**, or better, a **linear mixed-effects model** with `group` fixed and
    `sample`/`replicate` as a random effect.
  * Intensity data are usually right-skewed → **log-transform** (or use a
    generalised linear/log-normal model) before parametric testing.
  * Check normality (Shapiro–Wilk on residuals) and equal variance before choosing.
* **Batch / day effects: resolved; within-session drift is not.** All three dilutions were
  imaged in one session with identical settings, so day is not confounded with dilution and no
  `day` term is needed. Keep the check automated anyway — if a future batch is imaged on a
  different day, day and dilution become confounded and no statistical test can separate them.
  Laser/PMT **drift inside** the session is a separate threat and is only controlled by
  randomised acquisition order (§1); if the fields were acquired group-by-group, add
  acquisition time (or field order) as a covariate and check whether it explains as much
  variance as `group`.
* **Minimum replication:** ≥ 3 biological replicates per dilution, ≥ 5–10 fields per
  replicate, ≥ 50–100 nuclei per field (≈ 67 cells/field at this FOV, so 5 fields ≈ 300
  nuclei per replicate is realistic). Note that the trailing letter in the file name (e.g.
  `_D`) appears to mark **fields within a group**, which are technical sub-samples — they
  must be nested inside the sample, never counted as replicates.
  *Reconciliation with the strategy doc*, which asks for **8–15 FOVs per replicate**: the two
  numbers describe different regimes. That document images *bacteria-only* fields where a
  sparse high-dilution sample may contain a handful of bacteria, so field-to-field variance is
  enormous and only many FOVs tame it. Here every field contains ~67 nuclei, so the
  denominator is large and 5–10 fields is enough to estimate `frac_dead` per replicate.
  **But** if you later analyse the *sparse* GFP readout (low-dilution group, few bacteria per
  field) the strategy doc's 8–15 applies to that metric — the required number of FOVs is set
  by the sparsest readout you intend to quantify, not by the densest.
* **Nested design to encode in the CSV:** `group (A/B/C) → replicate → field → nucleus`.
  A mixed model with random intercepts for `replicate` and `field` handles this directly;
  the non-parametric fallback is to average up to the replicate first, then run
  Kruskal–Wallis on the replicate-level values.
* **Blinding:** assign group labels to the analysis script only *after* segmentation
  parameters are fixed.

### Phase 1 specifics: a proportion, and a classifier

* `frac_dead` is a **proportion of nuclei within a field** → analyse it on a suitable scale
  (logit or arcsine-root transform, or a binomial/beta-binomial GLM with `field` as the
  observation), not as a raw percentage in a t-test. The binomial noise at ~67 nuclei/field is
  `sqrt(p(1−p)/67)`: ±6 % at `p = 0.5`, but ±2.7 % at `p = 0.05` — and since baseline death is
  expected to be *low*, the relevant noise floor is a few percentage points, which is large
  compared with the differences you are likely to see.
* **Analyse relative to the baseline, not in absolute terms.** Because every field contains
  dead nuclei (§0), the quantity of interest is `frac_dead(treated) − frac_dead(baseline)` or
  the log-odds ratio, with the baseline's own field-to-field spread carried into the
  uncertainty. A mixed model with `group` fixed and `replicate`/`field` random does this
  automatically *provided the baseline condition is included as a level of `group`* — so
  include the uninfected control in the same run, not as a footnote.
* **Report classifier performance separately from the biology.** The Phase 1 deliverable is
  two numbers from the controls — false-positive rate (healthy cells) and true-positive rate
  (killed cells) — plus the `frac_dead` you measured in the real samples. Quoting a dead
  fraction without the false-positive rate is uninterpretable, and with no zero-death
  population in the dataset it is also *unfalsifiable*.
* **Report the threshold and its sensitivity** (`frac_dead` at `k = 2, 3, 5, 8`) so the
  reader can see whether the conclusion survives a different cut-off.
* In Phase 1 the three dilution groups are **not yet the comparison of interest** — the
  comparison is classifier-vs-controls. Do not run A-vs-B-vs-C tests on `frac_dead` until the
  classifier is validated, or you will be testing a threshold artefact.

---

## 8. Reporting rules

* Show composite images with **identical LUT min/max across all groups** — and state the
  values used. Different per-panel auto-scaling is the most common way a figure misleads.
* Always include a **scale bar** (0.6198 µm/px → e.g. 20 µm = 32 px) and state
  40×/0.95 NA, 12-bit, line-sequential, 3-frame averaging.
* State the background-subtraction method and the threshold values explicitly — and state
  them as **one number for the whole experiment**. If the threshold differs per image, say so
  and explain why the comparison is still valid (usually: it is not, see §6).
* State the **baseline death fraction** of the control condition, with its field-to-field
  spread, next to any `frac_dead` value. A dead fraction quoted without its baseline invites
  the reader to assume the floor is zero, which it is not (§0).
* Report the saturation check for every panel: fraction of pixels at **4095** *and* the
  99.9th-percentile value against the **3200 ADU** working ceiling.
* Report the **segmentation audit** (§4 Step 2a): precision and recall per group, the
  `probThresh` / `nmsThresh` / normalisation percentiles and area filter used, and the Fiji and
  StarDist versions. A per-nucleus readout is only as trustworthy as its denominator, and
  "we used StarDist" is not evidence that it worked on these images.
* Deposit the `.tif` files actually analysed, the `.oib` raw originals (or a per-file metadata
  dump from them), the per-nucleus CSV, and the macro version used. State in the methods which
  file the numbers came from and that the export was verified lossless (§2a).

---

## 9. Decisions and remaining open questions

**Decided (2026-12):**

| Topic | Decision | Consequence for the pipeline |
|---|---|---|
| Group labels | `sample-A`, `sample-B`, `sample-C` are the three dilutions | parse `sample-([ABC])` from the file name into a `group` column |
| Imaging session | all three dilutions imaged together, identical settings | no `day`/batch term needed; keep an automated settings-equality assertion |
| Extracellular bacteria | report **both** nucleus-associated and whole-field GFP | two CSVs (per-nucleus + per-field) and the `associated_fraction` diagnostic (§4, Step 5) — Phase 2 |
| Red (PI) channel | **binary dead/live only for now**; PI brightness deferred to Phase 2 | ratio-to-background or fixed ADU threshold validated on killed/healthy controls (§4, Step 4); keep `pi_median` in the CSV so Phase 2 needs no re-segmentation |
| Scope of the current work | validate the dead/live classifier; **no** cross-sample brightness comparison yet | most Phase 2 intensity rules are deferred (§0); threshold provenance and replication are not |
| Baseline death | **known and accepted: every field contains some dead nuclei** | no zero-death reference exists → the uninfected control is a *baseline*, not zero; report `frac_dead` relative to it; a global bimodal fit becomes a legitimate threshold option (§0, §6) |
| Z-stacks | none available — single plane only | the out-of-focus limitation below is accepted, not fixable |
| File format | **analysis runs on `.tif`; the `.oib` is also saved and is the raw original** | measure the TIFF, build the QC/provenance table from the `.oib`, verify the export is lossless before the first batch (§2a) |

**Still open:**

1. **`Ts-15m`** — is this a 15-minute infection, a treatment time, or a sample code? It is
   the only biological variable in the name whose meaning is not certain.
2. **Trailing `_D`** in the file name — a field/replicate letter within group C, or a
   fourth sub-sample? It determines whether `field` is a valid nesting level.
3. **Number of biological replicates per dilution** — how many independent preparations
   exist for each of A, B, C? This sets whether Kruskal–Wallis is even viable (needs ≥ 3 per
   group) or whether the result can only be descriptive.
4. **Dilution factors** — the actual numeric dilution behind A/B/C (e.g. 1:10 / 1:100 /
   1:1000). Needed to test *proportionality*, not just monotonic ordering. Write them into a
   sidecar `samples.csv` next to the images.
5. **Transmitted-light channel (CH4)** — keep as a morphology/confluence reference, or drop
   entirely? It costs file size but is useful for QC of focus and coverage.
6. **Phase 1 controls — do they exist?** *(Unconfirmed as of this revision — nobody in the
   project could say, and the repository contains only one `.oib` metadata dump, so it cannot
   be settled from the data.)* Is there a deliberately-killed sample (ethanol / Triton / heat)
   stained alongside the healthy one, and a no-PI or PI-only sample? Without a positive control
   the threshold can be made *consistent* but not *validated*, and "are the nuclei really dead?"
   stays unanswered. **§5 "If the Phase 1 controls do not exist yet" gives the decision tree for
   each case**, including the no-controls branch (pooled mixture fit + a manual morphological
   audit) and a one-coverslip recipe for producing a mixed live/killed control. Fastest way to
   answer this: list the file names in the acquisition folder (both `.tif` and `.oib`) — a
   control is normally
   visible in the `h-…/pi-…/sample-…` token pattern.
7. **TIFF export workflow — exactly how was the `.tif` produced?** (§2a) The options differ in
   what survives: Olympus/`docx`-style native export, Bio-Formats *save as OME-TIFF*, or a
   manual `File › Save As › Tiff`. Only the last two are safe for Phase 2, and only OME-TIFF
   keeps the PMT/laser tags. Concretely: name the exporter and settings, then run the
   bit-depth + min/max comparison against the `.oib` on ~5 files. Until this is known, the
   Phase 2 intensity numbers are provisional.
8. **Are the `.tif` and `.oib` in the same folder, and does `Process_Folder.ijm` see both?**
   With `suffix = .tif` it opens only the TIFFs, which is correct — but if a future batch
   changes the suffix to something looser, the same image could be processed twice from two
   files. Keep the raw `.oib` in a separate read-only folder from the `.tif` working set.
9. **Settings-equality assertion — where should it read from?** (§4 Step 0, §11)
   `Phase2_Measure.ijm` deliberately does **not** implement the "abort unless
   `PMTVoltage`/`ExcitationOutPutLevel`/`ZoomValue`/`IntegrationCount` match across all files"
   check, because those tags are not in the plain `.tif` (§2a). Two ways to close the gap:
   (a) export a per-file metadata dump from the `.oib` (or use OME-TIFF, which keeps the tags)
   and have the macro read it; or (b) maintain the four values as extra columns in
   `samples.csv` and assert on those. (b) is one afternoon of work and needs no exporter change;
   until then the only guard is the QC table, which catches the consequence (different means,
   different saturation) but not the cause.
10. **Segmentation audit — done yet?** (§4 Step 2a) Precision and recall of the StarDist masks
   on *these* images are unknown, and `n_nuclei` is the denominator of the primary Phase 2
   readout. The decisive question is not whether the segmentation is good but whether it is
   **equally** good in A, B and C. Needs ~15 fields scored by eye plus a `probThresh` 0.3 / 0.7
   re-run; until then every `*_per_nucleus` number carries an unquantified systematic.

**Accepted limitation — single plane.** `SizeZ = 1` samples only ~0.6–1 µm of a ~5–10 µm
thick epithelial cell, so bacteria above or below the nuclear plane are invisible and GFP
per nucleus is a *projection-limited* lower bound. This is acceptable as long as the same
z-reference was used for all groups (focus on the nuclei, or a fixed offset from the dish
bottom). State it explicitly in the methods; if the dilution groups were focused
differently, the comparison is invalid.

**Accepted limitation — background death cannot be attributed.** Some PI-positive nuclei will
be present in every field regardless of treatment (§0), and the classifier cannot tell *why*
a nucleus is PI-positive: mechanical/handling damage, apoptosis with secondary membrane
loss, fixation artefact, or genuinely dead cells all look the same in one red channel. So
Phase 1 can honestly report *"fraction PI-positive relative to baseline"*, not *"fraction
killed by the bacteria"*. State it that way. If the distinction matters later, the cheap
options are a morphology check (condensed/fragmented nuclei) or an Annexin V / TUNEL
counterstain in a future batch.

---

## 10. Relationship to [`imaging_and_processing_strategy.md`](./imaging_and_processing_strategy.md)

That document covers the **bacterial-suspension / dilution-series calibration** side of the
project (measure fluorescence of bacteria spotted without cells, prove the signal is
proportional to concentration, find the limit of detection and the saturation plateau).
This document covers the **cell-infection** side (BEAS-2B monolayer, per-nucleus readouts).
They are complementary and share the same non-negotiables: identical acquisition settings,
no measurement on processed pixels, background from cell-free regions, no pseudoreplication.

Full cross-check of every point the two documents share (performed against `metadata.txt`):

| Topic | `idea.md` | strategy doc | verdict |
|---|---|---|---|
| Saturation limit | was: "≈ 0 % of pixels at 4095" | §2A: keep brightest pixels **< 70–80 % of max** (< 3200 on 12-bit) | ❌ **conflict → fixed.** The strategy doc is right; the 4095-only test cannot see Analog-PMT compression. Now both limits are in §3 and §4 Step 1 |
| Threshold policy | per-image Otsu is invalid for anything compared between images (§6) | §3: "a **single fixed threshold** applied across all images" | ✅ agree — the strategy doc independently states the rule §6 argues for |
| Background | estimate in cell-free ROIs, subtract arithmetically | §3: same, from cell-free regions or matched blank | ✅ agree |
| Negative pixels | never clamp to 0 (positive bias, worst when sparse) | §3: "do **not** clip negative pixels to 0" | ✅ agree — but see the new **hardware-clipping** caveat: CH1's `AnalogPMTOffset = −1000` already clips at the uint16 floor before the file exists (§4 Step 1) |
| Rolling-ball background | unacceptable on measured data (31 µm ball ≈ a cell) | not addressed | ➕ `idea.md` adds this (macro-specific) |
| Flat-field | `Corr Bright OnOff = 0` → not applied; correct or restrict to centre | §2B/§3: acquire a flat-field reference, divide by it | ✅ agree; `idea.md` now lists the flat-field **control** in §5 |
| Dark frame | absent | §2B: recommended (camera pedestal) | ➕ **gap → fixed** in §5 |
| Segmentation vs measurement | keep separate; segment on blue, measure red/green | §3: keep segmentation and quantification separate | ✅ agree |
| Segmentation **validation** | the segmenter must be audited per group before a per-nucleus denominator is trusted (§4 Step 2a) | §3: segmentation is "optional mask generation", not validated | ➕ **gap → fixed.** Optional where the metric is whole-field intensity, but not where `n_nuclei` divides the readout |
| LoD | ratio-to-background `k × pi_bg` | §5: `LoD = Mean_blank + 3·SD_blank` | 🔄 **same construct, now merged** — §4 Step 4 expresses the cut-off as `mean_bg + k·SD_bg` so `k` inherits the LoD's meaning |
| Randomised order | absent | §2C: interleave samples/dilutions | ➕ **gap → fixed** in §1 and §7 |
| FOVs per replicate | 5–10 fields | §2C: 8–15 FOVs for sparse high dilutions | 🔄 **reconciled** in §7 — different regimes; the sparsest readout sets the number |
| ≥ 3 biological replicates | §7 | §2C | ✅ agree |
| Pseudoreplication | §7, nested mixed model | §5: FOVs are technical sub-samples | ✅ agree |
| 95 % CIs / report uncertainty | §8 | §5 | ✅ agree |
| "Object Count", "Mean Intensity per Bacterium" | not applicable to infection data | §4 lists them unqualified | ❌ **conflict → qualified in the strategy doc** (1.61 px/bacterium at 0.6198 µm/px makes per-bacterium metrics meaningless there) |
| Dilution-response slope / linearity | §4 Step 1 "Linearity" check, §5 dilution-series control | §5: plot dilution curves, compare slopes in the dynamic range | ✅ agree; the strategy doc is the more detailed procedure — follow it for the calibration experiment |
| File format | analysis runs on `.tif`, `.oib` also saved as the raw original; QC/provenance table must come from the `.oib` (§2a) | §3 Golden Rule: "never overwrite raw images (`.oib`, `.tif`)" | 🔄 **complementary.** The Golden Rule treats the two as equivalent; they are not — the `.oib` holds the PMT/laser tags a plain TIFF drops. `idea.md` §2a now assigns the roles and adds a lossless-export check |

One point needed reconciling in the other direction: the strategy document lists **Object
Count** and per-bacterium segmentation as metrics. That is achievable for a *bacteria-only*
dilution series imaged at low magnification over a large area, but **not** for the
cell-infection data analysed here — at 0.6198 µm/px a bacterium is 1.6 px (§3). So: object
counting belongs to the calibration experiment, intensity metrics belong to the infection
experiment.

---

## 11. Suggested concrete changes to the existing macros

### Phase 1 — do these now

> 🧩 **Ordering matters.** A *fixed* threshold cannot be computed from a single image — it
> needs the pooled per-nucleus PI distribution of the whole batch (or a control image). So the
> natural Phase 1 workflow is two passes: **pass 1** segments and exports raw per-nucleus PI
> values for every image, **pass 2** (a short script, not the macro) picks the threshold from
> the pooled distribution and writes the `pi_positive` / `frac_dead` columns. This also means
> re-choosing the threshold never costs another StarDist run.

| Macro | Change |
|---|---|
| [`make-composite_measure.ijm`](./make-composite_measure.ijm) | Handle **4** slices (drop `TD1`); measure the **raw** red channel per nucleus (`pi_median`, `pi_mean`, `pi_max`) *and* the binary call, so the threshold can be re-chosen without re-segmenting; replace `setAutoThreshold("Otsu")` with a **fixed threshold passed in as a `#@` parameter** (ratio-to-background or absolute ADU); verify the `Invert LUT` polarity; add `Set Scale` (0.6198 µm/px); add a saturation check at 4095; emit one long-format CSV with `condition`, `group`, `replicate`, `field`, `pi_positive` columns |
| [`Process_Folder.ijm`](./Process_Folder.ijm) | Same fixes; parse `sample-([ABC])` from the file name into a `group` column (plus a trailing field letter); make the hard-coded output path (`E:/01_PROJEKTY/12_bia_tibor/20261201/20261201/`) a `#@ File` parameter; add a `#@` threshold parameter; write a per-field summary (`n_nuclei`, `n_dead`, `frac_dead`) alongside the per-nucleus table. Since it already loops over a whole folder, it is the right place to **accumulate all per-nucleus PI values and derive one global threshold** |
| [`make-composit.ijm`](./make-composit.ijm) | Fine as a preview tool; add a note that the 4th slice is ignored |
| all three | They key on `<base>-0001/-0002/-0003`, which is produced by the **exporter**, not by the data (§2a). Confirm the slice names once on the real `.oib` → `.tif` export and freeze that export workflow. Keep `suffix = .tif` and store the raw `.oib` in a separate read-only folder so no batch ever picks up both copies of the same image |

### Phase 2 — implemented

The Phase 2 spec (§4 Step 5) is now implemented as a **pair** of macros, split so that the
expensive pixel pass runs once and the arithmetic can be re-run freely:

| Macro | Docs | What it covers from this document |
|---|---|---|
| [`Phase2_Measure.ijm`](./Phase2_Measure.ijm) | [`Phase2_Measure.md`](./Phase2_Measure.md) | Step 1 QC gate (saturation at 4095 / working ceiling 3200), Step 3 background in cell-free ROIs, raw per-nucleus GFP + PI statistics, whole-field statistics, nuclear area fraction, **one pooled global GFP threshold** (§6), `samples.csv` sidecar (§7) |
| [`Phase2_Report.ijm`](./Phase2_Report.ijm) | [`Phase2_Report.md`](./Phase2_Report.md) | Arithmetic background subtraction with **no clamping of negatives**, `associated_fraction` + extracellular split (Step 5), group summary, Welch tests in log space with CI, replicate / pseudoreplication check (§7), PI-compression check (§8) |

Status of the four original bullet points:

* ✅ `Subtract Background rolling=50` is **absent** from both new macros — background is measured in
  cell-free ROIs (3–5 random discs per image per channel, screened against the segmented nuclei)
  and subtracted arithmetically downstream. Negatives are kept.
* ✅ Whole-field GFP measurements and `associated_fraction` are in, together with
  `extracellular_gfp_net_per_um2`, so a settling/adhesion artefact cannot masquerade as infection.
* ⚠️ Partially done: numeric group/condition/replicate come from `samples.csv`, and the QC table
  reports saturation and whole-field means per image. The **settings-equality assertion is not
  implemented** — `PMTVoltage`/`ExcitationOutPutLevel`/`ZoomValue`/`IntegrationCount` are not in the
  plain `.tif` (§2a), so the check needs the `.oib` metadata dump or a sidecar. Tracked in §9.
* ✅ PI is re-opened as brightness, guarded: the report refuses to treat PI medians as measurements
  if any kept field exceeds the 3200 ADU working ceiling.

Deliberately **not** changed: the three original macros. The Phase 2 work is additive, so the
Phase 1 discussion above is still open and the 3-slice convention issue (§2, §2a) is still live.

See the companion docs [`make-composite_measure.md`](./make-composite_measure.md),
[`Process_Folder.md`](./Process_Folder.md) and [`make-composit.md`](./make-composit.md)
for a line-by-line description of what the current macros do.
