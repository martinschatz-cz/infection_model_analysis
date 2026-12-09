# Fluorescence Microscopy Imaging and Processing Strategy
**Goal:** Quantitatively compare fluorescence brightness across **3 bacterial samples** prepared across a **dilution series**, verifying whether brightness increases proportionally with bacterial concentration.

> **Scope.** This document is the *calibration* protocol: bacteria spotted **without cells**, imaged
> over a large area so that individual bacteria or clusters can be segmented. The companion
> document [idea.md](./idea.md) covers the **cell-infection** experiment (BEAS-2B monolayer,
> Hoechst/PI/GFP, per-nucleus readouts) and is authoritative there — at the infection
> magnification (40×, 0.62 µm/px) bacteria are ~1.6 px, so the object-level metrics in §4 below
> do not apply to it. The two documents were cross-checked against `metadata.txt`; the shared
> rules (fixed threshold across all images, no clipping of negatives, background from cell-free
> regions, randomised acquisition order, no pseudoreplication) are identical, and the
> reconciliation table is in [idea.md](./idea.md) §10.

---

## 1. Core Principle: When Does Brightness Equal More Bacteria?

Total fluorescence intensity scales linearly with bacterial count **only within a validated linear dynamic range** and under three assumptions:
1. **Per-cell fluorescence is comparable** (similar cell size, fluorophore expression/staining efficiency, and physiological state across samples and dilutions).
2. **No detector saturation** occurs at high bacterial concentrations.
3. **Background and autofluorescence are controlled** so low-concentration dilutions are distinguishable from the noise floor.

At very high concentrations, crowding, overlapping cells, self-shading, or out-of-focus light can cause the signal to plateau.

---

## 2. Microscope Acquisition Protocol

### A. Lock All Microscope Settings
Use **identical hardware and software settings** across all 3 samples, all dilutions, and all controls:
* **Excitation:** Fixed laser/LED power and excitation filter.
* **Emission & Camera:** Fixed emission filter, exposure time, camera gain/analog gain, and binning ($1 \times 1$).
* **Focus & Z-position:** Fixed focal plane (or identical z-stack step size and range).
* **Calibrate exposure on the brightest sample first:** Set exposure time so the brightest pixels stay comfortably below detector saturation (e.g., $< 70\text{--}80\%$ of max bit depth: $< 3200$ on 12-bit or $< 50000$ on 16-bit). Never use "Auto-Exposure" or "Auto-Gain."

### B. Essential Controls
Acquire images of the following under the exact same settings:
1. **Dark frame (optional/recommended):** Shutter closed or zero illumination to measure camera baseline offset (pedestal).
2. **Blank / Media-only control:** Cell-free buffer, medium, or agar pad on the same slide/plate type to measure background fluorescence.
3. **Unstained / Non-fluorescent bacterial control (if applicable):** Evaluates intrinsic cellular autofluorescence at matched dilutions.
4. **Flat-field reference (if illumination is uneven):** Uniform fluorescent slide or dye solution to map vignetting across the field of view (FOV).

### C. Experimental & Imaging Workflow
* **Standardize sample settling/incubation time:** Bacteria in liquid suspension drift or settle onto the coverslip over time. Wait a fixed number of minutes after loading before imaging each well/slide.
* **Focus without photobleaching:** Focus using transmitted light (brightfield/phase contrast) first, then switch to fluorescence for a single snapshot.
* **Randomize acquisition order:** Interleave samples and dilutions (rather than imaging Sample 1 completely, then Sample 2, then Sample 3) to prevent time-dependent drift, temperature changes, or photobleaching from biasing one sample.
* **Capture multiple FOVs per dilution:**
  * High dilutions (sparse bacteria) have high field-to-field variance—collect more FOVs (e.g., $8\text{--}15$ FOVs per replicate).
  * Collect at least **3 independent biological/experimental replicates** (separate dilution series preparations), not just multiple FOVs from one well.

---

## 3. Image Processing Pipeline

**Golden Rule:** Never overwrite raw images (`.oib`, `.tif`). Keep raw files read-only and apply the exact same scripted pipeline to every image.

> **The two formats are not equivalent.** In this project the analysis runs on **`.tif`** working copies while the Olympus **`.oib`** is saved alongside as the raw original. The `.oib` is the record of the *measurement* (PMT voltage, laser transmittance, gain/offset, sequential mode); a plain TIFF export usually drops those tags. So: verify the TIFF is a lossless 16-bit copy of its `.oib` (same bit depth, same min/max per channel) before measuring, and build the settings-equality check from the `.oib` — a TIFF-only check can "pass" having compared nothing. Prefer **OME-TIFF** as the export target. Details in [idea.md](./idea.md) §2a.

### Step 1: Metadata & Integrity Check
* Verify bit depth, pixel size ($\mu\text{m/px}$), channel order, and exposure time are identical across all files.
* Flag and inspect any images containing saturated pixels (`pixel_value == max_bit_depth`).

### Step 2: Illumination & Background Correction
1. **Camera Offset & Flat-Field Correction (if uneven illumination exists):**
   $$I_{\text{corrected}}(x, y) = \frac{I_{\text{raw}}(x, y) - I_{\text{dark}}(x, y)}{I_{\text{flat}}(x, y) - I_{\text{dark}}(x, y)} \times \overline{(I_{\text{flat}} - I_{\text{dark}})}$$
   *(If illumination is uniform across the FOV, skip flat-field division and proceed directly to background subtraction.)*
2. **Background Subtraction:**
   * Estimate background intensity ($B$) from cell-free regions in each image (or from matched blank-media control images using the exact same ROI size).
   * Subtract background:
     $$I_{\text{net}}(x, y) = I_{\text{corrected}}(x, y) - B$$
   * **Do not clip negative pixels to `0` before computing FOV means:** Background noise fluctuates slightly above and below zero around $B$. Clamping negative values to `0` introduces an artificial positive bias in high-dilution (mostly empty) images.

### Step 3: Denoising (Segmentation vs. Quantification)
Separate **image segmentation** from **intensity measurement**:
* **For Quantification:** Use **unsmoothed** $I_{\text{net}}(x, y)$ (or at most single-pixel hot-pixel removal via a $3 \times 3$ median filter if camera hot pixels are present). Avoid large Gaussian or rolling-ball filters directly on quantified intensities, as they smear flux and alter integrated brightness.
* **For Segmentation (optional mask generation):** If isolating individual bacteria from background, create a temporary smoothed copy (e.g., light Gaussian blur $\sigma = 1.0\text{--}1.5\text{ px}$), generate a binary bacterial mask using a **single fixed threshold** applied across all images, and map that mask back onto the **unsmoothed** $I_{\text{net}}(x, y)$ to measure intensity.

---

## 4. Quantitative Metrics to Extract

Extract both **field-level** and **object-level** metrics for every FOV so you can distinguish bacterial abundance from per-cell brightness:

| Metric | Formula / Definition | What It Tells You |
| :--- | :--- | :--- |
| **Net Integrated FOV Intensity** | $\sum_{x,y} I_{\text{net}}(x, y)$ | Total fluorescence in the FOV; directly proportional to total bacterial load in the linear regime. |
| **Net Mean FOV Intensity** | $\frac{1}{N_{\text{pixels}}} \sum_{x,y} I_{\text{net}}(x, y)$ | Area-normalized bulk brightness per FOV. |
| **Bacterial Area Fraction (%)** | $\frac{N_{\text{mask pixels}}}{N_{\text{total pixels}}} \times 100$ | Fraction of the FOV occupied by bacteria (proxy for cell density). |
| **Object Count** | Number of segmented bacteria/clusters | Direct count (accurate at low-to-moderate dilutions before cells overlap). ⚠️ **Calibration experiment only** — requires bacteria to be resolved, i.e. several pixels per bacterium. Not usable on the cell-infection images (40×/0.62 µm per px → a 1 µm bacterium is 1.6 px); see [idea.md](./idea.md) §3 |
| **Mean Intensity per Bacterium** | $\frac{\sum_{(x,y) \in \text{mask}} I_{\text{net}}(x, y)}{N_{\text{mask pixels}}}$ | Checks whether individual bacteria have the same brightness across the 3 samples. ⚠️ Same caveat as Object Count: it presupposes that individual bacteria can be segmented, which the infection data does not allow |

---

## 5. Quality Control & Statistical Comparison

1. **Plot Dilution Curves First:**
   * Plot **Net Integrated Intensity** (and **Bacterial Area Fraction**) vs. **Relative Concentration / Dilution Factor** on both linear and log-log scales for each of the 3 samples.
   * Identify the **Limit of Detection (LoD)** ($\text{Mean}_{\text{blank}} + 3 \times \text{SD}_{\text{blank}}$) and the **upper saturation plateau**. Restrict linear slope comparisons to the dynamic range between LoD and saturation.
2. **Avoid Pseudo-Replication:**
   * Multiple FOVs from the same well/slide are **technical sub-samples**, not independent replicates.
   * Aggregate FOVs per replicate well/experiment (or use a linear mixed-effects model with replicate/well as a random effect) before running statistical tests comparing the 3 samples.
3. **Compare Samples:**
   * Compare **dilution-response slopes** (fluorescence per unit dilution) and **matched-dilution net intensities** across the 3 samples, reporting effect sizes with $95\%$ confidence intervals alongside $p$-values.