# `Phase2_Measure.ijm` — Phase 2 step 1: batch brightness measurement

[Phase2_Measure.ijm](./Phase2_Measure.ijm) is the **pixel-touching half of Phase 2**: it walks a folder, segments nuclei, and writes
one row per nucleus and one row per image into plain CSV files. It measures. It does not classify, normalise, or test anything —
that is [Phase2_Report.ijm](./Phase2_Report.ijm)'s job, and separating the two is deliberate (see
[idea.md §4 Step 5](./idea.md)).

Design document: [idea.md](./idea.md), §4 *Step 5*, §3 *what the numbers say*, §11 *macro changes*.

---

## Where this sits in the project

| Phase | Question | Tool |
|---|---|---|
| 1 | *Are these nuclei really dead?* — one fixed PI threshold, decided once for the whole experiment | `Process_Folder.ijm` (existing), `idea.md` §4 Step 4 |
| **2 (this macro)** | *How bright is the GFP per nucleus, and does it differ between the three dilutions?* | `Phase2_Measure.ijm` → `Phase2_Report.ijm` |

Phase 1 is **not** repeated here. This macro never thresholds the red channel and never calls a nucleus dead.

## The four rules this macro exists to enforce

These come from [idea.md §3](./idea.md). Each one is the reason a piece of obvious ImageJ practice is *absent* from this macro.

1. **Measure raw pixels.** There is no `Subtract Background...` and no rolling ball anywhere in this file, even though
   `Process_Folder.ijm` and `make-composite_measure.ijm` both use `rolling=50`. At 0.6198 µm/px that ball is 31 µm wide ≈ one
   nucleus, so it subtracts the cell itself — and it subtracts a *different* amount from a sparse field than from a dense one,
   which is exactly the contrast being measured.
2. **Background is measured per image, inside that image, on cell-free regions**, and written into every row. The subtraction is
   done downstream, arithmetically, so it can be redone later without re-opening a single pixel.
3. **Nothing is clipped and nothing is clamped at zero.** Saturation is *reported* (`phase2_qc.csv`), never silently fixed.
   Negatives produced by background subtraction are kept by the report macro.
4. **Green and red are never compared to each other.** They are measured side by side, in separate columns, on the same ROIs.
   Laser powers differ by ~7× (488 nm 20 %, 561 nm 7 %, 405 nm 3 %), so a green/red intensity ratio carries no information.

## Prerequisites

* Fiji with **StarDist 2D** (the same plugin `Process_Folder.ijm` uses). With `useStarDist = false` the nuclei are found by an Otsu
  threshold on the nuclei channel — that is a fallback for **segmentation only** and must not be reused for the Phase 1 dead/live
  call ([idea.md §6](./idea.md) explains why a per-image threshold is fatal there).
* Input files are the **`.tif` working copies** exported from the Olympus `.oib` originals; the `.oib` stays the raw record
  ([idea.md §2a](./idea.md)). Keep the `.oib` files out of the input tree so nothing is measured twice.
* Before trusting any group comparison, the StarDist masks need a **manual audit** — precision and recall scored per group on ~15
  fields, plus a `probThresh` 0.3 / 0.7 re-run ([idea.md §4 Step 2a](./idea.md)). The macro cannot do this for you, and `n_nuclei`
  is the denominator of the main readout, so an unvalidated segmentation is an unquantified systematic in every `*_per_nucleus`
  column.

## How to run it

Because of the `#@` lines this is a **Script Mode** script, not a plain macro:

1. Fiji → *Plugins > New > Script…* (or *Automate > Custom Script*), language **ImageJ Macro**.
2. Load `Phase2_Measure.ijm`.
3. Fill the dialog and press **OK**. *Plugins > Macros > Run…* would ignore the parameters.

Run `Phase2_Measure.ijm` first, then point `Phase2_Report.ijm` at the **same output folder**.

## Parameters

| Parameter | Type | Default | Meaning |
|---|---|---|---|
| `inputDir` | `File`, `directory` | — | Root folder, scanned recursively |
| `outputDir` | `File`, `directory` | — | Where the CSVs and the log go |
| `suffix` | `String` | `.tif` | Filename filter |
| `channelOrder` | `String` | `1,2,3` | Slice numbers of **nuclei, GFP, PI**. Slice 4 (`TD1` transmitted light) is never selected and is discarded |
| `pixelSize` | `Number` | `0.6198` | µm/px, from `metadata.txt` |
| `satCeiling` | `Number` | `4095` | ADC ceiling (12-bit) |
| `workCeiling` | `Number` | `3200` | Working ceiling — above this the signal is considered compressed, not linear |
| `kLoD` | `Number` | `3` | k in `LoD = bg_mean + k·bg_sd` |
| `bgDiam` | `Number` | `25` | Background disc diameter, µm (≈ 40 px) |
| `nBgRois` | `Number` | `5` | Background discs per image per channel (spec: 3–5) |
| `minArea` / `maxArea` | `Number` | `20` / `4000` | Nucleus area filter, µm² (52 px / 10 413 px). Only used by the Otsu fallback |
| `useStarDist` | `Boolean` | `true` | Segmentation method |
| `batchMode` | `Boolean` | `false` | `true` → `setBatchMode(true)`, no windows |

## Optional `samples.csv` sidecar

Put a `samples.csv` **in the input directory** to supply the metadata the pixels cannot know:

```csv
file,group,condition,replicate
2024-01-15_sample-A_01_D.tif,A,1:100,donor-1
2024-01-15_sample-B_01_D.tif,B,1:200,donor-1
```

`file` is matched as a case-insensitive substring of the image filename, so a shorter key works. Without the sidecar:

* `group` is guessed from a `sample-X` token in the name, else `unknown`;
* `condition` is `na`;
* `replicate` falls back to the trailing `_X` field letter (`field-D`). **That is a proxy, not a replicate.** The replicate is the
  unit of inference ([idea.md §7](./idea.md)) and cannot be recovered from a filename unless you genuinely imaged exactly one field
  per well.

You do not have to type this file by hand. [Make_Samples_Csv.ijm](./Make_Samples_Csv.ijm) walks the same folder and writes it from
the file names — `group` is filled in, `condition` and `replicate` are written as `na` because they are not in the name. Run it
first, then hand-edit those two columns. See [Make_Samples_Csv.md](./Make_Samples_Csv.md).

## Outputs

All in `outputDir`.

| File | Rows | Content |
|---|---|---|
| `phase2_per_nucleus.csv` | one per nucleus | area + GFP and PI statistics + that image's background |
| `phase2_per_field.csv` | one per image | whole-field statistics, nuclear area fraction, background, global LoD |
| `phase2_qc.csv` | one per image × channel | max, median, fraction at ADC ceiling, fraction above working ceiling, mean, sd |
| `phase2_global.csv` | key/value | pooled background, global GFP LoD, the settings actually used |
| `phase2_measure_log.txt` | text | per-image progress + every QC warning |

### `phase2_per_nucleus.csv` (20 columns)

| Column | Meaning |
|---|---|
| `image, group, condition, replicate, field` | from `samples.csv` if present, else guessed |
| `roi_index` | index in the ROI manager, 0-based — ties the row back to a nucleus |
| `nuc_area_um2`, `nuc_area_px` | nucleus area; `px` is what background subtraction needs (background is per pixel) |
| `gfp_mean, gfp_median, gfp_intden, gfp_max` | **raw** ADU on the GFP channel, inside the nucleus |
| `pi_mean, pi_median, pi_intden, pi_max` | same on the PI channel |
| `bg_gfp_mean, bg_gfp_sd, bg_pi_mean, bg_pi_sd` | that image's cell-free background; `sd` is the spread **between** discs |

No column is background-corrected. `net = value − bg_mean` is done in the report macro.

### `phase2_per_field.csv` (25 columns)

`image, group, condition, replicate, field, n_nuclei, fov_area_um2`, then for each channel
`fov_<ch>_mean, _median, _sd, _max, _intden`, then `nuclei_area_fraction`, then
`bg_gfp_mean, bg_gfp_sd, bg_pi_mean, bg_pi_sd, n_bg_rois`, and finally the two columns appended after the loop:
`gfp_lod` (the single global threshold) and `gfp_areafraction_global` (fraction of field pixels above it).

### `phase2_qc.csv` (12 columns)

`image, channel, max, median, frac_at_ceiling, frac_above_work, mean, sd, n_bg_rois, bg_mean, bg_sd, n_nuclei`.
Channels are `nuclei`, `gfp`, `pi`, plus `gfp_bg` and `pi_bg` rows that carry the background numbers. Unused cells are `na`.

## Step-by-step

### 1. Parameters, output paths, headers

The `#@` annotations generate the dialog. The five output files are deleted and the three CSV headers written, so a run never
appends to a previous run's results. The output folder must already exist — `File.append` creates a file but not a directory, so
the macro stops with a readable message rather than a raw I/O error.

`NBINS = floor(satCeiling) + 1` — one histogram bin per integer ADU value, which is what makes the median and the saturation
fractions exact counts rather than estimates.

### 2. Read `samples.csv` if it exists

Loaded into four parallel arrays. Absent → a line in the log saying the metadata will be guessed.

### 3. Walk the folder

```java
function processFolder(dir) {
    var list, j, p;
    list = Array.sort(getFileList(dir));
    for (j = 0; j < list.length; j++) {
        p = dir + File.separator + list[j];
        if (File.isDirectory(p)) processFolder(p);
        else if (sEndsWith(list[j], suffix)) measureFile(p, list[j]);
    }
}
```

Same shape as `Process_Folder.ijm`. `processFolder` is recursive, so every variable it uses is declared `var` — the macro language
has **no block scoping**, and a loop counter left undeclared would be silently rewound by every helper called inside the loop.

### 4. Split the stack into channels

```java
close("*");
open(path);
run("Stack to Images");
tNuc = base + "-00" + CH_NUC;   // etc.
```

`Stack to Images` names the slices `<base>-0001`, `<base>-0002`, … — the naming `Process_Folder.ijm` already relies on. If any of
the three requested channels is missing, the image is skipped with a message naming `nSlices`. `SizeC = 4` in this dataset, so the
fourth slice (brightfield) is simply never selected.

### 5. Calibrate

`Set Scale... distance=1 known=<pixelSize> unit=um` on each of the three channels, so `Area` comes back in µm² and nothing leaves
the macro in uncalibrated pixels. Note that `Set Scale` does **not** change intensity values, and `RawIntDen` is scale-invariant
while `IntDen` is not — which is why `raw` is in the measurement list and `RawIntDen` is what is read.

### 6. Whole-field QC and statistics, from the histogram

`histStats(title)` selects the whole frame and calls `getHistogram` once, then derives **everything** from that one array: mean,
SD, min, max, exact median, integrated density, fraction at the ADC ceiling, fraction above the working ceiling. One API call
instead of several with version-dependent argument lists.

The real signature is `getHistogram(values, counts, nBins[, histMin, histMax])` — the first argument is the array of bin *values*
(or `0` to discard it), the second is the array of *counts*. The call is therefore
`getHistogram(0, hist, NBINS, 0, satCeiling)` for 16-bit data and `getHistogram(0, hist, 256)` for 8-bit (passing an explicit
range on an 8-bit image is a hard error in ImageJ).

Passing the range explicitly is what makes the arithmetic work: ImageJ computes `binSize = (histMax - histMin + 1) / nBins` and
puts pixel value *v* in bin `(v - histMin) / binSize`. With `histMin = 0`, `histMax = satCeiling` and `NBINS = satCeiling + 1`
that gives `binSize = 1`, so **bin index == ADU**, which is what `i * hist[i]`, `i >= satCeiling`, `i > workCeiling` and the
median walk all rely on. Without the explicit range ImageJ would use the image's own min..max, the bin width would vary per
image, and every one of those numbers would be wrong.

One consequence to be aware of: values above `histMax` are not counted, so `hsTotal` (used as the FOV area) excludes pixels
brighter than `satCeiling`. Harmless for 12-bit data acquired under the documented settings; for genuinely 16-bit input raise
`satCeiling` to 65535.

Two warnings are logged when they fire:

* `> 0.1 %` of pixels at the ADC ceiling → hard saturation;
* `> 5 %` above the working ceiling → compressed, non-linear, and the group comparison is suspect.

The QC line is written for the nuclei channel, the GFP channel and the PI channel. The GFP histogram is kept in memory
(`gfpHist`) for step 11.

### 7. Segment nuclei

StarDist is called with exactly the arguments `Process_Folder.ijm` uses (`Versatile (fluorescent nuclei)`, `normalizeInput true`,
`percentileBottom 1.0`, `percentileTop 99.8`, `probThresh 0.5`, `nmsThresh 0.25`, `outputType Both`, `nTiles 1`,
`excludeBoundary 2`), so the two phases segment nuclei identically and results stay comparable. These values are hard-coded rather
than parameters on purpose — tuning them per run is how a batch stops being comparable. If you change them, change them for the
whole experiment and re-run the audit in [idea.md §4 Step 2a](./idea.md).

`outputType Both` also produces a label image. Its window title is not reliably `Label Image` (it is often `Label Image (titled)`
or gets a numeric suffix), so `findLabelWindow()` scans `getList("window.titles")` instead of assuming.

The **nuclear area fraction** is computed from that label image's histogram: `labelled = pixels with value > 0`, divided by all
pixels. It is *not* `mean/max` — a label image holds 1…N, so its mean is a weighted jumble of label numbers, not a coverage.

An image with zero nuclei is skipped and logged.

### 8. Cell-free background ROIs

`findBackgroundRois()` drops `nBgRois` discs of `bgDiam` µm at random positions that

* lie fully inside the frame,
* touch no nucleus, and
* do not overlap each other.

"Touches no nucleus" is tested against the **bounding boxes of the ROIs the segmenter actually produced**, so *cell-free* means
"the segmenter found nothing here", not "I hope nothing is here". Bounding boxes are deliberately conservative — a round nucleus
inside a square box pushes the discs slightly further out than the strict minimum, which is the safe direction. (Pixel-level
testing was avoided because `getPixel(x, y)` is 8-bit only and the StarDist label image is 16-bit.)

Then, per channel, each disc is **re-drawn on that channel** before measuring: in ImageJ a selection belongs to one image, so a
disc drawn on CH1 does not exist on CH2. `bgStat(title, 1)` returns the mean of the discs, `bgStat(title, 2)` the **SD between
discs** — the latter is how far the background estimate itself could move, and it feeds the limit of detection.

If fewer discs than requested could be placed, that is logged. If **none** could be placed, the background is `NaN` and the report
macro treats the image as a QC failure. There is deliberately no fallback to "just use the image mean": that mixes the cells into
their own background and flatters the sparsest group the most.

### 9. Per-nucleus measurement

```java
run("Set Measurements...", "area mean min max median integrated raw stack display redirect=None decimal=4");
run("Clear Results");
selectWindow(tGfp);  roiManager("Measure");   // read GFP columns
run("Clear Results");
selectWindow(tPi);   roiManager("Measure");   // read PI columns
```

`roiManager("Measure")` **appends** to the Results table, hence the `Clear Results` between channels. Every value is read back with
`getResult("<heading>", row)` — by column **name**, so a change in ImageJ's column order cannot silently corrupt the output.
`RawIntDen` is used where available; `intdenOf()` falls back to `mean × area` if a build does not offer it.

### 10. Per-field row

Assembled and **kept in memory**, not written yet, because the global threshold is not known until every image has been seen.

### 11. Pooled global GFP threshold, then write the field table

```java
pooledBgMean = mean of per-image bg_gfp_mean
pooledBgSd   = mean of per-image bg_gfp_sd
gfp_lod      = pooledBgMean + kLoD * pooledBgSd
```

**One threshold for the whole experiment.** A per-image Otsu is a function of that image's own composition, so it quietly removes
the very difference being measured ([idea.md §6](./idea.md)).

`gfp_areafraction_global` is then computed from each image's saved GFP histogram — the exact count of pixels above that single
threshold, divided by the pixel count. Not reconstructed from mean and SD.

`phase2_global.csv` records the pooled values, `kLoD`, pixel size, both ceilings, the channel order and the image count, so a run
is reproducible from its own output. Its `note` row warns that `pooled_bg_gfp_sd` is a *mean of per-image SDs*; for a per-field
limit of detection, use that field's own `bg_gfp_sd`.

## Caveats and known limitations

* **The settings-equality assertion is not implemented.** [idea.md §4 Step 0](./idea.md) requires that `PMTVoltage`,
  `ExcitationOutPutLevel`, `ZoomValue` and `IntegrationCount` be identical across all files before anything is compared. Those tags
  are **not present in the plain `.tif`** ([idea.md §2a](./idea.md)), so the check needs the `.oib` metadata dump or a sidecar. Until
  that exists, the QC table is the only guard: if the settings differed, the whole-field means and the saturation fractions are
  where it shows up. Tracked as an open question in [idea.md §9](./idea.md).
* **Random background discs are not seeded.** Re-running gives slightly different background values. That is honest — it is the
  real sampling variability of the estimate — but it means `bg_*` columns are not bit-reproducible. Compare `bg_gfp_sd` between
  runs before worrying about a small shift.
* **The trailing `_X` letter is used as a replicate proxy** when there is no `samples.csv`. Write the sidecar.
* **The Otsu fallback changes the segmentation**, and therefore the areas and the background placement. Results from
  `useStarDist=false` are not interchangeable with StarDist results.
* **The segmentation itself is unvalidated on these images.** StarDist is the right segmenter and is used with the same arguments
  as `Process_Folder.ijm`, but "pretrained and generally reliable" is not evidence that it works on *this* dataset, and this macro
  puts `n_nuclei` in the denominator of its own primary readout (`gfp_*_net_per_nucleus` in the report). A systematic recall loss
  inflates the per-nucleus value by the same proportion — harmless only if it is identical in all three groups, which is exactly
  what has not been checked. The audit and the `probThresh` sensitivity check are specified in
  [idea.md §4 Step 2a](./idea.md); nothing in this macro performs them, because counting missed nuclei by eye cannot be automated.
  Two related consequences of the same fact:

  * `net = intden − bg_mean × nuc_area_px` means any systematic difference in **mask size** between groups (e.g. smaller condensed
    nuclei) becomes a per-group bias in the background term;
  * `normalizeInput true` with `percentileBottom 1.0` / `percentileTop 99.8` normalises **per image**, so detection depends on each
    image's own histogram. That is deliberate — it is what makes the model usable across fields of different brightness — but it is
    the same *kind* of dependence [idea.md §6](./idea.md) rejects for the dead/live threshold, so the settings must stay frozen and
    identical for every file, and must never be read as an intensity scale.

  Record the Fiji and StarDist versions with the output: results are reproducible for a given environment, not across environments.
* **`n_nuclei` is capped at ~67 per field** at this FOV (0.1007 mm²) and cell density; a field with far fewer nuclei than its
  neighbours is a handling artefact, not a biological result. The report macro flags fields below `minNuclei`.
* **The image is assumed to be a Z-slice-per-channel stack.** No z-projection is performed ([idea.md §2](./idea.md): no z-stacks in
  this dataset). A z-stack would be measured slice by slice, which is not what is wanted.
* **Nothing is normalised to a reference sample.** There is no healthy control or no-PI control in the dataset yet
  ([idea.md §5](./idea.md)), so the comparison is purely between the three dilutions.
