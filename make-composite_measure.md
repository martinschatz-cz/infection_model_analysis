# `make-composite_measure.ijm` — single-image analysis: StarDist nuclei + per-nucleus channel intensities

[make-composite_measure.ijm](./make-composite_measure.ijm) is the **single-image (manual) version** of the pipeline. You open one
3-channel stack in Fiji, run the macro, and it segments nuclei with StarDist 2D and writes two CSV tables — one measured on the
thresholded red (dead-nucleus) mask, one on the raw green channel.

[Process_Folder.ijm](./Process_Folder.ijm) is the batch version of exactly this logic; read that document for the parameterised
folder-walking wrapper. This file documents the analysis itself.

---

## Prerequisites

| Requirement | Why |
|---|---|
| **Fiji** (not plain ImageJ2) | `Merge Channels`, `Subtract Background`, `Convert to Mask` etc. |
| **StarDist 2D** plugin (+ its CSBDeep/TF-Learn dependencies) | called in step 5 via `Command From Macro` |
| **Command From Macro** plugin | provides the `run("Command From Macro", ...)` bridge that lets an `.ijm` macro call the Java plugin |
| One open 3-slice stack named `<base>-0001/0002/0003` | see [make-composit.md](./make-composit.md#what-it-expects) |
| Write access to the hard-coded output folder | CSVs are saved to `E:/01_PROJEKTY/12_bia_tibor/20261201/20261201/` |

## Inputs / outputs

**Input:** the currently selected image — a 3-slice stack (slice 1 nuclei, slice 2 green, slice 3 red). In this project that stack is
a **`.tif`** working copy exported from an Olympus `.oib` original; the macros never see the `.oib`, so nothing here can check that
the export preserved the 12-bit values. Verify bit depth (16-bit unsigned) and min/max against the `.oib` before trusting the
numbers — see [idea.md §2a](./idea.md).

**Outputs:**

| Output | Content |
|---|---|
| Composite window | red = `-0003`, green = `-0002`, magenta = `-0001` |
| StarDist `Label Image` (+ probability map) | nuclear segmentation |
| ROI Manager | one ROI per detected nucleus, reused for both measurements |
| `E:/…/Results<base>-redBinary.csv` | measurements of the **binary dead-nucleus mask** inside each nucleus |
| `E:/…/Results<base>-green.csv` | measurements of the **raw green channel** inside the same nuclei |

---

## Step-by-step

### 1. Configure what gets measured

```java
run("Set Measurements...", "area mean standard modal min centroid center perimeter bounding fit shape feret's integrated median skewness kurtosis area_fraction stack display redirect=None decimal=9");
```

This is the *Analyze > Set Measurements* dialog recorded as one string. Every later `roiManager("Measure")` writes exactly these
columns:

| Flag | Column(s) written |
|---|---|
| `area` | Area (px) |
| `mean` | Mean grey value |
| `standard` | Standard deviation |
| `modal` | Mode |
| `min` | Min & Max grey values |
| `centroid` | X/Y centroid |
| `center` | X/Y centre of mass |
| `perimeter` | Perimeter |
| `bounding` | Bounding box (X, Y, Width, Height) |
| `fit` | Fitted-ellipse major/minor axis, circularity, form factor, roundness, solidity |
| `shape` | Shape descriptors (AR box, AR fit, circularity, aspect, roundness, solidity) |
| `feret's` | Feret's diameter, circularity, circular variance, aspect, roundness |
| `integrated` | Integrated density = Area × Mean |
| `median` | Median grey value |
| `skewness`, `kurtosis` | Intensity-distribution shape |
| `area_fraction` | % of the ROI covered by thresholded (white) pixels |
| `stack` | Measure each slice of a stack (harmless here — the images are single slices) |
| `display` | Prefix each row with the image label |
| `redirect=None` | Measure the active image itself, not another image |
| `decimal=9` | 9 decimal places |

`decimal=9` is what makes the CSVs precise enough to re-derive area fractions downstream.

### 2. Derive the sample base name

```java
imageName = getTitle();
imageName = split(imageName, ".");
```

Same trick as in [make-composit.ijm](./make-composit.ijm): take the window title, split on `.`, keep `imageName[0]` as the sample
identifier. It is reused for the merge, and later for the two output file names.

### 3. Split the stack into single-channel images

```java
run("Stack to Images");
```

Three grayscale windows appear: `<base>-0001` (nuclei), `<base>-0002` (green), `<base>-0003` (red). The stack itself is closed.

### 4. Build the composite

```java
run("Merge Channels...", "c1="+imageName[0]+"-0003 c2="+imageName[0]+"-0002 c5="+imageName[0]+"-0001 create keep");
```

`c1` = red ← `-0003`, `c2` = green ← `-0002`, `c5` = magenta ← `-0001`. `create` opens a new composite window, `keep` leaves the
three single channels open — they are the images that actually get measured.

### 5. Segment nuclei with StarDist 2D

```java
nuclei = imageName[0]+"-0001";
selectImage(nuclei);

run("Command From Macro", "command=[de.csbdresden.stardist.StarDist2D], args=['input':'"+ nuclei +"', 'modelChoice':'Versatile (fluorescent nuclei)', 'normalizeInput':'true', 'percentileBottom':'1.0', 'percentileTop':'99.8', 'probThresh':'0.5', 'nmsThresh':'0.25', 'outputType':'Both', 'nTiles':'1', 'excludeBoundary':'2', 'roiPosition':'Automatic', 'verbose':'true', 'showCsbdeepProgress':'false', 'showProbAndDist':'false'], process=[false]");
```

The macro cannot call the StarDist dialog directly, so it invokes the Java plugin class
`de.csbdresden.stardist.StarDist2D` through *Plugins > Command From Macro*. Argument meanings:

| Argument | Value | Effect |
|---|---|---|
| `input` | `<base>-0001` | the nuclei channel |
| `modelChoice` | Versatile (fluorescent nuclei) | pre-trained StarDist model — no training data needed |
| `normalizeInput` | `true` | percentile normalisation before prediction |
| `percentileBottom` / `percentileTop` | `1.0` / `99.8` | clip to the 1st–99.8th percentile (StarDist default) |
| `probThresh` | `0.5` | minimum object-probability to start a nucleus |
| `nmsThresh` | `0.25` | non-maximum suppression IoU — removes overlapping duplicate nuclei |
| `outputType` | `Both` | produce a **label image** *and* **ROIs** |
| `nTiles` | `1` | process the whole image in one tile (no tiling) |
| `excludeBoundary` | `2` | discard nuclei touching the image border |
| `roiPosition` | `Automatic` | let StarDist decide which image the ROIs are attached to |
| `verbose` | `true` | log progress to the Fiji log window |
| `showCsbdeepProgress` / `showProbAndDist` | `false` | no extra progress / probability+distance-map windows |
| `process` | `false` | run on the named input only, not on every open image |

Result: a `Label Image` of the nuclei, and **one ROI per nucleus in the ROI Manager**. The ROI Manager is global in Fiji — that is
what allows the very same nuclear ROIs to be replayed on the red and green images in steps 6–9.

The commented-out `//selectImage("Label Image");` is a leftover from checking the segmentation output.

### 6. Switch to the dead-nucleus (red) channel

```java
selectImage(imageName[0]+"-0003");
```

All subsequent processing happens on the red channel.

### 7. Flat-field / background correction

```java
run("Subtract Background...", "rolling=50 sliding");
```

Rolling-ball style background subtraction with a **50 px** rolling ball radius; `sliding` uses the faster sliding-minimum
implementation. This removes uneven illumination and out-of-focus haze so that a single global threshold is meaningful. The radius
must be larger than the smallest real structure you want to keep — 50 px is chosen to be larger than a nucleus.

### 8. Otsu thresholding → binary mask

```java
setAutoThreshold("Otsu dark no-reset");
run("Convert to Mask");
run("Invert LUT");
```

* `Otsu` picks the threshold that minimises the weighted within-class variance of the histogram — i.e. it automatically finds the
  best bright-signal / background split without a hand-set level, so every image is treated identically.
* `dark` = the *dark background* assumption (objects of interest are brighter than the background).
* `no-reset` = do not reset the threshold before computing (keeps the current histogram state).
* `Convert to Mask` collapses the image to binary `0` / `255` at that threshold.
* `Invert LUT` flips black ↔ white so the mask polarity is the one the downstream measurement expects.

> ⚠️ **Check the polarity on your own data.** The combination `dark` + `Convert to Mask` + `Invert LUT` can end up with either the
> signal or the background as foreground, depending on the ImageJ version. Open the binary, confirm the *nuclei* are the colour you
> expect, and that `Area_fraction` in the CSV behaves as "fraction of the nucleus that is red-positive". If it looks inverted, drop
> or add the `Invert LUT` line.

### 9. Measure the binary red mask inside every nucleus

```java
roiManager("Show All");

run("Clear Results");
roiManager("Measure");
saveAs("Results", "E:/01_PROJEKTY/12_bia_tibor/20261201/20261201/Results"+imageName[0]+"-redBinary.csv");
```

* `roiManager("Show All")` overlays the ROIs — purely visual confirmation that the segmentation landed on the right image.
* `run("Clear Results")` empties the Results table so the CSV contains only this measurement pass.
* `roiManager("Measure")` runs the step-1 measurement set once per ROI and appends the rows to *Results*.
* `saveAs("Results", …)` writes the table to CSV.

Because the measured image is **binary**, `Mean` ≈ fraction of the nucleus that is thresholded-positive, `Max` is 255 whenever any
signal is present, and `Area_fraction` is the red-positive coverage of that nucleus — i.e. a per-cell "is this nucleus dead?" readout.

### 10. Measure the green channel in the same nuclei

```java
selectImage(imageName[0]+"-0002");
roiManager("Show All");

run("Clear Results");
roiManager("Measure");
saveAs("Results", "E:/01_PROJEKTY/12_bia_tibor/20261201/20261201/Results"+imageName[0]+"-green.csv");
```

Identical measurement, now on the **raw, unthresholded** green channel, so `Mean`/`Median`/`Integrated` give per-nucleus infection
marker intensity. Since the ROI Manager still holds the StarDist ROIs, row *n* of the green CSV corresponds to row *n* of the red
CSV — the two tables are joined by ROI order (and by the centroid columns).

---

## Flow

```mermaid
flowchart TD
    A[Open 3-slice stack] --> B[Set Measurements]
    B --> C[Stack to Images]
    C --> D[Merge Channels composite<br/>red/green/magenta]
    C --> E["-0001 nuclei"]
    E --> F[StarDist 2D<br/>label image + ROIs]
    C --> G["-0003 red"]
    G --> H[Subtract Background 50 px]
    H --> I[Otsu → mask → invert]
    F --> J[Measure ROIs on red mask]
    I --> J
    J --> K[redBinary.csv]
    C --> L["-0002 green"]
    F --> M[Measure ROIs on green]
    L --> M
    M --> N[green.csv]
```

---

## Caveats and known limitations

* **Hard-coded absolute output path** (`E:/01_PROJEKTY/12_bia_tibor/20261201/20261201/`) repeated twice. It must exist, and the
  folder name is baked in — this is the main thing to change when moving to a new dataset. [Process_Folder.ijm](./Process_Folder.ijm)
  solves this with `#@ File` parameters.
* **No `close("*")`** at the end: the composite, label image and channels stay open, so running the macro on a second image without
  closing the first one risks name collisions and stale ROIs.
* **ROI Manager is never cleared.** ROIs left over from a previous run are measured again. Clear the manager (or use the batch
  version, which deletes them) before re-running.
* **Row alignment between the two CSVs** relies on the ROI Manager order being unchanged between steps 9 and 10 — true here, but
  fragile if ROIs are edited in between.
* **StarDist must be installed and its model downloadable**; on a machine without the plugin the `Command From Macro` call fails
  silently-ish (error in the log) and the macro then measures with zero ROIs, producing empty CSVs.
* **Binary polarity** — see the warning in step 8.
* **Single image only** — for a whole folder use [Process_Folder.ijm](./Process_Folder.ijm).
