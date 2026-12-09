# `Process_Folder.ijm` — batch version of the nuclei / infection analysis

[Process_Folder.ijm](./Process_Folder.ijm) wraps the analysis of
[make-composite_measure.ijm](./make-composite_measure.ijm) in a **recursive folder walker** with script-runner parameters. Point it at
a directory, and it processes every matching image (including all subfolders) unattended, writing one pair of CSVs per image into the
chosen output directory.

This document covers the **batch wrapper** (steps 1–4) and then summarises the analysis, which is documented in full in
[make-composite_measure.md](./make-composite_measure.md).

---

## How to run it

Because of the `#@` lines, this is a **Script Mode** script, not a plain macro:

1. Fiji → *Plugins > New > Script…* (or *Automate > Custom Script*), language **ImageJ Macro**.
2. Paste/replace with the contents of `Process_Folder.ijm`, or open the `.ijm` and use *Plugins > Scripts > …*.
3. A dialog appears with **Input directory**, **Output directory**, **File suffix** fields → fill them in and press **OK**.

Running it with *Plugins > Macros > Run…* instead would ignore the parameters and fail on the undefined `input` variable.

## Parameters

| Parameter | Type | Default | Meaning |
|---|---|---|---|
| `input` | `File`, style `directory` | — | Root folder to scan (recursively) |
| `output` | `File`, style `directory` | — | Folder the CSVs are written to |
| `suffix` | `String` | `.tif` | Filename filter; also used as the "is this a file I can open" test |

## Inputs / outputs

**Input:** any number of 3-slice stacks under `input`, named `<base>-0001/-0002/-0003` per slice, with names free of extra dots.
In this project the input files are **`.tif`** working copies exported from Olympus `.oib` originals (the `.oib` is kept as the raw
record). With the default `suffix = .tif` only the TIFFs are opened, which is the intended behaviour — but keep the `.oib` files in a
separate read-only folder, otherwise a future change of the suffix risks processing the same image twice from two files. See
[idea.md §2a](./idea.md).

**Outputs, per image:**

| File | Content |
|---|---|
| `<output>/<base>-redBinary.csv` | per-nucleus measurements on the thresholded red (dead-nucleus) mask |
| `<output>/<base>-green.csv` | per-nucleus measurements on the raw green channel |

Plus lines in the Fiji **Log** window: `Processing: <path>` and `Saving to: <output>`.

---

## Step-by-step

### 1. Declare the script parameters

```java
#@ File (label = "Input directory", style = "directory") input
#@ File (label = "Output directory", style = "directory") output
#@ String (label = "File suffix", value = ".tif") suffix
```

These **Script Mode annotations** are read by the SciJava script framework *before* the macro body runs. They generate the input
dialog and inject three variables: two `java.io.File` objects and one `String`. This is what replaces the hard-coded
`E:/01_PROJEKTY/…` path of the single-image macro.

### 2. Start from a clean slate

```java
close("*");
```

Closes **every** open image window. Essential in a batch context: leftover images from a previous run would collide with the
`<base>-000N` names, and `Merge Channels...` would pick the wrong source. Note that it does **not** clear the ROI Manager — that is
handled per file in `processFile`.

### 3. Kick off the recursion

```java
processFolder(input);
```

One call on the root folder does everything; `processFolder` calls itself for each subdirectory.

### 4. The recursive folder walker

```java
function processFolder(input) {
	list = getFileList(input);
	list = Array.sort(list);
	for (i = 0; i < list.length; i++) {
		if(File.isDirectory(input + File.separator + list[i]))
			processFolder(input + File.separator + list[i]);
		if(endsWith(list[i], suffix))
			processFile(input, output, list[i]);
	}
}
```

| Line | What happens |
|---|---|
| `getFileList(input)` | Returns the entries of the folder as a string array |
| `Array.sort(list)` | Sorts alphabetically so processing order is **deterministic and reproducible** across runs and machines |
| `File.isDirectory(...)` | If the entry is a folder → recurse into it (depth-first, arbitrary depth) |
| `endsWith(list[i], suffix)` | If the name ends with `.tif` (or your suffix) → hand it to `processFile` |

Notes on the implementation:

* `input` is a `File` object; concatenating it with a string implicitly calls `toString()`, giving the absolute path.
* The two `if` statements are **independent, not `if/else`**. A directory whose *name* ends with the suffix (e.g. a folder called
  `scan1.tif`) would be recursed into **and** passed to `processFile`, which then fails to open it. Harmless in practice, but worth
  knowing.
* Files that don't match the suffix are silently skipped — useful for ignoring `.csv` results you wrote back into the tree, but also
  means a mis-typed suffix produces a run that "succeeds" while doing nothing.

### 5. Per-file setup: clear stale ROIs

```java
if (roiManager("count")>0) {
	roiManager("Deselect");
	roiManager("Delete");
}
```

The ROI Manager is **global** and survives between images. Without this, image 2 would be measured with image 1's nuclei still in
the list (and the CSVs would be wrong). `Deselect` first, so "Delete" removes *all* ROIs rather than only the selected ones.

### 6. Log and open

```java
print("Processing: " + input + File.separator + file);
open(input + File.separator + file);
```

`print` writes to the Fiji Log window — the progress trail for a long batch. `open` uses the Bio-Formats/standard importer to load
the file as the active image, with the slice names the rest of the macro depends on.

### 7. Configure the measurement set

```java
run("Set Measurements...", "area mean standard modal min centroid center perimeter bounding fit shape feret's integrated median skewness kurtosis area_fraction stack display redirect=None decimal=9");
```

Identical to step 1 of [make-composite_measure.md](./make-composite_measure.md#1-configure-what-gets-measured): area, intensity
statistics (mean/SD/mode/min/max/median/integrated density), distribution shape (skewness, kurtosis), geometry (perimeter, bounding
box, fitted ellipse, Feret's, circularity/solidity/roundness), `area_fraction`, 9 decimals. It is set once per file because
`Set Measurements` state is global and could otherwise be changed by a plugin in between.

### 8. Split the stack and build the composite

```java
imageName = getTitle();
imageName = split(imageName, ".");
run("Stack to Images");
run("Merge Channels...", "c1="+imageName[0]+"-0003 c2="+imageName[0]+"-0002 c5="+imageName[0]+"-0001 create keep");
```

Take the title, split on `.` to get the sample base name, explode the stack into `<base>-0001/0002/0003`, then merge them into a
composite with **red = `-0003` (dead nuclei), green = `-0002` (infection marker), magenta = `-0001` (nuclei)**. `create keep` opens a
new composite window and leaves the single channels open for measurement. See
[make-composit.md](./make-composit.md) for the same four lines in isolation.

### 9. Segment nuclei with StarDist 2D

```java
nuclei = imageName[0]+"-0001";
selectImage(nuclei);

run("Command From Macro", "command=[de.csbdresden.stardist.StarDist2D], args=['input':'"+ nuclei +"', 'modelChoice':'Versatile (fluorescent nuclei)', 'normalizeInput':'true', 'percentileBottom':'1.0', 'percentileTop':'99.8', 'probThresh':'0.5', 'nmsThresh':'0.25', 'outputType':'Both', 'nTiles':'1', 'excludeBoundary':'2', 'roiPosition':'Automatic', 'verbose':'true', 'showCsbdeepProgress':'false', 'showProbAndDist':'false'], process=[false]");
```

Pre-trained StarDist ("Versatile (fluorescent nuclei)") on the nuclei channel: percentile normalisation 1.0–99.8, object-probability
threshold `0.5`, NMS IoU `0.25`, single tile, border-touching nuclei excluded, `outputType:'Both'` → label image **and** ROIs in the
ROI Manager. Full argument table in
[make-composite_measure.md](./make-composite_measure.md#5-segment-nuclei-with-stardist-2d).

### 10. Red channel: background correction + Otsu mask

```java
selectImage(imageName[0]+"-0003");
run("Subtract Background...", "rolling=50 sliding");
setAutoThreshold("Otsu dark no-reset");
run("Convert to Mask");
run("Invert LUT");
```

50 px rolling-ball (sliding) background subtraction to flatten illumination, then automatic **Otsu** thresholding into a binary mask
with inverted LUT. Because the threshold is derived from each image's own histogram, no per-image manual level is needed — which is
exactly what makes unattended batch processing possible.

### 11. Export the red (dead-nucleus) measurements

```java
roiManager("Show All");
run("Clear Results");
roiManager("Measure");
saveAs("Results", output+File.separator+imageName[0]+"-redBinary.csv");
```

Measure every nuclear ROI on the binary mask and write `<base>-redBinary.csv` into the **user-chosen output folder** (this is the
line that was hard-coded in the single-image macro). `Clear Results` guarantees the CSV holds only this image and this channel.

### 12. Export the green measurements

```java
selectImage(imageName[0]+"-0002");
roiManager("Show All");
run("Clear Results");
roiManager("Measure");
saveAs("Results", output+File.separator+imageName[0]+"-green.csv");
print("Saving to: " + output);
```

Same ROIs, now on the raw green channel → per-nucleus infection-marker intensity. Row *n* of `green.csv` corresponds to row *n* of
`redBinary.csv` because the ROI order is unchanged.

### 13. Tear down before the next file

```java
close("*");
```

Closes all windows belonging to this image (composite, label image, probability map, channels) so the next iteration starts clean.
The ROI Manager is cleared at the **top** of the next `processFile` call (step 5).

---

## Flow

```mermaid
flowchart TD
    A[Dialog: input, output, suffix] --> B[close all open images]
    B --> C[processFolder root]
    C --> D{for each entry,<br/>alphabetical}
    D -->|directory| C
    D -->|name ends with suffix| E[processFile]
    E --> F[clear ROI Manager]
    F --> G[open image]
    G --> H[Stack to Images + Merge Channels]
    H --> I[StarDist 2D on -0001 → ROIs]
    I --> J["-0003: subtract background,<br/>Otsu mask"]
    J --> K[redBinary.csv]
    K --> L["-0002: measure green"]
    L --> M[green.csv]
    M --> N[close all images]
    N --> D
```

---

## Caveats and known limitations

* **Must be run from Script Mode** for the `#@` parameters to appear.
* **`close("*")` is aggressive.** It closes *every* window, including anything unrelated you had open, and it also closes the
  composite StarDist created. Save anything you care about first.
* **No `try/finally` error recovery.** If one file fails (wrong slice names, missing `-0002`, StarDist not installed, memory
  exhausted), the macro aborts and **the rest of the folder is skipped**. Files already processed keep their CSVs, but there is no
  resume — you must identify the failing file and restart, which re-processes earlier images and overwrites their CSVs.
* **ROI Manager cleared at the start, not the end** of `processFile`. If a file fails before step 5 of the *next* file, stale ROIs
  can linger.
* **`suffix` matching is case-sensitive and substring-based**: `.TIF`/`.tiff` files are skipped unless you set the suffix
  accordingly, and a suffix like `0001` would match several slices of the same stack.
* **Directory/file double-match** — see the note in step 4.
* **StarDist is slow and GPU-friendly but not GPU-required**; expect the segmentation to dominate batch runtime. `nTiles:'1'` means
  the whole image is loaded into memory at once — very large images may need tiling.
* **Binary polarity** of the Otsu mask should be verified on one image before trusting a whole batch (see
  [make-composite_measure.md](./make-composite_measure.md#8-otsu-thresholding--binary-mask)).
* **The header comment mentions `Process_Folder.py`**, which is not in this repository — the Python twin referenced there does not
  exist here.
