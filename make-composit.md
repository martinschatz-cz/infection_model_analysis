# `make-composit.ijm` — build an RGB composite from a 3-channel stack

[make-composit.ijm](./make-composit.ijm) is the smallest of the three macros (5 lines). It does **no analysis** — it only turns a
3-slice fluorescence stack into a colour composite image so the channels can be inspected visually.

It is the "preview" predecessor of [make-composite_measure.ijm](./make-composite_measure.ijm), which repeats the same four lines and
then measures them.

---

## What it expects

| Requirement | Detail |
|---|---|
| Active image | Exactly **one** image must be selected in Fiji: a **stack of 3 slices** |
| Slice order | slice 1 = nuclei, slice 2 = green signal, slice 3 = red / dead-nucleus signal |
| Slice names | Slices must be named `<name>-0001`, `<name>-0002`, `<name>-0003` (the naming produced by Bio-Format/BF import, MetaMorph, ND2, etc.) |
| File name | The image title must contain the `.` of the extension (e.g. `20261201-0001.tif`), because the title is split on `.` |

## What it produces

One new **composite (RGB) image** window, plus the three original single-slice images left open on screen. Nothing is saved to disk.

---

## Step-by-step

### 1. Read the title of the active image

```java
imageName = getTitle();
```

`getTitle()` returns the window title of the currently selected image, e.g. `"20261201-0001.tif"`. The result is stored in a variable
that is a *string* at this point.

### 2. Strip the extension to get the sample base name

```java
imageName = split(imageName, ".");
```

`split()` breaks the string at every `.` and returns a **string array**, so `imageName[0]` becomes the base name
`"20261201-0001"` → effectively `"20261201-0001"` minus anything after the first dot. The array is used later to rebuild the slice
names.

> ⚠️ Because the split happens on the **first** dot, a base name that itself contains a dot (`patient.1_x.tif`) is truncated to
> `patient`. Keep sample names dot-free.

### 3. Explode the stack into separate images

```java
run("Stack to Images");
```

Each slice of the stack becomes its own grayscale image window, keeping its slice name
(`<base>-0001`, `<base>-0002`, `<base>-0003`). The original stack is closed. After this step the macro can address each channel by
name.

### 4. Merge the channels into a composite

```java
run("Merge Channels...", "c1="+imageName[0]+"-0003 c2="+imageName[0]+"-0002 c5="+imageName[0]+"-0001 create keep");
```

Channel slots in *Image > Color > Merge Channels* have fixed colours, so this assigns:

| Slot | Colour | Source slice | Biological channel |
|---|---|---|---|
| `c1` | **Red** | `-0003` | dead nuclei / red signal |
| `c2` | **Green** | `-0002` | green signal (infection marker) |
| `c5` | **Magenta** | `-0001` | nuclei (DRAQ5/DAPI-type stain) |

Nuclei go to slot 5 (magenta) rather than blue so they stay visible where red and green overlap.

* `create` — build a **new composite window** instead of modifying a source image.
* `keep` — **do not close** the three single-channel images; they stay open because the analysis macros need them.

### 5. Make the composite behave as a colour image

```java
Stack.setDisplayMode("color");
```

Switches the merged window to **Color** display mode, so it renders as a single blended RGB picture instead of cycling through the
channels slice by slice.

---

## Flow

```mermaid
flowchart LR
    A[3-slice stack selected] --> B[getTitle + split on dot]
    B --> C[Stack to Images]
    C --> D["-0001 nuclei"]
    C --> E["-0002 green"]
    C --> F["-0003 red"]
    D --> G[Merge Channels c5 magenta]
    E --> H[Merge Channels c2 green]
    F --> I[Merge Channels c1 red]
    G & H & I --> J[Composite window]
    J --> K[Stack.setDisplayMode color]
```

---

## Caveats

* **No error handling.** If the active image is not a 3-slice stack, or the slices are not named `-0001/-0002/-0003`, `Merge
  Channels...` fails with "Image not found" and the macro aborts.
* **Nothing is saved.** The composite is display-only; close Fiji and it is gone.
* **Hard dependency on naming.** All three macros in this repository rely on the `-000N` slice naming convention. That naming is
  produced by the **importer/exporter**, not by the data itself: the files here are `.tif` working copies exported from Olympus
  `.oib` originals, and a different importer (native TIFF open, another Fiji version) can produce `Channel=1`-style names instead,
  which makes `Merge Channels...` fail with "Image not found". Confirm the convention once on the actual export workflow and keep
  using it. Re-exporting the data with a different convention breaks all three macros.
* **Typo in the file name** (`make-composit.ijm`, missing the final `e`) — kept as-is so existing workflows/shortcuts keep working.
