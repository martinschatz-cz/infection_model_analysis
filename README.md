# infection_model_analysis
This repository will be used for storing macros for Fiji. The macros are used with the program to ease the work and to make sure that the analysis always proceeds identically. 

## Macros

| Macro | Step-by-step docs | Purpose |
|---|---|---|
| [make-composit.ijm](./make-composit.ijm) | [make-composit.md](./make-composit.md) | Turn a 3-slice stack into an RGB/magenta composite (visual check only, nothing saved). |
| [make-composite_measure.ijm](./make-composite_measure.ijm) | [make-composite_measure.md](./make-composite_measure.md) | Single-image analysis: StarDist 2D nuclei segmentation, Otsu mask of the red (dead-nucleus) channel, two CSVs of per-nucleus measurements. |
| [Process_Folder.ijm](./Process_Folder.ijm) | [Process_Folder.md](./Process_Folder.md) | Batch version of the above: recursively processes every image in a folder via Script Mode parameters. |

All three rely on the same conventions: a 3-slice stack with slices named `<base>-0001` (nuclei), `<base>-0002` (green signal) and
`<base>-0003` (red / dead-nucleus signal), and a sample base name without extra dots.

## Analysis design

* [imaging_and_processing_strategy.md](./imaging_and_processing_strategy.md) — acquisition & processing protocol for the
  bacteria-only dilution-series calibration (linearity, limit of detection, saturation plateau).
* [idea.md](./idea.md) — the image-analysis plan, split into **Phase 1** (threshold the red
  channel to decide whether a nucleus is really dead) and **Phase 2** (red/green brightness
  statistics and the dilution comparison). Contains the channel map decoded from
  [metadata.txt](./metadata.txt) (the acquisitions are **4-channel**, the 4th slice is transmitted light),
  what is actually measurable at 0.62 µm/px, the recommended pipeline, required controls,
  and the statistics/pseudoreplication rules. Follows
  [bioimagingguide.org](https://www.bioimagingguide.org/).

The two design documents were cross-checked against each other and against
[metadata.txt](./metadata.txt); the reconciliation table — including where they differ and
which rule wins — is in [idea.md §10](./idea.md). Note also that the 3-slice convention the
macros rely on does **not** match the real 4-channel files (see
[idea.md §2](./idea.md)); the macros are deliberately left unchanged until that is decided.

## Data format

The acquisitions are saved twice: the Olympus **`.oib`** (raw original, carries PMT voltage, laser
transmittance, gain/offset) and a **`.tif`** working copy, which is what these macros open. The
roles are not interchangeable — measure the TIFF, take provenance from the `.oib`, and verify the
export is a lossless 16-bit copy before running a batch. Rationale and checklist:
[idea.md §2a](./idea.md).
