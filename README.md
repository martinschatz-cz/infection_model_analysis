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
