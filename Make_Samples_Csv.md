# `Make_Samples_Csv.ijm` — build the `samples.csv` sidecar from a folder of images

[Make_Samples_Csv.ijm](./Make_Samples_Csv.ijm) walks a folder, reads the group out of every file name, and writes the four-column
sidecar that [Phase2_Measure.ijm](./Phase2_Measure.ijm) reads:

```csv
file,group,condition,replicate
20261201_beas2b-fixed_Ts-15m_40x_4ch_h-05ugml_gfp-pos_pi-10ugml_br_bact-pos_atb-neg_sample-A_A.tif,A,na,na
20261201_beas2b-fixed_Ts-15m_40x_4ch_h-05ugml_gfp-pos_pi-10ugml_br_bact-pos_atb-neg_sample-B_A.tif,B,na,na
```

It is a **convenience writer, not an authority**. It fills in the one column that is genuinely in the file name (`group`) and
leaves the two that are not (`condition`, `replicate`) as `na` for you to edit by hand. It touches no pixels and opens no images.

Design document: [idea.md](./idea.md) §9 open question 4 (the numeric dilution is not recorded anywhere), §7 (the replicate is the
unit of inference).

---

## What it reads out of a file name

```
20261201_beas2b-fixed_Ts-15m_40x_4ch_h-05ugml_gfp-pos_pi-10ugml_br_bact-pos_atb-neg_sample-A_A
|                                                                                        | |
+-- date, cells, settings: ignored -------------------------------------------------------+ |
                                                                                           | |
   groupToken "sample-" + one letter  ->  group = "A" -------------------------------------+ |
                                                                                             |
   trailing "_A"  ->  the FIELD, not a replicate ---------------------------------------------+
```

| Column | Source | Editable afterwards? |
|---|---|---|
| `file` | the full file name, extension included | no — it is the join key |
| `group` | the single letter after `sample-`, uppercased | yes, but fix the file name instead |
| `condition` | the `conditionValue` parameter, default `na` | **yes — this is the point** |
| `replicate` | the `replicateValue` parameter, default `na` | **yes — this is the point** |

`file` is written in full rather than as a short key because `Phase2_Measure.ijm` matches that column as a **case-insensitive
substring** of the image name. A full name can only ever match its own file; a short key can match several.

## Why `condition` and `replicate` are `na`

* The numeric dilution behind `sample-A` / `sample-B` / `sample-C` is **not in the file name** and is not recorded in
  [metadata.txt](./metadata.txt) either — it is [idea.md §9](./idea.md) open question 4. Guessing it would put an invented number
  into the one column a reader is most likely to trust.
* The trailing `_A` / `_B` / `_C` is a **field within one well**, not a biological replicate. Writing it into `replicate` would
  inflate *n* by exactly the factor that pseudoreplication inflates it by, which is the failure [idea.md §7](./idea.md) exists to
  prevent.

**The honest consequence:** [Phase2_Report.ijm](./Phase2_Report.ijm) groups its replicate check by `group|replicate`. With every
row at `na`, that check collapses to a single pseudo-replicate per group and tells you nothing. It stays a placeholder until real
replicate labels are typed in. The script prints this warning every time it runs.

## Parameters

| Parameter | Type | Default | Meaning |
|---|---|---|---|
| `inputDir` | `File`, `directory` | — | Folder holding the `.tif` files. Point it at the **same** folder you will give `Phase2_Measure.ijm` |
| `suffix` | `String` | `.tif` | Filename filter. Case-**sensitive**, matching `Phase2_Measure.ijm` exactly |
| `outName` | `String` | `samples.csv` | Written into `inputDir` |
| `overwrite` | `Boolean` | `false` | `false` → refuses to replace an existing file |
| `includeSubfolders` | `Boolean` | `true` | Recurse, mirroring `Phase2_Measure.ijm`'s `processFolder()` |
| `groupToken` | `String` | `sample-` | The token that precedes the group letter |
| `conditionValue` | `String` | `na` | Written into every `condition` cell |
| `replicateValue` | `String` | `na` | Written into every `replicate` cell |

## How to run it

Because of the `#@` lines this is a **Script Mode** script, not a plain macro:

1. Fiji → *Plugins > New > Script…*, language **ImageJ Macro**.
2. Load `Make_Samples_Csv.ijm`.
3. Fill the dialog and press **OK**. *Plugins > Macros > Run…* would ignore the parameters.

Then run [Phase2_Measure.ijm](./Phase2_Measure.ijm) on the same folder. The console reports the file count, the per-group counts,
and any file whose group could not be read.

## What it refuses to do

| Situation | Behaviour |
|---|---|
| `samples.csv` already exists and `overwrite` is off | Stops, writes nothing |
| `conditionValue` or `replicateValue` contains a comma | Stops — the sidecar is comma-separated and the row would gain a column |
| `conditionValue` or `replicateValue` is empty | Stops — an empty cell reads back as `""`, not as a deliberate `na` |
| No file matches `suffix` | Stops, writes nothing |

## What it warns about but still writes

| Situation | Why it matters |
|---|---|
| A file has no `sample-` + letter | Written as group `unknown`. Every such file is pooled into one group, which is a group that does not exist |
| Two files share a bare name in different subfolders | Both match the same sidecar row; the first one wins and the second silently inherits its group |

## Caveats

* **It does not validate the group letter.** `sample-AB` yields group `A`, because the token is defined as one letter. If your
  naming ever grows a second letter, change `groupFromName()` rather than the file names.
* **It does not check that the images are the ones you think.** A `.tif` in the folder is a `.tif` in the sidecar. Stray exports,
  re-exports and duplicates all get a row.
* **`.TIF` is invisible.** The suffix test is case-sensitive in both this script and `Phase2_Measure.ijm`, so an uppercase
  extension is silently skipped by both. Rename it.
* **The sidecar is not a substitute for a lab notebook.** It records what the file name claims. If the file name is wrong, the
  sidecar is wrong, and nothing downstream can detect that.
* **Re-running overwrites your hand edits** unless `overwrite` is off — which is the default, and the reason it is the default.
  Once you have filled in `condition` and `replicate`, stop re-running this script.
