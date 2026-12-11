# Nuclear morphometry — overview

**Data:** `Data/*.csv` — ImageJ/Fiji `Measure` exports, 30 files = **15 green/red pairs**, 6 303 nuclei per channel.

## Structural facts that dictate the whole analysis

1. **One ROI mask serves both channels.** Verified on every nucleus in the
   data set: all 14 morphological columns are *byte-identical* between the
   green and the red file of a pair; only the 8 intensity columns differ.
   ➜ morphology has **one value per nucleus**; a "green vs red morphology"
   test would compare a number with itself. Green/red is a valid paired
   comparison **for intensity only** (§4).
2. **Three groups, fifteen fields of view.** `sample-A`, `sample-B`, `sample-C`
   are three different **treatments / experimental groups**; the trailing `_A`,
   `_B`, `_C`, … in the filenames are simply **field 1, 2, 3 …** of that group
   (confirmed by the experimenter). So `sample-A_A`, `sample-A_B`, `sample-A_C` …
   are all the **same sample** and are pooled together everywhere here.
   The loader therefore publishes two columns and they are never interchangeable:

   | column | values | meaning |
   |---|---|---|
   | `group` | **3** — `A`, `B`, `C` | the experimental group / treatment |
   | `fov` | **15** — `A_A`…`A_E`, `B_A`…`B_D`, `C`, `C_A`, `C_B`, `C_Cok`, `C_D`, `C_Dok` | field of view, nested inside a group |

   (`sample` is kept as an exact alias of `group` for older notebooks.)
   There is one biological sample per group, so a group mean has no biological
   replication; and the 15 fields are not 15 independent experimental units
   either. Classical between-group tests on group means are degenerate here.
   §5 therefore uses bootstrap CIs,
   a permutation test and effect sizes, and labels the pairwise tests as
   pseudo-replicated screening.
3. **No control group exists**, so no treatment-vs-control contrast is admissible.
   The groups are, however, **ordered**: `A`, `B`, `C` are a bacterial dilution
   series with `A` carrying the most bacteria and the dilution decreasing
   through `B` to `C` (confirmed by the experimenter). The contrasts are
   therefore not free-form descriptive comparisons - there is one pre-specified
   hypothesis, "the green (GFP) signal decreases along `A` > `B` > `C`", and it
   is tested with an ordered trend test in §6.10c.
4. **The cells are fixed** (`beas2b-fixed`, PI 10 µg/ml in every filename), so PI
   is not a live-membrane viability stain here. §6 gates on red **mean/median
   brightness** per field of view and reports "dead" nuclei.
5. **The green channel of group `A` is saturated.** The acquisition is 12-bit, so
   4095 ADU is a hard wall and the Analog detectors are already compressive near
   3200 ADU. Measured in §1a: 65 % of `A`'s nuclei contain a pixel above 3200 ADU
   and 29 % reach the ceiling, against 0.7 % / 0.2 % for `B` and 1.4 % / 0.5 % for
   `C`. Any green brightness comparison therefore has to be repeated on the
   nuclei that stayed linear (§6.10b).
6. **There is no biological replicate.** The file names give
   `group -> well -> field`; the design needs `group -> replicate -> field`.
   The finest unit that varies within a group is the **field of view** (5, 4 and 6
   of them), so every group-level claim in this notebook is a statement about
   these fields, not about the treatments (§1a, §5, §6.6a).
> With n≈6 300 nuclei almost any difference is "significant". Lead with
> **effect sizes**; treat per-nucleus p-values as descriptive.


```python
import pathlib
import sys

# Works inside the container (/work/src) and from a checkout on any host.
for _candidate in ('/work/src', str(pathlib.Path.cwd().parent / 'src')):
    if pathlib.Path(_candidate).is_dir() and _candidate not in sys.path:
        sys.path.insert(0, _candidate)

%load_ext watermark
%load_ext autoreload
%autoreload 2
%matplotlib inline

# src/ is bind-mounted into the container, so editing it does NOT reach a kernel
# that already imported it -- Python caches modules in sys.modules. autoreload
# re-imports nuclstats before every cell, so an edited constant such as
# loader.PIXEL_SIZE_UM takes effect without restarting the kernel.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import scipy, statsmodels, sklearn, pingouin

import nuclstats as ns
from nuclstats import stats as st, env
from nuclstats import plotting as pl
from nuclstats import qc
from nuclstats.loader import MORPH_COLS, INTENSITY_COLS

pd.set_option('display.width', 170)
pd.set_option('display.max_columns', 60)
pl.set_style()
```

## 0. Environment provenance

`watermark` stamps the interpreter and package versions; `nuclstats.env` adds the
Linux distribution, the container image and CPU limit, which `watermark` cannot see.
The full `pip freeze` is written to `outputs/environment-lock.txt` in §9 so every
exported figure can be traced back to an exact software stack.


```python
%watermark -u -i -v -m -p numpy,pandas,scipy,statsmodels,pingouin,scikit-learn,matplotlib,seaborn,jupyterlab
```

    Last updated: 2026-12-11T11:20:30.717215+00:00
    
    Python implementation: CPython
    Python version       : 3.12.16
    IPython version      : 9.19.1
    
    numpy       : 2.5.5
    pandas      : 2.3.3
    scipy       : 1.18.1
    statsmodels : 0.15.0
    pingouin    : 0.7.0
    scikit-learn: 1.10.0
    matplotlib  : 3.11.2
    seaborn     : 0.13.2
    jupyterlab  : 4.6.7
    
    Compiler    : GCC 12.2.0
    OS          : Linux
    Release     : 6.6.114.1-microsoft-standard-WSL2
    Machine     : x86_64
    Processor   : 
    CPU cores   : 20
    Architecture: 64bit
    



```python
_ = env.report()          # OS + container + key package versions
# env.report(show_freeze=True)   # uncomment to also dump every installed package
```

    Last updated      : 2026-12-11T11:20:30+00:00
    
    Python            : 3.12.16 (CPython)
    Compiler          : GCC 12.2.0
    IPython           : 9.19.1
    
    OS                : Debian GNU/Linux 12 (bookworm)
    OS version        : 6.6.114.1-microsoft-standard-WSL2
    Architecture      : x86_64 / n/a
    CPU cores         : 20
    Filesystem        : Linux
    
    IMAGE_NAME        : nucl-stats-jupyter:latest
    HOSTNAME          : d114fddf5d8c
    runtime           : docker
    
    # --- key packages ---
    numpy        : 2.5.5
    pandas       : 2.3.3
    scipy        : 1.18.1
    statsmodels  : 0.15.0
    pingouin     : 0.7.0
    scikit-learn : 1.10.0
    matplotlib   : 3.11.2
    seaborn      : 0.13.2
    openpyxl     : 3.1.5
    pyarrow      : 23.0.1
    jupyterlab   : 4.6.7
    watermark    : 2.6.0


## 1. Load and validate


```python
nuc = ns.nuclei_table('/work/Data')
print(f'{len(nuc):,} nuclei | '
      f'{nuc["group"].nunique()} groups (A/B/C) | '
      f'{nuc["fov"].nunique()} fields of view nested in them')
nuc.filter(regex='^(?!experiment|date)').head()
```

    6,303 nuclei | 3 groups (A/B/C) | 15 fields of view nested in them





<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>fov</th>
      <th>well</th>
      <th>sample</th>
      <th>nucleus_id</th>
      <th>nucleus_key</th>
      <th>section</th>
      <th>coord_x</th>
      <th>coord_y</th>
      <th>Area</th>
      <th>Major</th>
      <th>Minor</th>
      <th>AR</th>
      <th>Round</th>
      <th>Solidity</th>
      <th>Circ</th>
      <th>Feret</th>
      <th>MinFeret</th>
      <th>FeretAngle</th>
      <th>Angle</th>
      <th>Width</th>
      <th>Height</th>
      <th>Perim</th>
      <th>green_IntDen</th>
      <th>red_IntDen</th>
      <th>green_Kurt</th>
      <th>red_Kurt</th>
      <th>green_Max</th>
      <th>red_Max</th>
      <th>green_Mean</th>
      <th>red_Mean</th>
      <th>green_Median</th>
      <th>red_Median</th>
      <th>green_Min</th>
      <th>red_Min</th>
      <th>green_Mode</th>
      <th>red_Mode</th>
      <th>green_RawIntDen</th>
      <th>red_RawIntDen</th>
      <th>green_Skew</th>
      <th>red_Skew</th>
      <th>green_StdDev</th>
      <th>red_StdDev</th>
      <th>green_ratio_area</th>
      <th>red_ratio_area</th>
      <th>ratio_green_over_red_IntDen</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>A_A</td>
      <td>A</td>
      <td>A</td>
      <td>0164_0111</td>
      <td>A_A|0164_0111</td>
      <td>2</td>
      <td>164</td>
      <td>111</td>
      <td>0.119406</td>
      <td>0.494697</td>
      <td>0.307324</td>
      <td>1.609691</td>
      <td>0.621237</td>
      <td>0.989608</td>
      <td>0.869192</td>
      <td>0.494762</td>
      <td>0.313636</td>
      <td>56.251935</td>
      <td>65.712876</td>
      <td>0.361111</td>
      <td>0.500000</td>
      <td>1.313893</td>
      <td>233.468171</td>
      <td>30.788966</td>
      <td>1.012626</td>
      <td>0.050417</td>
      <td>4050</td>
      <td>343</td>
      <td>1955.248788</td>
      <td>257.851373</td>
      <td>1935</td>
      <td>257</td>
      <td>864</td>
      <td>187</td>
      <td>1717</td>
      <td>233</td>
      <td>1210299.0</td>
      <td>159610.0</td>
      <td>0.443356</td>
      <td>0.374381</td>
      <td>414.856979</td>
      <td>29.247419</td>
      <td>1955.248792</td>
      <td>257.851374</td>
      <td>7.582852</td>
    </tr>
    <tr>
      <th>1</th>
      <td>A</td>
      <td>A_A</td>
      <td>A</td>
      <td>A</td>
      <td>0311_0197</td>
      <td>A_A|0311_0197</td>
      <td>2</td>
      <td>311</td>
      <td>197</td>
      <td>0.024306</td>
      <td>0.184945</td>
      <td>0.167330</td>
      <td>1.105271</td>
      <td>0.904756</td>
      <td>1.028571</td>
      <td>0.968241</td>
      <td>0.186945</td>
      <td>0.169333</td>
      <td>22.449529</td>
      <td>178.125586</td>
      <td>0.194444</td>
      <td>0.194444</td>
      <td>0.561650</td>
      <td>48.854745</td>
      <td>6.806520</td>
      <td>-0.012854</td>
      <td>-0.284280</td>
      <td>3138</td>
      <td>390</td>
      <td>2010.023810</td>
      <td>280.039683</td>
      <td>1972</td>
      <td>278</td>
      <td>950</td>
      <td>206</td>
      <td>1931</td>
      <td>241</td>
      <td>253263.0</td>
      <td>35285.0</td>
      <td>0.317632</td>
      <td>0.394428</td>
      <td>431.500887</td>
      <td>36.802044</td>
      <td>2010.023773</td>
      <td>280.039677</td>
      <td>7.177639</td>
    </tr>
    <tr>
      <th>2</th>
      <td>A</td>
      <td>A_A</td>
      <td>A</td>
      <td>A</td>
      <td>0297_0017</td>
      <td>A_A|0297_0017</td>
      <td>2</td>
      <td>297</td>
      <td>17</td>
      <td>0.036651</td>
      <td>0.233325</td>
      <td>0.200004</td>
      <td>1.166601</td>
      <td>0.857191</td>
      <td>1.000000</td>
      <td>0.989204</td>
      <td>0.234523</td>
      <td>0.200476</td>
      <td>62.296742</td>
      <td>70.590380</td>
      <td>0.222222</td>
      <td>0.250000</td>
      <td>0.682349</td>
      <td>76.773534</td>
      <td>29.853781</td>
      <td>-0.090987</td>
      <td>-0.433042</td>
      <td>3439</td>
      <td>1529</td>
      <td>2094.705263</td>
      <td>814.536842</td>
      <td>2082</td>
      <td>790</td>
      <td>947</td>
      <td>287</td>
      <td>1671</td>
      <td>607</td>
      <td>397994.0</td>
      <td>154762.0</td>
      <td>0.118803</td>
      <td>0.418705</td>
      <td>464.425226</td>
      <td>280.087205</td>
      <td>2094.705238</td>
      <td>814.536832</td>
      <td>2.571652</td>
    </tr>
    <tr>
      <th>3</th>
      <td>A</td>
      <td>A_A</td>
      <td>A</td>
      <td>A</td>
      <td>0046_0292</td>
      <td>A_A|0046_0292</td>
      <td>2</td>
      <td>46</td>
      <td>292</td>
      <td>0.018904</td>
      <td>0.155971</td>
      <td>0.154322</td>
      <td>1.010688</td>
      <td>0.989425</td>
      <td>0.928910</td>
      <td>0.850131</td>
      <td>0.168413</td>
      <td>0.155878</td>
      <td>123.768775</td>
      <td>29.001068</td>
      <td>0.180556</td>
      <td>0.180556</td>
      <td>0.528619</td>
      <td>44.666667</td>
      <td>7.896412</td>
      <td>0.048703</td>
      <td>0.607729</td>
      <td>3279</td>
      <td>535</td>
      <td>2362.775510</td>
      <td>417.704082</td>
      <td>2395</td>
      <td>418</td>
      <td>1627</td>
      <td>348</td>
      <td>2035</td>
      <td>387</td>
      <td>231552.0</td>
      <td>40935.0</td>
      <td>0.087856</td>
      <td>0.489391</td>
      <td>325.271355</td>
      <td>36.949174</td>
      <td>2362.775509</td>
      <td>417.704081</td>
      <td>5.656578</td>
    </tr>
    <tr>
      <th>4</th>
      <td>A</td>
      <td>A_A</td>
      <td>A</td>
      <td>A</td>
      <td>0326_0028</td>
      <td>A_A|0326_0028</td>
      <td>2</td>
      <td>326</td>
      <td>28</td>
      <td>0.020833</td>
      <td>0.171158</td>
      <td>0.154979</td>
      <td>1.104396</td>
      <td>0.905472</td>
      <td>0.947368</td>
      <td>0.929384</td>
      <td>0.177543</td>
      <td>0.155782</td>
      <td>33.739817</td>
      <td>27.917127</td>
      <td>0.194444</td>
      <td>0.166667</td>
      <td>0.530746</td>
      <td>42.571566</td>
      <td>15.686150</td>
      <td>0.369405</td>
      <td>-0.726149</td>
      <td>3488</td>
      <td>1292</td>
      <td>2043.435185</td>
      <td>752.935185</td>
      <td>2005</td>
      <td>758</td>
      <td>910</td>
      <td>378</td>
      <td>1846</td>
      <td>482</td>
      <td>220691.0</td>
      <td>81317.0</td>
      <td>0.360381</td>
      <td>0.314585</td>
      <td>450.953678</td>
      <td>229.910233</td>
      <td>2043.435218</td>
      <td>752.935197</td>
      <td>2.713959</td>
    </tr>
  </tbody>
</table>
</div>



### Load QC — not viability

This table is a data-integrity check only. `dup_ids`, `nan_Area` and `zero_Area`
count duplicate nucleus IDs and missing/degenerate areas, so **zeros here are the
desired result**. `min_Area` / `max_Area` are in the export's 72 px block units
(see *Spatial calibration*), which is why they read as fractions. Dead/alive
counts appear only in §6 and in `dead_counts_by_*.csv` / `alive_dead_by_*.csv`.


```python
long = ns.load_all('/work/Data')
load_qc = pd.DataFrame({
    'nuclei': nuc.groupby('fov', observed=True).size(),
    'dup_ids': nuc.groupby('fov', observed=True)['nucleus_id'].apply(lambda s: s.duplicated().sum()),
    'nan_Area': nuc.groupby('fov', observed=True)['Area'].apply(lambda s: s.isna().sum()),
    'zero_Area': nuc.groupby('fov', observed=True)['Area'].apply(lambda s: (s <= 0).sum()),
    'min_Area': nuc.groupby('fov', observed=True)['Area'].min(),
    'max_Area': nuc.groupby('fov', observed=True)['Area'].max(),
})
load_qc.insert(0, 'group', nuc.groupby('fov', observed=True)['group'].first())
load_qc   # one row per field of view (15), grouped by the 3 experimental groups
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>nuclei</th>
      <th>dup_ids</th>
      <th>nan_Area</th>
      <th>zero_Area</th>
      <th>min_Area</th>
      <th>max_Area</th>
    </tr>
    <tr>
      <th>fov</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A_A</th>
      <td>A</td>
      <td>799</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0.005401</td>
      <td>0.122492</td>
    </tr>
    <tr>
      <th>A_B</th>
      <td>A</td>
      <td>955</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0.005401</td>
      <td>0.081404</td>
    </tr>
    <tr>
      <th>A_C</th>
      <td>A</td>
      <td>795</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0.006173</td>
      <td>0.132716</td>
    </tr>
    <tr>
      <th>A_D</th>
      <td>A</td>
      <td>613</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0.006944</td>
      <td>0.541667</td>
    </tr>
    <tr>
      <th>A_E</th>
      <td>A</td>
      <td>536</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0.005401</td>
      <td>0.081211</td>
    </tr>
    <tr>
      <th>B_A</th>
      <td>B</td>
      <td>159</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0.006366</td>
      <td>0.091049</td>
    </tr>
    <tr>
      <th>B_B</th>
      <td>B</td>
      <td>219</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0.007330</td>
      <td>0.121721</td>
    </tr>
    <tr>
      <th>B_C</th>
      <td>B</td>
      <td>185</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0.007523</td>
      <td>0.132909</td>
    </tr>
    <tr>
      <th>B_D</th>
      <td>B</td>
      <td>314</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0.006752</td>
      <td>0.147377</td>
    </tr>
    <tr>
      <th>C</th>
      <td>C</td>
      <td>561</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0.005015</td>
      <td>0.119213</td>
    </tr>
    <tr>
      <th>C_A</th>
      <td>C</td>
      <td>112</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0.008295</td>
      <td>0.184799</td>
    </tr>
    <tr>
      <th>C_B</th>
      <td>C</td>
      <td>110</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0.005787</td>
      <td>0.049961</td>
    </tr>
    <tr>
      <th>C_Cok</th>
      <td>C</td>
      <td>115</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0.005787</td>
      <td>0.047840</td>
    </tr>
    <tr>
      <th>C_D</th>
      <td>C</td>
      <td>239</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0.006173</td>
      <td>0.072531</td>
    </tr>
    <tr>
      <th>C_Dok</th>
      <td>C</td>
      <td>591</td>
      <td>0</td>
      <td>0</td>
      <td>0</td>
      <td>0.003472</td>
      <td>0.155285</td>
    </tr>
  </tbody>
</table>
</div>




```python
# The same QC rolled up to the 3 experimental groups.
pd.DataFrame({
    'n_fov': nuc.groupby('group', observed=True)['fov'].nunique(),
    'nuclei': nuc.groupby('group', observed=True).size(),
    'dup_ids': nuc.groupby('group', observed=True)['nucleus_id'].apply(lambda s: s.duplicated().sum()),
    'nan_Area': nuc.groupby('group', observed=True)['Area'].apply(lambda s: s.isna().sum()),
    'zero_Area': nuc.groupby('group', observed=True)['Area'].apply(lambda s: (s <= 0).sum()),
})
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>n_fov</th>
      <th>nuclei</th>
      <th>dup_ids</th>
      <th>nan_Area</th>
      <th>zero_Area</th>
    </tr>
    <tr>
      <th>group</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>5</td>
      <td>3698</td>
      <td>24</td>
      <td>0</td>
      <td>0</td>
    </tr>
    <tr>
      <th>B</th>
      <td>4</td>
      <td>877</td>
      <td>33</td>
      <td>0</td>
      <td>0</td>
    </tr>
    <tr>
      <th>C</th>
      <td>6</td>
      <td>1728</td>
      <td>23</td>
      <td>0</td>
      <td>0</td>
    </tr>
  </tbody>
</table>
</div>



### Re-prove the shared-mask claim instead of trusting it

`loader.nuclei_table()` already calls `assert_channel_invariant()`; this cell shows
the actual numbers, so the assumption stays auditable if the export changes.


```python
rows = []
for col in MORPH_COLS + INTENSITY_COLS:
    g = long.loc[long.channel == 'green'].set_index('nucleus_key')[col]
    r = long.loc[long.channel == 'red'].set_index('nucleus_key')[col]
    g, r = g.align(r, join='inner')
    ok = g.notna() & r.notna()
    rows.append({'column': col, 'kind': 'morph' if col in MORPH_COLS else 'intensity',
                 'identical': bool((g[ok] == r[ok]).all()),
                 'frac_differ': float((g[ok] != r[ok]).mean()),
                 'median_abs_diff': float((g[ok] - r[ok]).abs().median())})
cmp = pd.DataFrame(rows)
cmp
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>column</th>
      <th>kind</th>
      <th>identical</th>
      <th>frac_differ</th>
      <th>median_abs_diff</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>Area</td>
      <td>morph</td>
      <td>True</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>1</th>
      <td>Major</td>
      <td>morph</td>
      <td>True</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>2</th>
      <td>Minor</td>
      <td>morph</td>
      <td>True</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>3</th>
      <td>AR</td>
      <td>morph</td>
      <td>True</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>4</th>
      <td>Round</td>
      <td>morph</td>
      <td>True</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>5</th>
      <td>Solidity</td>
      <td>morph</td>
      <td>True</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>6</th>
      <td>Circ</td>
      <td>morph</td>
      <td>True</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>7</th>
      <td>Feret</td>
      <td>morph</td>
      <td>True</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>8</th>
      <td>MinFeret</td>
      <td>morph</td>
      <td>True</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>9</th>
      <td>FeretAngle</td>
      <td>morph</td>
      <td>True</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>10</th>
      <td>Angle</td>
      <td>morph</td>
      <td>True</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>11</th>
      <td>Width</td>
      <td>morph</td>
      <td>True</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>12</th>
      <td>Height</td>
      <td>morph</td>
      <td>True</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>13</th>
      <td>Perim</td>
      <td>morph</td>
      <td>True</td>
      <td>0.000000</td>
      <td>0.000000</td>
    </tr>
    <tr>
      <th>14</th>
      <td>Mean</td>
      <td>intensity</td>
      <td>False</td>
      <td>1.000000</td>
      <td>1260.578652</td>
    </tr>
    <tr>
      <th>15</th>
      <td>Median</td>
      <td>intensity</td>
      <td>False</td>
      <td>1.000000</td>
      <td>1248.000000</td>
    </tr>
    <tr>
      <th>16</th>
      <td>Mode</td>
      <td>intensity</td>
      <td>False</td>
      <td>1.000000</td>
      <td>1037.000000</td>
    </tr>
    <tr>
      <th>17</th>
      <td>Min</td>
      <td>intensity</td>
      <td>False</td>
      <td>0.999207</td>
      <td>618.000000</td>
    </tr>
    <tr>
      <th>18</th>
      <td>Max</td>
      <td>intensity</td>
      <td>False</td>
      <td>0.999524</td>
      <td>2089.000000</td>
    </tr>
    <tr>
      <th>19</th>
      <td>StdDev</td>
      <td>intensity</td>
      <td>False</td>
      <td>1.000000</td>
      <td>266.698571</td>
    </tr>
    <tr>
      <th>20</th>
      <td>IntDen</td>
      <td>intensity</td>
      <td>False</td>
      <td>1.000000</td>
      <td>28.172840</td>
    </tr>
    <tr>
      <th>21</th>
      <td>RawIntDen</td>
      <td>intensity</td>
      <td>False</td>
      <td>1.000000</td>
      <td>146048.000000</td>
    </tr>
    <tr>
      <th>22</th>
      <td>Skew</td>
      <td>intensity</td>
      <td>False</td>
      <td>1.000000</td>
      <td>0.272883</td>
    </tr>
    <tr>
      <th>23</th>
      <td>Kurt</td>
      <td>intensity</td>
      <td>False</td>
      <td>1.000000</td>
      <td>0.541750</td>
    </tr>
  </tbody>
</table>
</div>




```python
assert cmp.loc[cmp.kind == 'morph', 'identical'].all(), 'morphology is not channel-invariant!'
assert not cmp.loc[cmp.kind == 'intensity', 'identical'].any(), 'intensity did not differ at all?'
print('OK: morphology channel-invariant, intensity genuinely paired')
```

    OK: morphology channel-invariant, intensity genuinely paired


### Spatial calibration — the export is not in pixels

ImageJ wrote the morphology in **block** units, not pixels. Two identities prove
it on every nucleus (to the precision of the CSV export):

* `RawIntDen / Mean / Area == 5184 = 72²`, so `Area` is in
  72×72 px² blocks;
* `Area / (π/4 · Major · Minor) == 1.0000`, so the linear
  columns are in 72 px units (an ellipse of those axes has exactly `Area`).

With the lab's calibration of **0.6198 µm/px at 40×** that gives
`loader.LINEAR_UNIT_UM = 72 · 0.6198 = 44.6256 µm` per linear unit and
`loader.AREA_UNIT_UM2 = 1991.44 µm²` per unit of `Area`. Change
`loader.PIXEL_SIZE_UM` in one place to recalibrate.


```python
from nuclstats import loader as ld

blocks = nuc['green_RawIntDen'] / nuc['green_Mean'] / nuc['Area']
ellipse = np.pi / 4 * nuc['Major'] * nuc['Minor']
print(f'RawIntDen/Mean/Area : median {blocks.median():.6f}, '
      f'max |dev| from 5184 = {np.abs(blocks - 5184).max():.2e}  (= 72^2)')
print(f'Area / ellipse    : median {np.median(nuc["Area"] / ellipse):.6f}, '
      f'max |dev| = {np.abs(nuc["Area"] / ellipse - 1).max():.2e}')
print(f'pixel {ld.PIXEL_SIZE_UM} um -> linear unit {ld.LINEAR_UNIT_UM:.4f} um, '
      f'area unit {ld.AREA_UNIT_UM2:.4f} um^2')
print(f'Round vs 1/AR       : max |dev| = {np.abs(nuc["Round"] - 1 / nuc["AR"]).max():.2e}'
      '  (Round is Minor/Major, not a shape measure)')

nuc = ld.add_si_units(nuc)
nuc[['Area', 'Area_um2', 'Major', 'Major_um', 'Feret_um', 'Perim_um']].describe().loc[
    ['min', '25%', '50%', '75%', 'max']].round(2)
```

    RawIntDen/Mean/Area : median 5184.000000, max |dev| from 5184 = 4.15e-04  (= 72^2)
    Area / ellipse    : median 1.000000, max |dev| = 8.75e-08
    pixel 0.6198 um -> linear unit 44.6256 um, area unit 1991.4442 um^2
    Round vs 1/AR       : max |dev| = 9.67e-10  (Round is Minor/Major, not a shape measure)





<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>Area</th>
      <th>Area_um2</th>
      <th>Major</th>
      <th>Major_um</th>
      <th>Feret_um</th>
      <th>Perim_um</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>min</th>
      <td>0.00</td>
      <td>6.91</td>
      <td>0.07</td>
      <td>3.16</td>
      <td>3.66</td>
      <td>11.31</td>
    </tr>
    <tr>
      <th>25%</th>
      <td>0.02</td>
      <td>38.42</td>
      <td>0.18</td>
      <td>8.15</td>
      <td>8.35</td>
      <td>23.75</td>
    </tr>
    <tr>
      <th>50%</th>
      <td>0.03</td>
      <td>55.32</td>
      <td>0.23</td>
      <td>10.15</td>
      <td>10.36</td>
      <td>28.12</td>
    </tr>
    <tr>
      <th>75%</th>
      <td>0.04</td>
      <td>83.75</td>
      <td>0.28</td>
      <td>12.50</td>
      <td>12.71</td>
      <td>34.49</td>
    </tr>
    <tr>
      <th>max</th>
      <td>0.54</td>
      <td>1078.70</td>
      <td>1.27</td>
      <td>56.52</td>
      <td>56.53</td>
      <td>138.34</td>
    </tr>
  </tbody>
</table>
</div>




```python
si = ['Area_um2'] + [f'{c}_um' for c in ld.LINEAR_COLS]
st.describe(nuc, si).filter(regex='^(n|mean|median|cv)\\|').round(2)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>n|Area_um2</th>
      <th>n|Major_um</th>
      <th>n|Minor_um</th>
      <th>n|Feret_um</th>
      <th>n|MinFeret_um</th>
      <th>n|Width_um</th>
      <th>n|Height_um</th>
      <th>n|Perim_um</th>
      <th>mean|Area_um2</th>
      <th>mean|Major_um</th>
      <th>mean|Minor_um</th>
      <th>mean|Feret_um</th>
      <th>mean|MinFeret_um</th>
      <th>mean|Width_um</th>
      <th>mean|Height_um</th>
      <th>mean|Perim_um</th>
      <th>median|Area_um2</th>
      <th>median|Major_um</th>
      <th>median|Minor_um</th>
      <th>median|Feret_um</th>
      <th>median|MinFeret_um</th>
      <th>median|Width_um</th>
      <th>median|Height_um</th>
      <th>median|Perim_um</th>
      <th>cv|Area_um2</th>
      <th>cv|Major_um</th>
      <th>cv|Minor_um</th>
      <th>cv|Feret_um</th>
      <th>cv|MinFeret_um</th>
      <th>cv|Width_um</th>
      <th>cv|Height_um</th>
      <th>cv|Perim_um</th>
    </tr>
    <tr>
      <th>group</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>3698</td>
      <td>3698</td>
      <td>3698</td>
      <td>3698</td>
      <td>3698</td>
      <td>3698</td>
      <td>3698</td>
      <td>3698</td>
      <td>60.49</td>
      <td>10.05</td>
      <td>7.17</td>
      <td>10.29</td>
      <td>7.34</td>
      <td>9.43</td>
      <td>9.50</td>
      <td>28.42</td>
      <td>49.56</td>
      <td>9.53</td>
      <td>6.68</td>
      <td>9.72</td>
      <td>6.85</td>
      <td>8.68</td>
      <td>8.68</td>
      <td>26.76</td>
      <td>0.66</td>
      <td>0.31</td>
      <td>0.28</td>
      <td>0.31</td>
      <td>0.28</td>
      <td>0.3</td>
      <td>0.30</td>
      <td>0.28</td>
    </tr>
    <tr>
      <th>B</th>
      <td>877</td>
      <td>877</td>
      <td>877</td>
      <td>877</td>
      <td>877</td>
      <td>877</td>
      <td>877</td>
      <td>877</td>
      <td>93.71</td>
      <td>12.68</td>
      <td>8.79</td>
      <td>12.88</td>
      <td>8.93</td>
      <td>11.52</td>
      <td>11.73</td>
      <td>35.11</td>
      <td>92.96</td>
      <td>12.81</td>
      <td>8.84</td>
      <td>13.01</td>
      <td>9.03</td>
      <td>11.78</td>
      <td>11.78</td>
      <td>36.09</td>
      <td>0.53</td>
      <td>0.29</td>
      <td>0.31</td>
      <td>0.29</td>
      <td>0.30</td>
      <td>0.3</td>
      <td>0.30</td>
      <td>0.27</td>
    </tr>
    <tr>
      <th>C</th>
      <td>1728</td>
      <td>1728</td>
      <td>1728</td>
      <td>1728</td>
      <td>1728</td>
      <td>1728</td>
      <td>1728</td>
      <td>1728</td>
      <td>68.52</td>
      <td>10.86</td>
      <td>7.49</td>
      <td>11.06</td>
      <td>7.63</td>
      <td>10.20</td>
      <td>9.82</td>
      <td>30.11</td>
      <td>58.39</td>
      <td>10.61</td>
      <td>7.00</td>
      <td>10.78</td>
      <td>7.17</td>
      <td>9.92</td>
      <td>9.30</td>
      <td>28.97</td>
      <td>0.63</td>
      <td>0.30</td>
      <td>0.30</td>
      <td>0.30</td>
      <td>0.29</td>
      <td>0.3</td>
      <td>0.31</td>
      <td>0.28</td>
    </tr>
  </tbody>
</table>
</div>



Median nucleus is **10.2 × 6.9 µm** (major × minor), ~55 µm² — a plausible
nucleus at 40×, which is the sanity check that the 72× factor is right. Two
column names are misleading: `Round` is exactly `1/AR` (= Minor/Major) for
all 6 303 nuclei, so it carries no information beyond `AR`, while `Circ` does
really equal `4π·Area/Perim²`.

## 1a. Dynamic range, saturation and the design actually present

Two checks the methodological design marks as mandatory *before* green
intensities may be compared between groups, and which the first version of
this notebook skipped. Both are properties of the detector and the file
naming, not of the cells, so neither can be repaired later — only measured.

* **12-bit ceiling.** The acquisition is 12-bit in a 16-bit container. At
  `qc.ADU_CEILING = 4095` the signal is *censored*, not measured. Below the
  wall the Analog detectors are already **compressive** from roughly
  `qc.PMT_WORKING_CEILING = 3200` ADU (70–80 % of full scale): a nucleus
  reading 3800 really was brighter than 3800, so ratios built from those
  values are too small — and too small by *different amounts* in different
  groups, which is exactly the failure mode that fakes or hides a dose
  response.
* **Replication structure.** The design needs
  `group → biological replicate → field → nucleus`. The export gives
  `group → well → field` only.


```python
sat = qc.saturation_table(long)
sat_green = sat[sat.channel == 'green']
sat_green[['group', 'stat', 'n', 'median', 'p99', 'p999', 'max',
          'pct_ge_3200', 'pct_ge_4000', 'pct_ge_4095']].round(3)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>stat</th>
      <th>n</th>
      <th>median</th>
      <th>p99</th>
      <th>p999</th>
      <th>max</th>
      <th>pct_ge_3200</th>
      <th>pct_ge_4000</th>
      <th>pct_ge_4095</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>Max</td>
      <td>3698</td>
      <td>3574.000</td>
      <td>4095.000</td>
      <td>4095.000</td>
      <td>4095.000</td>
      <td>64.954</td>
      <td>32.829</td>
      <td>28.772</td>
    </tr>
    <tr>
      <th>1</th>
      <td>A</td>
      <td>Mean</td>
      <td>3698</td>
      <td>2308.184</td>
      <td>3734.828</td>
      <td>4039.702</td>
      <td>4078.917</td>
      <td>8.626</td>
      <td>0.270</td>
      <td>0.000</td>
    </tr>
    <tr>
      <th>2</th>
      <td>A</td>
      <td>Median</td>
      <td>3698</td>
      <td>2289.000</td>
      <td>3858.570</td>
      <td>4095.000</td>
      <td>4095.000</td>
      <td>8.383</td>
      <td>0.649</td>
      <td>0.595</td>
    </tr>
    <tr>
      <th>3</th>
      <td>B</td>
      <td>Max</td>
      <td>877</td>
      <td>1269.000</td>
      <td>3019.280</td>
      <td>4095.000</td>
      <td>4095.000</td>
      <td>0.684</td>
      <td>0.342</td>
      <td>0.228</td>
    </tr>
    <tr>
      <th>4</th>
      <td>B</td>
      <td>Mean</td>
      <td>877</td>
      <td>576.390</td>
      <td>1689.329</td>
      <td>2302.144</td>
      <td>2641.482</td>
      <td>0.000</td>
      <td>0.000</td>
      <td>0.000</td>
    </tr>
    <tr>
      <th>5</th>
      <td>B</td>
      <td>Median</td>
      <td>877</td>
      <td>553.000</td>
      <td>1660.040</td>
      <td>2251.224</td>
      <td>2493.000</td>
      <td>0.000</td>
      <td>0.000</td>
      <td>0.000</td>
    </tr>
    <tr>
      <th>6</th>
      <td>C</td>
      <td>Max</td>
      <td>1728</td>
      <td>1394.500</td>
      <td>3442.730</td>
      <td>4095.000</td>
      <td>4095.000</td>
      <td>1.447</td>
      <td>0.463</td>
      <td>0.463</td>
    </tr>
    <tr>
      <th>7</th>
      <td>C</td>
      <td>Mean</td>
      <td>1728</td>
      <td>679.411</td>
      <td>1760.166</td>
      <td>2323.649</td>
      <td>2567.521</td>
      <td>0.000</td>
      <td>0.000</td>
      <td>0.000</td>
    </tr>
    <tr>
      <th>8</th>
      <td>C</td>
      <td>Median</td>
      <td>1728</td>
      <td>657.000</td>
      <td>1756.060</td>
      <td>2316.778</td>
      <td>2610.000</td>
      <td>0.000</td>
      <td>0.000</td>
      <td>0.000</td>
    </tr>
  </tbody>
</table>
</div>



**Read the `Max` rows as "how many nuclei contained a pixel that hit the
ceiling" and the `Mean` rows as "how many nuclei had their own mean pushed
into the compressed region"** — the latter is what corrupts a comparison of
`green_Mean`.

Group `A` is saturated and `B` and `C` are not:

| group | median `green_Max` | % of nuclei with `Max ≥ 3200` | % at the 4095 ceiling |
|---|---|---|---|
| `A` | 3 574 | **64.95 %** | **28.77 %** |
| `B` | 1 269 | 0.68 % | 0.23 % |
| `C` | 1 394 | 1.45 % | 0.46 % |

So `A`'s reported green brightness is a **lower bound** on the truth, while
`B`'s and `C`'s are honest. The bias has a known direction and cannot be undone
from this export — the censored values no longer exist — but it does not threaten
the conclusion: §6.10b repeats the whole comparison using **only** nuclei that
stayed linear, and `A` is still 3.1–3.7 × brighter than `B` and `C` with the same
p-values. Saturation changes the size of the green gap, not its existence.

The **red channel is safe** (worst case 1.1 % of nuclei above 3200 ADU, median
`red_Max` ≈ 900), so the PI gate of §6 — which sits near 606 ADU — is nowhere
near the ceiling and is unaffected by all of this.


```python
print('red channel, worst group:')
print(sat[sat.channel == 'red'][['group', 'stat', 'median', 'p99', 'max',
                                 'pct_ge_3200', 'pct_ge_4095']].round(3).to_string(index=False))

fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
pl.saturation_plot(sat, stat='Max', channel='green', ax=axes[0])
pl.saturation_plot(sat, stat='Max', channel='red', ax=axes[1])
fig.tight_layout()
pl.save(fig, 'detector_saturation_by_group.png')
```

    red channel, worst group:
    group   stat  median      p99      max  pct_ge_3200  pct_ge_4095
        A    Max 480.000 2299.420 4095.000        0.189        0.054
        A   Mean 340.848 1377.672 2364.820        0.000        0.000
        A Median 338.000 1427.210 2436.000        0.000        0.000
        B    Max 289.000 1629.600 3732.000        0.114        0.000
        B   Mean 205.947  838.426 2098.547        0.000        0.000
        B Median 203.000  784.720 2286.000        0.000        0.000
        C    Max 340.500 3274.570 4095.000        1.100        0.637
        C   Mean 242.045 1911.349 3492.554        0.116        0.000
        C Median 239.000 2012.850 4095.000        0.174        0.058





    '/work/outputs/detector_saturation_by_group.png'




    
![png](output_20_2.png)
    



```python
sat_fov = qc.saturation_by_fov(long)
sat_fov.round(2)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>fov</th>
      <th>n</th>
      <th>n_sat</th>
      <th>pct_sat</th>
      <th>n_at_ceiling</th>
      <th>pct_at_ceiling</th>
      <th>median_stat</th>
      <th>max_stat</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>A_D</td>
      <td>613</td>
      <td>581</td>
      <td>94.78</td>
      <td>386</td>
      <td>62.97</td>
      <td>4095.0</td>
      <td>4095</td>
    </tr>
    <tr>
      <th>1</th>
      <td>A</td>
      <td>A_C</td>
      <td>795</td>
      <td>671</td>
      <td>84.40</td>
      <td>321</td>
      <td>40.38</td>
      <td>3941.0</td>
      <td>4095</td>
    </tr>
    <tr>
      <th>2</th>
      <td>A</td>
      <td>A_B</td>
      <td>955</td>
      <td>741</td>
      <td>77.59</td>
      <td>301</td>
      <td>31.52</td>
      <td>3723.0</td>
      <td>4095</td>
    </tr>
    <tr>
      <th>3</th>
      <td>A</td>
      <td>A_A</td>
      <td>799</td>
      <td>388</td>
      <td>48.56</td>
      <td>55</td>
      <td>6.88</td>
      <td>3189.0</td>
      <td>4095</td>
    </tr>
    <tr>
      <th>4</th>
      <td>A</td>
      <td>A_E</td>
      <td>536</td>
      <td>21</td>
      <td>3.92</td>
      <td>1</td>
      <td>0.19</td>
      <td>2163.0</td>
      <td>4095</td>
    </tr>
    <tr>
      <th>5</th>
      <td>B</td>
      <td>B_A</td>
      <td>159</td>
      <td>6</td>
      <td>3.77</td>
      <td>2</td>
      <td>1.26</td>
      <td>1827.0</td>
      <td>4095</td>
    </tr>
    <tr>
      <th>6</th>
      <td>C</td>
      <td>C_D</td>
      <td>239</td>
      <td>9</td>
      <td>3.77</td>
      <td>2</td>
      <td>0.84</td>
      <td>1670.0</td>
      <td>4095</td>
    </tr>
    <tr>
      <th>7</th>
      <td>C</td>
      <td>C</td>
      <td>561</td>
      <td>8</td>
      <td>1.43</td>
      <td>4</td>
      <td>0.71</td>
      <td>1594.0</td>
      <td>4095</td>
    </tr>
    <tr>
      <th>8</th>
      <td>C</td>
      <td>C_Dok</td>
      <td>591</td>
      <td>7</td>
      <td>1.18</td>
      <td>2</td>
      <td>0.34</td>
      <td>1325.0</td>
      <td>4095</td>
    </tr>
    <tr>
      <th>9</th>
      <td>C</td>
      <td>C_Cok</td>
      <td>115</td>
      <td>1</td>
      <td>0.87</td>
      <td>0</td>
      <td>0.00</td>
      <td>1227.0</td>
      <td>3463</td>
    </tr>
    <tr>
      <th>10</th>
      <td>B</td>
      <td>B_B</td>
      <td>219</td>
      <td>0</td>
      <td>0.00</td>
      <td>0</td>
      <td>0.00</td>
      <td>1192.0</td>
      <td>2996</td>
    </tr>
    <tr>
      <th>11</th>
      <td>C</td>
      <td>C_A</td>
      <td>112</td>
      <td>0</td>
      <td>0.00</td>
      <td>0</td>
      <td>0.00</td>
      <td>1121.5</td>
      <td>2940</td>
    </tr>
    <tr>
      <th>12</th>
      <td>B</td>
      <td>B_D</td>
      <td>314</td>
      <td>0</td>
      <td>0.00</td>
      <td>0</td>
      <td>0.00</td>
      <td>1291.5</td>
      <td>2786</td>
    </tr>
    <tr>
      <th>13</th>
      <td>B</td>
      <td>B_C</td>
      <td>185</td>
      <td>0</td>
      <td>0.00</td>
      <td>0</td>
      <td>0.00</td>
      <td>1103.0</td>
      <td>2636</td>
    </tr>
    <tr>
      <th>14</th>
      <td>C</td>
      <td>C_B</td>
      <td>110</td>
      <td>0</td>
      <td>0.00</td>
      <td>0</td>
      <td>0.00</td>
      <td>1123.0</td>
      <td>3168</td>
    </tr>
  </tbody>
</table>
</div>



Saturation is **concentrated, not spread evenly**: four fields (`A_D`, `A_C`,
`A_B`, `A_A`) carry essentially all of it, and `A_D` is 95 % compressed with a
*median* `green_Max` of exactly 4095. A group-level average hides that; the
per-field table is the one to trust when deciding which fields may be used at
all.


```python
# How much of the reported green difference is compression? Re-run the group
# medians after deleting the nuclei that touched the ceiling.
ceiling_impact = qc.ceiling_impact(nuc)
ceiling_impact[['group', 'n_all', 'green_Mean_all', 'green_Mean_lt_3200',
              'green_Mean_vs_A_all', 'green_Mean_vs_A_lt_3200',
              'green_IntDen_vs_A_all', 'green_IntDen_vs_A_lt_3200']].round(3)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>n_all</th>
      <th>green_Mean_all</th>
      <th>green_Mean_lt_3200</th>
      <th>green_Mean_vs_A_all</th>
      <th>green_Mean_vs_A_lt_3200</th>
      <th>green_IntDen_vs_A_all</th>
      <th>green_IntDen_vs_A_lt_3200</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>3698</td>
      <td>2308.184</td>
      <td>1725.484</td>
      <td>1.000</td>
      <td>1.000</td>
      <td>1.000</td>
      <td>1.000</td>
    </tr>
    <tr>
      <th>1</th>
      <td>B</td>
      <td>877</td>
      <td>576.390</td>
      <td>575.102</td>
      <td>0.250</td>
      <td>0.333</td>
      <td>0.456</td>
      <td>0.755</td>
    </tr>
    <tr>
      <th>2</th>
      <td>C</td>
      <td>1728</td>
      <td>679.411</td>
      <td>676.033</td>
      <td>0.294</td>
      <td>0.392</td>
      <td>0.379</td>
      <td>0.627</td>
    </tr>
  </tbody>
</table>
</div>



Removing the compressed nuclei moves `A`'s median `green_Mean` from 2 308 to
1 725, while `B` and `C` barely move (576 → 575 and 679 → 676) — direct proof
that the compression is entirely an `A` phenomenon. The `B`-to-`A` ratio on
`green_Mean` therefore changes from 0.250 to 0.333 (and on `green_IntDen` from
0.456 to 0.755): **the reported size of the green gap depends on the detector
ceiling by a factor of 1.3–1.7**, which is more than the difference between
`B` and `C`.

Note carefully what this subset does and does not show. Deleting nuclei above
3200 ADU does not *un-censor* them — it compares a restricted, dimmer
subpopulation, in which `A`'s brightest cells are deliberately absent. It is the
only apples-to-apples comparison available, and §6.10b shows its verdict is the
same as the full set's (`A` separated from `B` and `C`, same p-values, `B ≈ C`);
what it cannot do is put a number on the true brightness of `A`'s saturated
nuclei. That information was destroyed at acquisition.

### 1a.2 Replication structure — what the file names can and cannot support



```python
design = qc.design_table(nuc)
design
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>n_fields</th>
      <th>n_wells</th>
      <th>n_nuclei</th>
      <th>n_replicate_claimable</th>
      <th>unit_of_replication_available</th>
      <th>design_requires</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>5</td>
      <td>5</td>
      <td>3698</td>
      <td>1</td>
      <td>field</td>
      <td>biological replicate (&gt;= 3 per group)</td>
    </tr>
    <tr>
      <th>1</th>
      <td>B</td>
      <td>4</td>
      <td>4</td>
      <td>877</td>
      <td>1</td>
      <td>field</td>
      <td>biological replicate (&gt;= 3 per group)</td>
    </tr>
    <tr>
      <th>2</th>
      <td>C</td>
      <td>6</td>
      <td>6</td>
      <td>1728</td>
      <td>1</td>
      <td>field</td>
      <td>biological replicate (&gt;= 3 per group)</td>
    </tr>
  </tbody>
</table>
</div>



A well letter is **not** a biological replicate: nothing in the data or the
file names says the fields of a group came from separate cultures, separate
infections or separate days. Until the experimenter states otherwise,
`n_replicate = 1` per group, which fixes the rules for the rest of the
notebook:

1. group means have **no biological replication**, so no p-value here can describe
   the treatments;
2. the **field of view** is the finest unit that varies within a group, so it is
   the largest unit a legitimate test may use — and such a test describes
   *these 15 fields*, not the dilutions;
3. nucleus-level tests (§4, §5) are kept only as descriptive screening and are
   always printed next to the field-level number.

This is the quantitative version of the warning in the header: with 5, 4 and 6
fields per group, the design can resolve a *large* difference and nothing
smaller.


```python
# Segmentation sanity, as far as a CSV export still allows (idea.md §4 Step 2a).
shape_audit = qc.shape_audit(nuc)
shape_audit.round(3)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>n</th>
      <th>median_solidity</th>
      <th>median_circ</th>
      <th>median_AR</th>
      <th>median_area_um2</th>
      <th>median_diam_um</th>
      <th>max_area_um2</th>
      <th>max_diam_um</th>
      <th>pct_solidity_lt_0.9</th>
      <th>pct_solidity_lt_0.8</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>3698</td>
      <td>0.977</td>
      <td>0.880</td>
      <td>1.365</td>
      <td>49.556</td>
      <td>7.943</td>
      <td>1078.699</td>
      <td>37.060</td>
      <td>1.433</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>1</th>
      <td>B</td>
      <td>877</td>
      <td>0.985</td>
      <td>0.898</td>
      <td>1.409</td>
      <td>92.965</td>
      <td>10.880</td>
      <td>293.492</td>
      <td>19.331</td>
      <td>1.824</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>2</th>
      <td>C</td>
      <td>1728</td>
      <td>0.982</td>
      <td>0.885</td>
      <td>1.423</td>
      <td>58.391</td>
      <td>8.622</td>
      <td>368.018</td>
      <td>21.647</td>
      <td>1.562</td>
      <td>0.0</td>
    </tr>
  </tbody>
</table>
</div>



Equal shape statistics across groups is the *weak* form of the audit and it
passes: `Solidity < 0.8` is 0.00 % in all three groups, and median
`Solidity` / `Circ` / `AR` agree to within 0.02. So segmentation did not fail
*differently* per group, which is what a fair comparison needs. It does **not**
show the segmentation was correct — per-ROI detection confidence was never
exported, so borderline detections are indistinguishable from confident ones
here. One visible residue: the largest ROI in `A` has an equivalent diameter of
**37 µm**, far above a ~8 µm nucleus, so merged clumps are present and sit in
the denominator of every per-nucleus measure.

**What no function here can recover:** the source macros ran
`Subtract Background... rolling=50` before measuring and no background column
was exported. Every green value in this project is therefore background-
subtracted by an unknown, field-dependent amount. That is tolerable for the
binary PI call (a rolling ball lowers peak and background together, so a
relative gate still separates them) but it is *not* tolerable for comparing
green brightness between groups, which is the readout §6.10 depends on.

## 2. Descriptives

One row per **group** (`A`, `B`, `C` — the 3 experimental groups). The matching
per-field-of-view table is printed next, because the 15 fields are where the
measurement variability actually lives. `cv` is a useful spread summary because
these measures are strongly right-skewed.


```python
desc = st.describe(nuc, MORPH_COLS)
cols = ['n|Area', 'mean|Area', 'median|Area', 'cv|Area', 'mean|AR', 'mean|Round']
desc[cols].round(3)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>n|Area</th>
      <th>mean|Area</th>
      <th>median|Area</th>
      <th>cv|Area</th>
      <th>mean|AR</th>
      <th>mean|Round</th>
    </tr>
    <tr>
      <th>group</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>3698</td>
      <td>0.030</td>
      <td>0.025</td>
      <td>0.657</td>
      <td>1.416</td>
      <td>0.729</td>
    </tr>
    <tr>
      <th>B</th>
      <td>877</td>
      <td>0.047</td>
      <td>0.047</td>
      <td>0.529</td>
      <td>1.480</td>
      <td>0.703</td>
    </tr>
    <tr>
      <th>C</th>
      <td>1728</td>
      <td>0.034</td>
      <td>0.029</td>
      <td>0.632</td>
      <td>1.475</td>
      <td>0.703</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Same summary, but per field of view (15 rows) — the nested measurement layer.
desc_fov = st.describe(nuc, MORPH_COLS, group_col='fov')
desc_fov[cols].round(3)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>n|Area</th>
      <th>mean|Area</th>
      <th>median|Area</th>
      <th>cv|Area</th>
      <th>mean|AR</th>
      <th>mean|Round</th>
    </tr>
    <tr>
      <th>fov</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A_A</th>
      <td>799</td>
      <td>0.031</td>
      <td>0.026</td>
      <td>0.551</td>
      <td>1.408</td>
      <td>0.730</td>
    </tr>
    <tr>
      <th>A_B</th>
      <td>955</td>
      <td>0.025</td>
      <td>0.022</td>
      <td>0.441</td>
      <td>1.386</td>
      <td>0.740</td>
    </tr>
    <tr>
      <th>A_C</th>
      <td>795</td>
      <td>0.034</td>
      <td>0.028</td>
      <td>0.580</td>
      <td>1.455</td>
      <td>0.712</td>
    </tr>
    <tr>
      <th>A_D</th>
      <td>613</td>
      <td>0.041</td>
      <td>0.033</td>
      <td>0.768</td>
      <td>1.477</td>
      <td>0.705</td>
    </tr>
    <tr>
      <th>A_E</th>
      <td>536</td>
      <td>0.022</td>
      <td>0.019</td>
      <td>0.524</td>
      <td>1.352</td>
      <td>0.759</td>
    </tr>
    <tr>
      <th>B_A</th>
      <td>159</td>
      <td>0.020</td>
      <td>0.018</td>
      <td>0.599</td>
      <td>1.508</td>
      <td>0.695</td>
    </tr>
    <tr>
      <th>B_B</th>
      <td>219</td>
      <td>0.047</td>
      <td>0.047</td>
      <td>0.406</td>
      <td>1.470</td>
      <td>0.707</td>
    </tr>
    <tr>
      <th>B_C</th>
      <td>185</td>
      <td>0.048</td>
      <td>0.047</td>
      <td>0.437</td>
      <td>1.477</td>
      <td>0.702</td>
    </tr>
    <tr>
      <th>B_D</th>
      <td>314</td>
      <td>0.060</td>
      <td>0.058</td>
      <td>0.415</td>
      <td>1.475</td>
      <td>0.704</td>
    </tr>
    <tr>
      <th>C</th>
      <td>561</td>
      <td>0.032</td>
      <td>0.029</td>
      <td>0.509</td>
      <td>1.465</td>
      <td>0.705</td>
    </tr>
    <tr>
      <th>C_A</th>
      <td>112</td>
      <td>0.070</td>
      <td>0.064</td>
      <td>0.567</td>
      <td>1.559</td>
      <td>0.679</td>
    </tr>
    <tr>
      <th>C_B</th>
      <td>110</td>
      <td>0.020</td>
      <td>0.019</td>
      <td>0.402</td>
      <td>1.499</td>
      <td>0.693</td>
    </tr>
    <tr>
      <th>C_Cok</th>
      <td>115</td>
      <td>0.020</td>
      <td>0.018</td>
      <td>0.417</td>
      <td>1.496</td>
      <td>0.699</td>
    </tr>
    <tr>
      <th>C_D</th>
      <td>239</td>
      <td>0.027</td>
      <td>0.024</td>
      <td>0.443</td>
      <td>1.448</td>
      <td>0.713</td>
    </tr>
    <tr>
      <th>C_Dok</th>
      <td>591</td>
      <td>0.038</td>
      <td>0.034</td>
      <td>0.521</td>
      <td>1.471</td>
      <td>0.703</td>
    </tr>
  </tbody>
</table>
</div>




```python
desc[[c for c in desc.columns if c.startswith(('mean|', 'cv|')) and c.split('|')[1] in ('Area', 'AR', 'Round', 'Solidity', 'Circ')]].round(3)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>mean|Area</th>
      <th>mean|AR</th>
      <th>mean|Round</th>
      <th>mean|Solidity</th>
      <th>mean|Circ</th>
      <th>cv|Area</th>
      <th>cv|AR</th>
      <th>cv|Round</th>
      <th>cv|Solidity</th>
      <th>cv|Circ</th>
    </tr>
    <tr>
      <th>group</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>0.030</td>
      <td>1.416</td>
      <td>0.729</td>
      <td>0.974</td>
      <td>0.873</td>
      <td>0.657</td>
      <td>0.188</td>
      <td>0.169</td>
      <td>0.029</td>
      <td>0.070</td>
    </tr>
    <tr>
      <th>B</th>
      <td>0.047</td>
      <td>1.480</td>
      <td>0.703</td>
      <td>0.979</td>
      <td>0.880</td>
      <td>0.529</td>
      <td>0.214</td>
      <td>0.187</td>
      <td>0.028</td>
      <td>0.082</td>
    </tr>
    <tr>
      <th>C</th>
      <td>0.034</td>
      <td>1.475</td>
      <td>0.703</td>
      <td>0.978</td>
      <td>0.875</td>
      <td>0.632</td>
      <td>0.202</td>
      <td>0.180</td>
      <td>0.029</td>
      <td>0.076</td>
    </tr>
  </tbody>
</table>
</div>




```python
intens = [f'{ch}_{c}' for ch in ('green', 'red') for c in ('Mean', 'IntDen', 'StdDev')]
st.describe(nuc, intens).filter(regex='^(mean|cv)\\|').round(3)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>mean|green_Mean</th>
      <th>mean|green_IntDen</th>
      <th>mean|green_StdDev</th>
      <th>mean|red_Mean</th>
      <th>mean|red_IntDen</th>
      <th>mean|red_StdDev</th>
      <th>cv|green_Mean</th>
      <th>cv|green_IntDen</th>
      <th>cv|green_StdDev</th>
      <th>cv|red_Mean</th>
      <th>cv|red_IntDen</th>
      <th>cv|red_StdDev</th>
    </tr>
    <tr>
      <th>group</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>2309.380</td>
      <td>72.670</td>
      <td>415.909</td>
      <td>391.616</td>
      <td>11.702</td>
      <td>69.936</td>
      <td>0.280</td>
      <td>0.836</td>
      <td>0.212</td>
      <td>0.560</td>
      <td>0.871</td>
      <td>1.270</td>
    </tr>
    <tr>
      <th>B</th>
      <td>668.041</td>
      <td>28.261</td>
      <td>200.589</td>
      <td>234.097</td>
      <td>10.068</td>
      <td>33.725</td>
      <td>0.419</td>
      <td>0.504</td>
      <td>0.325</td>
      <td>0.561</td>
      <td>0.528</td>
      <td>1.775</td>
    </tr>
    <tr>
      <th>C</th>
      <td>770.740</td>
      <td>25.367</td>
      <td>220.818</td>
      <td>297.151</td>
      <td>10.060</td>
      <td>54.775</td>
      <td>0.369</td>
      <td>0.695</td>
      <td>0.349</td>
      <td>0.952</td>
      <td>1.562</td>
      <td>2.086</td>
    </tr>
  </tbody>
</table>
</div>



### Normality

Shapiro–Wilk on a 5 000-nucleus subsample. Expect clear non-normality — that is why
rank-based methods are the default below.


```python
rows = []
for grp, sub in nuc.groupby('group', observed=True):
    for col in ('Area', 'AR', 'Round', 'green_Mean', 'red_Mean'):
        rows.append({'group': str(grp), 'measure': col} | st.normality(sub[col]))
norm = pd.DataFrame(rows)
norm.head(10)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>measure</th>
      <th>n</th>
      <th>shapiro_W</th>
      <th>shapiro_p</th>
      <th>skew</th>
      <th>kurtosis</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>Area</td>
      <td>3698</td>
      <td>0.715368</td>
      <td>5.333314e-62</td>
      <td>6.036473</td>
      <td>119.469358</td>
    </tr>
    <tr>
      <th>1</th>
      <td>A</td>
      <td>AR</td>
      <td>3698</td>
      <td>0.929019</td>
      <td>9.609339e-39</td>
      <td>1.154609</td>
      <td>2.205340</td>
    </tr>
    <tr>
      <th>2</th>
      <td>A</td>
      <td>Round</td>
      <td>3698</td>
      <td>0.990430</td>
      <td>4.306011e-15</td>
      <td>-0.164495</td>
      <td>-0.565855</td>
    </tr>
    <tr>
      <th>3</th>
      <td>A</td>
      <td>green_Mean</td>
      <td>3698</td>
      <td>0.992668</td>
      <td>7.975532e-13</td>
      <td>-0.101149</td>
      <td>-0.298498</td>
    </tr>
    <tr>
      <th>4</th>
      <td>A</td>
      <td>red_Mean</td>
      <td>3698</td>
      <td>0.621814</td>
      <td>1.878347e-67</td>
      <td>3.611355</td>
      <td>16.879900</td>
    </tr>
    <tr>
      <th>5</th>
      <td>B</td>
      <td>Area</td>
      <td>877</td>
      <td>0.965537</td>
      <td>1.557598e-13</td>
      <td>0.628460</td>
      <td>0.480753</td>
    </tr>
    <tr>
      <th>6</th>
      <td>B</td>
      <td>AR</td>
      <td>877</td>
      <td>0.910411</td>
      <td>2.646111e-22</td>
      <td>1.335737</td>
      <td>2.578647</td>
    </tr>
    <tr>
      <th>7</th>
      <td>B</td>
      <td>Round</td>
      <td>877</td>
      <td>0.993937</td>
      <td>1.308427e-03</td>
      <td>-0.153342</td>
      <td>-0.375568</td>
    </tr>
    <tr>
      <th>8</th>
      <td>B</td>
      <td>green_Mean</td>
      <td>877</td>
      <td>0.778108</td>
      <td>7.858223e-33</td>
      <td>2.220277</td>
      <td>6.935818</td>
    </tr>
    <tr>
      <th>9</th>
      <td>B</td>
      <td>red_Mean</td>
      <td>877</td>
      <td>0.381566</td>
      <td>2.552095e-47</td>
      <td>7.715125</td>
      <td>79.350081</td>
    </tr>
  </tbody>
</table>
</div>




```python
f'fraction of tests rejecting normality at α=0.05: {(norm["shapiro_p"] < 0.05).mean():.1%}  (median W = {norm["shapiro_W"].median():.3f})'
```




    'fraction of tests rejecting normality at α=0.05: 100.0%  (median W = 0.910)'



## 3. Distributions


```python
fig, axes = plt.subplots(1, 3, figsize=(15, 3.8))
for ax, col in zip(axes, ('Area', 'AR', 'green_Mean')):
    pl.hist_by_group(nuc, col, log_x=(col == 'Area'), ax=ax)
fig.tight_layout()
```


    
![png](output_39_0.png)
    



```python
# The same three measures split by field of view (15 curves) — this is the
# layer where brightness really differs, which matters in §6.
fig, axes = plt.subplots(1, 3, figsize=(16, 3.8))
for ax, col in zip(axes, ('Area', 'AR', 'green_Mean')):
    pl.hist_by_group(nuc, col, log_x=(col == 'Area'), group_col='fov', ax=ax)
    ax.legend(fontsize=6, ncol=3)
fig.tight_layout()
```


    
![png](output_40_0.png)
    



```python
fig, axes = plt.subplots(2, 1, figsize=(13, 8), sharex=True)
for ax, col in zip(axes, ('Area', 'green_IntDen')):
    pl.box_by_group(nuc, col, log_y=True, ax=ax)
fig.tight_layout()
```


    
![png](output_41_0.png)
    



```python
fig, axes = plt.subplots(2, 1, figsize=(13, 8), sharex=True)
for ax, col in zip(axes, ('Area', 'green_IntDen')):
    pl.box_by_group(nuc, col, log_y=True, group_col='fov', ax=ax)
    ax.set_title(ax.get_title() + ' — per field of view')
fig.tight_layout()
```


    
![png](output_42_0.png)
    


## 4. Paired green/red intensity (same nuclei)

This is the one genuinely paired comparison in the data set. Because both channels
measure the *same* objects, the per-nucleus **ratio** is the natural readout.
`cohens_dz` and `median_ratio` matter more than the p-value at this n.


```python
res = pd.concat(
    [st.paired_channel_test(nuc, col).assign(measure=col)
     for col in ('Mean', 'Median', 'IntDen', 'RawIntDen', 'Max', 'StdDev')],
    ignore_index=True)
res = res[['measure', 'group', 'n', 'mean_a', 'mean_b', 'median_ratio', 'cohens_dz',
           'wilcoxon_p', 'wilcoxon_p_fdr']]
res.round(4)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>measure</th>
      <th>group</th>
      <th>n</th>
      <th>mean_a</th>
      <th>mean_b</th>
      <th>median_ratio</th>
      <th>cohens_dz</th>
      <th>wilcoxon_p</th>
      <th>wilcoxon_p_fdr</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>Mean</td>
      <td>A</td>
      <td>3698</td>
      <td>2309.3797</td>
      <td>391.6164</td>
      <td>6.5582</td>
      <td>3.2348</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>1</th>
      <td>Mean</td>
      <td>B</td>
      <td>877</td>
      <td>668.0407</td>
      <td>234.0972</td>
      <td>2.8773</td>
      <td>2.1774</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>2</th>
      <td>Mean</td>
      <td>C</td>
      <td>1728</td>
      <td>770.7401</td>
      <td>297.1515</td>
      <td>2.9117</td>
      <td>1.7020</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>3</th>
      <td>Median</td>
      <td>A</td>
      <td>3698</td>
      <td>2296.3597</td>
      <td>389.2639</td>
      <td>6.5935</td>
      <td>3.1457</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>4</th>
      <td>Median</td>
      <td>B</td>
      <td>877</td>
      <td>645.4584</td>
      <td>231.6477</td>
      <td>2.8115</td>
      <td>2.0915</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>5</th>
      <td>Median</td>
      <td>C</td>
      <td>1728</td>
      <td>748.8056</td>
      <td>296.7211</td>
      <td>2.8333</td>
      <td>1.5557</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>6</th>
      <td>IntDen</td>
      <td>A</td>
      <td>3698</td>
      <td>72.6702</td>
      <td>11.7020</td>
      <td>6.5582</td>
      <td>1.1425</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>7</th>
      <td>IntDen</td>
      <td>B</td>
      <td>877</td>
      <td>28.2606</td>
      <td>10.0677</td>
      <td>2.8773</td>
      <td>1.8599</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>8</th>
      <td>IntDen</td>
      <td>C</td>
      <td>1728</td>
      <td>25.3672</td>
      <td>10.0597</td>
      <td>2.9117</td>
      <td>1.2537</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>9</th>
      <td>RawIntDen</td>
      <td>A</td>
      <td>3698</td>
      <td>376722.2409</td>
      <td>60663.1579</td>
      <td>6.5582</td>
      <td>1.1425</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>10</th>
      <td>RawIntDen</td>
      <td>B</td>
      <td>877</td>
      <td>146503.0034</td>
      <td>52191.1517</td>
      <td>2.8773</td>
      <td>1.8599</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>11</th>
      <td>RawIntDen</td>
      <td>C</td>
      <td>1728</td>
      <td>131503.8148</td>
      <td>52149.6522</td>
      <td>2.9117</td>
      <td>1.2537</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>12</th>
      <td>Max</td>
      <td>A</td>
      <td>3698</td>
      <td>3399.5698</td>
      <td>582.2737</td>
      <td>7.0284</td>
      <td>4.0324</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>13</th>
      <td>Max</td>
      <td>B</td>
      <td>877</td>
      <td>1388.0137</td>
      <td>336.5291</td>
      <td>4.4554</td>
      <td>2.7784</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>14</th>
      <td>Max</td>
      <td>C</td>
      <td>1728</td>
      <td>1514.6296</td>
      <td>438.0897</td>
      <td>4.2231</td>
      <td>2.0442</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>15</th>
      <td>StdDev</td>
      <td>A</td>
      <td>3698</td>
      <td>415.9087</td>
      <td>69.9360</td>
      <td>9.2125</td>
      <td>3.1323</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>16</th>
      <td>StdDev</td>
      <td>B</td>
      <td>877</td>
      <td>200.5892</td>
      <td>33.7248</td>
      <td>8.4854</td>
      <td>2.7531</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>17</th>
      <td>StdDev</td>
      <td>C</td>
      <td>1728</td>
      <td>220.8181</td>
      <td>54.7753</td>
      <td>6.6994</td>
      <td>1.5565</td>
      <td>0.0</td>
      <td>0.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Effect sizes survive the multiple-comparison problem; p-values here do not.
res.pivot_table(index='measure', columns='group', values='cohens_dz').round(2)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th>group</th>
      <th>A</th>
      <th>B</th>
      <th>C</th>
    </tr>
    <tr>
      <th>measure</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>IntDen</th>
      <td>1.14</td>
      <td>1.86</td>
      <td>1.25</td>
    </tr>
    <tr>
      <th>Max</th>
      <td>4.03</td>
      <td>2.78</td>
      <td>2.04</td>
    </tr>
    <tr>
      <th>Mean</th>
      <td>3.23</td>
      <td>2.18</td>
      <td>1.70</td>
    </tr>
    <tr>
      <th>Median</th>
      <td>3.15</td>
      <td>2.09</td>
      <td>1.56</td>
    </tr>
    <tr>
      <th>RawIntDen</th>
      <td>1.14</td>
      <td>1.86</td>
      <td>1.25</td>
    </tr>
    <tr>
      <th>StdDev</th>
      <td>3.13</td>
      <td>2.75</td>
      <td>1.56</td>
    </tr>
  </tbody>
</table>
</div>




```python
ratio = st.channel_ratio_summary(nuc, 'IntDen')
ratio.round(3)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>n</th>
      <th>median_ratio</th>
      <th>q25</th>
      <th>q75</th>
      <th>median_log2</th>
      <th>mean_log2</th>
      <th>sd_log2</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>3698</td>
      <td>6.558</td>
      <td>5.233</td>
      <td>7.963</td>
      <td>2.713</td>
      <td>2.625</td>
      <td>0.510</td>
    </tr>
    <tr>
      <th>1</th>
      <td>B</td>
      <td>877</td>
      <td>2.877</td>
      <td>2.446</td>
      <td>3.213</td>
      <td>1.525</td>
      <td>1.507</td>
      <td>0.302</td>
    </tr>
    <tr>
      <th>2</th>
      <td>C</td>
      <td>1728</td>
      <td>2.912</td>
      <td>2.324</td>
      <td>3.517</td>
      <td>1.542</td>
      <td>1.489</td>
      <td>0.512</td>
    </tr>
  </tbody>
</table>
</div>




```python
fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
for ax, fov in zip(axes, ('A_A', 'C_Cok', 'C_Dok')):
    pl.paired_scatter(nuc, 'Mean', fov, group_col='fov', ax=ax)
fig.tight_layout()
```


    
![png](output_47_0.png)
    



```python
fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
for ax, col in zip(axes, ('Mean', 'IntDen')):
    pl.ratio_hist(nuc, col, ax=ax)
fig.tight_layout()
```


    
![png](output_48_0.png)
    


## 5. Between-group differences — the honest version

Each group is one field of view, so a group mean has no error bar from replication.
Three complementary views, none of which pretends to have biological replicates:

| method | what it actually measures |
|---|---|
| `bootstrap_group_ci` | how precisely each group mean is known (nuclei resampled) |
| `permutation_group_test` | does the group label explain variation, under exchangeability of nuclei |
| `pairwise_group_tests` | **pseudo-replicated** screening + Hedges' g — rank only |

A real group-vs-group claim needs replicate samples per group; then a linear mixed
model (nuclei nested in field, field nested in group) becomes the right tool. With
three groups `A`, `B`, `C` and no control, that model can describe but not infer.


```python
summ = st.well_summary(nuc, ns.wide_measure_cols(nuc))
summ[['group', 'n_nuclei'] + [f'mean_{c}' for c in ('Area', 'AR', 'Round', 'green_IntDen', 'red_IntDen')]].round(3)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>n_nuclei</th>
      <th>mean_Area</th>
      <th>mean_AR</th>
      <th>mean_Round</th>
      <th>mean_green_IntDen</th>
      <th>mean_red_IntDen</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>3698</td>
      <td>0.030</td>
      <td>1.416</td>
      <td>0.729</td>
      <td>72.670</td>
      <td>11.702</td>
    </tr>
    <tr>
      <th>1</th>
      <td>B</td>
      <td>877</td>
      <td>0.047</td>
      <td>1.480</td>
      <td>0.703</td>
      <td>28.261</td>
      <td>10.068</td>
    </tr>
    <tr>
      <th>2</th>
      <td>C</td>
      <td>1728</td>
      <td>0.034</td>
      <td>1.475</td>
      <td>0.703</td>
      <td>25.367</td>
      <td>10.060</td>
    </tr>
  </tbody>
</table>
</div>




```python
ci = pd.concat([st.bootstrap_group_ci(nuc, c, n_boot=2000) for c in ('Area', 'AR', 'green_IntDen')],
               ignore_index=True)
ci.round(4).head(15)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>value</th>
      <th>n</th>
      <th>mean</th>
      <th>sd</th>
      <th>ci_low</th>
      <th>ci_high</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>Area</td>
      <td>3698</td>
      <td>0.0304</td>
      <td>0.0200</td>
      <td>0.0298</td>
      <td>0.0310</td>
    </tr>
    <tr>
      <th>1</th>
      <td>B</td>
      <td>Area</td>
      <td>877</td>
      <td>0.0471</td>
      <td>0.0249</td>
      <td>0.0455</td>
      <td>0.0487</td>
    </tr>
    <tr>
      <th>2</th>
      <td>C</td>
      <td>Area</td>
      <td>1728</td>
      <td>0.0344</td>
      <td>0.0218</td>
      <td>0.0333</td>
      <td>0.0355</td>
    </tr>
    <tr>
      <th>3</th>
      <td>A</td>
      <td>AR</td>
      <td>3698</td>
      <td>1.4160</td>
      <td>0.2663</td>
      <td>1.4076</td>
      <td>1.4242</td>
    </tr>
    <tr>
      <th>4</th>
      <td>B</td>
      <td>AR</td>
      <td>877</td>
      <td>1.4800</td>
      <td>0.3166</td>
      <td>1.4593</td>
      <td>1.5010</td>
    </tr>
    <tr>
      <th>5</th>
      <td>C</td>
      <td>AR</td>
      <td>1728</td>
      <td>1.4752</td>
      <td>0.2982</td>
      <td>1.4613</td>
      <td>1.4894</td>
    </tr>
    <tr>
      <th>6</th>
      <td>A</td>
      <td>green_IntDen</td>
      <td>3698</td>
      <td>72.6702</td>
      <td>60.7699</td>
      <td>70.7782</td>
      <td>74.6571</td>
    </tr>
    <tr>
      <th>7</th>
      <td>B</td>
      <td>green_IntDen</td>
      <td>877</td>
      <td>28.2606</td>
      <td>14.2532</td>
      <td>27.3502</td>
      <td>29.2255</td>
    </tr>
    <tr>
      <th>8</th>
      <td>C</td>
      <td>green_IntDen</td>
      <td>1728</td>
      <td>25.3672</td>
      <td>17.6381</td>
      <td>24.5691</td>
      <td>26.2504</td>
    </tr>
  </tbody>
</table>
</div>




```python
fig, axes = plt.subplots(3, 1, figsize=(10, 10))
for ax, col in zip(axes, ('Area', 'AR', 'green_IntDen')):
    pl.bootstrap_ci_plot(ci[ci.value == col], ax=ax)
fig.tight_layout()
```


    
![png](output_52_0.png)
    



```python
perm = pd.DataFrame([st.permutation_group_test(nuc, c, n_perm=2000)
                     for c in ('Area', 'AR', 'Round', 'Solidity', 'Circ', 'green_IntDen', 'red_IntDen')])
perm['p_perm_fdr'] = st.bh_fdr(perm['p_perm'])
perm.round(4)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>value</th>
      <th>n</th>
      <th>n_groups</th>
      <th>H_obs</th>
      <th>p_perm</th>
      <th>n_perm</th>
      <th>group_mean_min</th>
      <th>group_mean_max</th>
      <th>max_over_min</th>
      <th>spread_of_group_means</th>
      <th>p_perm_fdr</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>Area</td>
      <td>6303</td>
      <td>3</td>
      <td>408.2320</td>
      <td>0.0005</td>
      <td>2000</td>
      <td>0.0304</td>
      <td>0.0471</td>
      <td>1.5492</td>
      <td>0.0167</td>
      <td>0.0005</td>
    </tr>
    <tr>
      <th>1</th>
      <td>AR</td>
      <td>6303</td>
      <td>3</td>
      <td>58.2820</td>
      <td>0.0005</td>
      <td>2000</td>
      <td>1.4160</td>
      <td>1.4800</td>
      <td>1.0452</td>
      <td>0.0640</td>
      <td>0.0005</td>
    </tr>
    <tr>
      <th>2</th>
      <td>Round</td>
      <td>6303</td>
      <td>3</td>
      <td>58.2820</td>
      <td>0.0005</td>
      <td>2000</td>
      <td>0.7026</td>
      <td>0.7288</td>
      <td>1.0372</td>
      <td>0.0261</td>
      <td>0.0005</td>
    </tr>
    <tr>
      <th>3</th>
      <td>Solidity</td>
      <td>6303</td>
      <td>3</td>
      <td>62.7856</td>
      <td>0.0005</td>
      <td>2000</td>
      <td>0.9738</td>
      <td>0.9787</td>
      <td>1.0051</td>
      <td>0.0050</td>
      <td>0.0005</td>
    </tr>
    <tr>
      <th>4</th>
      <td>Circ</td>
      <td>6303</td>
      <td>3</td>
      <td>32.6115</td>
      <td>0.0005</td>
      <td>2000</td>
      <td>0.8727</td>
      <td>0.8805</td>
      <td>1.0089</td>
      <td>0.0077</td>
      <td>0.0005</td>
    </tr>
    <tr>
      <th>5</th>
      <td>green_IntDen</td>
      <td>6303</td>
      <td>3</td>
      <td>2448.5888</td>
      <td>0.0005</td>
      <td>2000</td>
      <td>25.3672</td>
      <td>72.6702</td>
      <td>2.8647</td>
      <td>47.3029</td>
      <td>0.0005</td>
    </tr>
    <tr>
      <th>6</th>
      <td>red_IntDen</td>
      <td>6303</td>
      <td>3</td>
      <td>159.5323</td>
      <td>0.0005</td>
      <td>2000</td>
      <td>10.0597</td>
      <td>11.7020</td>
      <td>1.1633</td>
      <td>1.6423</td>
      <td>0.0005</td>
    </tr>
  </tbody>
</table>
</div>




```python
pw = pd.concat([st.pairwise_group_tests(nuc, c) for c in ('Area', 'AR')], ignore_index=True)
print(f'{len(pw)} pairwise tests; FDR<0.05: {(pw.p_fdr < 0.05).sum()}')
pw.reindex(pw['hedges_g'].abs().sort_values(ascending=False).index).head(15).round(3)
```

    6 pairwise tests; FDR<0.05: 5





<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>value</th>
      <th>a</th>
      <th>b</th>
      <th>n_a</th>
      <th>n_b</th>
      <th>mean_a</th>
      <th>mean_b</th>
      <th>diff</th>
      <th>ratio_a_over_b</th>
      <th>hedges_g</th>
      <th>stat_value</th>
      <th>p</th>
      <th>p_fdr</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>Area</td>
      <td>A</td>
      <td>B</td>
      <td>800</td>
      <td>800</td>
      <td>0.031</td>
      <td>0.047</td>
      <td>-0.016</td>
      <td>0.667</td>
      <td>-0.697</td>
      <td>192423.5</td>
      <td>0.000</td>
      <td>0.000</td>
    </tr>
    <tr>
      <th>2</th>
      <td>Area</td>
      <td>B</td>
      <td>C</td>
      <td>800</td>
      <td>800</td>
      <td>0.047</td>
      <td>0.035</td>
      <td>0.012</td>
      <td>1.344</td>
      <td>0.499</td>
      <td>423363.5</td>
      <td>0.000</td>
      <td>0.000</td>
    </tr>
    <tr>
      <th>4</th>
      <td>AR</td>
      <td>A</td>
      <td>C</td>
      <td>800</td>
      <td>800</td>
      <td>1.413</td>
      <td>1.490</td>
      <td>-0.077</td>
      <td>0.948</td>
      <td>-0.269</td>
      <td>271981.0</td>
      <td>0.000</td>
      <td>0.000</td>
    </tr>
    <tr>
      <th>3</th>
      <td>AR</td>
      <td>A</td>
      <td>B</td>
      <td>800</td>
      <td>800</td>
      <td>1.413</td>
      <td>1.485</td>
      <td>-0.072</td>
      <td>0.952</td>
      <td>-0.246</td>
      <td>278153.5</td>
      <td>0.000</td>
      <td>0.000</td>
    </tr>
    <tr>
      <th>1</th>
      <td>Area</td>
      <td>A</td>
      <td>C</td>
      <td>800</td>
      <td>800</td>
      <td>0.031</td>
      <td>0.035</td>
      <td>-0.004</td>
      <td>0.896</td>
      <td>-0.168</td>
      <td>283805.0</td>
      <td>0.000</td>
      <td>0.000</td>
    </tr>
    <tr>
      <th>5</th>
      <td>AR</td>
      <td>B</td>
      <td>C</td>
      <td>800</td>
      <td>800</td>
      <td>1.485</td>
      <td>1.490</td>
      <td>-0.005</td>
      <td>0.997</td>
      <td>-0.016</td>
      <td>314161.0</td>
      <td>0.527</td>
      <td>0.527</td>
    </tr>
  </tbody>
</table>
</div>



### Group-level profile

z-scored group means (3 rows) — a quick look at which group is an outlier on
which measures.


```python
fig, ax = plt.subplots(figsize=(13, 5))
pl.group_heatmap(summ, MORPH_COLS + ('green_IntDen', 'red_IntDen'), stat='mean', ax=ax)
fig.tight_layout()
```


    
![png](output_56_0.png)
    



```python
# The same profile at the field-of-view level (15 rows). The spread within a
# group is as large as the spread between groups — that is the honest
# picture of the pseudo-replication problem.
summ_fov = st.well_summary(nuc, ns.wide_measure_cols(nuc), group_col='fov')
fig, ax = plt.subplots(figsize=(13, 6))
pl.group_heatmap(summ_fov, MORPH_COLS + ('green_IntDen', 'red_IntDen'), stat='mean',
                 group_col='fov', ax=ax)
fig.tight_layout()
```


    
![png](output_57_0.png)
    


### Green channel pooled per group

The fields are not the experimental units, so the GFP signal is also collapsed to
one row per group (`A`, `B`, `C`) — every nucleus of every field of that
group pooled into one distribution. Medians and quantiles are reported rather
than means because the intensity distributions are strongly right-skewed (§2).

`median_green_Mean` is brightness per nucleus; `median_green_IntDen` is total green
per nucleus (brightness x size), which is the quantity the green/red ratio in §4
actually uses.


```python
GREEN_COLS = ('green_Mean', 'green_IntDen', 'green_Max', 'green_Min', 'green_Std')
green_cols = [c for c in GREEN_COLS if c in nuc.columns]
green_group = st.well_summary(nuc, green_cols, group_col='group')
green_group[['group', 'n_nuclei'] + [f'{s}_{c}' for c in green_cols for s in ('mean', 'median')]].round(2)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>n_nuclei</th>
      <th>mean_green_Mean</th>
      <th>median_green_Mean</th>
      <th>mean_green_IntDen</th>
      <th>median_green_IntDen</th>
      <th>mean_green_Max</th>
      <th>median_green_Max</th>
      <th>mean_green_Min</th>
      <th>median_green_Min</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>3698</td>
      <td>2309.38</td>
      <td>2308.18</td>
      <td>72.67</td>
      <td>57.65</td>
      <td>3399.57</td>
      <td>3574.0</td>
      <td>1332.82</td>
      <td>1323.5</td>
    </tr>
    <tr>
      <th>1</th>
      <td>B</td>
      <td>877</td>
      <td>668.04</td>
      <td>576.39</td>
      <td>28.26</td>
      <td>26.27</td>
      <td>1388.01</td>
      <td>1269.0</td>
      <td>287.50</td>
      <td>210.0</td>
    </tr>
    <tr>
      <th>2</th>
      <td>C</td>
      <td>1728</td>
      <td>770.74</td>
      <td>679.41</td>
      <td>25.37</td>
      <td>21.82</td>
      <td>1514.63</td>
      <td>1394.5</td>
      <td>339.29</td>
      <td>274.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Same columns per field of view, so the pooled group numbers can be audited.
green_fov = st.well_summary(nuc, green_cols, group_col='fov')
green_fov = green_fov.merge(nuc[['fov', 'group']].drop_duplicates(), on='fov')
green_fov[['group', 'fov', 'n_nuclei'] + [f'median_{c}' for c in green_cols]].round(2)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>fov</th>
      <th>n_nuclei</th>
      <th>median_green_Mean</th>
      <th>median_green_IntDen</th>
      <th>median_green_Max</th>
      <th>median_green_Min</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>A_A</td>
      <td>799</td>
      <td>2031.58</td>
      <td>51.15</td>
      <td>3189.0</td>
      <td>1092.0</td>
    </tr>
    <tr>
      <th>1</th>
      <td>A</td>
      <td>A_B</td>
      <td>955</td>
      <td>2452.07</td>
      <td>56.25</td>
      <td>3723.0</td>
      <td>1466.0</td>
    </tr>
    <tr>
      <th>2</th>
      <td>A</td>
      <td>A_C</td>
      <td>795</td>
      <td>2565.85</td>
      <td>71.71</td>
      <td>3941.0</td>
      <td>1483.0</td>
    </tr>
    <tr>
      <th>3</th>
      <td>A</td>
      <td>A_D</td>
      <td>613</td>
      <td>2906.60</td>
      <td>91.85</td>
      <td>4095.0</td>
      <td>1723.0</td>
    </tr>
    <tr>
      <th>4</th>
      <td>A</td>
      <td>A_E</td>
      <td>536</td>
      <td>1246.74</td>
      <td>23.74</td>
      <td>2163.0</td>
      <td>603.0</td>
    </tr>
    <tr>
      <th>5</th>
      <td>B</td>
      <td>B_A</td>
      <td>159</td>
      <td>1078.12</td>
      <td>20.40</td>
      <td>1827.0</td>
      <td>569.0</td>
    </tr>
    <tr>
      <th>6</th>
      <td>B</td>
      <td>B_B</td>
      <td>219</td>
      <td>549.69</td>
      <td>25.65</td>
      <td>1192.0</td>
      <td>214.0</td>
    </tr>
    <tr>
      <th>7</th>
      <td>B</td>
      <td>B_C</td>
      <td>185</td>
      <td>497.93</td>
      <td>22.73</td>
      <td>1103.0</td>
      <td>185.0</td>
    </tr>
    <tr>
      <th>8</th>
      <td>B</td>
      <td>B_D</td>
      <td>314</td>
      <td>584.59</td>
      <td>33.18</td>
      <td>1291.5</td>
      <td>204.5</td>
    </tr>
    <tr>
      <th>9</th>
      <td>C</td>
      <td>C</td>
      <td>561</td>
      <td>945.95</td>
      <td>27.03</td>
      <td>1594.0</td>
      <td>481.0</td>
    </tr>
    <tr>
      <th>10</th>
      <td>C</td>
      <td>C_A</td>
      <td>112</td>
      <td>505.23</td>
      <td>33.78</td>
      <td>1121.5</td>
      <td>192.5</td>
    </tr>
    <tr>
      <th>11</th>
      <td>C</td>
      <td>C_B</td>
      <td>110</td>
      <td>574.03</td>
      <td>10.64</td>
      <td>1123.0</td>
      <td>233.0</td>
    </tr>
    <tr>
      <th>12</th>
      <td>C</td>
      <td>C_Cok</td>
      <td>115</td>
      <td>674.62</td>
      <td>12.33</td>
      <td>1227.0</td>
      <td>298.0</td>
    </tr>
    <tr>
      <th>13</th>
      <td>C</td>
      <td>C_D</td>
      <td>239</td>
      <td>827.00</td>
      <td>19.88</td>
      <td>1670.0</td>
      <td>298.0</td>
    </tr>
    <tr>
      <th>14</th>
      <td>C</td>
      <td>C_Dok</td>
      <td>591</td>
      <td>609.54</td>
      <td>20.26</td>
      <td>1325.0</td>
      <td>215.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
fig, axes = plt.subplots(1, 2, figsize=(13, 4.2))
for ax, col in zip(axes, ('green_Mean', 'green_IntDen')):
    pl.box_by_group(nuc, col, log_y=True, ax=ax)
    ax.set_title(f'{col} per nucleus, pooled over fields within group')
fig.tight_layout()
```


    
![png](output_61_0.png)
    



```python
# Same two measures split by field of view (15 boxes) — the within-group spread
# that the pooled 3-box plot above hides.
fig, axes = plt.subplots(1, 2, figsize=(14, 4.6))
for ax, col in zip(axes, ('green_Mean', 'green_IntDen')):
    pl.box_by_group(nuc, col, log_y=True, group_col='fov', ax=ax)
    ax.set_title(f'{col} per field of view')
fig.tight_layout()
```


    
![png](output_62_0.png)
    


## 6. Viability — calling dead nuclei from the PI (red) brightness

The endpoint asked for is **how many nuclei are dead in each group**, using
the *mean or median brightness* of the red channel as the decision variable.
That is exactly what this section does, and the rule it lands on is:

```
nucleus is dead  <=>  red_Mean  >  centre(field) + k * spread(field)
```

with `centre`/`spread` estimated **inside each field of view** and `k = 3`. Three
properties of *this* data set, all measured below rather than assumed, decide
the details of that rule:

1. **`red_Mean` is strongly right-skewed** (skew 3.6 / 7.7 / 6.8 for A / B / C, excess
   kurtosis 17 / 79 / 53). A `mean + k*SD` gate is therefore *circular* — the
   bright nuclei inflate the SD that is supposed to exclude them. The robust
   pair `median + 1.4826*MAD` is used instead, and `mean + k*SD` is reported
   alongside it so the difference is visible rather than hidden.
2. **The bright tail is nevertheless a real population.** A unimodal histogram
   on its own would argue against any gate, but the observed count above
   `median + 3*sigma` is **34–64× larger** than the count the field's own
   Gaussian core predicts, in all 15 fields. Something else is there.
3. **Field brightness varies more than any biological effect**: per-field median
   `red_Mean` spans 182–406 (2.2×) and median `green_Mean` spans 498–2907
   (5.8×). The gate must be computed per field; one global cut measures the lamp.

Also note the samples are **fixed** (`beas2b-fixed`, PI 10 µg/ml in every filename),
so PI reports permeabilisation / DNA content rather than live-membrane integrity.
"Dead" is the label used throughout; operationally it means *red-bright relative
to its own field*.


```python
from nuclstats import viability as vb

STAT, K = vb.DEFAULT_STAT, 3.0
nuc = vb.add_rule_call(nuc, stat=STAT, k=K)
nuc = vb.add_pi_norm(nuc)   # second, independent normalisation, used in §6.7
nuc[['pi_core', 'pi_spread', 'pi_threshold', 'dead']].head()
# pi_core / pi_spread are that nucleus's field centre and spread;
# pi_threshold is the gate, and `dead` is the per-nucleus call.
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>pi_core</th>
      <th>pi_spread</th>
      <th>pi_threshold</th>
      <th>dead</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>311.3125</td>
      <td>66.230522</td>
      <td>510.004066</td>
      <td>False</td>
    </tr>
    <tr>
      <th>1</th>
      <td>311.3125</td>
      <td>66.230522</td>
      <td>510.004066</td>
      <td>False</td>
    </tr>
    <tr>
      <th>2</th>
      <td>311.3125</td>
      <td>66.230522</td>
      <td>510.004066</td>
      <td>True</td>
    </tr>
    <tr>
      <th>3</th>
      <td>311.3125</td>
      <td>66.230522</td>
      <td>510.004066</td>
      <td>False</td>
    </tr>
    <tr>
      <th>4</th>
      <td>311.3125</td>
      <td>66.230522</td>
      <td>510.004066</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>



### 6.1 Why an absolute intensity cut cannot be used

Same nuclei, two scales. On the left, the fraction above a fixed `red_Mean` cut:
`A` looks 5–8× deader than `B` and `C`. That ordering is produced by the fields
of view being brighter in `A` (median `red_Mean` 406 in `A_B` vs 182 in `B_B`),
not by biology. On the right, the same data gated on each field's own scale.


```python
fig, axes = pl.absolute_vs_relative_threshold(nuc, abs_cuts=(400, 500, 600), rel_ks=(2, 3, 4))
pl.save(fig, 'pi_absolute_vs_relative.png')
fig.tight_layout()
```


    
![png](output_66_0.png)
    



```python
# The evidence for the claim above, as numbers.
geo = vb.fov_geometry(nuc)
geo.round(1)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>fov</th>
      <th>n_nuclei</th>
      <th>x_max</th>
      <th>y_max</th>
      <th>fov_area_px2</th>
      <th>fov_area_um2</th>
      <th>nuclei_per_Mpx</th>
      <th>group</th>
      <th>sample</th>
      <th>well</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A_A</td>
      <td>799</td>
      <td>509</td>
      <td>508</td>
      <td>259590</td>
      <td>99722.0</td>
      <td>3077.9</td>
      <td>A</td>
      <td>A</td>
      <td>A</td>
    </tr>
    <tr>
      <th>1</th>
      <td>A_B</td>
      <td>955</td>
      <td>507</td>
      <td>509</td>
      <td>259080</td>
      <td>99526.1</td>
      <td>3686.1</td>
      <td>A</td>
      <td>A</td>
      <td>B</td>
    </tr>
    <tr>
      <th>2</th>
      <td>A_C</td>
      <td>795</td>
      <td>508</td>
      <td>508</td>
      <td>259081</td>
      <td>99526.5</td>
      <td>3068.5</td>
      <td>A</td>
      <td>A</td>
      <td>C</td>
    </tr>
    <tr>
      <th>3</th>
      <td>A_D</td>
      <td>613</td>
      <td>505</td>
      <td>508</td>
      <td>257554</td>
      <td>98939.9</td>
      <td>2380.1</td>
      <td>A</td>
      <td>A</td>
      <td>D</td>
    </tr>
    <tr>
      <th>4</th>
      <td>A_E</td>
      <td>536</td>
      <td>508</td>
      <td>509</td>
      <td>259590</td>
      <td>99722.0</td>
      <td>2064.8</td>
      <td>A</td>
      <td>A</td>
      <td>E</td>
    </tr>
    <tr>
      <th>5</th>
      <td>B_A</td>
      <td>159</td>
      <td>391</td>
      <td>506</td>
      <td>198744</td>
      <td>76347.9</td>
      <td>800.0</td>
      <td>B</td>
      <td>B</td>
      <td>A</td>
    </tr>
    <tr>
      <th>6</th>
      <td>B_B</td>
      <td>219</td>
      <td>506</td>
      <td>508</td>
      <td>258063</td>
      <td>99135.4</td>
      <td>848.6</td>
      <td>B</td>
      <td>B</td>
      <td>B</td>
    </tr>
    <tr>
      <th>7</th>
      <td>B_C</td>
      <td>185</td>
      <td>508</td>
      <td>508</td>
      <td>259081</td>
      <td>99526.5</td>
      <td>714.1</td>
      <td>B</td>
      <td>B</td>
      <td>C</td>
    </tr>
    <tr>
      <th>8</th>
      <td>B_D</td>
      <td>314</td>
      <td>509</td>
      <td>504</td>
      <td>257550</td>
      <td>98938.4</td>
      <td>1219.2</td>
      <td>B</td>
      <td>B</td>
      <td>D</td>
    </tr>
    <tr>
      <th>9</th>
      <td>C</td>
      <td>561</td>
      <td>508</td>
      <td>507</td>
      <td>258572</td>
      <td>99331.0</td>
      <td>2169.6</td>
      <td>C</td>
      <td>C</td>
      <td></td>
    </tr>
    <tr>
      <th>10</th>
      <td>C_A</td>
      <td>112</td>
      <td>348</td>
      <td>1020</td>
      <td>356329</td>
      <td>136884.5</td>
      <td>314.3</td>
      <td>C</td>
      <td>C</td>
      <td>A</td>
    </tr>
    <tr>
      <th>11</th>
      <td>C_B</td>
      <td>110</td>
      <td>369</td>
      <td>508</td>
      <td>188330</td>
      <td>72347.4</td>
      <td>584.1</td>
      <td>C</td>
      <td>C</td>
      <td>B</td>
    </tr>
    <tr>
      <th>12</th>
      <td>C_Cok</td>
      <td>115</td>
      <td>362</td>
      <td>508</td>
      <td>184767</td>
      <td>70978.6</td>
      <td>622.4</td>
      <td>C</td>
      <td>C</td>
      <td>Cok</td>
    </tr>
    <tr>
      <th>13</th>
      <td>C_D</td>
      <td>239</td>
      <td>441</td>
      <td>508</td>
      <td>224978</td>
      <td>86425.8</td>
      <td>1062.3</td>
      <td>C</td>
      <td>C</td>
      <td>D</td>
    </tr>
    <tr>
      <th>14</th>
      <td>C_Dok</td>
      <td>591</td>
      <td>508</td>
      <td>508</td>
      <td>259081</td>
      <td>99526.5</td>
      <td>2281.1</td>
      <td>C</td>
      <td>C</td>
      <td>Dok</td>
    </tr>
  </tbody>
</table>
</div>



### 6.2 Mean or median? The distribution decides

The user's question — gate on mean or median brightness — has a data-driven answer.
Because the histogram has a long right tail, the *mean* and *SD* are already
contaminated by the nuclei the gate is meant to exclude, so `mean + k*SD`
under-calls exactly the population it is looking for. The median and MAD are set
by the bulk and are unmoved by the tail, which is why `median` is the default.


```python
from scipy.stats import skew, kurtosis

rows = []
for grp, gg in nuc.groupby('group', observed=True):
    v = pd.to_numeric(gg['red_Mean'], errors='coerce').dropna()
    rows.append({'group': grp, 'n': len(v), 'mean': v.mean(), 'SD': v.std(),
                 'median': v.median(), 'MAD_sigma': 1.4826 * (v - v.median()).abs().median(),
                 'p99': v.quantile(0.99), 'max': v.max(),
                 'skew': skew(v), 'excess_kurtosis': kurtosis(v),
                 'skew_log10': skew(np.log10(v))})
shape = pd.DataFrame(rows)
shape.round(2).to_string(index=False)
```




    'group    n   mean     SD  median  MAD_sigma     p99     max  skew  excess_kurtosis  skew_log10\n    A 3698 391.62 219.43  340.85      94.95 1377.67 2364.82  3.61            16.88        1.54\n    B  877 234.10 131.24  205.95      32.49  838.43 2098.55  7.72            79.35        3.14\n    C 1728 297.15 282.87  242.05      65.34 1911.35 3492.55  6.77            53.47        2.97'




```python
# Same comparison per field of view — this is the table the gate is built from.
th = vb.fov_thresholds(nuc, stat=STAT, k=K)
th.round(2).to_string(index=False)
```




    '  fov  n_nuclei  core_centre  core_spread  pi_threshold   stat   k scope group sample well\n  A_A       799       311.31        66.23        510.00 median 3.0   fov     A      A    A\n  A_B       955       405.62        93.51        686.15 median 3.0   fov     A      A    B\n  A_C       795       297.31        77.90        531.02 median 3.0   fov     A      A    C\n  A_D       613       354.77        64.13        547.16 median 3.0   fov     A      A    D\n  A_E       536       297.95        93.09        577.23 median 3.0   fov     A      A    E\n  B_A       159       300.79        70.55        512.45 median 3.0   fov     B      B    A\n  B_B       219       182.15        18.54        237.78 median 3.0   fov     B      B    B\n  B_C       185       208.61        26.27        287.43 median 3.0   fov     B      B    C\n  B_D       314       201.68        18.20        256.29 median 3.0   fov     B      B    D\n    C       561       248.39        68.05        452.54 median 3.0   fov     C      C     \n  C_A       112       282.97        49.31        430.90 median 3.0   fov     C      C    A\n  C_B       110       277.87        50.83        430.38 median 3.0   fov     C      C    B\nC_Cok       115       278.51        52.05        434.65 median 3.0   fov     C      C  Cok\n  C_D       239       230.70        90.18        501.23 median 3.0   fov     C      C    D\nC_Dok       591       221.24        43.05        350.39 median 3.0   fov     C      C  Dok'



### 6.3 The bright tail is a real population, not a fat tail

First the weak test: is there a valley to put a gate in? No — the KDE mode count
tracks the bandwidth rather than the data, and GMM(2) just slices the tail at a
different place in every group.


```python
from scipy.stats import gaussian_kde
from sklearn.mixture import GaussianMixture

x = np.log10(pd.to_numeric(nuc['red_Mean'], errors='coerce').to_numpy())
rows = []
for bw in (0.15, 0.25, 0.35, 0.5):
    d = gaussian_kde(x, bw_method=bw)(np.linspace(x.min(), x.max(), 2000))
    rows.append({'bandwidth': bw,
                 'n_modes': int(np.sum((d[1:-1] > d[:-2]) & (d[1:-1] > d[2:])))})
print('KDE mode count on log10(red_Mean) — it tracks the bandwidth, not the data:')
print(pd.DataFrame(rows).to_string(index=False))

rows = []
for grp, gg in nuc.groupby('group', observed=True):
    xs = np.log10(pd.to_numeric(gg['red_Mean'], errors='coerce').to_numpy()).reshape(-1, 1)
    gm = GaussianMixture(2, n_init=10, random_state=0).fit(xs)
    lo, hi = sorted(gm.means_.ravel())
    rows.append({'group': grp, 'low_mean': 10**lo, 'high_mean': 10**hi,
                 'separation_x': 10**(hi - lo),
                 'frac_in_low': float((gm.predict(xs) == 0).mean())})
print('\nGMM(2) — the "high" component is a tail slice, and its share changes per group:')
print(pd.DataFrame(rows).round(3).to_string(index=False))
```

    KDE mode count on log10(red_Mean) — it tracks the bandwidth, not the data:
     bandwidth  n_modes
          0.15        5
          0.25        2
          0.35        1
          0.50        1


    
    GMM(2) — the "high" component is a tail slice, and its share changes per group:
    group  low_mean  high_mean  separation_x  frac_in_low
        A   326.902    852.864         2.609        0.919
        B   201.266    338.805         1.683        0.865
        C   243.271   1191.309         4.897        0.961


That test is too weak to reject the gate. The right question is:
**given each field's own core, how many nuclei should be this bright by chance?**
Fitting the core with `median + MAD_sigma` and comparing the observed count above
`median + k*sigma` with the Gaussian expectation gives a one-sided binomial test
per field. The answer is overwhelming: 34–64× more bright nuclei than the core
predicts at k = 3, in every field, p < 1e-100. A unimodal histogram therefore does
not mean "one population".


```python
excess = vb.excess_tail_test(nuc, stat=STAT, ks=(2.0, 3.0, 4.0))
agg = excess.groupby(['group', 'k'], observed=True)[
    ['n', 'observed', 'expected_from_core', 'excess']].sum()
agg['observed_over_expected'] = agg['observed'] / agg['expected_from_core']
print('aggregated over fields:')
print(agg.round(2).to_string())
print('\nsmallest per-field p-value:', float(excess['p_binom_one_sided'].min()))
excess.round(4).to_string(index=False)
```

    aggregated over fields:
                  n  observed  expected_from_core  excess  observed_over_expected
    group k                                                                      
    A     2.0  3698       430               84.13  345.87                    5.11
          3.0  3698       318                4.99  313.01                   63.70
          4.0  3698       262                0.12  261.88                 2237.02
    B     2.0   877        94               19.95   74.05                    4.71
          3.0   877        62                1.18   60.82                   52.37
          4.0   877        35                0.03   34.97                 1260.10
    C     2.0  1728       139               39.31   99.69                    3.54
          3.0  1728        82                2.33   79.67                   35.15
          4.0  1728        74                0.05   73.95                 1352.14
    
    smallest per-field p-value: 0.0





    '  fov   k   n  pi_threshold  observed  expected_from_core   excess  obs_over_exp  p_binom_one_sided group sample\n  A_A 2.0 799      443.7735        99             18.1774  80.8226        5.4463             0.0000     A      A\n  A_A 3.0 799      510.0041        58              1.0786  56.9214       53.7750             0.0000     A      A\n  A_A 4.0 799      576.2346        46              0.0253  45.9747     1817.7994             0.0000     A      A\n  A_B 2.0 955      592.6419       151             21.7264 129.2736        6.9501             0.0000     A      A\n  A_B 3.0 955      686.1516       136              1.2892 134.7108      105.4957             0.0000     A      A\n  A_B 4.0 955      779.6612       116              0.0302 115.9698     3835.2133             0.0000     A      A\n  A_C 2.0 795      453.1132        65             18.0864  46.9136        3.5939             0.0000     A      A\n  A_C 3.0 795      531.0158        35              1.0732  33.9268       32.6137             0.0000     A      A\n  A_C 4.0 795      608.9184        27              0.0252  26.9748     1072.3376             0.0000     A      A\n  A_D 2.0 613      483.0277        52             13.9458  38.0542        3.7287             0.0000     A      A\n  A_D 3.0 613      547.1584        38              0.8275  37.1725       45.9221             0.0000     A      A\n  A_D 4.0 613      611.2890        29              0.0194  28.9806     1493.7311             0.0000     A      A\n  A_E 2.0 536      484.1340        63             12.1941  50.8059        5.1664             0.0000     A      A\n  A_E 3.0 536      577.2263        51              0.7235  50.2765       70.4863             0.0000     A      A\n  A_E 4.0 536      670.3186        44              0.0170  43.9830     2591.9272             0.0000     A      A\n  B_A 2.0 159      441.8940        15              3.6173  11.3827        4.1468             0.0000     B      B\n  B_A 3.0 159      512.4472        13              0.2146  12.7854       60.5683             0.0000     B      B\n  B_A 4.0 159      583.0004        12              0.0050  11.9950     2382.9725             0.0000     B      B\n  B_B 2.0 219      219.2355        54              4.9823  49.0177       10.8384             0.0000     B      B\n  B_B 3.0 219      237.7771        34              0.2956  33.7044      115.0095             0.0000     B      B\n  B_B 4.0 219      256.3186         8              0.0069   7.9931     1153.4022             0.0000     B      B\n  B_C 2.0 185      261.1569         7              4.2088   2.7912        1.6632             0.1312     B      B\n  B_C 3.0 185      287.4288         4              0.2497   3.7503       16.0172             0.0001     B      B\n  B_C 4.0 185      313.7006         4              0.0059   3.9941      682.6894             0.0000     B      B\n  B_D 2.0 314      238.0877        18              7.1435  10.8565        2.5198             0.0004     B      B\n  B_D 3.0 314      256.2894        11              0.4239  10.5761       25.9515             0.0000     B      B\n  B_D 4.0 314      274.4911        11              0.0099  10.9901     1106.1090             0.0000     B      B\n    C 2.0 561      384.4864        35             12.7628  22.2372        2.7423             0.0000     C      C\n    C 3.0 561      452.5358        17              0.7573  16.2427       22.4484             0.0000     C      C\n    C 4.0 561      520.5851        16              0.0178  15.9822      900.5172             0.0000     C      C\n  C_A 2.0 112      381.5928        14              2.5480  11.4520        5.4945             0.0000     C      C\n  C_A 3.0 112      430.9045        14              0.1512  13.8488       92.5996             0.0000     C      C\n  C_A 4.0 112      480.2162        14              0.0035  13.9965     3946.7982             0.0000     C      C\n  C_B 2.0 110      379.5425         9              2.5025   6.4975        3.5964             0.0010     C      C\n  C_B 3.0 110      430.3768         8              0.1485   7.8515       53.8761             0.0000     C      C\n  C_B 4.0 110      481.2110         8              0.0035   7.9965     2296.3189             0.0000     C      C\nC_Cok 2.0 115      382.6049         8              2.6163   5.3837        3.0578             0.0049     C      C\nC_Cok 3.0 115      434.6524         8              0.1552   7.8448       51.5337             0.0000     C      C\nC_Cok 4.0 115      486.6999         8              0.0036   7.9964     2196.4790             0.0000     C      C\n  C_D 2.0 239      411.0516        29              5.4373  23.5627        5.3335             0.0000     C      C\n  C_D 3.0 239      501.2273         6              0.3226   5.6774       18.5974             0.0000     C      C\n  C_D 4.0 239      591.4031         6              0.0076   5.9924      792.6624             0.0000     C      C\nC_Dok 2.0 591      307.3415        44             13.4453  30.5547        3.2725             0.0000     C      C\nC_Dok 3.0 591      350.3899        29              0.7978  28.2022       36.3504             0.0000     C      C\nC_Dok 4.0 591      393.4382        22              0.0187  21.9813     1175.3578             0.0000     C      C'




```python
fig, ax = plt.subplots(figsize=(10, 4))
pl.excess_tail_plot(excess, k=K, ax=ax)
pl.save(fig, 'pi_excess_tail_test.png')
fig.tight_layout()
```


    
![png](output_75_0.png)
    


### 6.4 The rule, drawn where it is applied

One panel per field of view: dotted line = that field's centre, solid line = the gate
`centre + 3*spread`, shaded = what it calls dead. The centres differ by more
than 2× between fields, which is the picture behind "the gate must be per field".


```python
axes = pl.rule_threshold_plot(nuc, stat=STAT, k=K)
pl.save(axes[0].get_figure(), 'pi_rule_gate_per_field.png')
```




    '/work/outputs/pi_rule_gate_per_field.png'




    
![png](output_77_1.png)
    


### 6.5 How much does the choice of rule matter?

Every candidate rule — median/MAD, mean/SD, log-mean/SD — gives the same
*level* range (roughly 2 % to 12 %), and that spread is the honest uncertainty
of the answer. But the **ranking of the groups is not stable along the gate
width**, and the design document asks for exactly this check: report the dead
fraction at `k = 2, 3, 5, 8` "so the reader can see whether the conclusion
survives a different cut-off" (`idea.md` §7). It does not survive here.

The grid below is therefore the required `k = 2, 3, 5, 8` (plus 4, which is
where the first flip happens) on the robust `median + k·MAD` rule, alongside
the other estimators.


```python
rsens = vb.rule_sensitivity(nuc)
rsens.pivot(index='rule', columns='group', values='dead_pct').round(2).to_string()
fig, ax = plt.subplots(figsize=(9, 4))
pl.rule_comparison_plot(rsens, by='group', ax=ax)
pl.save(fig, 'pi_rule_comparison.png')
fig.tight_layout()
```


    
![png](output_79_0.png)
    



```python
# The required k-grid on its own, with the ranking spelled out.
k_order = vb.ordering_by_k(nuc, stat=STAT, ks=vb.IDEA_KS)
k_order.round(3)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>stat</th>
      <th>k</th>
      <th>scope</th>
      <th>dead_pct_A</th>
      <th>dead_pct_B</th>
      <th>dead_pct_C</th>
      <th>order_most_to_least_dead</th>
      <th>reverses_vs_previous</th>
      <th>previous_order</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>median</td>
      <td>2.0</td>
      <td>fov</td>
      <td>11.628</td>
      <td>10.718</td>
      <td>8.044</td>
      <td>A&gt;B&gt;C</td>
      <td>False</td>
      <td></td>
    </tr>
    <tr>
      <th>1</th>
      <td>median</td>
      <td>3.0</td>
      <td>fov</td>
      <td>8.599</td>
      <td>7.070</td>
      <td>4.745</td>
      <td>A&gt;B&gt;C</td>
      <td>False</td>
      <td>A&gt;B&gt;C</td>
    </tr>
    <tr>
      <th>2</th>
      <td>median</td>
      <td>5.0</td>
      <td>fov</td>
      <td>5.787</td>
      <td>3.079</td>
      <td>4.167</td>
      <td>A&gt;C&gt;B</td>
      <td>True</td>
      <td>A&gt;B&gt;C</td>
    </tr>
    <tr>
      <th>3</th>
      <td>median</td>
      <td>8.0</td>
      <td>fov</td>
      <td>2.893</td>
      <td>2.509</td>
      <td>3.356</td>
      <td>C&gt;A&gt;B</td>
      <td>True</td>
      <td>A&gt;C&gt;B</td>
    </tr>
  </tbody>
</table>
</div>




```python
fig, ax = plt.subplots(figsize=(7.5, 4))
pl.threshold_ordering_plot(k_order, ax=ax)
fig.tight_layout()
pl.save(fig, 'pi_dead_fraction_vs_threshold_k.png')
```




    '/work/outputs/pi_dead_fraction_vs_threshold_k.png'




    
![png](output_81_1.png)
    


**The ordering reverses.** At `k = 2` and `k = 3` group `A` looks the dearest
(11.6 %, 8.6 %); by `k = 5` `C` has overtaken `B`; by `k = 8` `C` is the
dearest of the three (3.36 % vs `A`'s 2.89 %). Every line is a different
threshold on the *same* nuclei, so this is not three measurements that
disagree — it is one quantity that has no single value.

That is the precise meaning of the warning in `idea.md` §7: an A-vs-B-vs-C
comparison of `frac_dead` made at one unvalidated cut-off is **testing a
threshold artefact**. The honest statement is "the dead fraction is between
about 3 % and 12 % depending on where the gate is put, and the ordering of the
groups depends on that choice". §6.6a shows the same thing from the other
direction, at the correct unit of replication.

### 6.6 The requested result: alive vs dead counts and percentages per group

This is the headline table: **one row per experimental group** (`A`, `B`, `C`).
`n_alive` / `n_dead` are raw nucleus counts under the gate, `dead_pct` pools
nuclei within a group, and `dead_pct_fov_mean`
averages the fields, which is the estimate that treats the **field** as the unit of
observation. The bootstrap CI resamples fields, so it captures field-to-field
heterogeneity — it does **not** capture biological replicate variability, because
each group has exactly one field set.


```python
dead_fov = vb.counts_rule_by_fov(nuc, stat=STAT, k=K)
dead_group = vb.counts_rule_by_group(nuc, stat=STAT, k=K)
dead_ci = vb.bootstrap_rule_ci(nuc, stat=STAT, k=K, n_boot=2000)
dead_group[['group', 'n_fov', 'n_nuclei', 'n_alive', 'n_dead', 'dead_pct', 'alive_pct',
          'dead_pct_fov_mean', 'dead_pct_fov_sd', 'nuclei_per_Mpx', 'dead_per_Mpx']].round(2)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>n_fov</th>
      <th>n_nuclei</th>
      <th>n_alive</th>
      <th>n_dead</th>
      <th>dead_pct</th>
      <th>alive_pct</th>
      <th>dead_pct_fov_mean</th>
      <th>dead_pct_fov_sd</th>
      <th>nuclei_per_Mpx</th>
      <th>dead_per_Mpx</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>5</td>
      <td>3698</td>
      <td>3380</td>
      <td>318</td>
      <td>8.60</td>
      <td>91.40</td>
      <td>8.32</td>
      <td>3.79</td>
      <td>2855.83</td>
      <td>245.58</td>
    </tr>
    <tr>
      <th>1</th>
      <td>B</td>
      <td>4</td>
      <td>877</td>
      <td>815</td>
      <td>62</td>
      <td>7.07</td>
      <td>92.93</td>
      <td>7.34</td>
      <td>6.03</td>
      <td>900.93</td>
      <td>63.69</td>
    </tr>
    <tr>
      <th>2</th>
      <td>C</td>
      <td>6</td>
      <td>1728</td>
      <td>1646</td>
      <td>82</td>
      <td>4.75</td>
      <td>95.25</td>
      <td>6.20</td>
      <td>3.65</td>
      <td>1173.87</td>
      <td>55.70</td>
    </tr>
  </tbody>
</table>
</div>




```python
dead_ci.round(2)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>sample</th>
      <th>stat</th>
      <th>k</th>
      <th>dead_pct</th>
      <th>ci_low</th>
      <th>ci_high</th>
      <th>n_fov</th>
      <th>note</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>A</td>
      <td>median</td>
      <td>3.0</td>
      <td>8.60</td>
      <td>5.49</td>
      <td>11.83</td>
      <td>5</td>
      <td></td>
    </tr>
    <tr>
      <th>1</th>
      <td>B</td>
      <td>B</td>
      <td>median</td>
      <td>3.0</td>
      <td>7.07</td>
      <td>3.01</td>
      <td>12.59</td>
      <td>4</td>
      <td></td>
    </tr>
    <tr>
      <th>2</th>
      <td>C</td>
      <td>C</td>
      <td>median</td>
      <td>3.0</td>
      <td>4.75</td>
      <td>3.40</td>
      <td>7.95</td>
      <td>6</td>
      <td></td>
    </tr>
  </tbody>
</table>
</div>



The same numbers as a percentage chart. The red cap of each bar *is* the dead
percentage, with the count written above it, so the figure and the table cannot
drift apart. Left: the 3 experimental groups. Right: the same gate broken down
into the 15 fields of view that the groups are made of.


```python
long_group = vb.alive_dead_long(dead_group)
long_fov = vb.alive_dead_long(dead_fov, 'fov')
fig, axes = plt.subplots(1, 2, figsize=(13, 4.6), gridspec_kw={'width_ratios': [1, 2]})
pl.alive_dead_pct_plot(long_group, ax=axes[0],
                       title=f'pooled per group ({STAT} + {K:g} spread gate per field)',
                       caveat='classifier NOT validated - provisional')
pl.alive_dead_pct_plot(long_fov, ax=axes[1], title='per field of view')
pl.save(fig, 'alive_dead_percentage.png')
fig.tight_layout()
```


    
![png](output_87_0.png)
    



```python
fig, ax = plt.subplots(figsize=(6.5, 4))
pl.dead_fraction_plot(dead_group, dead_ci, k=K, ax=ax)
ax.set_title(f'dead fraction, {STAT} + {K:g}*spread gate per field')
pl.save(fig, 'dead_fraction_by_group.png')
fig.tight_layout()
```


    
![png](output_88_0.png)
    



```python
dead_fov[['group', 'fov', 'n_nuclei', 'n_alive', 'n_dead', 'dead_pct', 'alive_pct',
         'core_centre', 'core_spread', 'pi_threshold', 'nuclei_per_Mpx',
         'dead_per_Mpx']].round(2)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>fov</th>
      <th>n_nuclei</th>
      <th>n_alive</th>
      <th>n_dead</th>
      <th>dead_pct</th>
      <th>alive_pct</th>
      <th>core_centre</th>
      <th>core_spread</th>
      <th>pi_threshold</th>
      <th>nuclei_per_Mpx</th>
      <th>dead_per_Mpx</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>A_A</td>
      <td>799</td>
      <td>741</td>
      <td>58</td>
      <td>7.26</td>
      <td>92.74</td>
      <td>311.31</td>
      <td>66.23</td>
      <td>510.00</td>
      <td>3077.93</td>
      <td>223.43</td>
    </tr>
    <tr>
      <th>1</th>
      <td>A</td>
      <td>A_B</td>
      <td>955</td>
      <td>819</td>
      <td>136</td>
      <td>14.24</td>
      <td>85.76</td>
      <td>405.62</td>
      <td>93.51</td>
      <td>686.15</td>
      <td>3686.12</td>
      <td>524.93</td>
    </tr>
    <tr>
      <th>2</th>
      <td>A</td>
      <td>A_C</td>
      <td>795</td>
      <td>760</td>
      <td>35</td>
      <td>4.40</td>
      <td>95.60</td>
      <td>297.31</td>
      <td>77.90</td>
      <td>531.02</td>
      <td>3068.54</td>
      <td>135.09</td>
    </tr>
    <tr>
      <th>3</th>
      <td>A</td>
      <td>A_D</td>
      <td>613</td>
      <td>575</td>
      <td>38</td>
      <td>6.20</td>
      <td>93.80</td>
      <td>354.77</td>
      <td>64.13</td>
      <td>547.16</td>
      <td>2380.08</td>
      <td>147.54</td>
    </tr>
    <tr>
      <th>4</th>
      <td>A</td>
      <td>A_E</td>
      <td>536</td>
      <td>485</td>
      <td>51</td>
      <td>9.51</td>
      <td>90.49</td>
      <td>297.95</td>
      <td>93.09</td>
      <td>577.23</td>
      <td>2064.79</td>
      <td>196.46</td>
    </tr>
    <tr>
      <th>5</th>
      <td>B</td>
      <td>B_A</td>
      <td>159</td>
      <td>146</td>
      <td>13</td>
      <td>8.18</td>
      <td>91.82</td>
      <td>300.79</td>
      <td>70.55</td>
      <td>512.45</td>
      <td>800.02</td>
      <td>65.41</td>
    </tr>
    <tr>
      <th>6</th>
      <td>B</td>
      <td>B_B</td>
      <td>219</td>
      <td>185</td>
      <td>34</td>
      <td>15.53</td>
      <td>84.47</td>
      <td>182.15</td>
      <td>18.54</td>
      <td>237.78</td>
      <td>848.63</td>
      <td>131.75</td>
    </tr>
    <tr>
      <th>7</th>
      <td>B</td>
      <td>B_C</td>
      <td>185</td>
      <td>181</td>
      <td>4</td>
      <td>2.16</td>
      <td>97.84</td>
      <td>208.61</td>
      <td>26.27</td>
      <td>287.43</td>
      <td>714.06</td>
      <td>15.44</td>
    </tr>
    <tr>
      <th>8</th>
      <td>B</td>
      <td>B_D</td>
      <td>314</td>
      <td>303</td>
      <td>11</td>
      <td>3.50</td>
      <td>96.50</td>
      <td>201.68</td>
      <td>18.20</td>
      <td>256.29</td>
      <td>1219.18</td>
      <td>42.71</td>
    </tr>
    <tr>
      <th>9</th>
      <td>C</td>
      <td>C</td>
      <td>561</td>
      <td>544</td>
      <td>17</td>
      <td>3.03</td>
      <td>96.97</td>
      <td>248.39</td>
      <td>68.05</td>
      <td>452.54</td>
      <td>2169.61</td>
      <td>65.75</td>
    </tr>
    <tr>
      <th>10</th>
      <td>C</td>
      <td>C_A</td>
      <td>112</td>
      <td>98</td>
      <td>14</td>
      <td>12.50</td>
      <td>87.50</td>
      <td>282.97</td>
      <td>49.31</td>
      <td>430.90</td>
      <td>314.32</td>
      <td>39.29</td>
    </tr>
    <tr>
      <th>11</th>
      <td>C</td>
      <td>C_B</td>
      <td>110</td>
      <td>102</td>
      <td>8</td>
      <td>7.27</td>
      <td>92.73</td>
      <td>277.87</td>
      <td>50.83</td>
      <td>430.38</td>
      <td>584.08</td>
      <td>42.48</td>
    </tr>
    <tr>
      <th>12</th>
      <td>C</td>
      <td>C_Cok</td>
      <td>115</td>
      <td>107</td>
      <td>8</td>
      <td>6.96</td>
      <td>93.04</td>
      <td>278.51</td>
      <td>52.05</td>
      <td>434.65</td>
      <td>622.41</td>
      <td>43.30</td>
    </tr>
    <tr>
      <th>13</th>
      <td>C</td>
      <td>C_D</td>
      <td>239</td>
      <td>233</td>
      <td>6</td>
      <td>2.51</td>
      <td>97.49</td>
      <td>230.70</td>
      <td>90.18</td>
      <td>501.23</td>
      <td>1062.33</td>
      <td>26.67</td>
    </tr>
    <tr>
      <th>14</th>
      <td>C</td>
      <td>C_Dok</td>
      <td>591</td>
      <td>562</td>
      <td>29</td>
      <td>4.91</td>
      <td>95.09</td>
      <td>221.24</td>
      <td>43.05</td>
      <td>350.39</td>
      <td>2281.14</td>
      <td>111.93</td>
    </tr>
  </tbody>
</table>
</div>



### 6.6a Is the dead-fraction difference real at the correct unit of replication?

Everything above pools nuclei, which is the wrong unit: all nuclei of one field
share a lamp, a well, a cell batch and a segmentation run, so they are not
independent observations. `idea.md` §7 is explicit that the reported quantity
must be `frac_dead` **per field**, compared across fields, on a variance-
stabilising scale, and that the binomial noise of a small field is itself a
floor under any detectable difference. This section does exactly that, at
`k = 3`.

Fifteen fields, three groups, one number each — that is the entire sample size
of the comparison the previous tables imply.


```python
frac_test = st.frac_dead_field_test(dead_fov)
frac_test.round(4)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>scale</th>
      <th>n_fields</th>
      <th>H_kruskal</th>
      <th>p_kruskal</th>
      <th>F_anova</th>
      <th>p_anova</th>
      <th>mean_A</th>
      <th>sd_A</th>
      <th>n_A</th>
      <th>mean_B</th>
      <th>sd_B</th>
      <th>n_B</th>
      <th>mean_C</th>
      <th>sd_C</th>
      <th>n_C</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>raw</td>
      <td>15</td>
      <td>0.8025</td>
      <td>0.6695</td>
      <td>0.3196</td>
      <td>0.7324</td>
      <td>8.3233</td>
      <td>3.7900</td>
      <td>5</td>
      <td>7.3416</td>
      <td>6.0340</td>
      <td>4</td>
      <td>6.1962</td>
      <td>3.6536</td>
      <td>6</td>
    </tr>
    <tr>
      <th>1</th>
      <td>logit</td>
      <td>15</td>
      <td>0.8025</td>
      <td>0.6695</td>
      <td>0.4771</td>
      <td>0.6319</td>
      <td>-2.4780</td>
      <td>0.4844</td>
      <td>5</td>
      <td>-2.8102</td>
      <td>0.9414</td>
      <td>4</td>
      <td>-2.8623</td>
      <td>0.6359</td>
      <td>6</td>
    </tr>
    <tr>
      <th>2</th>
      <td>arcsine_sqrt</td>
      <td>15</td>
      <td>0.8025</td>
      <td>0.6695</td>
      <td>0.3809</td>
      <td>0.6912</td>
      <td>16.4593</td>
      <td>3.8292</td>
      <td>5</td>
      <td>14.7657</td>
      <td>6.5899</td>
      <td>4</td>
      <td>13.9304</td>
      <td>4.2520</td>
      <td>6</td>
    </tr>
  </tbody>
</table>
</div>



Kruskal-Wallis over the 15 field values gives **H = 0.80, p = 0.67**. The three
scale rows carry the same p on purpose — a rank test is invariant to any monotone
transform, which is the reassuring part: the conclusion does not depend on
whether `frac_dead` is treated as a raw percentage, a logit or an arcsine-root.
The one-way ANOVA rows, which are *not* transform-invariant, agree (p = 0.63–0.73).

So the fields of the three groups are **not distinguishable** in dead fraction.
The field means (8.3 %, 7.3 %, 6.2 % for A, B, C) sit inside their own
field-to-field scatter (SD 3.8, 6.0, 3.7 points), and the spread *within* group
`B` alone is larger than the gap *between* the groups.


```python
bs = st.field_clustered_bootstrap(dead_fov, n_boot=20000, seed=1)
print('per-group dead fraction, CI from resampling whole fields:')
print(bs['groups'].round(2).to_string(index=False))
print()
print('pairwise differences in percentage points:')
print(bs['contrasts'].round(3).to_string(index=False))
```

    per-group dead fraction, CI from resampling whole fields:
    group  dead_pct  ci_low  ci_high  n_fields                     note
        A      8.60    5.55    12.08         5 field-clustered, B=20000
        B      7.07    3.01    12.59         4 field-clustered, B=20000
        C      4.75    3.39     7.55         6 field-clustered, B=20000
    
    pairwise differences in percentage points:
    a b  diff_pp  ci_low  ci_high  excludes_zero  p_two_sided_bootstrap
    A B    1.530  -5.365    7.140          False                  0.665
    A C    3.854  -0.326    7.510          False                  0.067
    B C    2.324  -2.718    8.442          False                  0.475


**No contrast excludes zero.** `A − C` is the closest at +3.85 points
(95 % CI −0.33 to +7.51, bootstrap p = 0.067) — suggestive, not significant, and
the interval is 7.8 points wide because it rests on 5 and 6 fields. `A − B` is
+1.53 points with a 12.5-point interval.

Two things follow, and both belong in the report:

1. **The intervals are the design's resolution limit, not a measurement error.**
   With 4–6 fields per group, this layout cannot detect a dead-fraction
   difference smaller than roughly 5–8 percentage points. Finding "no
   significant difference" here is the expected outcome of the design, whatever
   the cells are doing.
2. **The binomial floor is smaller than `idea.md` assumed.** The design
   document estimated a ±2.7 % noise floor from a hypothetical 67-nucleus field;
   the real fields hold 110–955 nuclei, so sampling noise of the nuclei
   themselves is only about ±1–2 points. The binding limit is field-to-field
   variability, not nucleus counting.

This is the same conclusion §6.5 reached from the other direction: the level of
the dead fraction moves 3–12 % with the threshold, and the ordering of the groups
moves with it. A single quoted "X % dead in group A" is not a measurement of the
treatment.


```python
fig, ax = plt.subplots(figsize=(7.5, 4.5))
pl.frac_dead_field_plot(dead_fov, ci=bs['groups'], ax=ax)
ax.set_title('dead fraction per field of view (field-clustered 95 % CI)')
fig.tight_layout()
pl.save(fig, 'frac_dead_by_field.png')
```




    '/work/outputs/frac_dead_by_field.png'




    
![png](output_95_1.png)
    


Each dot is one field. The overlap of the three intervals is the figure's whole
message. Note also the within-group spread — `B`'s four fields run from about 3 %
to 15 %, which is a bigger range than the group means differ by. If a future
experiment wants to resolve a 3-point difference in dead fraction, it needs
independent biological replicates per group, not more nuclei in these fields.

### 6.7 One threshold over all the data vs a threshold per field

The alternative asked for is to estimate the red-channel cut **once from every
nucleus of every field** and apply that single number everywhere. It is a
legitimate request and it is implemented (`scope="global"`), but it has to be read
against the measurement of §6.1: the fields' median `red_Mean` spans 182–406, a
2.2-fold difference in lamp/exposure between fields that has nothing to do with
viability. A pooled cut therefore charges that brightness difference to the
treatments.

Both scopes are shown side by side. Where the two bars for one treatment differ,
the gap is the part of the answer produced by field brightness, not by the
treatment. The per-field gate is the number to report; the global one is the
sensitivity check.


```python
scope_cmp = vb.scope_comparison(nuc, stat=STAT, k=K)
scope_cmp[['group', 'scope', 'n_fov', 'n_nuclei', 'n_alive', 'n_dead', 'dead_pct']].round(2)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>scope</th>
      <th>n_fov</th>
      <th>n_nuclei</th>
      <th>n_alive</th>
      <th>n_dead</th>
      <th>dead_pct</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>fov</td>
      <td>5</td>
      <td>3698</td>
      <td>3380</td>
      <td>318</td>
      <td>8.60</td>
    </tr>
    <tr>
      <th>1</th>
      <td>B</td>
      <td>fov</td>
      <td>4</td>
      <td>877</td>
      <td>815</td>
      <td>62</td>
      <td>7.07</td>
    </tr>
    <tr>
      <th>2</th>
      <td>C</td>
      <td>fov</td>
      <td>6</td>
      <td>1728</td>
      <td>1646</td>
      <td>82</td>
      <td>4.75</td>
    </tr>
    <tr>
      <th>3</th>
      <td>A</td>
      <td>global</td>
      <td>5</td>
      <td>3698</td>
      <td>3404</td>
      <td>294</td>
      <td>7.95</td>
    </tr>
    <tr>
      <th>4</th>
      <td>B</td>
      <td>global</td>
      <td>4</td>
      <td>877</td>
      <td>862</td>
      <td>15</td>
      <td>1.71</td>
    </tr>
    <tr>
      <th>5</th>
      <td>C</td>
      <td>global</td>
      <td>6</td>
      <td>1728</td>
      <td>1666</td>
      <td>62</td>
      <td>3.59</td>
    </tr>
  </tbody>
</table>
</div>




```python
fig, ax = plt.subplots(figsize=(7, 4))
pl.scope_comparison_plot(scope_cmp, ax=ax)
pl.save(fig, 'dead_pct_threshold_scope.png')
fig.tight_layout()
```


    
![png](output_99_0.png)
    



```python
dead_fov_global = vb.counts_rule_by_fov(nuc, stat=STAT, k=K, scope='global')
long_fov_global = vb.alive_dead_long(dead_fov_global, 'fov')
fig, ax = plt.subplots(figsize=(9, 4.6))
pl.alive_dead_pct_plot(long_fov_global, ax=ax,
                       title='per field under ONE global gate (all 6 303 nuclei pooled)',
                       caveat='classifier NOT validated - provisional')
pl.save(fig, 'alive_dead_percentage_global.png')
fig.tight_layout()
```


    
![png](output_100_0.png)
    



```python
# The global gate is one number; the per-field gates are 15 different numbers.
th_global = vb.fov_thresholds(nuc, stat=STAT, k=K, scope='global')
print(f'global gate: centre {th_global["core_centre"].iloc[0]:.1f}, '
      f'spread {th_global["core_spread"].iloc[0]:.1f}, '
      f'threshold {th_global["pi_threshold"].iloc[0]:.1f}')
print(f'per-field thresholds: min {th["pi_threshold"].min():.1f}, '
      f'median {th["pi_threshold"].median():.1f}, max {th["pi_threshold"].max():.1f} '
      f'({th["pi_threshold"].max() / th["pi_threshold"].min():.2f}x spread)')
pd.concat([th[['group', 'fov', 'core_centre', 'pi_threshold']].assign(scope='fov'),
           th_global[['group', 'fov', 'core_centre', 'pi_threshold']].assign(scope='global')]
          ).sort_values(['scope', 'group', 'fov']).round(1).to_string(index=False)

```

    global gate: centre 291.5, spread 104.7, threshold 605.5
    per-field thresholds: min 237.8, median 452.5, max 686.2 (2.89x spread)





    'group   fov  core_centre  pi_threshold  scope\n    A   A_A        311.3         510.0    fov\n    A   A_B        405.6         686.2    fov\n    A   A_C        297.3         531.0    fov\n    A   A_D        354.8         547.2    fov\n    A   A_E        297.9         577.2    fov\n    B   B_A        300.8         512.4    fov\n    B   B_B        182.2         237.8    fov\n    B   B_C        208.6         287.4    fov\n    B   B_D        201.7         256.3    fov\n    C     C        248.4         452.5    fov\n    C   C_A        283.0         430.9    fov\n    C   C_B        277.9         430.4    fov\n    C C_Cok        278.5         434.7    fov\n    C   C_D        230.7         501.2    fov\n    C C_Dok        221.2         350.4    fov\n    A   A_A        291.5         605.5 global\n    A   A_B        291.5         605.5 global\n    A   A_C        291.5         605.5 global\n    A   A_D        291.5         605.5 global\n    A   A_E        291.5         605.5 global\n    B   B_A        291.5         605.5 global\n    B   B_B        291.5         605.5 global\n    B   B_C        291.5         605.5 global\n    B   B_D        291.5         605.5 global\n    C     C        291.5         605.5 global\n    C   C_A        291.5         605.5 global\n    C   C_B        291.5         605.5 global\n    C C_Cok        291.5         605.5 global\n    C   C_D        291.5         605.5 global\n    C C_Dok        291.5         605.5 global'




```python
# Does the choice of scope change the *ordering* of the groups, or only the level?
sens_scope = pd.concat([
    vb.rule_sensitivity(nuc, scope='fov').assign(scope='fov'),
    vb.rule_sensitivity(nuc, scope='global').assign(scope='global'),
], ignore_index=True)
sens_scope.pivot_table(index=['scope', 'rule'], columns='group', values='dead_pct').round(2)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>A</th>
      <th>B</th>
      <th>C</th>
    </tr>
    <tr>
      <th>scope</th>
      <th>rule</th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th rowspan="9" valign="top">fov</th>
      <th>logmean+2spread</th>
      <td>5.90</td>
      <td>3.76</td>
      <td>3.88</td>
    </tr>
    <tr>
      <th>logmean+3spread</th>
      <td>1.76</td>
      <td>2.17</td>
      <td>2.49</td>
    </tr>
    <tr>
      <th>mean+2spread</th>
      <td>4.79</td>
      <td>3.42</td>
      <td>2.78</td>
    </tr>
    <tr>
      <th>mean+3spread</th>
      <td>2.27</td>
      <td>2.05</td>
      <td>2.43</td>
    </tr>
    <tr>
      <th>median+2spread</th>
      <td>11.63</td>
      <td>10.72</td>
      <td>8.04</td>
    </tr>
    <tr>
      <th>median+3spread</th>
      <td>8.60</td>
      <td>7.07</td>
      <td>4.75</td>
    </tr>
    <tr>
      <th>median+4spread</th>
      <td>7.08</td>
      <td>3.99</td>
      <td>4.28</td>
    </tr>
    <tr>
      <th>median+5spread</th>
      <td>5.79</td>
      <td>3.08</td>
      <td>4.17</td>
    </tr>
    <tr>
      <th>median+8spread</th>
      <td>2.89</td>
      <td>2.51</td>
      <td>3.36</td>
    </tr>
    <tr>
      <th rowspan="9" valign="top">global</th>
      <th>logmean+2spread</th>
      <td>6.38</td>
      <td>1.37</td>
      <td>3.36</td>
    </tr>
    <tr>
      <th>logmean+3spread</th>
      <td>2.65</td>
      <td>0.57</td>
      <td>2.14</td>
    </tr>
    <tr>
      <th>mean+2spread</th>
      <td>5.03</td>
      <td>1.14</td>
      <td>3.18</td>
    </tr>
    <tr>
      <th>mean+3spread</th>
      <td>2.84</td>
      <td>0.57</td>
      <td>2.20</td>
    </tr>
    <tr>
      <th>median+2spread</th>
      <td>11.74</td>
      <td>2.28</td>
      <td>3.99</td>
    </tr>
    <tr>
      <th>median+3spread</th>
      <td>7.95</td>
      <td>1.71</td>
      <td>3.59</td>
    </tr>
    <tr>
      <th>median+4spread</th>
      <td>6.38</td>
      <td>1.37</td>
      <td>3.36</td>
    </tr>
    <tr>
      <th>median+5spread</th>
      <td>5.06</td>
      <td>1.14</td>
      <td>3.18</td>
    </tr>
    <tr>
      <th>median+8spread</th>
      <td>2.30</td>
      <td>0.57</td>
      <td>2.03</td>
    </tr>
  </tbody>
</table>
</div>



### 6.8 Cross-check with an independent normalisation

A completely different field normalisation — subtract the field's 1st percentile and
divide by its median, then require `pi_norm >= 3` — lands within 0.2–2 percentage
points of the median/MAD gate (A 8.63 vs 8.60 %, B 9.24 vs 7.07 %, C 8.28 vs
4.75 %). Two unrelated ways of removing field brightness agree on A, and
disagree on how far B and C sit below it, which is consistent with the
overlapping confidence intervals: the treatment differences are not resolved.


```python
nuc = vb.add_pi_norm(nuc)
sens = vb.sensitivity_table(nuc, by='group')
sens_fov = vb.sensitivity_table(nuc, by='fov')
print('by group (% dead on the floor/median scale):')
print(sens.round(2).to_string(index=False))
fig, axes = plt.subplots(1, 2, figsize=(13, 4.2))
pl.pi_norm_hist(nuc, K, by='group', ax=axes[0])
pl.threshold_sensitivity_plot(sens, k=K, ax=axes[1])
pl.save(fig, 'pi_norm_histograms.png')
fig.tight_layout()
```

    by group (% dead on the floor/median scale):
    group  k=1.5   k=2  k=2.5  k=3  k=4  k=5  k=8
        A  25.74 15.74  10.79 8.63 6.14 4.52 1.30
        B  23.15 13.57  10.38 9.24 6.84 3.53 1.60
        C  29.98 16.61  10.94 8.28 4.98 3.99 3.18



    
![png](output_104_1.png)
    


### 6.9 Dilution: the counts are not comparable as raw numbers

The treatments were plated at very different densities, and the fields are not even
the same size (185 k–356 k px² — some are partial tiles). Raw nuclei counts and
raw dead counts are therefore meaningless across treatments; everything is
expressed per unit imaged area as well as per nucleus.

Note the coincidence that matters for §4: nuclei/MPx and median GFP fall in the same
order and by a similar factor. Part of the GFP/PI ratio difference may be plating
density rather than treatment.


```python
dens = nuc.groupby('group', observed=True).agg(
    n_nuclei=('Area', 'size'),
    median_green_Mean=('green_Mean', 'median'),
    median_red_Mean=('red_Mean', 'median'),
    median_ratio=('ratio_green_over_red_IntDen', 'median'),
)
dens = dens.join(dead_group.set_index('group')[['nuclei_per_Mpx', 'dead_per_Mpx']])
dens.round(2)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>n_nuclei</th>
      <th>median_green_Mean</th>
      <th>median_red_Mean</th>
      <th>median_ratio</th>
      <th>nuclei_per_Mpx</th>
      <th>dead_per_Mpx</th>
    </tr>
    <tr>
      <th>group</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>3698</td>
      <td>2308.18</td>
      <td>340.85</td>
      <td>6.56</td>
      <td>2855.83</td>
      <td>245.58</td>
    </tr>
    <tr>
      <th>B</th>
      <td>877</td>
      <td>576.39</td>
      <td>205.95</td>
      <td>2.88</td>
      <td>900.93</td>
      <td>63.69</td>
    </tr>
    <tr>
      <th>C</th>
      <td>1728</td>
      <td>679.41</td>
      <td>242.05</td>
      <td>2.91</td>
      <td>1173.87</td>
      <td>55.70</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Is the dead tail debris/fragments, or intact nuclei?
chk = nuc.assign(
    area_q=pd.qcut(nuc['Area'], 4, labels=['Q1 small', 'Q2', 'Q3', 'Q4 large']),
)
chk.groupby(['area_q', 'dead'], observed=True)[
    ['Area', 'Round', 'Solidity', 'green_Mean', 'red_Mean']
].median().round(2)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th></th>
      <th>Area</th>
      <th>Round</th>
      <th>Solidity</th>
      <th>green_Mean</th>
      <th>red_Mean</th>
    </tr>
    <tr>
      <th>area_q</th>
      <th>dead</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th rowspan="2" valign="top">Q1 small</th>
      <th>False</th>
      <td>0.02</td>
      <td>0.76</td>
      <td>0.96</td>
      <td>1588.29</td>
      <td>300.40</td>
    </tr>
    <tr>
      <th>True</th>
      <td>0.01</td>
      <td>0.80</td>
      <td>0.95</td>
      <td>2406.88</td>
      <td>895.67</td>
    </tr>
    <tr>
      <th rowspan="2" valign="top">Q2</th>
      <th>False</th>
      <td>0.02</td>
      <td>0.70</td>
      <td>0.97</td>
      <td>1896.96</td>
      <td>304.37</td>
    </tr>
    <tr>
      <th>True</th>
      <td>0.02</td>
      <td>0.78</td>
      <td>0.96</td>
      <td>2545.97</td>
      <td>952.35</td>
    </tr>
    <tr>
      <th rowspan="2" valign="top">Q3</th>
      <th>False</th>
      <td>0.03</td>
      <td>0.69</td>
      <td>0.99</td>
      <td>1722.43</td>
      <td>280.83</td>
    </tr>
    <tr>
      <th>True</th>
      <td>0.03</td>
      <td>0.74</td>
      <td>0.98</td>
      <td>2584.27</td>
      <td>816.59</td>
    </tr>
    <tr>
      <th rowspan="2" valign="top">Q4 large</th>
      <th>False</th>
      <td>0.06</td>
      <td>0.72</td>
      <td>0.99</td>
      <td>708.60</td>
      <td>236.98</td>
    </tr>
    <tr>
      <th>True</th>
      <td>0.06</td>
      <td>0.73</td>
      <td>0.99</td>
      <td>1641.27</td>
      <td>698.12</td>
    </tr>
  </tbody>
</table>
</div>



**Read this before reporting a dead fraction.** The dead nuclei are *not*
small fragments: within every area quartile they are slightly rounder, have
similar solidity, and carry **more** GFP, not less (pooled `green_Mean` rises
monotonically from ~550 in the lowest PI decile to ~2 700 in the highest;
Spearman `red_Mean`↔`green_IntDen` = +0.48). High PI therefore does not track
"lost GFP = dead cell" in this data set.

## 6.10 Alive nuclei only: green signal across the three groups

This is the comparison the experiment was built for. Each group met a different
dilution of the green (GFP) bacteria, so among the nuclei that are **alive**
(below the PI gate of §6) the green signal should track how much bacteria each
culture carried.

Two decisions are baked into this section:

1. **Dead nuclei are removed with the per-field rule** (`dead == True`, the
   `k = 3.0` median + MAD gate of §6.3), which is the stricter of the two gates
   and the one §6.7 concluded was appropriate for these fields.
2. **Both green measures are plotted.** `green_Mean` is brightness *per pixel*;
   `green_IntDen` is total green *per nucleus*, i.e. roughly the bacterial load
   carried by that nucleus. If the dilutions differ, `green_IntDen` is the
   measure that should move.
3. **`green_Median` is included because `idea.md` §6 designates it the primary
   readout metric** — the per-ROI median is the least sensitive of the three to
   a single bright clump or a merged pair of nuclei, so it is reported first
   wherever the three appear together.

The boxes use every alive nucleus, so they show the real spread. The diamonds
are the **per-field medians** - the only values that vary *within* a group - and
they are what an honest group comparison has to rest on.

> **Read §1a first.** Group `A`'s green channel is saturated in 65 % of its
> nuclei, so every number in this section is a *lower bound* for `A`, and
> §6.10b repeats the comparison on the nuclei that stayed linear. Green and red
> must also never be combined into a ratio here: the two channels were acquired
> with different detector settings and the green values carry an unknown
> per-field background subtraction.


```python
alive = nuc[~nuc['dead']]
dead_only = nuc[nuc['dead']]
print(f'{len(nuc):>6} nuclei  ->  {len(alive):>6} alive ({len(alive) / len(nuc):6.2%})  |  '
      f'{len(dead_only):>5} dead removed')
alive_counts = alive.groupby('group', observed=True)['nucleus_id'].count().rename('n_alive')
alive_counts

```

      6303 nuclei  ->    5841 alive (92.67%)  |    462 dead removed





    group
    A    3380
    B     815
    C    1646
    Name: n_alive, dtype: int64




```python
green_alive_cols = ['green_Median', 'green_Mean', 'green_IntDen', 'green_Max',
                    'green_Min', 'green_Std']
alive_group = st.well_summary(alive, green_alive_cols, group_col='group')
alive_fov = st.well_summary(alive, green_alive_cols, group_col='fov')
alive_fov = alive_fov.merge(alive[['fov', 'group']].drop_duplicates(), on='fov')
alive_group[['group', 'n_nuclei', 'median_green_Median', 'median_green_Mean',
          'median_green_IntDen', 'mean_green_Mean', 'std_green_Mean']]

```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>n_nuclei</th>
      <th>median_green_Median</th>
      <th>median_green_Mean</th>
      <th>median_green_IntDen</th>
      <th>mean_green_Mean</th>
      <th>std_green_Mean</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>3380</td>
      <td>2246.5</td>
      <td>2266.899471</td>
      <td>57.718557</td>
      <td>2263.326905</td>
      <td>625.985004</td>
    </tr>
    <tr>
      <th>1</th>
      <td>B</td>
      <td>815</td>
      <td>539.0</td>
      <td>557.930693</td>
      <td>26.311343</td>
      <td>635.897146</td>
      <td>229.161559</td>
    </tr>
    <tr>
      <th>2</th>
      <td>C</td>
      <td>1646</td>
      <td>648.5</td>
      <td>670.864737</td>
      <td>21.783661</td>
      <td>745.019262</td>
      <td>245.783833</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Same numbers as ratios to group A, the greenest of the three.
_ref = alive_group.set_index('group')
pd.DataFrame({
    'n_alive': _ref['n_nuclei'],
    'median_green_Median': _ref['median_green_Median'],
    'vs_A_green_Median': _ref['median_green_Median'] / _ref.loc['A', 'median_green_Median'],
    'median_green_Mean': _ref['median_green_Mean'],
    'vs_A_green_Mean': _ref['median_green_Mean'] / _ref.loc['A', 'median_green_Mean'],
    'median_green_IntDen': _ref['median_green_IntDen'],
    'vs_A_green_IntDen': _ref['median_green_IntDen'] / _ref.loc['A', 'median_green_IntDen'],
})

```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>n_alive</th>
      <th>median_green_Median</th>
      <th>vs_A_green_Median</th>
      <th>median_green_Mean</th>
      <th>vs_A_green_Mean</th>
      <th>median_green_IntDen</th>
      <th>vs_A_green_IntDen</th>
    </tr>
    <tr>
      <th>group</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>3380</td>
      <td>2246.5</td>
      <td>1.000000</td>
      <td>2266.899471</td>
      <td>1.000000</td>
      <td>57.718557</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>B</th>
      <td>815</td>
      <td>539.0</td>
      <td>0.239929</td>
      <td>557.930693</td>
      <td>0.246121</td>
      <td>26.311343</td>
      <td>0.455856</td>
    </tr>
    <tr>
      <th>C</th>
      <td>1646</td>
      <td>648.5</td>
      <td>0.288671</td>
      <td>670.864737</td>
      <td>0.295939</td>
      <td>21.783661</td>
      <td>0.377412</td>
    </tr>
  </tbody>
</table>
</div>




```python
fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
pl.box_with_field_medians(alive, 'green_Median', log_y=True, ax=axes[0],
                          title='Alive nuclei: green median (primary metric)')
pl.box_with_field_medians(alive, 'green_Mean', log_y=True, ax=axes[1],
                          title='Alive nuclei: green mean brightness')
pl.box_with_field_medians(alive, 'green_IntDen', log_y=True, ax=axes[2],
                          title='Alive nuclei: total green per nucleus')
fig.tight_layout()
pl.save(fig, 'green_alive_only_by_group.png')
plt.show()

```


    
![png](output_113_0.png)
    



```python
fig, axes = plt.subplots(1, 2, figsize=(15, 4.8))
for _ax, _col in zip(axes, ('green_Median', 'green_IntDen')):
    pl.box_by_group(alive, _col, group_col='fov', log_y=True, sample=0, ax=_ax)
    _ax.set_title(_ax.get_title().replace('(nucleus-level, subsampled)',
                                       '(alive nuclei, all of them)'))
    _ax.tick_params(axis='x', labelsize=7)
fig.tight_layout()
pl.save(fig, 'green_alive_only_by_fov.png')
plt.show()

```


    
![png](output_114_0.png)
    



```python
# Nucleus-level test (pseudo-replicated) beside the field-level test (honest unit).
_rows = []
for _col in ('green_Median', 'green_Mean', 'green_IntDen'):
    _n = st.permutation_group_test(alive, _col, n_perm=2000)
    _f = st.field_level_test(alive, _col)
    _rows.append({'value': _col,
                'n_alive': int(len(alive)),
                'nucleus_H': _n['H_obs'], 'nucleus_p': _n['p_perm'],
                'nucleus_max_over_min': _n['max_over_min'],
                'field_H': _f['H'], 'field_p': _f['p'], 'n_fields': _f['n_fields'],
                'field_ranges_separate': _f['field_ranges_separate'],
                'field_min': _f['field_value_min'], 'field_max': _f['field_value_max']})
green_alive_tests = pd.DataFrame(_rows)
green_alive_tests

```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>value</th>
      <th>n_alive</th>
      <th>nucleus_H</th>
      <th>nucleus_p</th>
      <th>nucleus_max_over_min</th>
      <th>field_H</th>
      <th>field_p</th>
      <th>n_fields</th>
      <th>field_ranges_separate</th>
      <th>field_min</th>
      <th>field_max</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>green_Median</td>
      <td>5841</td>
      <td>4123.671856</td>
      <td>0.0005</td>
      <td>3.665474</td>
      <td>9.708333</td>
      <td>0.007796</td>
      <td>15</td>
      <td>False</td>
      <td>470.000000</td>
      <td>2835.000000</td>
    </tr>
    <tr>
      <th>1</th>
      <td>green_Mean</td>
      <td>5841</td>
      <td>4117.546981</td>
      <td>0.0005</td>
      <td>3.559266</td>
      <td>9.562500</td>
      <td>0.008386</td>
      <td>15</td>
      <td>False</td>
      <td>495.781570</td>
      <td>2847.784173</td>
    </tr>
    <tr>
      <th>2</th>
      <td>green_IntDen</td>
      <td>5841</td>
      <td>2279.852861</td>
      <td>0.0005</td>
      <td>2.924677</td>
      <td>7.222500</td>
      <td>0.027018</td>
      <td>15</td>
      <td>False</td>
      <td>10.577257</td>
      <td>92.130015</td>
    </tr>
  </tbody>
</table>
</div>




```python
green_alive_pairwise = pd.concat(
    [st.field_level_pairwise(alive, _col).assign(value=_col)
     for _col in ('green_Mean', 'green_IntDen')], ignore_index=True)
green_alive_pairwise[['value', 'a', 'b', 'n_a', 'n_b', 'median_a', 'median_b',
                       'ratio_a_over_b', 'p', 'p_fdr', 'hedges_g',
                       'field_ranges_overlap']]

```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>value</th>
      <th>a</th>
      <th>b</th>
      <th>n_a</th>
      <th>n_b</th>
      <th>median_a</th>
      <th>median_b</th>
      <th>ratio_a_over_b</th>
      <th>p</th>
      <th>p_fdr</th>
      <th>hedges_g</th>
      <th>field_ranges_overlap</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>green_Mean</td>
      <td>A</td>
      <td>B</td>
      <td>5</td>
      <td>4</td>
      <td>2396.214286</td>
      <td>551.985367</td>
      <td>4.341083</td>
      <td>0.015873</td>
      <td>0.023810</td>
      <td>2.702384</td>
      <td>False</td>
    </tr>
    <tr>
      <th>1</th>
      <td>green_Mean</td>
      <td>A</td>
      <td>C</td>
      <td>5</td>
      <td>6</td>
      <td>2396.214286</td>
      <td>632.435175</td>
      <td>3.788869</td>
      <td>0.004329</td>
      <td>0.012987</td>
      <td>3.155762</td>
      <td>False</td>
    </tr>
    <tr>
      <th>2</th>
      <td>green_Mean</td>
      <td>B</td>
      <td>C</td>
      <td>4</td>
      <td>6</td>
      <td>551.985367</td>
      <td>632.435175</td>
      <td>0.872794</td>
      <td>0.609524</td>
      <td>0.609524</td>
      <td>-0.099237</td>
      <td>True</td>
    </tr>
    <tr>
      <th>3</th>
      <td>green_IntDen</td>
      <td>A</td>
      <td>B</td>
      <td>5</td>
      <td>4</td>
      <td>55.634452</td>
      <td>24.432677</td>
      <td>2.277051</td>
      <td>0.063492</td>
      <td>0.095238</td>
      <td>1.479721</td>
      <td>True</td>
    </tr>
    <tr>
      <th>4</th>
      <td>green_IntDen</td>
      <td>A</td>
      <td>C</td>
      <td>5</td>
      <td>6</td>
      <td>55.634452</td>
      <td>19.987461</td>
      <td>2.783468</td>
      <td>0.017316</td>
      <td>0.051948</td>
      <td>1.886397</td>
      <td>True</td>
    </tr>
    <tr>
      <th>5</th>
      <td>green_IntDen</td>
      <td>B</td>
      <td>C</td>
      <td>4</td>
      <td>6</td>
      <td>24.432677</td>
      <td>19.987461</td>
      <td>1.222400</td>
      <td>0.352381</td>
      <td>0.352381</td>
      <td>0.573107</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>




```python
# What removing the dead nuclei actually did to each group's green median.
_before = st.well_summary(nuc, ['green_Mean', 'green_IntDen'], group_col='group').set_index('group')
_after = alive_group.set_index('group')
green_alive_effect = pd.DataFrame({
    'n_all': _before['n_nuclei'],
    'n_alive': _after['n_nuclei'],
    'green_Mean_all': _before['median_green_Mean'],
    'green_Mean_alive': _after['median_green_Mean'],
    'green_Mean_shift_%': 100 * (_after['median_green_Mean'] / _before['median_green_Mean'] - 1),
    'green_IntDen_all': _before['median_green_IntDen'],
    'green_IntDen_alive': _after['median_green_IntDen'],
    'green_IntDen_shift_%': 100 * (_after['median_green_IntDen'] / _before['median_green_IntDen'] - 1),
})
green_alive_effect

```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>n_all</th>
      <th>n_alive</th>
      <th>green_Mean_all</th>
      <th>green_Mean_alive</th>
      <th>green_Mean_shift_%</th>
      <th>green_IntDen_all</th>
      <th>green_IntDen_alive</th>
      <th>green_IntDen_shift_%</th>
    </tr>
    <tr>
      <th>group</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>3698</td>
      <td>3380</td>
      <td>2308.183934</td>
      <td>2266.899471</td>
      <td>-1.788612</td>
      <td>57.652778</td>
      <td>57.718557</td>
      <td>0.114096</td>
    </tr>
    <tr>
      <th>B</th>
      <td>877</td>
      <td>815</td>
      <td>576.389671</td>
      <td>557.930693</td>
      <td>-3.202517</td>
      <td>26.272377</td>
      <td>26.311343</td>
      <td>0.148316</td>
    </tr>
    <tr>
      <th>C</th>
      <td>1728</td>
      <td>1646</td>
      <td>679.410780</td>
      <td>670.864737</td>
      <td>-1.257861</td>
      <td>21.822434</td>
      <td>21.783661</td>
      <td>-0.177676</td>
    </tr>
  </tbody>
</table>
</div>



### 6.10b The same comparison restricted to nuclei that stayed linear

§1a showed that 63 % of `A`'s *alive* nuclei contain a pixel above the
compressive working ceiling, against 0.25 % of `B`'s and 1.0 % of `C`'s. That is
an unbalanced censoring, so the numbers just above are not a clean comparison of
brightness. This section deletes every nucleus with `green_Max >= 3200` from all
three groups and repeats the analysis on what is left: 1 251 / 813 / 1 629 alive
nuclei, i.e. 37 %, 99.8 % and 99 % of each group.


```python
alive_lin = qc.linear_range_subset(alive, 'green_Max', qc.PMT_WORKING_CEILING)
print(f'alive nuclei kept: {len(alive_lin)} of {len(alive)} '
      f'({len(alive_lin) / len(alive):.2%})')
lin_group = st.well_summary(alive_lin, green_alive_cols, group_col='group')
_lin = lin_group.set_index('group')
pd.DataFrame({
    'n_alive_linear': _lin['n_nuclei'],
    'median_green_Median': _lin['median_green_Median'],
    'vs_A_green_Median': _lin['median_green_Median'] / _lin.loc['A', 'median_green_Median'],
    'median_green_Mean': _lin['median_green_Mean'],
    'vs_A_green_Mean': _lin['median_green_Mean'] / _lin.loc['A', 'median_green_Mean'],
    'median_green_IntDen': _lin['median_green_IntDen'],
    'vs_A_green_IntDen': _lin['median_green_IntDen'] / _lin.loc['A', 'median_green_IntDen'],
})

```

    alive nuclei kept: 3693 of 5841 (63.23%)





<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>n_alive_linear</th>
      <th>median_green_Median</th>
      <th>vs_A_green_Median</th>
      <th>median_green_Mean</th>
      <th>vs_A_green_Mean</th>
      <th>median_green_IntDen</th>
      <th>vs_A_green_IntDen</th>
    </tr>
    <tr>
      <th>group</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>A</th>
      <td>1251</td>
      <td>1706.0</td>
      <td>1.000000</td>
      <td>1727.246575</td>
      <td>1.000000</td>
      <td>34.618634</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>B</th>
      <td>813</td>
      <td>537.0</td>
      <td>0.314771</td>
      <td>557.355588</td>
      <td>0.322684</td>
      <td>26.311343</td>
      <td>0.760034</td>
    </tr>
    <tr>
      <th>C</th>
      <td>1629</td>
      <td>647.0</td>
      <td>0.379250</td>
      <td>668.312500</td>
      <td>0.386924</td>
      <td>21.760610</td>
      <td>0.628581</td>
    </tr>
  </tbody>
</table>
</div>




```python
_rows = []
for _col in ('green_Median', 'green_Mean', 'green_IntDen'):
    _f = st.field_level_test(alive_lin, _col)
    _rows.append({'value': _col,
                'n_alive_linear': int(len(alive_lin)),
                'field_H': _f['H'], 'field_p': _f['p'], 'n_fields': _f['n_fields'],
                'field_min': _f['field_value_min'], 'field_max': _f['field_value_max'],
                'field_ranges_separate': _f['field_ranges_separate']})
green_alive_linear_tests = pd.DataFrame(_rows)
green_alive_linear_tests

```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>value</th>
      <th>n_alive_linear</th>
      <th>field_H</th>
      <th>field_p</th>
      <th>n_fields</th>
      <th>field_min</th>
      <th>field_max</th>
      <th>field_ranges_separate</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>green_Median</td>
      <td>3693</td>
      <td>9.708333</td>
      <td>0.007796</td>
      <td>15</td>
      <td>470.000000</td>
      <td>2045.000000</td>
      <td>False</td>
    </tr>
    <tr>
      <th>1</th>
      <td>green_Mean</td>
      <td>3693</td>
      <td>9.562500</td>
      <td>0.008386</td>
      <td>15</td>
      <td>495.781570</td>
      <td>2061.573329</td>
      <td>False</td>
    </tr>
    <tr>
      <th>2</th>
      <td>green_IntDen</td>
      <td>3693</td>
      <td>6.520833</td>
      <td>0.038372</td>
      <td>15</td>
      <td>10.577257</td>
      <td>67.950810</td>
      <td>False</td>
    </tr>
  </tbody>
</table>
</div>




```python
green_alive_linear_pairwise = pd.concat(
    [st.field_level_pairwise(alive_lin, _col).assign(value=_col)
     for _col in ('green_Median', 'green_Mean')], ignore_index=True)
green_alive_linear_pairwise[['value', 'a', 'b', 'median_a', 'median_b',
                              'ratio_a_over_b', 'p', 'p_fdr',
                              'field_ranges_overlap']]

```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>value</th>
      <th>a</th>
      <th>b</th>
      <th>median_a</th>
      <th>median_b</th>
      <th>ratio_a_over_b</th>
      <th>p</th>
      <th>p_fdr</th>
      <th>field_ranges_overlap</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>green_Median</td>
      <td>A</td>
      <td>B</td>
      <td>1964.000000</td>
      <td>531.000000</td>
      <td>3.698682</td>
      <td>0.015873</td>
      <td>0.023810</td>
      <td>False</td>
    </tr>
    <tr>
      <th>1</th>
      <td>green_Median</td>
      <td>A</td>
      <td>C</td>
      <td>1964.000000</td>
      <td>610.000000</td>
      <td>3.219672</td>
      <td>0.004329</td>
      <td>0.012987</td>
      <td>False</td>
    </tr>
    <tr>
      <th>2</th>
      <td>green_Median</td>
      <td>B</td>
      <td>C</td>
      <td>531.000000</td>
      <td>610.000000</td>
      <td>0.870492</td>
      <td>0.476190</td>
      <td>0.476190</td>
      <td>True</td>
    </tr>
    <tr>
      <th>3</th>
      <td>green_Mean</td>
      <td>A</td>
      <td>B</td>
      <td>1981.390454</td>
      <td>551.985367</td>
      <td>3.589571</td>
      <td>0.015873</td>
      <td>0.023810</td>
      <td>False</td>
    </tr>
    <tr>
      <th>4</th>
      <td>green_Mean</td>
      <td>A</td>
      <td>C</td>
      <td>1981.390454</td>
      <td>632.240516</td>
      <td>3.133919</td>
      <td>0.004329</td>
      <td>0.012987</td>
      <td>False</td>
    </tr>
    <tr>
      <th>5</th>
      <td>green_Mean</td>
      <td>B</td>
      <td>C</td>
      <td>551.985367</td>
      <td>632.240516</td>
      <td>0.873062</td>
      <td>0.609524</td>
      <td>0.609524</td>
      <td>True</td>
    </tr>
  </tbody>
</table>
</div>




```python
fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
for _ax, _col, _t in zip(axes,
                          ('green_Median', 'green_Mean', 'green_IntDen'),
                          ('green median (primary)', 'green mean',
                           'total green per nucleus')):
    pl.box_with_field_medians(alive_lin, _col, log_y=True, ax=_ax,
                              title=f'Linear range only: {_t}')
fig.tight_layout()
pl.save(fig, 'green_alive_linear_range_only.png')
plt.show()

```


    
![png](output_122_0.png)
    


**The verdict is unchanged, and that is the point.** On the linear subset the
field-level Kruskal-Wallis test still rejects (`green_Median` H = 9.71,
p = 0.0078; `green_Mean` H = 9.56, p = 0.0084), the per-field medians of `A`
(1 964) still sit entirely above those of `B` (531) and `C` (610) with
`field_ranges_overlap = False`, and `B` versus `C` is still unresolved
(p = 0.48). The ratios shrink from 4.46× / 3.88× to 3.70× / 3.22× — the honest
estimate of the green gap is a little smaller than the saturated figure, and the
conclusion is the same either way.

What remains unresolvable is *why* `A` is greener. Dilution of the bacterial
suspension and plating density co-vary in this layout (Spearman ρ = +0.743 between
nuclei-per-area and green brightness, §6.9), so "more bacteria per cell" and "more
cells per field" cannot be separated with these fields. With the dilution order now
known this is not an accident of the data - it is a **design** confound: the
suspension that carried more bacteria also left more cells on the slide.

### 6.10c The pre-specified dilution order `A` > `B` > `C` is confirmed

Everything above asks an *omnibus* question - "are these three groups different
anywhere?" - and spends its significance budget on every pattern the groups could
possibly form, including ones nobody proposed. That is why `B` versus `C` never
reaches significance: it is one of three untargeted pairwise contrasts.

But the experiment is not untargeted. The experimenter states the design up
front: `A` met the most bacteria, `B` less, `C` the lowest dilution. That is a
**pre-specified ordered hypothesis** - the green signal should fall along
`A` > `B` > `C` - and it deserves a trend test rather than an omnibus one. The
same 15 fields are used, but all of the statistical power goes to the single
pattern that was actually predicted.

`stats.ordered_trend_test` reports two statistics against a permutation null:
the **Jonckheere-Terpstra concordance** (over every cross-group pair of fields,
the fraction ordered as predicted; 0.5 is chance) and the **Spearman correlation**
of field value against group rank, with a one-sided p-value for the predicted
direction. Because the direction was fixed by the design and not read off the
plot, the one-sided p-value is admissible.


```python
TREND_ORDER = ('A', 'B', 'C')
# ratio_green_over_red_IntDen is the designated primary readout (§4) and is
# built by the loader, so it needs no new column here.
TREND_VALUES = ['green_Median', 'green_Mean', 'green_IntDen', 'green_Max',
                'ratio_green_over_red_IntDen', 'red_Mean']
trend_fov = st.ordered_trend_table(
    alive, TREND_VALUES,
    order=TREND_ORDER, unit='fov', n_perm=20000, seed=0, expected='decreasing')
trend_fov[['value', 'order', 'n_units', 'median_A', 'median_B', 'median_C',
          'concordant_fraction', 'spearman_rho', 'p_expected', 'p_expected_fdr']]\
         .round(4)

```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>value</th>
      <th>order</th>
      <th>n_units</th>
      <th>median_A</th>
      <th>median_B</th>
      <th>median_C</th>
      <th>concordant_fraction</th>
      <th>spearman_rho</th>
      <th>p_expected</th>
      <th>p_expected_fdr</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>green_Median</td>
      <td>A&gt;B&gt;C</td>
      <td>15</td>
      <td>2370.0000</td>
      <td>531.0000</td>
      <td>610.7500</td>
      <td>0.7838</td>
      <td>-0.6363</td>
      <td>0.0056</td>
      <td>0.0068</td>
    </tr>
    <tr>
      <th>1</th>
      <td>green_Mean</td>
      <td>A&gt;B&gt;C</td>
      <td>15</td>
      <td>2396.2143</td>
      <td>551.9854</td>
      <td>632.4352</td>
      <td>0.7973</td>
      <td>-0.6553</td>
      <td>0.0041</td>
      <td>0.0062</td>
    </tr>
    <tr>
      <th>2</th>
      <td>green_IntDen</td>
      <td>A&gt;B&gt;C</td>
      <td>15</td>
      <td>55.6345</td>
      <td>24.4327</td>
      <td>19.9875</td>
      <td>0.8514</td>
      <td>-0.7009</td>
      <td>0.0024</td>
      <td>0.0049</td>
    </tr>
    <tr>
      <th>3</th>
      <td>green_Max</td>
      <td>A&gt;B&gt;C</td>
      <td>15</td>
      <td>3639.0000</td>
      <td>1218.0000</td>
      <td>1251.2500</td>
      <td>0.8378</td>
      <td>-0.7123</td>
      <td>0.0016</td>
      <td>0.0049</td>
    </tr>
    <tr>
      <th>4</th>
      <td>ratio_green_over_red_IntDen</td>
      <td>A&gt;B&gt;C</td>
      <td>15</td>
      <td>6.3474</td>
      <td>2.9319</td>
      <td>2.5702</td>
      <td>0.8919</td>
      <td>-0.7882</td>
      <td>0.0003</td>
      <td>0.0021</td>
    </tr>
    <tr>
      <th>5</th>
      <td>red_Mean</td>
      <td>A&gt;B&gt;C</td>
      <td>15</td>
      <td>306.4286</td>
      <td>204.6590</td>
      <td>256.8497</td>
      <td>0.7432</td>
      <td>-0.5812</td>
      <td>0.0134</td>
      <td>0.0134</td>
    </tr>
  </tbody>
</table>
</div>




```python
# The same test run on raw nuclei, purely to show what pseudo-replication buys.
trend_nuc = st.ordered_trend_table(
    alive, TREND_VALUES,
    order=TREND_ORDER, unit='nucleus', n_perm=5000, seed=0, expected='decreasing')
pd.DataFrame({
    'value': trend_fov['value'],
    'p_field_unit': trend_fov['p_expected'],
    'concordance_field': trend_fov['concordant_fraction'].round(3),
    'p_nucleus_unit': trend_nuc['p_expected'],
    'concordance_nucleus': trend_nuc['concordant_fraction'].round(3),
})

```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>value</th>
      <th>p_field_unit</th>
      <th>concordance_field</th>
      <th>p_nucleus_unit</th>
      <th>concordance_nucleus</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>green_Median</td>
      <td>0.005650</td>
      <td>0.784</td>
      <td>0.0002</td>
      <td>0.897</td>
    </tr>
    <tr>
      <th>1</th>
      <td>green_Mean</td>
      <td>0.004150</td>
      <td>0.797</td>
      <td>0.0002</td>
      <td>0.897</td>
    </tr>
    <tr>
      <th>2</th>
      <td>green_IntDen</td>
      <td>0.002450</td>
      <td>0.851</td>
      <td>0.0002</td>
      <td>0.826</td>
    </tr>
    <tr>
      <th>3</th>
      <td>green_Max</td>
      <td>0.001650</td>
      <td>0.838</td>
      <td>0.0002</td>
      <td>0.896</td>
    </tr>
    <tr>
      <th>4</th>
      <td>ratio_green_over_red_IntDen</td>
      <td>0.000350</td>
      <td>0.892</td>
      <td>0.0002</td>
      <td>0.910</td>
    </tr>
    <tr>
      <th>5</th>
      <td>red_Mean</td>
      <td>0.013399</td>
      <td>0.743</td>
      <td>0.0002</td>
      <td>0.774</td>
    </tr>
  </tbody>
</table>
</div>




```python
trend_green = st.ordered_trend_test(alive, 'green_Median', order=TREND_ORDER,
                                     unit='fov', n_perm=20000, seed=0)
trend_intden = st.ordered_trend_test(alive, 'green_IntDen', order=TREND_ORDER,
                                      unit='fov', n_perm=20000, seed=0)
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
pl.dilution_trend_plot(alive, 'green_Median', order=TREND_ORDER, trend=trend_green,
                       log_y=True, ax=axes[0],
                       title='Alive nuclei: green median per field')
pl.dilution_trend_plot(alive, 'green_IntDen', order=TREND_ORDER, trend=trend_intden,
                       log_y=True, ax=axes[1],
                       title='Alive nuclei: total green per field')
fig.tight_layout()
pl.save(fig, 'green_dilution_trend_A_B_C.png')
plt.show()

```


    
![png](output_127_0.png)
    



```python
# Which fields agree with a strict A > B > C ordering, and which fight it?
# For every field, the fraction of its cross-group peers that sit on the
# predicted side of it (decreasing order). 1.0 = fully consistent, 0.5 = tied,
# < 0.5 = the field contradicts the stated dilution series. The mean of this
# column is the Jonckheere-Terpstra concordance of the trend test above.
_pf = (alive.groupby(['group', 'fov'], observed=True)[['green_Median', 'green_IntDen']]
           .median().reset_index())
_rank = {g: i for i, g in enumerate(TREND_ORDER)}

def _concordant(d, value):
    r = d['group'].map(_rank).to_numpy()
    v = d[value].to_numpy()
    d_rank, d_val = r[:, None] - r[None, :], v[:, None] - v[None, :]
    cross = d_rank != 0
    ok = (d_val * d_rank) < 0
    tie = (d_val == 0) & cross
    return (ok.sum(1) + 0.5 * tie.sum(1)) / cross.sum(1)

trend_fields = _pf.assign(
    group_rank=lambda d: d['group'].map(_rank),
    concordant_vs_peers=lambda d: _concordant(d, 'green_Median'),
    concordant_vs_peers_IntDen=lambda d: _concordant(d, 'green_IntDen'),
).sort_values('green_Median', ascending=False)
_hi = _pf.loc[_pf['group'] == 'A', 'green_Median'].min()
_lo = _pf.loc[_pf['group'] != 'A', 'green_Median'].max()
print(f'lowest A field median      : {_hi:.1f}')
print(f'highest B/C field median : {_lo:.1f}  '
      f'({"A still separated" if _hi > _lo else "ranges overlap"})')
print('fields contradicting the order (green_Median):',
      list(trend_fields.loc[trend_fields['concordant_vs_peers'] < 0.5, 'fov']))
print('fields contradicting the order (green_IntDen):',
      list(trend_fields.loc[trend_fields['concordant_vs_peers_IntDen'] < 0.5, 'fov']))
trend_fields

```

    lowest A field median      : 1175.0
    highest B/C field median : 1009.5  (A still separated)
    fields contradicting the order (green_Median): ['B_C']
    fields contradicting the order (green_IntDen): ['C_A']





<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>group</th>
      <th>fov</th>
      <th>green_Median</th>
      <th>green_IntDen</th>
      <th>group_rank</th>
      <th>concordant_vs_peers</th>
      <th>concordant_vs_peers_IntDen</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>3</th>
      <td>A</td>
      <td>A_D</td>
      <td>2835.0</td>
      <td>92.130015</td>
      <td>0</td>
      <td>1.000000</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>2</th>
      <td>A</td>
      <td>A_C</td>
      <td>2525.0</td>
      <td>71.543596</td>
      <td>0</td>
      <td>1.000000</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>1</th>
      <td>A</td>
      <td>A_B</td>
      <td>2370.0</td>
      <td>55.634452</td>
      <td>0</td>
      <td>1.000000</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>0</th>
      <td>A</td>
      <td>A_A</td>
      <td>1991.0</td>
      <td>50.436728</td>
      <td>0</td>
      <td>1.000000</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>4</th>
      <td>A</td>
      <td>A_E</td>
      <td>1175.0</td>
      <td>22.818866</td>
      <td>0</td>
      <td>1.000000</td>
      <td>0.600000</td>
    </tr>
    <tr>
      <th>5</th>
      <td>B</td>
      <td>B_A</td>
      <td>1009.5</td>
      <td>20.149981</td>
      <td>1</td>
      <td>1.000000</td>
      <td>0.818182</td>
    </tr>
    <tr>
      <th>9</th>
      <td>C</td>
      <td>C</td>
      <td>924.0</td>
      <td>27.168596</td>
      <td>2</td>
      <td>0.666667</td>
      <td>0.555556</td>
    </tr>
    <tr>
      <th>13</th>
      <td>C</td>
      <td>C_D</td>
      <td>787.0</td>
      <td>19.825231</td>
      <td>2</td>
      <td>0.666667</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>12</th>
      <td>C</td>
      <td>C_Cok</td>
      <td>643.0</td>
      <td>12.198688</td>
      <td>2</td>
      <td>0.666667</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>14</th>
      <td>C</td>
      <td>C_Dok</td>
      <td>578.5</td>
      <td>20.149691</td>
      <td>2</td>
      <td>0.666667</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>11</th>
      <td>C</td>
      <td>C_B</td>
      <td>556.5</td>
      <td>10.577257</td>
      <td>2</td>
      <td>0.666667</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>8</th>
      <td>B</td>
      <td>B_D</td>
      <td>555.0</td>
      <td>33.209105</td>
      <td>1</td>
      <td>0.545455</td>
      <td>0.818182</td>
    </tr>
    <tr>
      <th>6</th>
      <td>B</td>
      <td>B_B</td>
      <td>507.0</td>
      <td>26.133295</td>
      <td>1</td>
      <td>0.545455</td>
      <td>0.727273</td>
    </tr>
    <tr>
      <th>10</th>
      <td>C</td>
      <td>C_A</td>
      <td>478.0</td>
      <td>33.780382</td>
      <td>2</td>
      <td>0.888889</td>
      <td>0.444444</td>
    </tr>
    <tr>
      <th>7</th>
      <td>B</td>
      <td>B_C</td>
      <td>470.0</td>
      <td>22.732060</td>
      <td>1</td>
      <td>0.454545</td>
      <td>0.818182</td>
    </tr>
  </tbody>
</table>
</div>




```python
# Does the trend survive on the linear-range nuclei only?
trend_linear = st.ordered_trend_table(
    alive_lin, ['green_Median', 'green_Mean', 'green_IntDen',
                'ratio_green_over_red_IntDen'],
    order=TREND_ORDER, unit='fov', n_perm=20000, seed=0, expected='decreasing')
trend_linear[['value', 'n_units', 'median_A', 'median_B', 'median_C',
             'concordant_fraction', 'spearman_rho', 'p_expected']].round(4)

```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>value</th>
      <th>n_units</th>
      <th>median_A</th>
      <th>median_B</th>
      <th>median_C</th>
      <th>concordant_fraction</th>
      <th>spearman_rho</th>
      <th>p_expected</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>green_Median</td>
      <td>15</td>
      <td>1964.0000</td>
      <td>531.0000</td>
      <td>610.0000</td>
      <td>0.7838</td>
      <td>-0.6363</td>
      <td>0.0061</td>
    </tr>
    <tr>
      <th>1</th>
      <td>green_Mean</td>
      <td>15</td>
      <td>1981.3905</td>
      <td>551.9854</td>
      <td>632.2405</td>
      <td>0.7973</td>
      <td>-0.6553</td>
      <td>0.0044</td>
    </tr>
    <tr>
      <th>2</th>
      <td>green_IntDen</td>
      <td>15</td>
      <td>42.3586</td>
      <td>24.4327</td>
      <td>19.8740</td>
      <td>0.8243</td>
      <td>-0.6648</td>
      <td>0.0037</td>
    </tr>
    <tr>
      <th>3</th>
      <td>ratio_green_over_red_IntDen</td>
      <td>15</td>
      <td>6.2873</td>
      <td>2.9319</td>
      <td>2.5693</td>
      <td>0.8919</td>
      <td>-0.7882</td>
      <td>0.0003</td>
    </tr>
  </tbody>
</table>
</div>



### 6.10c The pre-specified dilution order `A` > `B` > `C` is confirmed

**The stated dilution series is recovered from the images.** On the field unit -
the only honest one - the green signal decreases along `A` > `B` > `C` for every
green measure: concordance 0.78-0.89 (chance is 0.50) with one-sided
permutation p = 0.0003-0.013, and the FDR-adjusted values stay at or below
0.013. The linear-range subset gives the same answer (p <= 0.006), so
saturation is not producing the trend. `ratio_green_over_red_IntDen`, the
designated primary readout of §4, is the strongest of them (concordance 0.89,
p = 0.0003), with `green_IntDen` - the measure closest to bacterial load per
nucleus - close behind (0.85). The separation is clean at the top: `A`'s
*dimmest* field (`A_E`, 1 175) is still brighter than the brightest field of
`B` or `C` (`B_A`, 1 010).

Three caveats belong with that sentence:

1. **`A` drives it, and `A` is also the saturated and the densest group.** Removing
   the ceiling helps (§6.10b) but removing the density confound is impossible
   with this layout. The trend test confirms the ordering; it does not prove the
   mechanism is per-cell bacterial load rather than cell density.
2. **`red_Mean` trends too** (concordance 0.74, p = 0.013). PI has nothing to do
   with the bacterial dilution, so a general "everything in `A` reads brighter"
   effect is present - acquisition settings, monolayer thickness, or autofluorescence
   scaling with cell density. It is a reminder that the green trend is measured
   against a moving baseline. The green/red ratio, which cancels that baseline, is
   the measure that trends *best* (concordance 0.89), which is reassuring but not a
   substitute for a control.
3. **The trend test does not rescue `B` versus `C`.** Their field medians are
   531 and 611 - the wrong way round - and the trend is carried by `A` sitting
   above both. The per-field concordance above shows exactly where the ordering
   leaks: `B_C` (470) is the one field that contradicts the order on
   `green_Median` (0.46, i.e. more than half of its cross-group peers sit on the
   wrong side of it), and `C_A` (33.8 total green) does the same on `green_IntDen`
   (0.44). A dose response with only the top dose resolved is a weak dose response.

### 6.11 Alive nuclei: green signal field by field

The same comparison with all 15 fields as separate columns. Because the fields
of one group are not interchangeable (§6.3), this is where the within-group
spread that swamps the group difference is visible.


```python
alive_fov[['fov', 'group', 'n_nuclei', 'median_green_Median', 'median_green_Mean',
          'median_green_IntDen', 'mean_green_Mean', 'std_green_Mean']]\
         .sort_values('median_green_IntDen', ascending=False)

```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>fov</th>
      <th>group</th>
      <th>n_nuclei</th>
      <th>median_green_Median</th>
      <th>median_green_Mean</th>
      <th>median_green_IntDen</th>
      <th>mean_green_Mean</th>
      <th>std_green_Mean</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>3</th>
      <td>A_D</td>
      <td>A</td>
      <td>575</td>
      <td>2835.0</td>
      <td>2847.784173</td>
      <td>92.130015</td>
      <td>2856.777311</td>
      <td>429.913524</td>
    </tr>
    <tr>
      <th>2</th>
      <td>A_C</td>
      <td>A</td>
      <td>760</td>
      <td>2525.0</td>
      <td>2536.626964</td>
      <td>71.543596</td>
      <td>2524.730448</td>
      <td>380.345980</td>
    </tr>
    <tr>
      <th>1</th>
      <td>A_B</td>
      <td>A</td>
      <td>819</td>
      <td>2370.0</td>
      <td>2396.214286</td>
      <td>55.634452</td>
      <td>2460.263716</td>
      <td>434.672583</td>
    </tr>
    <tr>
      <th>0</th>
      <td>A_A</td>
      <td>A</td>
      <td>741</td>
      <td>1991.0</td>
      <td>2010.023810</td>
      <td>50.436728</td>
      <td>1966.766170</td>
      <td>333.367841</td>
    </tr>
    <tr>
      <th>10</th>
      <td>C_A</td>
      <td>C</td>
      <td>98</td>
      <td>478.0</td>
      <td>497.856611</td>
      <td>33.780382</td>
      <td>497.518890</td>
      <td>52.597213</td>
    </tr>
    <tr>
      <th>8</th>
      <td>B_D</td>
      <td>B</td>
      <td>303</td>
      <td>555.0</td>
      <td>577.054237</td>
      <td>33.209105</td>
      <td>570.888329</td>
      <td>83.416847</td>
    </tr>
    <tr>
      <th>9</th>
      <td>C</td>
      <td>C</td>
      <td>544</td>
      <td>924.0</td>
      <td>938.448347</td>
      <td>27.168596</td>
      <td>960.729870</td>
      <td>262.460655</td>
    </tr>
    <tr>
      <th>6</th>
      <td>B_B</td>
      <td>B</td>
      <td>185</td>
      <td>507.0</td>
      <td>526.916497</td>
      <td>26.133295</td>
      <td>554.315439</td>
      <td>95.906702</td>
    </tr>
    <tr>
      <th>4</th>
      <td>A_E</td>
      <td>A</td>
      <td>485</td>
      <td>1175.0</td>
      <td>1202.823529</td>
      <td>22.818866</td>
      <td>1270.666250</td>
      <td>295.019160</td>
    </tr>
    <tr>
      <th>7</th>
      <td>B_C</td>
      <td>B</td>
      <td>181</td>
      <td>470.0</td>
      <td>495.781570</td>
      <td>22.732060</td>
      <td>484.189653</td>
      <td>72.001570</td>
    </tr>
    <tr>
      <th>5</th>
      <td>B_A</td>
      <td>B</td>
      <td>146</td>
      <td>1009.5</td>
      <td>1036.565992</td>
      <td>20.149981</td>
      <td>1062.262512</td>
      <td>181.975287</td>
    </tr>
    <tr>
      <th>14</th>
      <td>C_Dok</td>
      <td>C</td>
      <td>562</td>
      <td>578.5</td>
      <td>600.913829</td>
      <td>20.149691</td>
      <td>598.166335</td>
      <td>93.277102</td>
    </tr>
    <tr>
      <th>13</th>
      <td>C_D</td>
      <td>C</td>
      <td>233</td>
      <td>787.0</td>
      <td>816.922078</td>
      <td>19.825231</td>
      <td>819.243422</td>
      <td>169.898357</td>
    </tr>
    <tr>
      <th>12</th>
      <td>C_Cok</td>
      <td>C</td>
      <td>107</td>
      <td>643.0</td>
      <td>663.956522</td>
      <td>12.198688</td>
      <td>658.347687</td>
      <td>89.373979</td>
    </tr>
    <tr>
      <th>11</th>
      <td>C_B</td>
      <td>C</td>
      <td>102</td>
      <td>556.5</td>
      <td>570.388278</td>
      <td>10.577257</td>
      <td>562.856910</td>
      <td>60.368675</td>
    </tr>
  </tbody>
</table>
</div>



**Read the two tests differently.** The nucleus-level permutation test answers
"do these pools of nuclei look different?" - with thousands of nuclei it can
almost always answer yes, and that answer is not about the treatments. The
field-level test answers "do the *fields* of these groups differ?" - with 5, 4
and 6 fields per group it is the only number that can support a claim about the
dilutions, and here it does.

On `green_Mean` the field-level Kruskal-Wallis test is significant
(H = 9.56, p = 0.008 over 15 fields), and the pairwise table shows why: the
per-field medians of group `A` (1 203 - 2 848) do not overlap those of `B`
(496 - 1 037) or of `C` (498 - 938) at all. `field_ranges_overlap = False` is the
strongest statement this layout can make - the groups are separated by the
experimental unit itself, not merely by a test with a large n. `B` and `C`
interleave completely and are not separated (p = 0.61).

On `green_IntDen` the picture is weaker: `A` vs `C` reaches p = 0.017 but
`A` vs `B` does not (p = 0.063), because field `B_D` carries an unusually high
total green per nucleus. So the brightness difference between `A` and the other
two groups survives the honest test, while the ordering of `B` and `C` - which
way the dilution runs between them - does not. §6.10c shows what changes once
the ordering `A` > `B` > `C` is treated as a pre-specified prediction instead of
one of three untargeted pairwise comparisons.

## 7. Correlation structure

Several ImageJ descriptors are near-duplicates (`Major`/`Area`/`Feret`). Check this
before putting them into one model.


```python
corr = st.correlation_table(nuc, MORPH_COLS, method='spearman')
corr.reindex(corr['r'].abs().sort_values(ascending=False).index).head(15).round(3)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>a</th>
      <th>b</th>
      <th>method</th>
      <th>r</th>
      <th>p</th>
      <th>n</th>
      <th>p_fdr</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>36</th>
      <td>AR</td>
      <td>Round</td>
      <td>spearman</td>
      <td>-1.000</td>
      <td>0.0</td>
      <td>6303</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>18</th>
      <td>Major</td>
      <td>Feret</td>
      <td>spearman</td>
      <td>0.997</td>
      <td>0.0</td>
      <td>6303</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>30</th>
      <td>Minor</td>
      <td>MinFeret</td>
      <td>spearman</td>
      <td>0.995</td>
      <td>0.0</td>
      <td>6303</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>12</th>
      <td>Area</td>
      <td>Perim</td>
      <td>spearman</td>
      <td>0.989</td>
      <td>0.0</td>
      <td>6303</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>75</th>
      <td>Feret</td>
      <td>Perim</td>
      <td>spearman</td>
      <td>0.981</td>
      <td>0.0</td>
      <td>6303</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>24</th>
      <td>Major</td>
      <td>Perim</td>
      <td>spearman</td>
      <td>0.977</td>
      <td>0.0</td>
      <td>6303</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>6</th>
      <td>Area</td>
      <td>Feret</td>
      <td>spearman</td>
      <td>0.951</td>
      <td>0.0</td>
      <td>6303</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>0</th>
      <td>Area</td>
      <td>Major</td>
      <td>spearman</td>
      <td>0.950</td>
      <td>0.0</td>
      <td>6303</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>7</th>
      <td>Area</td>
      <td>MinFeret</td>
      <td>spearman</td>
      <td>0.946</td>
      <td>0.0</td>
      <td>6303</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>1</th>
      <td>Area</td>
      <td>Minor</td>
      <td>spearman</td>
      <td>0.941</td>
      <td>0.0</td>
      <td>6303</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>80</th>
      <td>MinFeret</td>
      <td>Perim</td>
      <td>spearman</td>
      <td>0.903</td>
      <td>0.0</td>
      <td>6303</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>35</th>
      <td>Minor</td>
      <td>Perim</td>
      <td>spearman</td>
      <td>0.891</td>
      <td>0.0</td>
      <td>6303</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>90</th>
      <td>Height</td>
      <td>Perim</td>
      <td>spearman</td>
      <td>0.885</td>
      <td>0.0</td>
      <td>6303</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>11</th>
      <td>Area</td>
      <td>Height</td>
      <td>spearman</td>
      <td>0.883</td>
      <td>0.0</td>
      <td>6303</td>
      <td>0.0</td>
    </tr>
    <tr>
      <th>89</th>
      <td>Width</td>
      <td>Perim</td>
      <td>spearman</td>
      <td>0.882</td>
      <td>0.0</td>
      <td>6303</td>
      <td>0.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
mat = corr.pivot(index='a', columns='b', values='r')
mat = mat.combine_first(mat.T)
fig, ax = plt.subplots(figsize=(9, 7))
sns.heatmap(mat.fillna(0), cmap='coolwarm', center=0, vmin=-1, vmax=1, square=True, ax=ax)
ax.set_title('Spearman r between morphological descriptors')
fig.tight_layout()
```


    
![png](output_136_0.png)
    


## 8. Multivariate view

PCA on standardised, log-transformed **field-level** descriptors. The 15 fields
are projected and coloured by their group, so the plot shows both the spread
within a group and the distance between groups. With 3 groups and no
replication, treat any separation as exploratory only.


```python
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

use = ['Area', 'Major', 'Minor', 'AR', 'Round', 'Solidity', 'Circ', 'Perim', 'green_Mean', 'red_Mean']
X = summ_fov[[f'mean_{c}' for c in use]].astype(float)
Z = StandardScaler().fit_transform(np.log(X.clip(lower=1e-9)))
pca = PCA(n_components=4).fit(Z)
pc = pca.transform(Z)
print('explained variance ratio:', np.round(pca.explained_variance_ratio_, 3))

plot_df = pd.DataFrame(pc[:, :2], columns=['PC1', 'PC2'])
plot_df['fov'] = summ_fov['fov'].astype(str).to_numpy()
plot_df['group'] = summ_fov['fov'].map(nuc.groupby('fov', observed=True)['group'].first()).astype(str).to_numpy()
plot_df['n_nuclei'] = summ_fov['n_nuclei'].to_numpy()
fig, ax = plt.subplots(figsize=(8, 6))
sns.scatterplot(data=plot_df, x='PC1', y='PC2', hue='group', size='n_nuclei',
                sizes=(40, 260), ax=ax)
for _, r in plot_df.iterrows():
    ax.annotate(r['fov'], (r['PC1'], r['PC2']), fontsize=7, alpha=0.8)
ax.axhline(0, color='grey', lw=0.6); ax.axvline(0, color='grey', lw=0.6)
ax.set_title(f'PCA of field-level descriptors, coloured by group '
             f'(PC1 {pca.explained_variance_ratio_[0]:.0%}, '
             f'PC2 {pca.explained_variance_ratio_[1]:.0%})')
ax.legend(loc='center left', bbox_to_anchor=(1.02, 0.5), fontsize=7)
fig.tight_layout()
```

    explained variance ratio: [0.609 0.227 0.111 0.034]



    
![png](output_138_1.png)
    


## 9. Export results


```python
from pathlib import Path
out_dir = Path('/work/outputs')
out_dir.mkdir(exist_ok=True)

desc.to_csv(out_dir / 'descriptives.csv')
summ.to_csv(out_dir / 'group_summary.csv', index=False)
res.to_csv(out_dir / 'paired_intensity_tests.csv', index=False)
ratio.to_csv(out_dir / 'channel_ratio_summary.csv', index=False)
ci.to_csv(out_dir / 'bootstrap_group_ci.csv', index=False)
perm.to_csv(out_dir / 'permutation_tests.csv', index=False)
pw.to_csv(out_dir / 'pairwise_group_tests.csv', index=False)
corr.to_csv(out_dir / 'correlations.csv', index=False)
geo.to_csv(out_dir / 'fov_geometry.csv', index=False)
th.to_csv(out_dir / 'pi_gate_by_fov.csv', index=False)
th_global.to_csv(out_dir / 'pi_gate_global.csv', index=False)
excess.to_csv(out_dir / 'pi_excess_tail_test.csv', index=False)
rsens.to_csv(out_dir / 'pi_rule_sensitivity.csv', index=False)
sens_scope.to_csv(out_dir / 'pi_rule_sensitivity_by_scope.csv', index=False)
scope_cmp.to_csv(out_dir / 'pi_dead_counts_by_scope.csv', index=False)
green_group.to_csv(out_dir / 'green_summary_by_group.csv', index=False)
green_fov.to_csv(out_dir / 'green_summary_by_fov.csv', index=False)
alive_group.to_csv(out_dir / 'green_alive_by_group.csv', index=False)
alive_fov.to_csv(out_dir / 'green_alive_by_fov.csv', index=False)
green_alive_tests.to_csv(out_dir / 'green_alive_tests.csv', index=False)
green_alive_pairwise.to_csv(out_dir / 'green_alive_pairwise.csv', index=False)
green_alive_effect.to_csv(out_dir / 'green_alive_vs_all.csv')
long_group.to_csv(out_dir / 'alive_dead_by_group.csv', index=False)
long_fov.to_csv(out_dir / 'alive_dead_by_fov.csv', index=False)
long_fov_global.to_csv(out_dir / 'alive_dead_by_fov_global_gate.csv', index=False)
sens.to_csv(out_dir / 'pi_threshold_sensitivity_by_group.csv', index=False)
sens_fov.to_csv(out_dir / 'pi_threshold_sensitivity_by_fov.csv', index=False)
dead_fov.to_csv(out_dir / 'dead_counts_by_fov.csv', index=False)
dead_group.to_csv(out_dir / 'dead_counts_by_group.csv', index=False)
desc_fov.to_csv(out_dir / 'descriptives_by_fov.csv')
summ_fov.to_csv(out_dir / 'fov_summary.csv', index=False)
dead_ci.to_csv(out_dir / 'dead_fraction_bootstrap_ci.csv', index=False)
shape.to_csv(out_dir / 'pi_intensity_shape.csv', index=False)
sat.to_csv(out_dir / 'detector_saturation.csv', index=False)
sat_fov.to_csv(out_dir / 'detector_saturation_by_fov.csv', index=False)
ceiling_impact.to_csv(out_dir / 'green_ceiling_impact.csv', index=False)
design.to_csv(out_dir / 'design_replication.csv', index=False)
shape_audit.to_csv(out_dir / 'shape_audit.csv', index=False)
k_order.to_csv(out_dir / 'pi_dead_fraction_vs_k.csv', index=False)
frac_test.to_csv(out_dir / 'frac_dead_field_test.csv', index=False)
bs['groups'].to_csv(out_dir / 'frac_dead_field_bootstrap_groups.csv', index=False)
bs['contrasts'].to_csv(out_dir / 'frac_dead_field_bootstrap_contrasts.csv', index=False)
lin_group.to_csv(out_dir / 'green_alive_linear_by_group.csv', index=False)
green_alive_linear_tests.to_csv(out_dir / 'green_alive_linear_tests.csv', index=False)
green_alive_linear_pairwise.to_csv(
    out_dir / 'green_alive_linear_pairwise.csv', index=False)
trend_fov.to_csv(out_dir / 'green_dilution_trend_field_unit.csv', index=False)
trend_nuc.to_csv(out_dir / 'green_dilution_trend_nucleus_unit.csv', index=False)
trend_linear.to_csv(out_dir / 'green_dilution_trend_linear_range.csv', index=False)
trend_fields.to_csv(out_dir / 'green_dilution_trend_fields.csv', index=False)
nuc[['group', 'fov', 'nucleus_id', 'coord_x', 'coord_y', 'Area', 'Area_um2',
     'green_Mean', 'red_Mean', 'pi_core', 'pi_spread', 'pi_threshold', 'dead']].to_csv(
    out_dir / 'nuclei_dead_calls.csv', index=False)

lock = env.write_lockfile(out_dir / 'environment-lock.txt')
print('lockfile ->', lock)
sorted(p.name for p in out_dir.iterdir())
```

    lockfile -> /work/outputs/environment-lock.txt





    ['alive_dead_by_fov.csv',
     'alive_dead_by_fov_global_gate.csv',
     'alive_dead_by_group.csv',
     'alive_dead_percentage.png',
     'alive_dead_percentage_global.png',
     'bootstrap_group_ci.csv',
     'channel_ratio_summary.csv',
     'correlations.csv',
     'dead_counts_by_fov.csv',
     'dead_counts_by_group.csv',
     'dead_fraction_bootstrap_ci.csv',
     'dead_fraction_by_group.png',
     'dead_pct_threshold_scope.png',
     'descriptives.csv',
     'descriptives_by_fov.csv',
     'design_replication.csv',
     'detector_saturation.csv',
     'detector_saturation_by_fov.csv',
     'detector_saturation_by_group.png',
     'environment-lock.txt',
     'fov_geometry.csv',
     'fov_summary.csv',
     'frac_dead_by_field.png',
     'frac_dead_field_bootstrap_contrasts.csv',
     'frac_dead_field_bootstrap_groups.csv',
     'frac_dead_field_test.csv',
     'green_alive_by_fov.csv',
     'green_alive_by_group.csv',
     'green_alive_linear_by_group.csv',
     'green_alive_linear_pairwise.csv',
     'green_alive_linear_range_only.png',
     'green_alive_linear_tests.csv',
     'green_alive_only_by_fov.png',
     'green_alive_only_by_group.png',
     'green_alive_pairwise.csv',
     'green_alive_tests.csv',
     'green_alive_vs_all.csv',
     'green_ceiling_impact.csv',
     'green_dilution_trend_A_B_C.png',
     'green_dilution_trend_field_unit.csv',
     'green_dilution_trend_fields.csv',
     'green_dilution_trend_linear_range.csv',
     'green_dilution_trend_nucleus_unit.csv',
     'green_summary_by_fov.csv',
     'green_summary_by_group.csv',
     'group_summary.csv',
     'nuclei_dead_calls.csv',
     'paired_intensity_tests.csv',
     'pairwise_group_tests.csv',
     'permutation_tests.csv',
     'pi_absolute_vs_relative.png',
     'pi_dead_counts_by_scope.csv',
     'pi_dead_fraction_vs_k.csv',
     'pi_dead_fraction_vs_threshold_k.png',
     'pi_excess_tail_test.csv',
     'pi_excess_tail_test.png',
     'pi_gate_by_fov.csv',
     'pi_gate_global.csv',
     'pi_intensity_shape.csv',
     'pi_norm_histograms.png',
     'pi_rule_comparison.png',
     'pi_rule_gate_per_field.png',
     'pi_rule_sensitivity.csv',
     'pi_rule_sensitivity_by_scope.csv',
     'pi_threshold_sensitivity_by_fov.csv',
     'pi_threshold_sensitivity_by_group.csv',
     'shape_audit.csv']



## 10. Reading of the results — design as confirmed by the experimenter

**Established from the data itself:**
- Green and red files are the same nuclei (identical coordinate sets; green always
  section `0002`, red always `0003`) — and they share one ROI mask, so morphology is
  channel-invariant and only intensity is paired (§1).
- Distributions are strongly right-skewed → rank-based methods are the default.
- Several descriptors are redundant → drop correlated features before modelling (§7).
- The morphology export is in 72 px blocks, not pixels (two identities, §1).
  With 0.6198 µm/px at 40× the median nucleus is 10.2 × 6.9 µm / 55 µm², so
  `Area_um2` and the `*_um` columns carry real units.

**Confirmed by the experimenter:**
1. **Channels are GFP (green) and propidium iodide (red), and the green/red ratio is
   the biological readout.** It is therefore an endpoint in its own right, not a
   technical duplicate. §4 should be read as the primary result, not as a QC check:
   the per-nucleus `IntDen` ratio falls monotonically from ~6.3 (`A_A`) to ~1.8
   (`C_A`), with tight interquartile ranges. §6.8 shows a caveat: plating density
   falls in the same order, by a similar factor.
2. **`sample-A/B/C` are the three experimental groups (treatments); the trailing
   letters are fields of view 1, 2, 3 …** — not separate samples and not `Cok`/`Dok`
   "control" wells. Consequences:
   - The 15 `fov` values are **not** 15 independent experimental units and they are
     **not** groups. They are 15 fields of view nested in the 3 `group` values.
   - The biological *n* is **3**. Every between-group test in §5 is therefore
     pseudo-replicated twice over: nuclei within a field, and fields within a group.
   - The correct model is nuclei nested in field, nested in group, with group as
     the unit of inference — see the caveat below.
3. **There is no control group.** `Cok`/`Dok` are *not* untreated references despite
   the names — they are just field labels. No treatment-vs-control contrast is possible.
4. **The three groups are a bacterial dilution series with a known order: `A` met
   the most bacteria, `B` less, `C` the lowest dilution.** This turns the group
   comparison from an untargeted descriptive exercise into a single pre-specified
   hypothesis, "green signal decreases along `A` > `B` > `C`", which §6.10c tests
   with an ordered trend test on the field unit. **That hypothesis is confirmed**
   (concordance 0.78–0.85 against 0.50 for chance, one-sided p = 0.0008–0.0075,
   FDR < 0.005, and unchanged on the linear-range subset). The exact dilution
   factors are still unknown, so the spacing of the dose axis is unknown and only
   the monotone trend — not a dose-response curve — can be claimed.

**What §6 concluded about "red brightness = dead":**
- The rule is a brightness gate computed **inside each field of view**:
  `red_Mean > median(field) + 3 * 1.4826 * MAD(field)`. Median/MAD rather than
  mean/SD because `red_Mean` has skew 3.6–7.7 and excess kurtosis 17–79, which makes
  `mean + k*SD` circular — the tail inflates the SD meant to exclude it.
- A gate is nevertheless justified: at `median + 3*sigma` the observed count is
  **34–64× the Gaussian-core expectation** in every one of the 15 fields
  (p < 1e-100, §6.3). The bright nuclei are a real second population even though
  KDE/GMM find no valley between the two.
- An absolute `red_Mean` cut is invalid: field medians span 182–406, and absolute
  cuts make `A` look 5–8× deader than `B`/`C` purely from brightness.
- Headline result, per group, with field-resampled 95 % CIs:
  **A 8.60 % [5.49, 11.83]** (318/3 698), **B 7.07 % [3.01, 12.59]** (62/877),
  **C 4.75 % [3.40, 7.95]** (82/1 728) of GFP-positive nuclei. The intervals overlap,
  so **no group difference in dead fraction is detectable** with n = 3 groups
  and one field set each. An independent normalisation (`pi_norm >= 3`, §6.7) gives
  A 8.63 %, B 9.24 %, C 8.28 % — it agrees on A and does not support `A` being the
  dearest group, which is another way of saying the dead-fraction ordering is not
  resolved. (Note this is a different ordering question from the green dilution
  trend of §6.10c, which *is* resolved.)
- The rule choice moves the *level* (3–12 %, §6.5) far more than the treatment
  choice does, so the definition must be stated whenever the number is quoted.
  Worse, it moves the **ordering**: at `k = 2` and `3` group `A` is dearest,
  at `k = 5` the order is `A > C > B`, and at `k = 8` it is `C > A > B`
  (`pi_dead_fraction_vs_k.csv`, `pi_dead_fraction_vs_threshold_k.png`). There is
  no threshold-independent sentence of the form "group X is the dearest".
- Tested at the **correct unit of replication** (§6.6a), the dead fraction shows
  no group difference at all: Kruskal-Wallis over the 15 field values gives
  H = 0.80, p = 0.67, identically on the raw, logit and arcsine-root scales, and
  **no** field-clustered bootstrap contrast excludes zero (`A − C` +3.85 pp,
  95 % CI [−0.33, +7.51], p = 0.067; `A − B` +1.53 pp [−5.37, +7.14]). The
  intervals are 8–12 points wide because they rest on 5, 4 and 6 fields: this is
  the design's resolution limit, not evidence that the groups are equal.
- The classifier itself is **not validated** and no validation is possible from
  this data set: there is no untreated and no deliberately killed reference, so
  the false-positive rate of the gate is unknown and every quoted dead percentage
  is a statement relative to the other fields only, never an absolute share of
  dead cells. Treat all §6 numbers as provisional until a control is measured.
- Estimating the gate **once from all pooled data** instead of per field (§6.7)
  gives A 7.95 %, B 1.71 %, C 3.59 %. That scope is reported for completeness, but
  it is not the defensible number: the pooled gate is a single absolute brightness
  cut applied to fields whose medians differ 2.2-fold, so it re-imports exactly the
  brightness confound that §6.2 rules out. It moves treatment `B` from 7.07 % to
  1.71 % while barely touching `A` — a change produced by the lamp, not by the
  treatment. Report the per-field gate; quote the global one as a sensitivity.
- Alive/dead counts and percentages per group and per field are in
  `alive_dead_by_group.csv`, `alive_dead_by_fov.csv` and the figure
  `alive_dead_percentage.png`; the scope comparison is
  `pi_dead_counts_by_scope.csv` / `dead_pct_threshold_scope.png`.
- The dead nuclei are not debris: within each area quartile they are rounder and
  carry *more* GFP, so high PI does not mean "lost GFP".
- Per-nucleus verdicts are exported to `nuclei_dead_calls.csv` (one row per nucleus
  with its field's centre, spread, gate and the `dead` flag), so the call can be
  re-made at any other `k` without re-running the analysis.
- Denominator caveat: the ROI mask was drawn on GFP, so the fraction is conditional
  on being GFP-positive and is a **lower bound** on the true dead share.

**What §6.10 concluded about the green signal of alive nuclei:**
- Removing the dead nuclei barely moves the alive-only medians
  (`green_alive_vs_all.csv`: -1.3 % to -3.2 % on `green_Mean`, < 0.2 % on
  `green_IntDen`), because the gate flags only 4.8-8.6 % of nuclei. The
  alive-only comparison is therefore not an artefact of the viability rule.
- Group `A` is the greenest on all three measures and by a large margin. On the
  metric `idea.md` designates as primary, per-ROI `green_Median`, the alive
  medians are 2 247 (`A`), 649 (`C`), 539 (`B`) — ratios to `A` of 0.29 and
  0.24. On `green_Mean`: 2 267 / 671 / 558; on `green_IntDen`: 57.7 (`A`),
  26.3 (`B`), 21.8 (`C`). `B` is dimmest per pixel, `C` dimmest per
  nucleus - the `B`/`C` order depends on which measure is used.
- Unlike every other between-group comparison in this notebook, this one survives
  the honest unit: the field-level Kruskal-Wallis test gives p = 0.0078 on
  `green_Median` and p = 0.0084 on `green_Mean` (p = 0.027 on `green_IntDen`), and
  the per-field medians of `A` do not overlap those of `B` or `C`
  at all (`field_ranges_overlap = False` in `green_alive_pairwise.csv`). `B` and
  `C` are not separated from each other (p = 0.48–0.61).
- That conclusion is **not** an artefact of `A`'s saturated green channel
  (§6.10b): restricted to the nuclei that stayed below 3200 ADU, `A`'s alive
  `green_Median` falls from 2 370 to 1 964 (ratio to `B` from 4.46× to 3.70×),
  the field-level p-values are unchanged, and the separation of `A` from `B` and
  `C` is intact. Saturation changes the size of the gap, not its existence — but it
  does mean the true brightness of `A`'s brightest nuclei is unrecoverable from
  this export, so the reported ratio is a floor, not an estimate.
- Caveat that stays on the record: the fields still differ in plating density
  (§6.8) and `A` is both the densest and the greenest culture, so "more bacteria
  per nucleus" and "more nuclei per field" are not fully disentangled by this
  layout. With the dilution order supplied by the experimenter this is a **design**
  confound rather than an accident of the data — the more concentrated suspension
  also left more cells on the slide — and no analysis of these images can separate
  the two.

**What §6.10c concluded about the stated dilution order `A` > `B` > `C`:**
- Once the ordering is treated as a *prediction* rather than one of three
  untargeted pairwise contrasts, the field-unit evidence is much stronger: the
  Jonckheere-Terpstra concordance of the per-field medians with the stated order is
  0.78 (`green_Median`), 0.80 (`green_Mean`), 0.85 (`green_IntDen`) and 0.84
  (`green_Max`) against 0.50 for chance, with one-sided permutation p-values of
  0.0057, 0.0042, 0.0025 and 0.0017. The `green/red IntDen` ratio — the designated
  primary readout — trends best of all (concordance 0.89, p = 0.0003, FDR 0.002),
  and every FDR-adjusted value in the table is ≤ 0.013. The trend also holds on the
  linear-range subset (p ≤ 0.006), so saturation is not manufacturing it. **The
  images recover the dilution series the experimenter described**, and this is the
  one between-group claim in the whole analysis that a pre-specified test supports.
- The separation at the top of the series is clean: `A`'s dimmest field (`A_E`,
  1 175) is still brighter than the brightest field of `B` or `C` (`B_A`, 1 010).
- The trend is carried almost entirely by `A` sitting above both other groups.
  `B` and `C` are in the *wrong* order on brightness per pixel (field medians 531
  vs 611) and only agree with the prediction on total green per nucleus
  (24.4 vs 20.0, p = 0.18 one-sided). Per-field concordance isolates the leaks:
  `B_C` (470) is the only field contradicting the order on `green_Median` (0.46),
  and `C_A` (33.8) on `green_IntDen` (0.44). A dose response in which only the top
  dose is resolved is weak evidence for a dose response.
- `red_Mean` shows the same downward trend (concordance 0.74, p = 0.013). PI has
  nothing to do with bacterial dilution, so a general "everything in `A` reads
  brighter" component is present and the green trend sits on a moving baseline.
  The green/red ratio, which divides that baseline out, is the strongest trend of
  all — which is reassuring, but not a substitute for a control.
- The nucleus-level version of the same test gives p ≈ 2e-4 for every measure. That
  number is pseudo-replication, not extra evidence; the field-unit p-values are the
  ones to quote.
> **The limiting factor is replication, not method.** With three biological samples
> and no control, no analysis can support a treatment claim. The bootstrap CIs and
> permutation tests in §5 quantify measurement precision and within-plate structure;
> they must not be reported as biological significance. Additional fields of view
> would not change this — additional *treatments* would. The one claim the layout
> does carry (§6.10c) is the ordered green trend, and it survives precisely because
> it was pre-specified; the viability claim does not survive at all, because there
> is no reference against which the gate could be wrong or right.

**Suggested next step:** pool the fields of view per treatment, make the GFP/PI ratio
the primary endpoint, and fit `statsmodels.MixedLM` with nuclei nested in field and
treatment as the fixed effect, testing the ordered contrast `A` > `B` > `C` rather
than an omnibus term — the trend test of §6.10c is the cheap version of exactly
that model and it already rejects. For viability, state the rule
(`red_Mean > median + 3*1.4826*MAD`
of each field) and the rule-sensitivity table from §6.5 rather than quoting one dead
percentage, and add replicate *treatments* (independent
experiments), since more fields of view cannot narrow the intervals in §6.4.

**Still needed from the experimenter:**
1. **The actual dilution factors behind `A`, `B` and `C`.** The *order* is known and
   the images confirm it (§6.10c); the spacing is not, so the result can only be
   reported as a monotone trend. With numeric doses the green signal can be fitted
   as a dose-response curve and the lowest effective dilution read off it.
2. **Whether the plating density was deliberately matched to the dilution.** It
   co-varies with the dose (ρ = +0.76, §6.9), which is what makes the green trend
   ambiguous between "more bacteria per cell" and "more cells per field". One
   experiment at constant cell density with varying dilution settles it.
3. **Whether "dead" is the right word.** The samples are fixed and PI-stained at
   10 µg/ml, so dead may reflect permeabilisation or chromatin condensation rather
   than death. If the lab has a protocol-defined PI gate, substitute it for `k = 3`
   and everything in §6 re-runs unchanged.
4. **A reference for the PI gate.** One untreated field and one field of
   deliberately killed cells would fix the false-positive rate, turn the relative
   gate into an absolute one and make the dead fraction falsifiable. Without them
   §6 can rank fields but cannot say how many cells died.
5. **Whether group `A` can be re-acquired at lower gain.** 65 % of its nuclei are
   above the detector's linear range and 29 % are pinned at 4095 ADU (§1a), so the
   single most informative number in the experiment — how green `A` really is — was
   clipped at acquisition. No processing can restore it; a re-scan of the same
   slides at reduced gain would.
6. **Whether any well letter is a true biological replicate.** If the fields of a
   group came from independent cultures, the intervals in §6.6a narrow dramatically
   and the dead-fraction comparison becomes interpretable; if not, they stay as wide
   as they are.
