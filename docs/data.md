# Data dictionary and use

## Archived arrays

The 16 field archives under results/fields are named by layout and seed. Seeds 100–107 are retained for both layouts at wavelength 24. These histories are measurements of the numerical state in the region of interest. They omit the longitudinal ends and intermediate time levels. Exact continuation requires rerunning the solver.

| NPZ key | Shape | Description |
|---|---|---|
| u | 53 × 128 × 256 | Float32 displacement, indexed by time, y and x |
| mu | 128 × 256 | Float32 shear modulus, matching the displacement crop |
| time | 53 | Displacement times 0 through 260 at spacing 5 |
| trace | 521 × 128 | Float64 line displacement at x = 264 for every step |
| dt | scalar | Time step 0.5 |
| x0 | scalar | Left crop boundary 96 |
| h | scalar | Spacing 1 |

The solver and all derived diagnostics use float64. Only stored field and mask copies use float32. The crop includes every disk and all receiver sites. Its cell centers span x = 96.5 through 351.5 and y = 0.5 through 127.5. Three clean archives contain only the trace array, one for each carrier wavelength. No random padding or duplicated files are needed for the dataset.

~~~python
from pathlib import Path
import numpy as np
from shearwave.statistics import mode_weights

files = Path('results/fields')
with np.load(files / 'shifted_104.npz', allow_pickle=False) as f:
    print(f.files)
    print('Frame at t = 155', f['u'][31].shape)
    print('Coherent share', mode_weights(f['trace'])[0])
    print('Soft cells', (f['mu'] < 1).sum())
~~~

## Tables

| Table | Records | Interpretation |
|---|---:|---|
| runs.csv | 96 | Three wavelengths × 16 paired seeds × two layouts. Includes receiver total, coherent proxy, share, centroid and last regional fractions |
| centers.csv | 768 | Disk centers per seed and layout, reused across all wavelengths |
| energy.csv | 5,088 | 53 records per main run. Drift equals the three fractions summed minus one |
| effects.csv | 21 | Aligned and shifted means plus paired difference and confidence limits by metric and wavelength |
| windows.csv | 12 | Paired downstream differences at four sampled times for each wavelength |
| modes.csv | 1,040 | 65 Fourier bins per archived receiver trace, normalized to sum to one |
| refine.csv | 12 | Two seeds, two layouts and three grid configurations. Area measures the soft phase in reduced square units |
| replication.csv | 48 | Two gates for each of 24 additional pairs at wavelength 36 |
| repeat_summary.csv | 3 | Mean early, late and within-pair late minus early effects with intervals |

The positive column counts strictly positive paired differences. It is not a probability. All tables use reduced units and all seeds refer to NumPy's default random generator. The 7,088 rows include time samples and derived records. They are not independent experiments.

## Regeneration order

Run from the root of the repository. These commands create a new run in a directory named local_run. Individual scripts may overwrite their own outputs if that path already exists.

~~~bash
python simulate.py local_run
python validate.py local_run
python replicate.py local_run
python analyze.py local_run
python audit.py local_run
python report.py local_run
python manifest.py local_run
python manifest.py local_run --check
~~~

Prefer reproduce.py for a protected destination. The input arrays are generated from code. The reference prose and selected settings in the report correspond to the original protocol. Recheck those before interpreting a modified experiment. Different numerical libraries can change low-order digits. The manifest checks file integrity for a single run rather than equality of separately generated PDF metadata.
