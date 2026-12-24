# ShearWave · Ultrasonic scattering in two-phase composites

**Can the same pair of materials trade places in a pulse transmission experiment just because the observer waits longer?** This study compares two arrangements of 24 soft inclusions in an elastic strip. At the longest carrier wavelength, the average downstream energy ranking reverses between two observation times.

[Seven-page report](results/ShearWave_Study.pdf) · [Solver](shearwave/model.py) · [Equations](docs/methods.md) · [Data guide](docs/data.md) · [Mac upload guide](docs/mac.md)

![Aligned and shifted soft inclusions with a scattered shear pulse](results/wavefields.png)

Both plots show out-of-plane displacement at time 155. The outlines mark the soft disks. Red and blue encode opposite displacement signs on a common scale. The dashed line marks the receiver.

## What repeated on new samples?

At carrier wavelength 36, compare the fraction of initial energy downstream of x = 246 in shifted and aligned geometries. Differences below are in percentage points.

| Time | First 16 pairs | Fresh 24 pairs | 95% paired interval on fresh pairs |
|---|---:|---:|---:|
| 200 | +6.67 | +5.87 | +3.64 to +8.11 |
| 260 | −2.80 | −3.40 | −5.06 to −1.78 |

All 24 new contrasts decreased over time. Sixteen individual pairs changed from positive to negative. Because the model is lossless, reduced downstream energy can represent delayed arrival, scattering back toward the source or temporary storage among inclusions.

![Replication on 24 additional paired configurations](results/repeat.png)

## Explore a wavefield on your computer

Use Python 3.12. From the directory containing this README on macOS or Linux, run

~~~bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m shearwave view --seed 104 --time 155 --output preview.png
~~~

On macOS run `open preview.png`. To use a plot window instead, omit the output option. Choose any archived seed from 100 to 107 and any time from 0 through 260 in increments of five. Run a new pair with a different random seed or material contrast using

~~~bash
python -m shearwave solve --wave 36 --seed 700 --soft 0.35 --radius 4
~~~

## Verification and reproduction

~~~bash
python -m unittest discover -v
python manifest.py results --check
python audit.py
python reproduce.py
~~~

The first three commands run the tests, verify archived checksums and compare derived quantities with raw data. The last command rebuilds all simulations, CSVs, figures and the PDF under reproduced/. It stops before overwriting a populated output directory. Reserve at least 300 MB of free disk space for the extracted project and a separate calculation, in addition to your Python environment. Timings vary by machine. The automated [GitHub workflow](.github/workflows/test.yml) skips full regeneration.

## Project map

| File | Role |
|---|---|
| [model.py](shearwave/model.py) | Medium construction, conservative spatial operator, leapfrog updates, receiver traces and energy accounting |
| [statistics.py](shearwave/statistics.py) | Paired inference and transverse Fourier power |
| [simulate.py](simulate.py) | 96 main simulations and three homogeneous reference traces |
| [analyze.py](analyze.py) | Layout differences, time windows and receiver modes |
| [replicate.py](replicate.py) | 48 additional runs at locked times and wavelength |
| [validate.py](validate.py) | Independent time and space step checks on two pairs |
| [tests](tests) | Geometry, stability, symmetry, conservation, discrete dispersion and inference |
| [results/fields](results/fields) | 16 compressed NumPy histories and three homogeneous receiver records |
| [report.py](report.py) | Seven figures and a PDF with reference-study explanations |

## Limits and provenance

This is an AI-assisted computational demonstration with synthetic data. AI generated the initial solver, experiment design, report and supporting materials. The scalar model describes anti-plane shear in an idealized two-dimensional strip. It omits dissipation, density contrast, mode conversion and actual transducer response. These results are not experimental measurements, inspection criteria or evidence of a qualification. Document any independent changes and tests when building on the study.
