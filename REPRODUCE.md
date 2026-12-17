# Reproduce the TOI-876 analysis

Use a fresh clone for each experiment. Run commands from its root. Some analysis scripts overwrite output files. Preserve your starting commit and record changes.

The [v1.0.0 research release](https://github.com/samuyoon/optimismus-toi-876/releases/tag/v1.0.0) includes both the original work and the [follow-up analysis](analysis/followup/README.md). That guide gives the commands for the separate pixel extraction method, the two search grids, the full 779-star replay, 130 comparison stars, new archive checks, timing predictions, figures and sensitivity worksheet.

## 1. Verify the snapshot

Run `python3 verify.py` with Python 3.10 or newer. No downloads or extra packages are needed. It checks the snapshot, compares the original eight light curves embedded in the worksheet and the Sector 110 cutout with the recorded hashes, then runs `python3 review/verify_tess.py`. The latter checks the selected windows and bins using the supplied uncertainties. The offline verifier also checks the 512 sign flips, 82 usable transit centers, all 33,600 local timing trials and the comparison summaries. It then verifies [the follow-up tables](checks/followup/README.md), counts the sign patterns using saved coefficients and checks the embedded worksheet data. These offline checks use stored results for the expensive searches. See [review notes](review/README.md).

For an independent search, use the [original product URLs](review/tess_sources.csv) and your own photometry pipeline. For the original approach, continue below. The NPZ extracts contain selected columns from the downloaded FITS files. In a disposable clone with the environment below, moving the data directory aside and running `python analysis/survey_replay.py --tic 32497972 --inputs-only --fetch` regenerates those extracts and checks the download hashes.

## 2. Rebuild from the NASA products

```sh
python3.12 -m venv ../toi876-fit
source ../toi876-fit/bin/activate
python -m pip install -r analysis/requirements.txt
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python analysis/run876.py
python analysis/select_hosts.py
```

The first script reads the eight original SPOC column extracts and Sector 110 cutout, reconstructs the 90 windows, checks the 275.03 ± 136.44 ppm forecast result and recomputes the posterior medians. The second replays the host comparison using the saved scores and prior periods. Core data analysis runs offline after installing dependencies. See `analysis/environment.txt` for the broader environment snapshot including optional tools.

To reproduce the discovery grid, build the small C++ shared library. On Apple silicon with Clang use

```sh
clang++ -O3 -ffast-math -mcpu=native -std=c++17 -dynamiclib analysis/fold.cpp -o analysis/fold.so
```

On Linux with GCC the equivalent command is

```sh
g++ -O3 -ffast-math -std=c++17 -fPIC -shared analysis/fold.cpp -o analysis/fold.so
```

Then run

```sh
python analysis/run876.py --grid
python analysis/survey_replay.py --tic 32497972 --invert
```

The expected top period is 2.1427733826 days with score 7.44625. The inverted curve peaks at about 3.595703 days and 5.77543. Different compilers and math libraries may change rounding and the rank of nearly tied solutions. Preserve `predictions/32497972.json` as the original forecast.

To regenerate the finer grid using the same compiled library and original observations, run `python analysis/refine876.py`. The two workers evaluate both flux directions. The [peak table](checks/period_refinement.csv) and `checks/grid_refined.npz` store the results. The latter holds the subdivision count and two float32 score arrays, `observed` and `inverted`. Every tenth entry corresponds to the original frequency array in `checks/grid_observed.npz`. The intermediate frequencies are linearly spaced within each original interval. For a quick comparison of the stored arrays without compiling the library, run `python analysis/check_refinement.py`.

To regenerate the nine Sector 110 measurements and all 512 sign assignments, run `python analysis/signflip876.py`. This uses the original forecast and TESSCut extraction before the final timing adjustment. Expect 54 outcomes at least as deep as the observed average. The [threshold study instructions](checks/threshold/README.md#reproduce-the-threshold-study) cover the additional public inputs, 64 gap fills, control stars and catalog audit.

To repeat the time-consuming null tests in a working copy, move `checks/nulls.csv` aside first. The driver resumes by trial ID. It searches both reference curves and all 1,024 transformed series with `python analysis/controls.py 1024 4`, using four workers. The stored durations are machine dependent. The two kinds of trials alternate by ID, with seeds 2026121600 + ID.

## 3. Reductions and diagnostics

Run the scripts below in a working copy. They rely on the stored chains unless the sampling commands in section 4 have been run.

```sh
python analysis/window876.py
python analysis/independent.py
python analysis/testcut.py
python analysis/phasecheck.py
python analysis/extra876.py
python analysis/evidence876.py
python analysis/noise876.py
python analysis/instrument876.py
python analysis/predict.py
```

For the pixel localization tests, download the eight SPOC target pixels and 30 NASA pixel response functions from [target products](sources/target_products.csv). Save each at its listed file path under pixel/ or prf/ and compare the SHA-256 with sha256_source. These downloads total roughly 200 MB. Then run the following.

```sh
python analysis/source876.py
python analysis/bootstrap876.py
python analysis/twosource876.py
python analysis/wings876.py
```

## 4. Regenerate the posterior samples

The commands below overwrite the saved chains in the working copy. The original sensitivity runs used fewer steps than the primary fit. Check convergence for each new run. Repeat `evidence876.py`, `noise876.py`, `predict.py` and the ancillary timing checks with any new fit.

```sh
python analysis/orbit876.py full 7600 32497
python analysis/orbit876.py full 4800 876
python analysis/orbit876.py train 4000 1920
python analysis/orbit876.py ex108 3800 2631
```

In each NPZ, `samples` columns are period offset in microdays relative to the saved forecast, epoch offset in minutes, radius ratio, impact parameter, stellar radius and mass in solar units, and the two quadratic limb-darkening coefficients. `analysis/orbit876.py` supplies `summary` for derived quantities. Small numerical differences can lead to distinct Markov chains. Compare credible intervals, diagnostics and posterior summaries.

## 5. Ancillary checks

The [source inventory](sources/README.md) describes omitted inputs. Scripts for other archives are included as method records. Spectroscopy, image registration and TRICERATOPS require external files and cannot run from this checkout alone. Use a separate environment for the pinned TRICERATOPS packages. Do not infer a confirmation probability from the model.

### TESS cameras and historical observations

The [archive study](checks/archives/README.md) gives the selection rules and caveats. To check just this part offline, run `python3 -m analysis.archives.verify` from the repository root. It reads the nine original TESS headers, rebuilds the [camera and sector tables](checks/archives/tess_cameras.csv) in memory and checks the median-fit timing, event counts, local brightness comparisons and image-noise combinations. It uses the saved barycentric times, timing fractions, quality decisions, relative measurements and aperture sums. The full archive replay below recalculates these inputs.

To regenerate only the two camera tables with the standard library, run `python3 -m analysis.archives.cameras`. For the full replay use a fresh checkout at the published commit with the Python 3.12 environment from section 2. Both generation commands overwrite the derived CSV files.

```sh
python -m analysis.archives.fetch
python -m analysis.archives.rebuild
python verify.py
```

The fetch requests approximately 107 MiB in 49 public inputs and saves them in the ignored `.archive-inputs/` directory. The [manifest](sources/archive_inputs.csv) lists the exact requests, sizes and SHA-256 values. The MAST request is a form POST. The Las Cumbres entry points to the first page, and [the pagination code](analysis/lcofield.py) produces a metadata index. CSV responses may differ only in row order or serialization. The second hash uses the original header followed by lexicographically sorted CSV rows with duplicates preserved. The fetch stops on a changed payload. If an archive has changed, the published tables remain available for the offline check.

The rebuild reads the saved posterior samples, converts the archive times, checks target and quality criteria, processes the 28 SPHEREx cutouts at three radii and regenerates the tables. Expect 3,212 time records, 80 nominal matches, 31 qualifying exposures in 19 events and a pooled 2.5-pixel noise estimate of 867.70 ppm. Small changes in libraries can change the last digits and therefore the file hashes. Compare any differences with the original checkout. The separate time-only summary of observer-contributed ExoFOP material is outside this public replay.

## 6. Optional survey-scale reconstruction

Reactivate the main fit environment. The package omits the original multi-gigabyte light curves of the other stars. These commands request missing data from the public MAST mirror and check FITS identities and source SHA-256 values. A full survey replay requires substantial bandwidth, storage and CPU time. The target-only checks do not require it.

```sh
source ../toi876-fit/bin/activate
python analysis/survey_replay.py --hosts --fetch --invert
python analysis/inversion.py
python analysis/select_hosts.py
python analysis/survey_replay.py --field --fetch
python analysis/comparison.py
```

Use `python analysis/survey_replay.py --all --fetch --invert` instead of the first survey command to include the other samples. Run `inversion.py` only with the complete inverted host set to reconstruct the full paired table. The frozen roster reproduces the selected sample. It does not reconstruct all decisions made while exploring the archive.

The `*_get.py` files provide optional online retrieval for supplemental sources. They are unnecessary for offline replay. The ASAS-SN client used was `asassnV3==0.3.4` with `zstandard==0.26.0`. Site data and interfaces may change. For new investigations, retain fresh downloads separately and repeat the priority check before circulating any claim.
