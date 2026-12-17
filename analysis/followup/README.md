# Reproduce the follow-up analysis

[Results and figures](../../checks/followup/README.md) · [Original analysis](../../REPRODUCE.md) · [Public inputs](../../sources/README.md) · [v1.0.0 downloads](https://github.com/samuyoon/optimismus-toi-876/releases/tag/v1.0.0)

## Verify the published evidence offline

Download the source archive from the release, extract it and run the following from its root. Python 3.10 or later suffices. Keep assertions enabled.

```sh
python3 -B verify.py
```

This checks [SHA256SUMS](../../SHA256SUMS) and the original analysis, then runs three follow-up checks. To inspect them individually, use the commands below.

```sh
python3 -B analysis/followup/verify.py
python3 -B analysis/followup/recount.py
python3 -B analysis/followup/build_review.py --check
```

* [verify.py](verify.py) reconstructs all 90 depths and errors from 22,754 retained points, evaluates all 512 event signs for Sector 110 and checks the pixel, injection, omission, detector, archive and observing tables. It recomputes 312 spatial fits, 24 aperture calibrations and the effect of removing each comparison star. It compares the saved two-direction replay with the earlier peaks and inversions.
* [recount.py](recount.py) recomputes the union of qualifying sign assignments for every distinct partition using the saved block coefficients. It needs neither the large arrays nor a compiler. Repeating the [full sign scan](#repeat-the-sign-tests) also checks which boxes qualify for the recount.
* [build_review.py](build_review.py) checks that the [interactive sensitivity worksheet](../../worksheet/TOI-876-sensitivity.html) agrees with [the gap results](../../checks/followup/gap_sensitivity.csv) and [sector omission tests](../../checks/followup/pixel_predictions.csv). Omit `--check` to rebuild it.

The [light-curve worksheet](https://github.com/samuyoon/optimismus-toi-876/releases/download/v1.0.0/TOI-876-worksheet.html) and [sensitivity worksheet](https://github.com/samuyoon/optimismus-toi-876/releases/download/v1.0.0/TOI-876-sensitivity.html) are standalone HTML files. Download and open them locally. The first contains the original eight TESS light curves. The second lets you change the gap cutoff and inspect all eleven omissions.

## Prepare a disposable working copy

The following sections rebuild outputs and can overwrite result files. Run the offline checks first. The calculations used Python 3.12.12 and Apple silicon. The full survey requires several GB of downloads and can take hours. Some experiments are independent, so you can skip the larger downloads when checking only one result.

```sh
D=$(mktemp -d)
C="$D/discovery"
F="$C/analysis/followup"
git clone --branch v1.0.0 --depth 1 https://github.com/samuyoon/optimismus-toi-876.git "$C"
cd "$C"
python3.12 -m venv "$D/venv"
source "$D/venv/bin/activate"
python -m pip install -r analysis/requirements.txt
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python -B verify.py
python analysis/run876.py
```

Keep this shell open for the following commands. `D` holds raw downloads and `C` is the checkout. The last command checks the original windows, the Sector 110 forecast and fitted medians. All reported numbers come from fixed input versions. Keep newer responses separate if an archive has changed.

## Extract the original TESS pixels again

```sh
python "$F/restore.py" "$D" pixels prf
python "$F/pixels.py" "$C" "$D"
python "$F/pixelchecks.py" "$C" "$D"
python "$F/transfer.py" "$D"
python "$F/predictive.py"
(cd "$D" && python "$F/centroid.py" "$C")
python "$F/observing.py" "$C"
python "$F/build_review.py"
```

The [restorer](restore.py) checks eight calibrated pixel files and 30 pixel response models against [the input manifest](../../sources/target_products.csv). Add `--offline` to check files you already have. The pixel search runs four variants. The omission tests reuse the Sector 108 omission and perform ten more broad searches. The [spatial moment test](centroid.py) reads the downloaded models from the scratch directory. The [observing calculation](observing.py) uses the stored posterior, field positions, alternative fit and pixel peak. It can also run directly from the published checkout with the Python dependencies installed.

## Repeat the sign tests

Use the eight target light curves already in the checkout. Compile the C++17 libraries from its root. On Apple silicon use Clang.

```sh
clang++ -O3 -ffast-math -mcpu=native -std=c++17 -dynamiclib analysis/fold.cpp -o analysis/fold.so
clang++ -O3 -ffp-contract=fast -mcpu=native -std=c++17 -dynamiclib "$F/signscan.cpp" -o signscan.so
```

For Linux the corresponding GCC commands are below. This build has yet to be tested here. Floating-point order and exact ties can vary by platform.

```sh
g++ -O3 -ffast-math -march=native -std=c++17 -shared -fPIC analysis/fold.cpp -o analysis/fold.so
g++ -O3 -ffp-contract=fast -march=native -std=c++17 -shared -fPIC "$F/signscan.cpp" -o signscan.so
```

Run the following commands once the libraries are built.

```sh
python analysis/run876.py --grid
for OPT_GRID in original refined
do
    export OPT_GRID
    python "$F/signscan.py"
    python "$F/count.py" "$C"
    python "$F/crosscheck.py"
done
unset OPT_GRID
python "$F/recount.py" --write
python "$F/sweep_check.py"
python "$F/recount.py"
```

The compiled scan recreates the per-frequency arrays. The counter checks both original and inverted scores against the earlier saved grids and writes the qualifying sign identifiers. The split calculation independently compares the full list of identifiers for 36 blocks. The sweep directly enumerates assignments for every partition of 20 or fewer blocks. See [the counting argument and assumptions](../../checks/followup/README.md#how-the-sign-test-works).

### Optional intermediate files

The [search intermediates ZIP](https://github.com/samuyoon/optimismus-toi-876/releases/download/v1.0.0/optimismus-v1.0.0-search-intermediates.zip) is about 150 MB. It contains exactly four files, two under `checks/followup/` and two under `checks/followup/refined/`. They are generated from the target’s TESS data. Extract it at the root of a fresh disposable checkout if you want to inspect the results without rerunning the compiled scan.

```sh
curl --fail --location --output "$D/intermediates.zip" https://github.com/samuyoon/optimismus-toi-876/releases/download/v1.0.0/optimismus-v1.0.0-search-intermediates.zip
python -m zipfile -e "$D/intermediates.zip" "$C"
shasum -a 256 -c checks/followup/intermediates.sha256
```

Each `sign_grid.npz` contains the frequency array, best positive and inverted scores, absolute upper bound and number of boxes tested at each frequency. Each `sign_ids_run.txt` lists the sorted unique integer identifiers of the qualifying sign choices. A set bit means the corresponding run in `sign_blocks.csv` was reversed. After extraction, `python "$F/crosscheck.py"` and `OPT_GRID=refined python "$F/crosscheck.py"` check the identifiers using the two halves of the block set.

## Replay all 779 targets and the detector controls

Compile `analysis/fold.so` as above. The [survey manifest](../../sources/survey_products.csv) includes additional controls. The acquisition script selects the 4,314 products belonging to the 779 stars in [the original cohort](../../survey/top_peaks.csv). The nearby comparison list adds 131 products. Keep the two sky samples separate.

```sh
python "$F/acquire.py"
python "$F/survey.py" --workers 6
python "$F/detector.py"
python "$F/local_targets.py"
python "$F/detector.py" --local
```

The replay resumes from per-star checkpoints under `paired_work/`. Start a fresh checkout after changing the inputs or code. The mirrored TESS files go in `data/` and the MIT lists in `local_lists/`. The default nearby-star selection checks the original list and source hashes against [the saved selection](../../checks/followup/local_products.csv). The option `--refresh` deliberately replaces that selection.

## Check independent archival measurements

```sh
python "$F/gaia_check.py" "$C"
python "$F/restore.py" "$D" ztf
python "$F/forced.py" "$C" "$D"
python "$F/other_surveys.py" "$D"
python "$F/epochs.py" "$C" "$D"
python "$F/ps1_field.py" "$D"
python "$F/arch_timing.py"
python "$F/angular_scales.py"
```

The restorer checks [228 ZTF cutouts](../../checks/followup/stamp_manifest.csv) by SHA-256. These are generated on request. An archive may return different bytes in a later version. The Pan-STARRS and SkyMapper step records the hashes it receives in the working copy. Compare the new [query log](../../checks/followup/other_surveys.csv) against the release before comparing the measurements. For example, run `git diff -- checks/followup/other_surveys.csv`. Updated query times are expected.

To regenerate the six figures after downloading the ZTF images, run the following.

```sh
python "$F/figures.py" "$C" "$D"
python "$F/comparison_figures.py"
python "$F/verify.py"
```

### Optional catalog and coverage refresh

These commands query live services. Run them separately from the frozen comparison in a fresh working copy. The [Sector 110 inventory](../../checks/followup/sector110_inventory.csv) describes the specific URLs and times checked. A later download may legitimately change.

```sh
python "$F/catalogs.py" "$C" "$D"
python "$F/cone.py" "$D"
python "$F/sector110.py" "$D"
python "$F/coverage.py" "$D" --fetch
python "$F/fetch_stamps.py" "$D"
```

The cutout downloader accepts `--retry-small` and `--retry-mid` for incomplete image sets. The source archive excludes the underlying catalog dumps, third-party images and observer-contributed files. See [provider credits](../../sources/README.md).

## Compare your run

Use `git status --short` and `git diff -- checks/followup` in the disposable checkout. Gzip headers, timestamps, plot rendering and floating-point rounding may change file hashes. Compare the uncompressed values and record changes in data releases, masks, software and timing conventions. The root checksum test is for an untouched snapshot. The [numerical checks](verify.py) and [recount](recount.py) can be run again on regenerated results. A successful reproduction of these calculations alone cannot establish a planet or identify its host.
