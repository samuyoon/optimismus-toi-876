# Cameras and independent observations of TOI-876

**The 2.143-day dip remains unconfirmed.** All three TESS cameras that observed TIC 32497972 give a positive average depth at the chosen times. Three other archives contain exposures at those times, but none resolves a dip as small as 0.04%. An exposure counts here because of its timing and quality, regardless of whether the star got brighter or fainter.

[Reproduce the checks](../../REPRODUCE.md#tess-cameras-and-historical-observations) · [Input requests and hashes](../../sources/archive_inputs.csv) · [Source credits](../../sources/README.md#additional-archives) · [Analysis code](../../analysis/archives)

## TESS camera breakdown

| Camera | Sectors | Windows with a positive depth | Depth ± scaled error (ppm) | Weight |
|---|---|---:|---:|---:|
| 2 | 5, 6, 32, 33, 98, 109, 110 | 58 of 72 | 370 ± 51 | 79.3% |
| 3 | 108 | 7 of 8 | 807 ± 183 | 8.2% |
| 4 | 107 | 8 of 10 | 288 ± 167 | 12.5% |
| All | 9 sectors | 73 of 90 | 396 ± 49 | 100% |

The cameras share a spacecraft. Camera 2 accounts for nearly four fifths of the statistical weight. Camera 3 recorded the deepest sector, 108, and contributed only eight windows. A camera-specific effect and a sector-specific effect would be difficult to separate.

We verified the [source hashes](../../review/tess_sources.csv) and read each sector, camera and CCD from the original FITS header. Each of the [90 final windows](../windows.csv) contributes once. For a window with error *s*, the weight is 1/*s*². Within each group the mean depth is the weighted average. Its uncertainty is the inverse square root of the total weight, multiplied by the square root of reduced chi-square when that exceeds one. Each group's scatter adjustment is separate. The weight column gives the share before that adjustment.

[Camera results](tess_cameras.csv) · [Individual sectors and CCDs](tess_sectors.csv) · [Calculation](../../analysis/archives/cameras.py)

## What the other telescopes covered

The 17 December 2026 UTC search used the [existing circular fit](../fit_full_32497.csv). We did not change the predicted times to improve agreement with the other telescopes. The three qualifying surveys sampled **19 different predicted events** from November 2000 to March 2026. No additional exposure entered the TESS fit or the [threshold analysis](../threshold/README.md).

| Archive | Records checked | Inside nominal window | Passing records | Distinct qualifying exposures | Predicted events |
|---|---:|---:|---:|---:|---:|
| ASAS-3 | 1,012 | 36 | 12 | 12 | 11 |
| NEOWISE | 376 | 9 | 5 | 5 | 4 |
| SPHEREx | 378 | 28 | 24 | 14 | 4 |
| Pan-STARRS1 | 89 | 7 | 0 | 0 | 0 |
| SkyMapper | 62 | 0 | 0 | 0 | 0 |
| AllWISE | 31 | 0 | 0 | 0 | 0 |
| 2MASS | 1 | 0 | 0 | 0 | 0 |
| Las Cumbres | 1,263 | 0 | 0 | 0 | 0 |
| Total | 3,212 | 80 | 41 | 31 | 19 |

The rows mix survey records, image products and field metadata. Some ASAS-3 records are poor position matches and some SPHEREx images are simultaneous. LCO and 2MASS entries provide timing only. We group SPHEREx images with the same observation ID before counting exposures, then group exposures by predicted cycle before counting events.

[All 3,212 records](observations.csv) · [80 nominal matches and decisions](nominal_windows.csv) · [19 event times](event_times.csv) · [Coverage totals](coverage.csv)

### Timing and quality

The [reference fit](../fit_full_32497.npz) has a median period of 2.1427762172 days, a center of 2221.60234736 BTJD and a duration of 97.94 minutes. BTJD is the barycentric Julian date in TDB minus 2,457,000. Each cycle number is the nearest integer to (BTJD − center) / period. A negative time offset means the measurement preceded the predicted center.

1. We propagated the [Gaia DR3 position](../../gaia/32497972.csv) from 2016 using proper motion. For ground and low-Earth observations we approximated the observer by Earth's center. We converted UTC to TDB and applied the light-travel correction. For ASAS-3 we treated the reported heliocentric times as UTC and corrected from the Sun to the solar system barycenter. The printed time precision does not capture possible clock and ephemeris errors.
2. A nominal match is inside half the median duration on either side of the predicted center. We separately computed the fraction of all 49,248 joint period, epoch and duration draws placing the observation inside a dip. This fraction is conditional on the assumed orbit. It cannot tell us whether a planet exists.
3. We required a nominal match, a timing fraction above 90%, and a passing quality screen. We excluded ±0.15 days around the 29.4829022-day TOI-876.01 signal using reference center 1457.39545 BTJD. The checks use exposure midpoints where available. A short visit can sample part of a predicted dip without showing its beginning or end.

In the observation table, `reference` identifies a record within a survey. `exposure` groups simultaneous detector products. `quality` lists the failed criteria, `pass`, `timing_only` or `not_tested`. The last label marks SPHEREx records outside the image selection. `offset_arcsec` compares the reported source or field-catalog coordinate to the propagated target where available. [Time conversion](../../analysis/archives/timing.py) · [Selection code](../../analysis/archives/surveys.py)

## How sensitive were the observations?

### SPHEREx

The star was in the field during predicted dips on 8 and 13 September 2025 and 1 and 12 March 2026 UTC. The inventory contains 235 DR1 and 143 QR3 spectral image records. We excluded the combined cube. The 28 selected DR1 images correspond to 14 exposures, with two detector products per exposure. Their FITS times agree with the catalog to within 0.1 second. Four central pixels carried the overflow flag, leaving 24 images with usable centers.

We located the star in each cutout using the sky coordinates and read the wavelength and bandwidth at that detector position. We accepted finite image pixels with positive finite variance and no flag other than the catalog-source bit. We subtracted the median sky in an annulus from 5 to 9 pixels. Within a 2.5-pixel aperture we summed the remaining signal and divided the square root of the summed variances by that signal to estimate fractional noise.

| Radius | Combined noise with valid pixels | Combined noise requiring a fully valid aperture |
|---|---:|---:|
| 2 pixels | 869 ppm | 964 ppm |
| 2.5 pixels | 868 ppm | 962 ppm |
| 3 pixels | 871 ppm | 970 ppm |

The nominal value, **0.087%**, exceeds twice the TESS depth. This is an estimate of sensitivity. We did not measure a SPHEREx transit depth. Combining fractional errors by inverse variance assumes independent noise, a perfectly known baseline at each wavelength and equal fractional dimming across different wavelengths. Uncertain backgrounds, source blending, calibration and incomplete coverage can all limit the comparison. The aperture sums use the image's MJy/sr pixel values and are only used in ratios.

[Per-image aperture sums and flags](spherex_pixels.csv) · [Six noise calculations](spherex_sensitivity.csv) · [Image processing](../../analysis/archives/spherex.py)

### NEOWISE and ASAS-3

For each band and field, the [relative photometry](relative_photometry.csv) gives the difference from the median of quality-selected, unmasked measurements in thousandths of a magnitude. A constant offset cancels when comparing the event to its local baseline. The [brightness comparisons](brightness_comparisons.csv) use the mean magnitude during each event and the median of nearby reference measurements with timing fraction below 1%. Given a difference of *d* thousandths of a magnitude, the light loss in percent is 100 × (1 − 10^(−0.0004 × *d*)). Positive loss means fainter. We estimate local scatter using 1.4826 times the median absolute deviation of the reference magnitudes and a first-order conversion to percent.

- **NEOWISE** contributed five measurements in each of two infrared bands across four events. We used comparison measurements within two days. Median reported errors were 1.57% in W1 and 1.38% in W2. The star appeared both brighter and fainter at the predicted times. We required positive frame quality, no flagged artifacts or moon contamination, positive distance from the South Atlantic Anomaly boundary, a single fitted component, AA photometry and zero saturation fractions. Testing the [subsecond to 1.57-second band timing offsets](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1a.html) did not change the selection.
- **ASAS-3** is a separate optical survey from [ASAS-SN](../asassn.csv). We used aperture zero, grades A or B, a catalog position within 6 arcseconds, magnitudes between 0 and 25 and a positive reported frame error. The reference window is ±180 days in the same field. Two fields sampled the same event on 24 March 2003, so each has its own comparison. The median local scatter was 8.98%. The error proxy describes frame quality and should not be interpreted as a precise error for this star.

The 20 comparison rows consist of eight NEOWISE band/event pairs and twelve ASAS-3 field/event pairs. They do not represent 20 independent detections.

### Searches without a usable match

- **Pan-STARRS1 DR2** returned seven nominal matches for object 78900841091777214. Four passed the stricter timing test. All four had poor point-spread-function quality, two also had a saturation warning. The only nominal match passing quality was inside the dip in about 54% of the orbital draws. The cut requires positive PSF flux and error, `psfQfPerfect` at least 0.85 and none of the SATSTAR, BADPSF, DEFECT or SATURATED flags.
- **SkyMapper DR4** object 23353317 and the **AllWISE** multiepoch records had no nominal matches. The closest midpoints were 81 and 91 minutes from a predicted center. The **2MASS** All-Sky field time was about 501 minutes away.
- **Las Cumbres Observatory** returned 1,263 public level-91 frames, including six experimental frames. The closest midpoint was 2.59 hours from a predicted center. Separately, a local timing check of six observer-contributed ExoFOP tables found zero matches among 1,228 timestamps, with the closest about 6.52 hours away. Some timestamps can overlap the LCO set. We exclude those contributor files from the repository and the 3,212-record count. See [data use and credits](../../sources/README.md).
- **GALEX** returned two products for [one visit](galex_visit.csv). Its entire reported time span falls between adjacent predicted windows across every draw. **Hubble, JWST, Kepler and K2** returned no records in the MAST cone.
- **CHEOPS, Spitzer/IRAC and XMM-Newton's Optical Monitor** had no matching field in the queried ESASky footprints. The nearest CHEOPS pointing in the five-degree DACE search was 2.59° away. The **CoRoT, KELT, SuperWASP and NGTS** tables searched returned no matching target.

These are results for the named tables, releases, coordinates and search areas. Other products may exist. [Search counts](catalog_searches.csv) · [Exact queries](../../sources/archive_inputs.csv) · [Coverage and comparison formulas](../../analysis/archives/tables.py)
