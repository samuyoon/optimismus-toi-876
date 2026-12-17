# Optimismus and the TESS detection threshold

TIC 32497972 (TOI-876) · Archive snapshot checked 17 December 2026 UTC

**The evidence is borderline.** At the fitted timing, the median reconstructed score was **6.97**. Choosing the best of 525 nearby timings in each run raised the median to **7.17**. Both sets of results straddle 7.1. We haven’t established an official TESS threshold crossing, a search-wide significance level or the cause of the dips.

## What does 7.1σ mean?

The [TESS pipeline](https://arxiv.org/pdf/2103.12538#page=8) compares the repeated dips with the noise in a star’s light curve. Its Multiple Event Statistic (MES) combines evidence across transits. A Threshold Crossing Event requires an MES above 7.1, at least two observed transits and additional checks for false alarms. Scientists then examine whether a planet could explain it.

Suppose we chose one exact transit pattern before looking and knew that its score under noise alone followed a standard normal distribution. A score of 7.1 would lie 7.1 standard deviations above the mean. The one-sided chance of getting that score or higher under those assumptions is about 6.24 × 10⁻¹³, or once in 1.6 trillion tests. The [Kepler detection metrics guide](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/kepler/_documents/KSCI-19086-004.pdf#page=7) explains the ideal calculation and the need to check the actual noise. The arithmetic can be reproduced in Python with `math.erfc(7.1 / math.sqrt(2)) / 2`.

That calculation asks how often noise would produce a large score. It gives no probability that a particular signal comes from a planet. Our search explored many stars, periods, phases and durations. Nearby trials often reuse the same measurements, so even the number of independent attempts is unknown. Stellar activity, other stars in the aperture and instrument effects are additional possibilities.

## What NASA published

We verified the hashes and contents of [134 detection catalogs](../../sources/tce_files.csv) from [MAST](https://archive.stsci.edu/missions/tess/catalogs/tce/). Among 343,215 records, [three rows](catalog_matches.csv) belong to this star. Their fitted periods are 10.855, 29.4829 and 38.6963 days. None matches 2.142776 days. The latest multi-sector catalog in this inventory ends at Sector 96. The absence of an entry cannot tell us how the full eight-sector data set would score in SPOC.

The [TESS data format, section 15.4](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/active-missions/tess/_documents/EXP-TESS-ARC-ICD-TM-0014-Rev-F.pdf#page=90) explains that the public single-event statistics are calculated after detected transits have been removed for a bootstrap test. The [Sectors 1–36 validation file](https://stpubdata.s3.amazonaws.com/tess/public/tid/s0036/0000/0000/3249/7972/tess2018206190142-s0001-s0036-0000000032497972-00471_dvt.fits) contains measurements of this star from Sectors 5, 6, 32 and 33. We used this file once. Two shorter files cover subsets.

For the early four sectors, the 90-minute template closest to the fitted 98-minute duration gave **5.76** at the proposed timing. Of 47 possible centers within those sectors, 43 had finite statistics and 42 had positive weights. The largest value across [all 15 archived pulse widths](archived_four.csv) was 6.12 for a 2.5-hour template. These are our calculations on archived residuals. Only the TESS team’s original detection-stage search could supply an official score for this signal.

## What we reconstructed

We used the archived early values and estimated the missing statistics from the public two-minute light curves in Sectors 98, 107, 108 and 109. At the fitted timing, [82 of 113 possible centers](events_random.csv) contributed. The separate [90-window depth measurement](../../METHODS.md#3-depth-duration-and-correlated-errors) uses other selection rules and includes Sector 110. Its 200-second image extraction was excluded from this eight-sector test.

The filter requires a continuous series. We ran it 64 times, varying the simulated noise in gaps in the later sectors. All actual brightness measurements remained fixed. We gave missing transit centers zero weight. Values used to fill gaps can still influence the filter at nearby measured times.

| Timing | Minimum | Median | Maximum | Runs above 7.1 |
|---|---:|---:|---:|---:|
| [Published fit](../fit_full_32497.csv) | 6.74 | 6.97 | 7.16 | 6 of 64 |
| [Earlier timing saved before Sector 110](../../predictions/32497972.json) | 6.82 | 7.04 | 7.23 | 20 of 64 |
| Best of 525 nearby timings per run | 6.95 | 7.17 | 7.42 | 53 of 64 |

The fitted timing uses information from Sector 110. The earlier timing model lets us check how that affects the result. The selected maximum cannot be lower than the score at the fitted timing, which is among the 525 choices. These ranges measure sensitivity to gap filling. The counts are neither false alarm rates nor probabilities that a planet exists.

[All 64 runs](gap_seeds.csv) · [All 33,600 timing scores](timing_trials.csv) · [Sector contributions](per_sector.csv) · [Other settings](sensitivity.csv)

### Overlap with the known candidate

In Sector 108 the proposed center at BTJD 4317.23749 is about 45 seconds from the nominal prediction for the 29.4829-day signal. This difference is between two model predictions. It does not measure their timing accuracy. Following the original research mask, we excluded that overlap. Restoring the other signal to the later data raises one example score from 7.04 to 7.41 when short gaps are filled at the local baseline. We cannot attribute the overlapping dip to Optimismus alone. Compare [baseline filling](events_mean.csv) and [noise filling](events_random.csv) with the mask settings in [the sensitivity table](sensitivity.csv).

### How closely did the calculation match NASA?

We compared the results with [12 published detections on 11 other stars](controls.csv) at the actual TESS search timings and durations. With the reference noise fill, the median absolute difference from the official MES was **0.34 points** and the largest was **1.37**. Filling short gaps at the local baseline gave a median absolute difference of **0.51**. Using the published weights on [three other detections for TIC 32497972](other_signals_same_star.csv), we missed one score by **1.63**. The comparison sample informed the weighting model. These discrepancies give a sense of method agreement, without providing a formal error bar for Optimismus.

## How the calculation works

The [implementation](../../analysis/threshold/matched.py) draws on the public [Kepler pipeline](https://github.com/nasa/kepler-pipeline/tree/f58b21df2c82969d8bd3e26a269bd7f5b9a770e1/source-code/matlab/tps), which [NASA describes as the basis for TESS processing](https://heasarc.gsfc.nasa.gov/docs/tess/data-handling.html). The production TESS search is not run here.

1. **Times.** Use the fit medians of 2.142776217232898 days and 2221.6023473582213 BTJD, or the earlier 2.1427743692701045 days and 2221.6043140635284 BTJD. BTJD is the barycentric Julian date on the TDB scale minus 2,457,000. Match archive rows by cadence number. Select the nearest center, using the boundary between exposures for even-width templates. Interpolated times only locate missing samples.
2. **Photometry.** Normalize finite PDCSAP flux in each sector by its median and subtract a 1,441-cadence running median. Exclude times within 0.15 day of BTJD 1457.39545 plus an integer number of 29.4829022-day cycles. The mask switch only affects reconstructed data.
3. **Gaps.** Fill gaps with centered Gaussian noise. Estimate its scale from the median absolute first difference divided by 0.6745 times the square root of two. Add the sector number to base seeds 876 through 939. Weights taper for 720 cadences near boundaries and gaps of 100 or more samples. An initial test using a shorter taper around medium gaps and reconstructing all eight sectors gave 7.38. The main analysis retains the archived early values and uses the longer taper suggested by the comparison files.
4. **Filtering.** Pad by reflection to a power of two. Use a nondecimated 12-tap Daubechies wavelet transform, a moving median of absolute detail coefficients scaled by 0.6745, an initial span of seven pulse widths scaled by band and inverse-variance weighting. Omit the final low-pass band. Correlate with a spline-sampled Kepler pulse. The archived and reconstructed series each provide a correlation C and normalization N.
5. **Combination.** Follow the [Kepler weighting convention](https://github.com/nasa/kepler-pipeline/blob/f58b21df2c82969d8bd3e26a269bd7f5b9a770e1/source-code/matlab/tps/search/mfiles/apply_deemphasis_weights.m). For finite events with positive weight w and normalization N, compute `sum(w × C) / sqrt(sum(N²))` over all sectors together. The event tables include both contributions. The per-sector scores do not add linearly.
6. **Timing variations.** Hold the template at 90 minutes. Shift the reference period by −10 to +10 millionths of a day in steps of one millionth and the epoch by −12 to +12 minutes in one-minute steps. This gives 525 correlated choices. See the [reference noise fill](local_timing_random.csv) and [baseline fill](local_timing_mean.csv).
7. **Comparison selection.** Choose three detections from each later sector. Require a single detection per star within that sector, a converged fit, at least four transits, MES between 7.1 and 13, duration between 0.5 and 4 hours and period between 0.7 and 5 days. Rank by absolute log ratios to a 2.1427762-day period and 1.63-hour duration, plus 0.2 times the absolute log ratio to a 1,000 ppm depth. Evaluate at the search parameters in the official XML. See [selection and scoring](../../analysis/threshold/evaluate.py).

The alternative fills in the sensitivity table use base seed 876. For gaps under 100 samples, `mean` sets detrended values to zero, `weak` scales simulated amplitudes to 35%, and `linear` interpolates. The `reflect` and `resample` options mirror or resample observed data. Exact TESS conditioning, gap handling, weights, harmonic removal, joint whitening, resampling, search grids, iterative removal of other signals and detection vetoes are unavailable in this analysis.

## Reproduce the threshold study

Run from the repository root. The standard-library check reads only the saved tables.

```sh
python3 verify.py
```

For a fresh calculation use a disposable clone and the [Python 3.12 environment](../../REPRODUCE.md#2-rebuild-from-the-nasa-products). The commands overwrite the corresponding result tables. Original files are fetched to the ignored `.threshold-inputs/` directory and checked against the [input hashes](../../sources/threshold_inputs.csv).

```sh
python analysis/threshold/fetch.py
python analysis/threshold/evaluate.py
python analysis/threshold/sensitivity.py
python analysis/threshold/catalog_check.py
python analysis/threshold/verify.py
```

The first command verifies 55 files totaling about 255 MB. The separate catalog audit needs roughly 550 MB more. Add `--live` to the catalog command to compare the current MAST listing with the frozen inventory. If the inventory changes, inspect the new releases separately. Small numerical differences can occur on other platforms. See the [broader research record](../../METHODS.md#7-how-likely-is-a-false-alarm) for the original grid controls and astrophysical alternatives.
