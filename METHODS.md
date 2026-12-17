# Measurement record

Prepared for independent review on 17 December 2026 UTC. The candidate is the **2.142776-day signal in TIC 32497972**. The 29.48-day transit candidate and the 717-day astrometric candidate both predate this analysis. All times labeled BTJD are BJD_TDB minus 2,457,000. Positive depths denote dimming. One part per million (ppm) is 10⁻⁶ of the reference flux.

The [follow-up record](checks/followup/README.md) extends these methods with a separate pixel reduction, tests against 130 comparison stars, additional archive checks and a replay of both signs across all 779 targets. The [protocol](checks/followup/protocol.md) and [extensions](checks/followup/extensions.md) document which choices came after seeing the signal.

## 1. What the search tested

The initial screen covered 4,314 star-sector products from 779 distinct stars. It combined 346 known TOI hosts, 380 small stars and 59 targets selected for previously detected threshold-crossing events (TCEs), with overlap between samples. The selection favored systems in which more TESS observations might reveal missed transits. This was an exploratory search. It has no completeness calibration and cannot support population or occurrence-rate claims. [Target list and highest peaks](survey/top_peaks.csv) · [Products](sources/survey_products.csv)

For TIC 32497972 the discovery data were two-minute NASA SPOC light curves in sectors 5, 6, 32, 33, 98, 107, 108 and 109. The search used valid, unflagged, systematics-corrected aperture flux (PDCSAP), masked previously cataloged transits using `eph.json` and applied robust local smoothing. For this star the smoothing scale was 0.936 day. The analysis removed 0.185 day at each end of continuous segments after gaps longer than 0.06 day and combined the remaining measurements in ten-minute bins. Sector weights account for noise on roughly hourly scales. [Reduction](analysis/light.py)

The search computed a weighted, box-shaped dimming score at 469,255 periods between 0.42 and 30 days. At each frequency, it tested five duration scales and multiple phases. The highest peak was at 2.14277338 days with a 1.38-hour grid width and a score of 7.446. This is a ranking statistic. Its null distribution differs from the single-test normal distribution. Many periods and phases are correlated. A more precise fit later refines the duration and period. [Period grid](analysis/seek.py) · [Folding routine](analysis/fold.cpp)

### Finer period grid

We divided each adjacent frequency interval into ten equal parts. This retained all 469,255 original frequencies and produced 4,692,541 trials. The same eight light curves gave a top score of 7.46658 at 2.14277159 days. Reversing the brightness changes gave a peak of 6.16741 at 1.07319931 days, compared with 5.77543 on the original grid. Every score at a retained frequency matched its original counterpart in both directions in this run. The additional trials reuse the measurements. This box score has no direct conversion to a TESS MES or to a p-value. The 1,024 scramble tests in section 7 used the original grid only. [Calculation](analysis/refine876.py) · [Peaks](checks/period_refinement.csv) · [Both score arrays](checks/grid_refined.npz)

## 2. Which observations were held back

The [saved prediction](predictions/32497972.json) from eight sectors fixed the period at 2.14277436927 days, the midpoint at BTJD 2221.60431406, the duration at 1.70061 hours and the expected depth at 335.8 ppm. This file was written before inspecting Sector 110. It is a local record without an independent timestamp or public preregistration. Its SHA-256 is `0280011666a09e356e42fee86bba38e6fffcbfc674dd44669fa82d6de9e4fc92`.

The planned MIT QLP product for Sector 110 was unavailable. The substitute was a 15 × 15 TESSCut full-frame image series at 200-second cadence, using a circular aperture of radius two pixels and a four- to seven-pixel sky annulus. The test used the saved times, duration and a trapezoid integrated over each exposure, with local linear baselines. No phase or duration was optimized in this sector.

Nine usable windows gave **275 ± 136 ppm** at those times, with six showing positive depth in the final window set. Alternative radii from 1.2 to 2.7 pixels gave 240–331 ppm. Among 241 correlated phase offsets, four depths and five formal scores reached or exceeded the measured values. This is weak support. The primary extraction was changed from the plan, and the outcome is too noisy to serve as independent confirmation. Sector 109 already contributed to discovery. [Extractions](checks/extractions.csv) · [Phase controls](checks/holdout_controls.csv)

We also tested the [nine forecast windows](checks/sector110_events.csv) by independently preserving or reversing each signed depth, keeping its inverse-variance weight fixed. The null assumes independent, symmetric signs conditional on the magnitudes and uncertainties. Of the 512 equally weighted sign combinations, 54 reached or exceeded the observed weighted depth, including the observed combination. The exact one-sided p-value under those assumptions is 54/512 = 0.10546875. The formal depth-to-error ratio of 2.02 and this test use different noise assumptions. The sign-flip analysis was retrospective. Correlated windows or asymmetric errors could affect the result. [Code](analysis/signflip876.py) · [All outcomes](checks/sector110_sign_flips.csv)

For the final fit only, the full-frame timestamps were adjusted from the TESSCut reference direction to approximately the target barycentric time using Earth’s position and the target sky vector. This neglects the TESS–Earth displacement. Comparison in Sector 109 against SPOC target timing gave a subsecond discrepancy. The new Sector 110 depth of 268 ± 139 ppm uses that adjustment and the final quality cuts. It uses the same exposures as the 275 ppm test.

## 3. Depth, duration and correlated errors

The final reduction started from uncorrected aperture photometry (SAP) with the SPOC CROWDSAP correction for the first eight sectors. It used the custom aperture for Sector 110. At the frozen times, the analysis excluded ±0.15 day around TOI-876.01 and around isolated earlier TCE epochs BTJD 1448.18 and 2183.61. Those two dips occurred in older fits at 38.6963 and 10.855 days that also included events of the 29.48-day series. A separate trial of periods dividing their separation by integers from 1 to 134 found no convincing additional repetitions. Some longer periods have no testable extra event. This pair is not being advanced as a discovery. [Early-event test](run_notes/extra876.log)

Each window spans up to 2.7 durations on either side. A local line was fitted outside ±0.75 duration with iterative 4.5-MAD clipping, where MAD is scaled to a Gaussian standard deviation. The central interval uses a 5-MAD cut. At least 60% of the expected in-transit coverage and reference data on both sides were required before final clipping. An exposure-integrated trapezoid with 10.5% ingress and egress gave a signed depth. Formal errors include the uncertainty of the reference line and a floor equal to 75% of the sector median event error. [Window code](analysis/window876.py)

The [90 windows](checks/windows.csv) contain [22,754 measurements](checks/photometry.csv). A positive estimate in 73 windows is a sign count, not 73 individually detected transits. Inverse-variance weighting gives 395.64 ± 41.90 ppm. The root reduced chi-square is 1.174, raising the error to 49.19 ppm. Every sector has positive mean depth. The [alternative subsets](checks/subsets.csv) show the influence of each sector, detrending choice and known-event mask.

**TESS cameras.** We read SECTOR, CAMERA and CCD from the primary FITS headers of the nine [source files](review/tess_sources.csv) after verifying their hashes. Each window contributes once. Within each group we use inverse-variance weights and multiply the formal error by the larger of one and the square root of the reduced chi-square. Weights in the [camera table](checks/archives/tess_cameras.csv) are shares of the total inverse variance before that adjustment. The [sector table](checks/archives/tess_sectors.csv) uses the final 90 windows, including the final Sector 110 reduction. Camera 3 corresponds to Sector 108 and camera 4 to Sector 107. These observations cannot separate a camera effect from a sector effect.

| Check | Depth in ppm | Uncertainty convention |
|---|---:|---|
| All windows | 396 ± 49 | Scatter scaled |
| Without the deepest sector, 108 | 359 ± 49 | Scatter scaled |
| Early four sectors | 417 ± 67 | Scatter scaled |
| Late five sectors | 376 ± 72 | Scatter scaled |
| Alternating windows | 405 ± 59 and 386 ± 60 | Formal |
| Half a cycle away | 40 ± 43 | Formal |
| Mask only the known candidate | 388 ± 42 | Formal |
| Quadratic baselines | 361 ± 52 | Formal |
| Exact 15/7-day period | 172 ± 43 | Formal |
| Correlated noise, all sectors | 401 ± 52 | Clustered by event |

A separate model estimates white noise plus exponential covariance from baseline cadences only, after projecting out each window’s intercept and slope. Restricted maximum likelihood selects the red variance fraction per sector and one of five timescales from 5 to 120 minutes. Generalized least squares fits a common amplitude at the fixed nine-sector timing and shape. The error is 48 ppm formally, 52 ppm when clustered by event and 52 ppm when clustered by sector. Only nine sectors are available. Removing Sector 108 gives 374 ± 54 ppm with event clustering. These estimates condition on the selected timing and shape. [Covariance results](checks/noise_results.csv)

A 30-hour rolling median and Astropy BoxLeastSquares search of the same eight original sectors recovered 2.142776 days in SAP. The best corrected-flux box period of 2.14279957 days differs by roughly two seconds per cycle. Its January 8 prediction is about **21 minutes later** than the adopted model. The period fit is conditional on the reduction and does not capture all systematic uncertainty. Reprocessing the same exposures cannot count as a second observation. [Local searches](checks/alternate_bls.csv)

MIT QLP in five sectors gave 254 ± 47 ppm in raw aperture flux and 243 ± 46 ppm in its corrected flux. These reductions use different apertures, cadences and selection. Their lower amplitudes are a reason to keep testing dilution and systematics. At fixed period, 235 usable offset phases in the nine-sector reduction had a depth standard deviation of 50.6 ppm. Adjacent offsets share measurements.

**Pointing and sky background.** At the eight-sector forecast, all 81 two-minute windows passed coverage cuts after excluding 19 cadences with missing pointing values in Sector 108. Simultaneously fitting a linear time trend and the trapezoid in each window gave a depth of 398 ± 52 ppm. Adding the two SPOC pointing corrections and estimated sky level as regressors gave **408 ± 57 ppm**, or 370 ± 58 ppm without Sector 108. Adding time curvature gave 350 ± 62 ppm. Depths are weighted by remaining template information divided by baseline variance. Errors here use a leave-one-window-out jackknife. Omitting entire sectors gives 76 ppm uncertainty for the 408 ppm result.

Neither pointing coordinate, the modeled background nor the two measured centroids after subtracting pointing showed a mean change reaching twice its window jackknife error. These five diagnostics use unweighted window means. The measured centroids include target photons and were excluded from the flux regressions. The sign counts are descriptive at an already selected period. These checks address simple linear couplings only. [Instrument checks](checks/instrument.csv) · [Event coefficients](checks/instrument_events.csv) · [Calculation](analysis/instrument876.py)

## 4. Physical model

A circular orbit and a quadratic limb-darkening law describe the conditional fit. The star has independent Gaussian priors of 0.600 ± 0.017 solar radii and 0.590 ± 0.020 solar masses from [Gore et al.](https://arxiv.org/abs/2402.13223). The adopted temperature for irradiation calculations is 3904 ± 60 K. Limb-darkening coefficients have weak Gaussian priors of 0.34 ± 0.15 and 0.22 ± 0.15 with physical intensity constraints. The impact parameter is uniform from zero to 1 + radius ratio. The radius ratio is allowed from 0.001 to 0.065. This explicitly fits the local planet-sized solution and cannot compare the full range of possible blends or aliases.

The model uses BATMAN’s quadratic profile at ten-second spacing integrated to 120 or 200 seconds. Each window gets an independent intercept and slope. Cadence errors are scaled by 1.18. The period and epoch are restricted to ±24 microdays and ±16 minutes around the eight-sector prediction. The likelihood uses the central 0.75 duration on each side after projection of each baseline. The chosen solution has support well inside that window. Eccentricity, starspots, non-linear transit timing and an unknown host are outside the model. [Fit code and bounds](analysis/orbit876.py)

The main emcee chain used 36 walkers, 7,600 steps, seed 32497, a 28% discard and thinning by four. It retains 49,248 draws. Integrated autocorrelation times span about 89–108 steps. A second run with 4,800 steps and seed 876 gives a median radius within 0.001 Earth radii. Separate fits omit Sector 108 or 110. Numerical agreement is a convergence check on a shared model.

| Quantity | Median | 16th–84th percentiles |
|---|---:|---:|
| Period, days | 2.14277622 | 2.14277304–2.14278050 |
| Midpoint, BJD_TDB | 2459221.60235 | 2459221.59866–2459221.60480 |
| Midpoint depth, ppm | 402 | 348–453 |
| Duration, hours | 1.63 | 1.55–1.70 |
| Planet to star radius ratio | 0.01862 | 0.01732–0.01985 |
| Radius, Earth radii | 1.22 | 1.13–1.30 |
| Semimajor axis, AU | 0.02728 | 0.02697–0.02758 |

The trapezoid depth, limb-darkened midpoint depth and search-box depth are distinct estimators. The conditional equilibrium temperature of 882 K assumes zero Bond albedo and full heat redistribution. It is not a surface temperature measurement. The archive contains [full intervals](checks/fit_full_32497.csv) and [timing predictions](checks/transit_predictions.csv).

## 5. Where the light is lost

A pixel-level analysis used 78 usable windows in the eight two-minute target pixel files. The distinct count follows from pixel quality, pointing and baseline requirements. Local regressions removed a time slope and the two recorded pointing shifts. In each sector, a NASA pixel response function (PRF) interpolated to the relevant camera position was aligned with a median image of the field. The fit includes an additive sky term for each event.

The best position is 0.38″ east and 1.72″ south of TOI-876. Resampling events 8,000 times gave a 95th-percentile radial displacement of 5.81″ around the fitted position. Resampling sectors gave 6.00″. Omitting pointing regressors shifted the peak to 2.69″ east and 2.11″ south. Tests on the 29.48-day signal gave 1.91″ east and 0.79″ south. These are internal measures of stability, with no calibration of absolute systematic error. [Pixel analysis](run_notes/source876.log) · [Position resampling](run_notes/bootstrap876.log)

Simultaneously fitting two fixed sources gives **340 ± 65 ppm** associated with TOI-876 and **57 ± 54 ppm** associated with TIC 32497970, both measured relative to the primary. Event-bootstrap 95% intervals are 200–473 and −57 to 175 ppm. A sensitivity check added a 400 ppm PRF signal to per-pixel depth measurements at 88 shifted phases. Average recovered amplitudes were 392 ppm for injections on the target and 407 ppm for injections on the neighbor. These injections skip detector and original light-curve processing. [Two-source fit](checks/two_source.csv) · [Controls](checks/two_source_controls.csv)

A further check used only pixels outside the SPOC photometric aperture and within four pixels of the fitted center. Sky offsets, pointing regressors and local baselines were fitted separately. At the eight-sector forecast the result was 440 ± 225 ppm across 82 usable windows. One shifted control reached 443 ppm. Those pixels contain different photons from the original aperture, but the planet search, source tests and this diagnostic use the same exposures. [Wing checks](checks/wings.csv)

## 6. Checks outside TESS

**Gaia DR4.** Gaia source 2963392606627366912 has an astrometric candidate, [Gaia-ASOI-00374](gaia/dr4/outer_association.csv). The Orbital and OrbitalAlternative fits use the same data. The main period is 717.2 ± 9.7 days. A dark companion to a 0.59-solar-mass primary would yield about six Jupiter masses using the nominal photocenter orbit. This illustrative limit assumes negligible companion light. It is not a mass measurement. The Gaia mass table allows a broad range, and the light contribution is uncertain.

If the transit crosses the primary and the adopted primary radius is held fixed, extra light in ratio f to the primary would multiply the inferred radius by approximately √(1 + f). Examples are 1.27 Earth radii at f = 0.1 and 1.49 at f = 0.5. An actual companion could also bias the stellar radius estimate. A transit on another star requires a new fit. [Dilution examples](checks/dilution_scenarios.csv)

Gaia DR4's [rotation modulation record](gaia/dr4/dr4_vari_rotation_modulation.csv) gives a preferred period of 40.08 days and segment estimates ranging from 1.75 to 40.08 days. None matches 2.143 days. The discrepant estimates do not exclude stellar activity. The archived DR4 eclipsing-binary and planetary-transit queries for this source returned no entries.

Gaia epoch times were converted from TCB to TDB. Of 117 G-band visits, four fall inside nominal windows, three with at least five CCD samples, fractional error under 5% and above 90% timing overlap across the posterior draws. The unweighted mean loss is 0.037%, with an out-of-window scatter of about 0.255%. The median is −0.117%. The agreement of the mean with the TESS estimate is inconclusive. At the three other sources bright enough in the adopted aperture model, two qualifying visits each show no eclipse close to the required depth. Sparse timing and different colors limit the comparison. [Visits](checks/gaia_epochs.csv) · [Summary](checks/gaia_summary.csv)

**Velocities and spectra.** A weighted fit to 60 valid Gaia velocities used a constant, two fixed-phase circular sinusoids for the transit periods and the nominal 717-day eccentric orbit shape with free amplitude. The 2.143-day coefficient is −0.020 ± 0.327 km/s. The error far exceeds the expected signal of an Earth-mass planet. [Gaia fits](checks/gaia_rv.csv)

**Other archives.** We omit observer-contributed spectroscopy, images and time series from this release. See [scope and sources](sources/README.md). Independent observations are still needed.

ZTF catalog detections in a 72″ cone were associated within 2″ of the four Gaia sources and restricted to unflagged measurements. Three distinct cycles had target detections with a greater than 90% probability of being in transit under a linear extrapolation. No available neighbor measurement shows the depth required in TESS. Catalog detections near a magnitude limit are selection-biased and no missing detection was treated as evidence. [ZTF table](checks/ztf_summary.csv)

ASAS-SN Sky Patrol V3 returned 9,184 aperture measurements. After quality, precision, camera- and season-based selection and masking the known candidate, 5,043 remained. Of those, 171 from 64 nights sampled the predicted dip. A fixed trapezoid with separate camera, field and season levels gave 626 ± 2,467 ppm with errors clustered by integer BJD. This was far too noisy to test the candidate. [ASAS-SN fits](checks/asassn.csv)

**Further archival coverage.** We tested the previously fitted period, epoch and duration against historical measurements without tuning the timing to those data. We used all 49,248 joint samples of the primary circular fit to check timing uncertainty. Of the new searches, SPHEREx, NEOWISE and ASAS-3 provided 31 qualifying exposures across 19 predicted events. The SPHEREx calculation estimates precision from image variances. The NEOWISE and ASAS-3 comparisons use relative photometry and local baselines. None provides a reliable independent depth at the TESS amplitude. We kept the original TESS fit and threshold analysis unchanged.

[Selection, timing conventions and sensitivity checks](checks/archives/README.md) · [Individual records](checks/archives/observations.csv) · [Brightness comparisons](checks/archives/brightness_comparisons.csv) · [Catalog queries and data products](sources/archive_inputs.csv)

## 7. How likely is a false alarm?

### How does the signal compare with the TESS threshold?

The [threshold study](checks/threshold/README.md) combines four sectors of TESS residual statistics with four sectors of independently reconstructed wavelet statistics. At the fitted timing the median score was 6.97 over 64 gap fills. Selecting the largest value from 525 timing choices per fill raised that median to 7.17. The gap fills assess sensitivity to missing samples. They retain the measured dips, so they cannot estimate a false alarm rate. There is no measured survey-wide p-value or official 7.1 crossing for this signal in these results.

### How sign changes affect the full search

The [block-sign test](checks/followup/README.md#how-the-sign-test-works) searches every period, phase and width on each of two grids, conditional on the adopted residuals and weights. The [36 results](checks/followup/gap_sensitivity.csv) include cases above and below the 0.05 threshold after adjusting for 779 targets. The block structure is an assumption. These conditional results cannot calibrate all the decisions in the exploratory search. The [full comparison across 779 stars](checks/followup/survey_summary.json) extends the earlier 346-host analysis below.

### Search noise and astrophysical alternatives

**Could a search produce an apparent signal?** For this star, the same grid was repeated after 512 independent sector-wise rolls and 512 within-sector permutations of 72-bin blocks, roughly 12 hours of data each. Data gaps can make the elapsed time in a block longer. The largest scores were 6.62 and 6.79. Inverting the star’s brightness changes gave 5.78. None of the 1,024 scrambles reached 7.45. The search found this star first. These tests use changed temporal correlations and have insufficient tail resolution for a survey-wide probability. [Trials](checks/nulls.csv)

For a retrospective comparison, the highest peak on each of 346 TOI hosts and its sign-inverted series was screened using signal, number of epochs, odd–even agreement, sector dependence, side lobes and secondary depth. Conditional on the grid score and both local raw and corrected measurements reaching the TOI-876 thresholds, 32 ordinary and two inverted curves passed. Among the ordinary results, 31 had a close prior period or integer ratio up to nine within a fractional tolerance of 0.006. The unmatched ordinary case was TOI-876. One inverted case also lacked a match. The cuts are post hoc. [Criteria](analysis/inversion.py) · [Passing targets](survey/strongest_with_matches.csv)

At the target timing, 96 comparisons covering 49 stars on the same detectors gave no absolute score above three local scatter units. A separate timing screen compared 393,529 reference rows in ten catalogs, including 343,215 SPOC TCE rows from 134 files. Usable ephemerides with integer ratios through eight and relative tolerance 0.0005 were tested for at least 70% of the possible coincidences within one hour, with less than two hours of drift across the baseline. Four shorter-period coincidences lie over 85° away. None was a one-to-one match. Missing epochs and limited precision can hide true matches. [Timing audit](checks/harmonic_summary.csv) · [Four positions](checks/harmonic_positions.csv) · [Catalog checks](sources/catalog_checks.csv)

**Scope.** The following sensitivity analysis depends on external imaging constraints. Only aggregate model outputs and analysis code are supplied for this test. It cannot be reproduced from this checkout alone.

**If the signal is astrophysical, could it come from another configuration?** TRICERATOPS 1.1.0 used the saved star list, actual aperture masks, Gaia-based background population and folded TESS measurements. The main run used six-minute bins with a representative 170 ppm uncertainty. A conservative monotone version of the Lowell 880 nm speckle contrast curve approximated the TESS band at separations of at least 0.1″. Twenty runs of one million draws each gave mean modeled FPP 0.783%, with a between-run standard deviation of 0.037 percentage point and nearby-star contribution of 0.043%. Removing the imaging constraint raised FPP to 3.41%. An extended contrast floor at ten-minute binning gave 1.01%. A secondary SOAR curve is a rough reading of a figure. [All configurations](checks/false_positive.csv)

The largest modeled alternative involves a planet crossing an unresolved companion. The simulation does not explicitly condition on the particular Gaia DR4 outer orbit, and it excludes instrumental artifacts and survey selection. Do not interpret 1 − FPP as a planet probability or use it to validate this candidate. Do not multiply the results of correlated checks. Independent resolved photometry, renewed companion modeling and expert review remain necessary.

