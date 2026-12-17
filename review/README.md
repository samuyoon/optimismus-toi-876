# A 2.143-day transit signal at TOI-876

Project contact Sam Yoon  
Analysis dated December 17, 2026 UTC  
Target TIC 32497972

The public TESS measurements show a shallow dip near the predicted times in the attached note. This is a request for independent review. Discovery priority and a planetary origin remain open. The date above describes this analysis. It does not establish a public posting date.

Sam Yoon initiated the search. OpenAI Codex wrote and ran the analysis, plotted the measurements and drafted these materials. The results need human scientific review. The short note and the accompanying data use public TESS photometry. No ground-based follow-up files from ExoFOP are included.

## Start an independent analysis

Use the nine original product URLs in tess_sources.csv to retrieve unmodified measurements. To test independent recovery, start from the TESS products before inspecting the selected windows. Repeat the period search with a separate reduction. A fit at a supplied period answers a narrower question. A different telescope observing a later dip can test the prediction on new photons.

1. Download the [NASA TESS SPOC light curves at MAST](https://archive.stsci.edu/tess/bulk_downloads.html) for sectors 5, 6, 32, 33, 98, 107, 108 and 109. The table links to the STScI public mirror. Use the data quality flags and check both SAP and PDCSAP. Mask the previously reported TOI-876.01 signal at 29.4829022 days, centered at BTJD 1457.39545. Compare with [Gore et al. (2024)](https://arxiv.org/abs/2402.13223).
2. Search a broad period range. The original grid covered 0.42 to 30 days. Test other detrending choices and check the result without sector 108. Examine eclipses half an orbit away, pointing motion, sky background and known pipeline events. Estimate the effect of multiple comparisons. The original exploratory search involved 779 stars.
3. The earlier eight-sector timing prediction is in forecast.json. The specified Quick-Look Pipeline product was unavailable for sector 110. The actual test used 200-second [TESSCut](https://mast.stsci.edu/tesscut/) images, a two-pixel radius and a sky annulus from four to seven pixels. At the fixed times the result was 275 ± 136 ppm. The later reduction gave 268 ± 139 ppm from the same exposures. Sector 110 has now been inspected, so it cannot serve as new data in a future test. A re-requested cutout can have a different file hash if the service regenerates the FITS headers.
4. For resolved observations, measure the field around TOI-876 and the fainter TIC 32497970 separately. Keep baseline on both sides. Retain and report both detections and non-detections. The predicted minima are conditional on a linear ephemeris. Another timing reduction gives a midpoint about 21 minutes later for January 8.

## Check the supplied arithmetic

Run `python3 verify_tess.py` in this folder with Python 3.10 or later. It runs offline using only the standard library. It checks file hashes, reconstructs 37 time bins and 90 depth estimates, and repeats the three weighted means. It assumes the supplied window uncertainties. It does not select windows, search for the period, refit the orbit or verify the cause of the dip.

The expected result is 395.64 ± 49.19 ppm over 22,754 measurements, or 358.89 ± 49.35 ppm without sector 108. Reproducing this calculation does not establish a planet or independent discovery.

## File guide

- photometry.csv contains selected measurements after local baseline removal. Times are BTJD, meaning BJD on the TDB time scale minus 2,457,000 days. Flux and noise use parts per million. Positive flux is brighter than the local reference.
- windows.csv lists cycles at the original forecast. Depth is positive for dimming. The sector, cycle, midpoint, cadence in days, formal depth uncertainty, noise and crowding factor identify each window. The 90 depths use local linear baselines and an exposure-integrated trapezoid. The original local fits masked ±0.15 day around the known candidate and two old events at BTJD 1448.18 and 2183.61.
- fit.csv contains posterior percentiles for a circular orbit with TOI-876 as the host. The first column names the parameter. The 0.5 column is the median. The fitted period is 2.14277622 days. The reference midpoint is 2459221.60235 BJD TDB. The fitted shape differs from the fixed trapezoid used to estimate the mean depth.
- fold_10min.csv gives binned measurements at that fitted period. model_profile.csv contains two exposure-integrated transit curves. The note shows the 120-second model. The plot uses errors scaled by a factor of 1.18. The full depth estimate instead scales the error by the measured scatter of the window depths.
- subsets.csv summarizes sector and sensitivity checks. extractions.csv includes the original sector 110 aperture result. The sector 109 reductions use data already in the search.
- observing_windows.csv gives possible ground-based times in UTC with site and sky geometry. transit_predictions.csv gives the underlying predictions and quantiles in BJD TDB. The forecast gives no guarantee of an observable transit or telescope access.

NASA’s Science Mission Directorate funds TESS. The mission and Science Processing Operations Center supplied the measurements through the Mikulski Archive for Space Telescopes at STScI. Consult [MAST acknowledgment guidance](https://archive.stsci.edu/publishing/mission-acknowledgements) and the relevant archive references before publication.
