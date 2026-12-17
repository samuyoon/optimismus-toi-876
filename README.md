# Optimismus

Every 2.143 Earth days, the light measured by NASA’s TESS satellite around **TIC 32497972** appears to dip by about **0.040%** for roughly **98 minutes**. We’re asking whether that pattern survives independent analysis and which star is dimming.

**The signal is unconfirmed.** A planet crossing the primary star could explain it. Nearby stars, unresolved companions, stellar variability, instrument effects and the way the search selected this target still need scrutiny. “Optimismus” is our informal name for the possible planet in the TOI-876 system. TOI-876.01 is a previously reported candidate with a different, 29.48-day period. No official designation or discovery priority is claimed for the shorter signal.

![TESS brightness measurements folded at the proposed period](Optimismus-TESS.png)

[Statistical checks](checks/threshold/README.md) · [Cameras and other telescopes](checks/archives/README.md) · [One-page observing note](review/TOI-876-observation-note.pdf) · [Methods and limitations](METHODS.md) · [Reproduction guide](REPRODUCE.md) · [Data sources](sources/README.md)

## What the data show

| Measurement | Result |
| --- | --- |
| Initial search | 779 stars, with 469,255 trial periods for this target |
| [Finer search of the same eight sectors](checks/period_refinement.csv) | 4,692,541 trial periods, strongest dip at 2.14277159 days |
| Fitted period | 2.14277622 days |
| Reference midpoint | 2459221.60235 BJD TDB |
| Weighted depth across 90 predicted windows | 395.64 ± 49.19 parts per million |
| Without Sector 108, the deepest sector | 358.89 ± 49.35 parts per million |
| Sector 110 alone, using the earlier timing prediction | 275 ± 136 parts per million |

Of the 90 windows, 73 were dimmer than their local baseline. The quoted uncertainty on the combined depth accounts for scatter between windows. It does not account for searching many stars and periods. Sector 110 was a weak check. The planned data product was unavailable, so the analysis used a different extraction. That sector has already been examined.

If a planet crosses the primary star, the fitted radius would be about 1.22 Earth radii. The measurements do not establish its mass, composition or surface conditions.

## Did more than one camera see the dip?

The average depth is positive in all three TESS cameras that observed this star. They share one spacecraft. Camera 2 contributed most of the statistical weight, and cameras 3 and 4 each observed just one sector.

| TESS camera | Sectors | Windows with a positive depth | Mean depth ± uncertainty (ppm) | Weight |
|---|---|---:|---:|---:|
| 2 | 5, 6, 32, 33, 98, 109, 110 | 58 of 72 | 370 ± 51 | 79.3% |
| 3 | 108 | 7 of 8 | 807 ± 183 | 8.2% |
| 4 | 107 | 8 of 10 | 288 ± 167 | 12.5% |

[Camera calculations](checks/archives/tess_cameras.csv) · [Sector and detector breakdown](checks/archives/tess_sectors.csv)

## Did another telescope see it?

**We found observations at the predicted times, but no independent detection of the 0.04% dip.** In three additional archives, 31 exposures passed our timing and quality checks across 19 predicted events.

| Archive | Exposures | Predicted events | What limits the test |
|---|---:|---:|---|
| SPHEREx | 14 | 4 | Even with a known baseline, we estimate about 0.087% combined noise across the infrared images. |
| NEOWISE | 5 | 4 | Typical reported errors per measurement were 1.4–1.6%. |
| ASAS-3 | 12 | 11 | Nearby measurements in the same field showed about 9% scatter. |

These data are too noisy to confirm or rule out the proposed signal. The cameras and other archives do not add to the TESS detection score.

[Archive analysis and limitations](checks/archives/README.md) · [Observation times and selection](checks/archives/observations.csv) · [19 predicted events](checks/archives/event_times.csv) · [Other catalog searches](checks/archives/catalog_searches.csv)

## Does Optimismus clear the 7.1σ threshold?

**We can’t establish that from the public data.** The dip stands out at the chosen period, but we haven’t established its statistical significance across the full search. The [TESS pipeline](https://arxiv.org/pdf/2103.12538#page=8) uses a score called the Multiple Event Statistic (MES) to screen for repeated dips. A score above 7.1 is one of several requirements for further review.

Imagine picking one exact pattern of dips before looking at the data. If the noise alone produced a standard normal score, it would reach 7.1 or higher about [once in 1.6 trillion tests](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/kepler/_documents/KSCI-19086-004.pdf#page=7). We searched many stars, periods and timings. Real stars and instruments can also produce repeating signals. Those ideal odds don’t apply to Optimismus or tell us the chance that a planet exists.

We combined NASA’s archived residual statistics for four sectors with our estimates for four more. We repeated the calculation 64 times, varying only the simulated noise used to fill gaps for the filter.

| Timing used | Median reconstructed score | Range across 64 runs |
|---|---:|---:|
| Timing from the published fit | 6.97 | 6.74–7.16 |
| Timing saved before examining Sector 110 | 7.04 | 6.82–7.23 |
| Best of 525 nearby timing choices in each run | 7.17 | 6.95–7.42 |

Choosing the best timing pushes scores up. The ranges show sensitivity to missing data. On 12 comparison detections, the median absolute difference between one reconstruction and NASA’s score was 0.34, larger than the 0.07 margin above 7.1. **None of these scores is an official NASA result for Optimismus.**

In a separate check of Sector 110, [54 of 512 sign combinations](checks/sector110_sign_flips.csv) produced a dip at least as deep as the one measured at the predicted times. The one-sided p-value was 0.105 under the sign-flip assumptions. This sector alone falls short of the conventional 0.05 significance level.

[How we ran the tests and what they can tell us](checks/threshold/README.md) · [All 64 runs](checks/threshold/gap_seeds.csv) · [Comparison detections](checks/threshold/controls.csv)

## Check the measurements

With Python 3.10 or newer, run the following in a terminal.

```sh
git clone https://github.com/samuyoon/optimismus-toi-876.git
cd optimismus-toi-876
python3 verify.py
```

This offline check verifies file hashes, recomputes the depth from 22,754 selected measurements and checks the event scores, timing trials and Sector 110 sign flips. It also recomputes the camera averages, archive coverage, brightness comparisons and SPHEREx noise estimates from the published tables. For a hands-on comparison, open [the worksheet](worksheet/TOI-876-worksheet.html) locally after cloning. It contains eight original TESS light curves and runs in your browser. The [full calculation](REPRODUCE.md) also replays the period search, checks an inverted light curve and reconstructs the windows.

## What would change the interpretation?

1. **Independent recovery.** Start with the [original NASA products](review/tess_sources.csv). Try another reduction and a broad period search. Report competing peaks, non-detections and sensitivity to masking the known transit.
2. **Source location.** Can TIC 32497970, just 13.7 arcseconds away, explain the dip? The [finder chart and observing plan](followup/observing-note.md) describe a resolved test.
3. **New evidence or an earlier identification.** Check later observations against the timing prediction or link an earlier record of the same sky position and period.

[Submit a review on GitHub](https://github.com/samuyoon/optimismus-toi-876/issues/new?template=replication.md). Include the commit, data products, method, uncertainties and null results. Repeating the arithmetic alone cannot confirm a planet.

## Contributions and reuse

Samuel Yoon initiated the search. OpenAI Codex selected this signal, wrote and ran the analysis, produced the plots and drafted the materials. Independent human scientific review is pending.

The [MIT license](LICENSE) covers original software. Observational data and third-party materials retain their providers’ terms. See [credits and exclusions](sources/README.md). Cite the commit you used and credit NASA TESS, MAST and the relevant original teams.
