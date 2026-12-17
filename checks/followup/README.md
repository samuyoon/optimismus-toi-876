# Follow-up tests of the 2.143-day signal

**17 December 2026 · TIC 32497972 · TOI-876**

The short dip is reproducible in TESS data. Its statistical significance depends on the noise model, the source is unresolved, and the other observatories have yet to establish a matching dip. TOI-876.01 refers to the separate 29.48-day signal.

[Rebuild the results](../../analysis/followup/README.md) · [Interactive tests](https://github.com/samuyoon/optimismus-toi-876/releases/download/v1.0.0/TOI-876-sensitivity.html) · [Observing plan](../../followup/observing-note.md) · [Data sources](../../sources/README.md)

These experiments extend the [earlier analysis](https://github.com/samuyoon/optimismus-toi-876/tree/ef4391ea3d007c9d6e01de28c60531ad92d30955). We already knew the target, period and some diagnostics. The [initial plan](protocol.md) records the first set of retrospective questions and the [extensions](extensions.md) record later choices. The study was exploratory. It was neither blinded nor preregistered. Samuel Yoon initiated the search. OpenAI Codex selected the signal, wrote and ran the analysis and prepared the figures and text. Independent review is pending.

## Does a different measurement recover the period?

Starting with the [calibrated target pixels](../../sources/target_products.csv) from TESS sectors 5, 6, 32, 33, 98, 107, 108 and 109, we summed the light inside a fixed circular aperture of radius 1.8 pixels. We fitted a 24-hour trend, masked TOI-876.01 and grouped [122,967 usable measurements into 24,773 ten-minute bins](pixel_counts.csv). An Astropy BoxLeastSquares search tried 1,035,161 periods between 0.42 and 30 days at nine widths. We used the entire range without centering the search on the proposed period.

![Period search of the separately extracted TESS pixels](figures/tess_search.png)

The [strongest peak](pixel_peaks.csv) was at 2.14277642 days. Removing Sector 108 gave the same leading period. Leaving the longer signal unmasked recovered 29.48245 days first. Inverting the light curve gave a leading peak at 0.54802 days. The best short-period search box was 60 minutes wide. The roughly 98-minute fitted duration includes the gradual start and end of a possible transit.

![Folded brightness and depth by TESS sector for the separate pixel extraction](figures/tess_reduction.png)

| Measurement | Windows | Dimmer | Depth in parts per million |
|---|---:|---:|---:|
| [Nine-sector estimate](../subsets.csv) | 90 | 73 | 395.64 ± 49.19 |
| [Separate pixel estimate at the fitted timing](pixel_depths.csv) | 76 | 60 | 393.31 ± 55.71 |
| [Sector 110 tested against the earlier forecast](../sector110_events.csv) | 9 | 6 | 275.03 ± 136.44 |

The estimates share data. The [nine-sector windows](../windows.csv) include Sector 110, which had already been examined when this follow-up began. The separate pixel search uses the original eight sectors only. Coverage and quality cuts also differ. One part per million (ppm) is 0.0001%.

The [retained measurements](../photometry.csv) reproduce all 90 window depths. Weighting by inverse variance and multiplying the formal error of 41.90 ppm by the measured scatter factor of 1.174 gives 49.19 ppm. The window count column `n_obs` precedes clipping. Cycle 998 in Sector 110 kept 132 of 133 measurements. The original [forecast test](../../predictions/32497972.json) and the later fit use different timing corrections. In the forecast test, [54 of 512](../sector110_sign_flips.csv) combinations of event signs were at least as deep as the observed result.

### What happened when we removed sectors?

We repeated the period search after excluding each sector in turn and then three larger groups. To count as a match, both the accumulated period drift over the baseline and the maximum midpoint difference across the withheld interval had to be under 49 minutes. We measured the omitted observations using the winning period, phase and width with no timing adjustment.

All eight individual omissions and two of the three larger omissions recovered matching timing. **The earliest four sectors alone favored 0.46961654 days.** Their prediction gave −31 ± 34 ppm in the later sectors, consistent with no dimming at that alternative period. The eleven trials overlap and the target was selected using all eight sectors.

[All predictions](pixel_predictions.csv) · [Omitted-window measurements](pixel_predicted_events.csv) · [Pixel photometry](pixel_photometry.csv.gz) · [Sector measurements](pixel_sectors.csv) · [Aperture and phase checks](pixel_events.csv)

We also [injected artificial dips and brightenings](injection_recovery.csv) of 400 ppm at 20 phases each before fitting the baseline. The median [recovered fraction](injection_summary.csv) was about 99% for both signs at the injected timing. This measures attenuation of that profile. It cannot tell us how often the complete search finds a planet.

## Did the same detector show a dip in other stars?

We fitted each star at the same TESS exposure numbers, using a fixed trapezoid and local baseline. For each event we subtracted the comparison stars’ median depth from the target depth. The target weights were held fixed. We repeated the calculation on the original aperture flux (SAP) and corrected flux (PDCSAP), at offset phases and without Sector 108.

| Corrected TESS flux, 82 windows | Stars | Light curves | Comparison depth, ppm | Target after subtraction, ppm |
|---|---:|---:|---:|---:|
| [Nearby comparison stars](local_summary.csv) | 61 | 131 | −12 ± 14 | 379 ± 51 |
| [Other survey stars on the same detectors](detector_summary.csv) | 69 | 145 | 6 ± 32 | 361 ± 60 |

The [nearby sample](local_products.csv) used MIT’s two-minute target lists, TESS magnitudes from 8 to 13.5 and a search between 3 and 90 arcminutes. We selected up to 20 of the nearest stars per sector. Each local comparison uses 11 to 20 stars. The two lists contain 130 distinct stars. They use the same 82 target windows, whose mean before subtraction was 367 ± 52 ppm.

![Target and nearby comparison stars measured at matching exposures](figures/tess_local.png)

Omitting Sector 108 leaves 344 ± 51 ppm after local subtraction. Removing each nearby comparison star in turn gives a range of 368 to 383 ppm across the full eight sectors. The comparison argues against a dip shared across the detector. It leaves open an effect confined to the target, a nearby star or an unresolved source.

[Nearby reference values](local_references.csv) · [Nearby event fits](local_events.csv.gz) · [Omit one nearby star](local_omitted.csv) · [Wider reference values](detector_references.csv) · [Wider event fits](detector_events.csv.gz) · [Omit one wider star](detector_omitted.csv)

## How unusual was the peak in the original search?

The [original list](../../survey/top_peaks.csv) has 785 entries and 779 distinct stars. We used the same masks, time sampling, preprocessing, period grids and ranking on 4,314 light curves. We searched for dimming and brightening by reversing the signs of the processed residuals, with 399,745,531 star-period combinations in each direction.

| Cumulative selection | Dips | Brightenings |
|---|---:|---:|
| At least the target’s original grid score of 7.446249 | 363 | 382 |
| Also pass the event and shape checks | 80 | 27 |
| Also reach the target’s local SAP and PDCSAP scores | 36 | 4 |

Two stars passed in both directions. The selected sample includes actual stellar variability and known transit candidates. The thresholds use the target’s measured scores. These counts cannot give a false-alarm rate.

The replay matched all 779 saved top periods and scores and all 346 earlier inverted results. Fifteen positive searches tied at the top. Choosing the first tied period instead of the original ranking rule would change the result for 11 other stars. TIC 32497972 had a unique leading peak. The [clipping check](clipping_check.csv) shows that symmetric clipping retained the same samples for this target.

[Both signs for each star](survey_controls.csv) · [Original peaks and replay](positive_replay.csv) · [Earlier inversions](inverted_replay.csv) · [Tied peaks](tied_peaks.csv) · [Counts](survey_summary.json) · [Selection code](../../analysis/followup/survey.py)

## How the sign test works

We asked how often noise could produce a peak as strong as the one observed **at any period, phase or width in the grid**. The test keeps the detrending, masks, samples, times and weights fixed. It assumes the joint distribution of noise would be unchanged if we reversed the signs of all residuals in any combination of time blocks. Correlated variability, one-sided outliers and choices made during preprocessing can break that assumption.

Start a new block at a new sector or after a gap longer than the chosen cutoff. Each block can keep its sign or reverse it. Count a sign assignment once if any searched box meets or beats the unflipped maximum on the same grid. The observed assignment and ties within 10⁻¹⁰ count. Divide by the number of assignments, then multiply by 779 and cap at 1. That Bonferroni adjustment accounts for the number of targets for the specified test. It does not account for selecting a noise model, a grid or a reduction after seeing results.

| Within-sector cutoff | Blocks | Original grid, qualifying / possible | Adjusted p | Finer grid, qualifying / possible | Adjusted p |
|---|---:|---:|---:|---:|---:|
| 0.40 day | 36 | 251,380 / 68,719,476,736 | 0.00285 | 1,298,077 / 68,719,476,736 | 0.01471 |
| 1 day | 20 | 2 / 1,048,576 | 0.00149 | 30 / 1,048,576 | 0.02229 |
| 2 days | 16 | 1 / 65,536 | 0.01189 | 9 / 65,536 | 0.10698 |
| Whole sectors | 8 | 1 / 256 | 1 | 1 / 256 | 1 |

The two grids use the same eight sectors. The [original grid](sign_summary.json) covers 469,255 periods and 611,251,430 boxes. The [finer grid](refined/sign_summary.json) samples frequency ten times as densely, covering 4,692,541 periods and 6,112,489,151 boxes. Each of 561 cutoffs from 0.40 to 6.00 days in 0.01-day steps maps to one of 18 distinct partitions per grid. [All 36 counts](gap_sensitivity.csv) are included. The two-day example comes from the later sweep. The eight-sector case has too few possible assignments to give an adjusted result below 0.05. **These conditional tests do not establish a single survey-wide significance level or a probability that a planet exists.**

### Checking the count

For a box with weight W inside it and total weight S, each block contributes the following to the recentered box score.

```text
((W / S) × sum of weighted residuals in the block
 − sum of weighted residuals in the block and box) / sqrt(W × (1 − W / S))
```

The sum of the absolute block contributions bounds the score under every sign choice. The [compiled scan](../../analysis/followup/signscan.cpp) keeps all boxes whose bound reaches 7.44, below the observed peak on both grids. Merging blocks cannot increase the bound. The [counter](../../analysis/followup/count.py) starts from each box’s highest scoring signs, enumerates reversals that can still reach the observed maximum and takes the union across boxes. A [separate counting method](../../analysis/followup/crosscheck.py) splits the 36 signs into two halves. [Direct enumeration](gap_direct_check.csv) checks every partition with at most 20 blocks.

The [offline recount](../../analysis/followup/recount.py) uses the retained coefficients for the [original](crossing_templates.csv.gz) and [finer](refined/crossing_templates.csv.gz) grids. To check whether every relevant box was retained, [repeat the compiled scan](../../analysis/followup/README.md#repeat-the-sign-tests).

## Which star dimmed?

In this section A is TIC 32497972 and B is TIC 32497970. They are about 13.74 arcseconds apart in January 2027. A 0.040% loss on A or an eclipse of roughly 16.6% on B could explain the TESS depth in the modeled aperture. Other apertures and filters can change those numbers.

![ZTF r-band image from Palomar and positions propagated from Gaia DR4](figures/field.png)

The earlier [two-source response fit](../two_source.csv) favored A, giving 340 ± 65 ppm on A and 57 ± 54 ppm on B. A second approach used the shift in the distribution of light along the line from A to B. With a 2.35-pixel aperture and a pointing correction, [81 usable windows](moment_summary.csv) gave contributions of 234 ± 82 ppm on A and 142 ± 71 ppm on B. Without Sector 108 these become 162 ± 85 and 184 ± 74 ppm. These estimates refer to contributions to the measured aperture loss. Neither approach settles where the signal originates.

[Calibration injections](moment_calibration.csv) · [Spatial measurements](moment_events.csv.gz) · [Propagation of stellar positions](../../followup/field_positions.csv)

An unresolved companion is also possible. [Ziegler et al., Table 7](https://arxiv.org/pdf/2103.12076#page=42) report a SOAR observation at epoch 2019.859 with an estimated resolution of 69 milliarcseconds. Using the [717-day Gaia astrometric solution](../../gaia/dr4/outer_association.csv), a 0.59-solar-mass primary and companion masses ranging from negligible to equal gives a [relative semimajor axis](angular_scales.csv) of about 17–21 milliarcseconds. Even twice the latter separation is below the quoted resolution. This calculation illustrates a limit of the imaging. It neither confirms a companion nor associates it with the short dip.

## What did other telescopes see?

The external observations test the timing and, in some cases, the possibility of a deep eclipse on the faint neighbor. Their precision, filters and coverage differ. **No other observatory in these checks independently recovered the 0.040% signal.**

| Archive | Measurement | Limitation |
|---|---|---|
| [ZTF at Palomar](ztf_forced.csv) | We measured flux at the catalog positions in 228 images. Of [11 frames in nominal windows](ztf_in_window.csv), six across four cycles passed quality cuts. | The individual measurements scatter too much to establish a 400 ppm dip. The image-level test extends the earlier catalog search. |
| [ESA Gaia](gaia_stable.csv) | One usable G-band visit on B falls inside the window for all three timings. It was 0.71% brighter than its reference with a formal uncertainty of 1.36%. | A single visit in another band cannot rule out every eclipse geometry or timing shift. [Other bands and visits](gaia_band_timing.csv). |
| [Pan-STARRS](ps1_comparison.csv) | Six measurements of B fell in nominal windows on two nights. We compared them with other stars in the same frames. Two 2011 r-band exposures showed no clear deep eclipse. | More than 99% of the fitted timing samples put each 2011 r-band visit inside the dip, but the alternative corrected-flux timing puts both outside. |
| [SkyMapper](sky_times.csv) | None of the 62 exposure midpoints fell in a nominal window. | This archive provides no direct in-window test here. |

A large apparent loss on 14 December 2014 illustrates the need for controls. In Pan-STARRS image 83770775, B appeared 62.0% dimmer. The median loss among [82 other field objects](ps1_field_controls.csv) was 64.5%. After dividing each source’s flux by its reference from other nights and correcting B by the field median, B appeared 6.9% **brighter**, with 15.4% formal uncertainty. That uncertainty omits the uncertainty in the reference and field correction. The apparent loss provides no persuasive evidence for an eclipse.

![Neighbor and field comparisons for the Pan-STARRS measurements](figures/ps1_field.png)

The [timing overlap table](archive_overlap.csv) projects all 49,248 joint fit samples to exposure midpoints. Its fractions assume a fixed period, a circular transit model and the fitted duration. They omit possible changes in the orbit and systematic timing errors. Pan-STARRS catalog times use TAI. We shifted SkyMapper start times by half the exposure length. See [per-visit estimates](other_epochs.csv), [image timing](ps_warp_screen.csv), [query records](other_surveys.csv) and the [other archive checks](../archives/README.md).

## How could an observer test it?

Measure both stars separately before, during and after the predicted dip. Repeat on a second night and report the limiting precision even if neither star dims. The [observing brief](../../followup/TOI-876-observing-brief.pdf) shows the field. The [five suggested visits](observing_times.csv) list both UTC and local times. Recheck the coordinates and timing at the actual telescope.

![Timing predictions for the 8 January 2027 visit at Cerro Tololo](figures/timing.png)

The adopted nine-sector timing uses a period of 2.1427762172 days and midpoint of 2459221.60234736 BJD TDB. The pixel search gives 2.1427764177 days and the [local corrected-flux box fit](../alternate_bls.csv) gives 2.1427995705 days. The fits have different reference phases. On 8 January their predicted midpoints differ by up to 21 minutes. BTJD is BJD TDB minus 2,457,000. Use the site-specific UTC times for scheduling.

## What was already cataloged?

The [17 December catalog check](duplicate_queries.csv) and [120-arcsecond search](cone_queries.csv) covered ExoFOP TOIs, community TOIs, NASA Archive TOIs and confirmed planets. The [two matching rows](cone_matches.csv) identify the same previously reported 29.48-day candidate. Catalog coverage changes and an earlier report could exist elsewhere. This search establishes neither discovery priority nor an official designation. See the [earlier checks](../../sources/catalog_checks.csv).

To report a replication, a failed recovery or a prior identification, [open a review issue](https://github.com/samuyoon/optimismus-toi-876/issues/new?template=replication.md) with your version, public inputs, method, uncertainty and whether you knew the proposed period before starting.
