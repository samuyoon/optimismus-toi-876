# TOI-876 • A test of the 2.142776-day signal

**Purpose.** Resolve TOI-876 and the faint star 13.7 arcseconds away. Measure them simultaneously during multiple predicted transits. A 0.040% dip on TOI-876 is approximately 0.43 millimagnitude. A dip confined to the nearest resolved star would need to be much deeper, approximately 16.6% in the TESS band under the modeled aperture. This corresponds to about 0.20 magnitude. The required depth depends on filter and aperture.

This note is for planning. No observation, telescope time or reporting commitment has been arranged. The cataloged TOI-876.01 has a different period of 29.48 days.

[One-page observing brief](TOI-876-observing-brief.pdf) · [Five windows in UTC and local time](../checks/followup/observing_times.csv) · [Timing calculation](../analysis/followup/observing.py)

## Field

ICRS positions for early January 2027 from a linear propagation of Gaia DR4 coordinates and proper motions. They omit annual parallax and unresolved orbital displacement. Use [the machine-readable table](field_positions.csv) to place apertures and recheck the current field before observing.

| TIC | RA, degrees | Dec, degrees | G | Offset from primary |
|---|---:|---:|---:|---|
| 32497972 | 84.109695 | −24.244881 | 12.50 | Primary, TESS magnitude 11.53 |
| 32497970 | 84.113682 | −24.246042 | 18.86 | 13.1″ east, 4.2″ south |
| 708386557 | 84.112160 | −24.238060 | 20.00 | 8.1″ east, 24.6″ north |
| 708386547 | 84.110148 | −24.259616 | 18.36 | 1.5″ east, 53.0″ south |

The position in the brief and observation-time calculation uses the prior DR3 position propagated to late 2026. It agrees with DR4 within a tenth of an arcsecond. Gaia source 2963392606627366912 and 2MASS J05362611−2414377 identify the primary.

Open the [finder chart](TOI-876-finder.svg) for the 10-arcminute field and a 2-arcminute close view. Load the [DS9 region file](TOI-876.reg) on a plate-solved ICRS image or use the [eight marked positions](finder-stars.csv). The finder labels the target T, the nearest neighbor 1 and the reference stars A through D. In the close-up below and the observing brief, A and B refer to the target and nearest neighbor respectively. Use TIC numbers when reporting measurements. The finder comparison stars are bluer than TOI-876 and have not been tested for stability. Select comparison stars from the actual time series, checking for color-dependent extinction and blending. Circles mark positions only.

![ZTF image of the target and faint neighbor with predicted source positions for January 2027](../checks/followup/figures/field.png)

## UTC observing windows

| Date | Site | Observe | Predicted first contact | Midpoint | Last contact | Minimum altitude |
|---|---|---|---|---|---|---:|
| 24 Dec 2026 | Cerro Tololo | 01:33–06:03 | 02:59 | 03:48 | 04:37 | 54.7° |
| 30 Dec 2026 | Siding Spring | 11:50–16:20 | 13:16 | 14:05 | 14:54 | 46.6° |
| **8 Jan 2027** | **Cerro Tololo** | **01:33–06:03** | **02:59** | **03:48** | **04:36** | **51.5°** |
| 14 Jan 2027 | Siding Spring | 11:50–16:20 | 13:16 | 14:05 | 14:54 | 34.1° |
| 23 Jan 2027 | Cerro Tololo | 01:33–06:03 | 02:59 | 03:48 | 04:36 | 38.8° |

January 8 gives a full window with the Moon below the horizon at midpoint, about 125° from the field. In Chile the window begins on the local evening of January 7. Check sky conditions, actual telescope constraints and current time conversions. Further windows are in [observing_windows.csv](../checks/observing_windows.csv).

The median linear ephemeris for integer cycle N is BJD_TDB = 2459221.602347 + 2.142776217 × N. The five rows are cycles 1016, 1019, 1023, 1026 and 1030. UTC entries are rounded to the nearest minute. Use [joint posterior predictions](../checks/transit_predictions.csv) for uncertainty. A barycentric time cannot be read directly from an observatory clock.

The formal 95% midpoint intervals span approximately −7 to +9 minutes. On January 8, the separate pixel search puts the midpoint 14 minutes later and a box fit to the corrected TESS flux puts it 21 minutes later. Allow for that systematic shift, possible deviations from a fixed period and imperfect clock corrections. Keep the full baseline on both sides.

![Three predicted midpoints for 8 January at Cerro Tololo. Each bar assumes a 98-minute duration.](../checks/followup/figures/timing.png)

## Measurements that would change the conclusion

1. Keep both stars unsaturated and separable. Use simultaneous comparison stars and record UTC mid-exposure times, uncertainty, airmass, sky background, position, point-spread width and both raw and differential flux. A second band helps test a color-dependent eclipse. Preserve the original images and reduction choices.
2. Test the predicted time and shape before optimizing the midpoint. Check transit depth in multiple apertures. Share limits on the faint neighbor separately, including the assumed contamination from TOI-876. A null result with insufficient precision is inconclusive.
3. Seek repeatable dimming on TOI-876 with no deep eclipse on adjacent stars. A single good night on the neighbor can be informative. Several nights may be needed for the primary. For scale, at a two-minute cadence there are about 49 in-transit and 86 out-of-transit samples. With independent 1,000 ppm errors, the depth error would be about 179 ppm per night before scintillation, detrending and other correlated errors. Estimate those errors empirically.
4. Check the known 29.48-day signal as a separate object. If the shorter dip is confirmed, high angular resolution observations and additional spectra across the 717-day orbit can constrain the light contribution of Gaia-ASOI-00374. A dip in the unresolved primary image alone does not identify which component is transited.
5. Record outcomes including non-detections. Consult the data contributors before scientific use of the archival follow-up and report actual contributions, uncertainties and the use of AI.
