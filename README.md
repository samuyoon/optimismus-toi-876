# Optimismus

Every 2.143 Earth days, the light measured by NASA’s TESS satellite around **TIC 32497972** appears to dip by about **0.040%** for roughly **98 minutes**. We’re asking whether that pattern survives independent analysis and which star is dimming.

**The signal is unconfirmed.** A planet crossing the primary star could explain it. Nearby stars, unresolved companions, stellar variability, instrument effects and the way the search selected this target still need scrutiny. “Optimismus” is our informal name for the possible planet in the TOI-876 system. TOI-876.01 is a previously reported candidate with a different, 29.48-day period. No official designation or discovery priority is claimed for the shorter signal.

![TESS brightness measurements folded at the proposed period](Optimismus-TESS.png)

[One-page observing note](review/TOI-876-observation-note.pdf) · [Methods and limitations](METHODS.md) · [Reproduction guide](REPRODUCE.md) · [Data sources](sources/README.md)

## What the data show

| Measurement | Result |
| --- | --- |
| Initial search | 779 stars, with 469,255 trial periods for this target |
| Fitted period | 2.14277622 days |
| Reference midpoint | 2459221.60235 BJD TDB |
| Weighted depth across 90 predicted windows | 395.64 ± 49.19 parts per million |
| Without Sector 108, the deepest sector | 358.89 ± 49.35 parts per million |
| Sector 110 alone, using the earlier timing prediction | 275 ± 136 parts per million |

Of the 90 windows, 73 were dimmer than their local baseline. The quoted uncertainty on the combined depth accounts for scatter between windows. It does not account for searching many stars and periods. Sector 110 was a weak check. The planned data product was unavailable, so the analysis used a different extraction. That sector has already been examined.

If a planet crosses the primary star, the fitted radius would be about 1.22 Earth radii. The measurements do not establish its mass, composition or surface conditions.

## Check the measurements

With Python 3.10 or newer, run the following in a terminal.

```sh
git clone https://github.com/samuyoon/optimismus-toi-876.git
cd optimismus-toi-876
python3 verify.py
```

This offline check verifies file hashes and recomputes the depth from 22,754 selected measurements. For a hands-on comparison, open [the worksheet](worksheet/TOI-876-worksheet.html) locally after cloning. It contains eight original TESS light curves and runs in your browser. The [full calculation](REPRODUCE.md) also replays the period search, checks an inverted light curve and reconstructs the windows.

## What would change the interpretation?

1. **Independent recovery.** Start with the [original NASA products](review/tess_sources.csv). Try another reduction and a broad period search. Report competing peaks, non-detections and sensitivity to masking the known transit.
2. **Source location.** Can TIC 32497970, just 13.7 arcseconds away, explain the dip? The [finder chart and observing plan](followup/observing-note.md) describe a resolved test.
3. **New evidence or an earlier identification.** Check later observations against the timing prediction or link an earlier record of the same sky position and period.

[Submit a review on GitHub](https://github.com/samuyoon/optimismus-toi-876/issues/new?template=replication.md). Include the commit, data products, method, uncertainties and null results. Repeating the arithmetic alone cannot confirm a planet.

## Contributions and reuse

Samuel Yoon initiated the search. OpenAI Codex selected this signal, wrote and ran the analysis, produced the plots and drafted the materials. Independent human scientific review is pending.

The [MIT license](LICENSE) covers original software. Observational data and third-party materials retain their providers’ terms. See [credits and exclusions](sources/README.md). Cite the commit you used and credit NASA TESS, MAST and the relevant original teams.
