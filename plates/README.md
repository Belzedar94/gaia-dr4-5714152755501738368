# Gaia DR4 5714152755501738368 on archival plates, 1890-1995

This folder measures the star on the Harvard (DASCH) plates from 1890 to 1989 and on the five DSS plates (POSS-I and UK Schmidt) from 1954 to 1995. It asks two questions: how bright was the star before 2004, and did it dim earlier?

**Short answer.** From 1890 to 1954 the star held steady near B = 12.7; the median of all 249 DASCH plates is B = 12.69. That is 0.91 mag brighter than the 2000-2003 ASAS-3 level that the main analysis treats as the bright state. It is also 0.64 mag brighter than the latest ZTF level (2025). The plates show the fading began before 2000. DASCH and the DSS both find the star 0.2-0.8 mag fainter in 1979-1995 than in 1890-1954. The 2004 step and the 2010-2016 minimum are later stages of a decline that had already started by 1979.

![Century light curve](century_lightcurve.png)

Top: the DASCH plates (grey; black squares are decade medians), the DSS plates and the modern data. All are on a B scale, or a B-equivalent scale for other bands. The dashed line is the DASCH median and the green dotted line is the 2000-2003 ASAS-3 level. Bottom left: the star's DASCH residuals from its own median, against those of the 7 comparison stars within 0.6 mag of it. Bottom right: the median of the 1970-1989 plates minus that of the 1890-1954 plates, for the star and for each comparison star.

## DASCH (Harvard plates, 1890-1989)

**Data.** The DASCH light curve has 2,199 rows. After daschlab's standard AFLAGS rejections, `local_bin_reject_flag` = 0 and `magcal_magdep_rms` < 0.5 mag, 249 detections remain, from 1890.2 to 1989.2. Most of the other rows are plates whose local limit is brighter than the star; their median limit is B = 11.99. The magnitudes are `magcal_magdep`, calibrated to APASS B. The detections have a median local limiting magnitude of 14.82, so the star sits about 2 mag above the limit on a typical plate. Coverage is dense from 1890 to 1954 (210 points before 1950). Plates stop in 1954 (the Harvard plate gap) and resume in 1971-1989 with 25 points, almost all from the Damon (`dsb`) series.

**Comparison stars.** There are 16 isolated APASS stars within 20′, with B = 12.2-14.4 and B-V = 0.72-1.39. Two are dropped because their DASCH median differs from APASS B by more than 0.2 mag (blends). For the other 14, DASCH median minus APASS B is +0.004 ± 0.065 mag (mean ± s.d.), so the calibration is sound at this brightness and colour. On each exposure, the median residual of the comparison stars is subtracted from every star (216 of the star's 249 points have at least 3 comparison stars on the same exposure). The 7 comparison stars within 0.6 mag of the star have a robust scatter of 0.114 mag per point.

### Pre-2004 level

| Reference | B | DASCH median minus reference (mag) |
|---|---|---|
| DASCH median, 1890-1989 (249 plates) | 12.687 ± 0.017 | — |
| 2000-2003 level: ASAS-3 V = 12.601 ± 0.005 (205 epochs) + (B-V)<sub>DR3</sub> = 0.994 | 13.595 | **−0.91 ± 0.07** |
| ZTF g, 2025.1 (B-equivalent) | 13.32 | −0.64 ± 0.07 |
| Gaia DR3 synthetic B (2014.6-2017.4) | 13.963 | −1.28 |
| APASS DR9 (2010-2012) | 14.17 | −1.48 |

Negative means the star was brighter on the plates. The ± 0.07 combines the median's error (0.017) with the 0.065 mag scatter of the comparison stars' DASCH-minus-APASS offsets.

The modern bands are put on a B scale with the star's own colour (`modern_baseline.py`). ASAS-3 V uses the Gaia DR3 synthetic B-V. ZTF g and i use B - g<sub>PS1</sub> = 0.729 and B - i<sub>PS1</sub> = 2.007. These are fits to 124 and 207 field stars of similar BP-RP, with scatters of 0.021 and 0.031 mag. The dimming is nearly grey, so a colour change should move these values by only about 10 per cent of the dimming depth.

**Decade medians** (B, error from the scatter, floored at the comparison scatter):

| 1890s | 1900s | 1920s | 1930s | 1940s | 1950-54 | 1970s | 1980s |
|---|---|---|---|---|---|---|---|
| 12.57 ± 0.05 (7) | 12.71 ± 0.04 (11) | 12.59 ± 0.04 (32) | 12.67 ± 0.03 (76) | 12.70 ± 0.03 (84) | 12.64 ± 0.09 (14) | 13.02 ± 0.19 (4) | 12.85 ± 0.04 (21) |

### Did it dim earlier?

- **Long-term trend.** The 1970-1989 median minus the 1890-1954 median is +0.185 ± 0.048 mag (fainter). For the 7 comparison stars within 0.6 mag of the star, the same difference lies between −0.06 and +0.12 mag. A straight line through all 249 points gives +0.23 ± 0.05 mag per century. However, the comparison stars' slopes scatter by 0.26 mag per century (median |slope| 0.08), and 3 of 14 are as steep. So the DASCH trend alone is suggestive, not conclusive. It rests on the Damon plates, and the late fading is clearer in the DSS (below).
- **Late 1970s.** The three Damon plates from 1979 put the star at B = 13.18, 13.25 and 12.85. The DSS SERC-J plate of 1979 Mar 27 gives B = 13.39 ± 0.08. The DASCH 1980s median is 12.85 ± 0.04.
- **Deepest single-plate excursions.** The faintest point is 0.95 mag below the median (1948.25, plate am26718). That is 8.3 times the comparison scatter, but 0.27 per cent of the comparison-star points are as faint, so about 0.7 such points are expected among 249. The next ones (+0.71 in 1944.9, +0.65 in 1932.2) are single plates, each next to normal plates. Of the star's points, 2.8 per cent are 0.5 mag or more faint, against 1.3 per cent for the comparison stars. This is a mild excess, and the faint points are scattered single plates, not a sustained dip.
- **Non-detections.** On 27 plates the star is not detected although the local limit is at least 0.5 mag fainter than its median (limits 13.2-14.05). On 13 of them none of the 7 similar comparison stars is detected either. On only 3 are three or more detected, and those limits (13.27-13.58) are only 0.6-0.9 mag below the star. They do not show a dimming.

### Blending

The star has Gaia DR3 neighbours at 14.6″ (G = 15.6) and 19.5″ (G = 14.8). The neighbours within 20″ sum to B = 15.33 and those within 45″ to B = 14.42. On fully blended plates they would brighten the DASCH value by 0.09 and 0.20 mag. That is far less than the 0.91 mag offset. Two checks agree. The Bruce (`a`) plates have 13″ images that separate the neighbours, and they give a median of 12.72 (5 plates). The 8″ aperture on the POSS-I O plate gives 12.71. ASAS-3, with its 15″ pixels, includes the neighbours, so the 2000-2003 level, if anything, overstates the star's brightness.

## DSS plates (1954-1995)

There are five distinct plates; `phase2_gsc1` and `phase2_gsc2` repeat SERC-J and AAO-SES. The DSS has no Quick-V plate here. The star is saturated on every plate: its peak reaches 95-97 per cent of the plate maximum. The adopted photometry therefore uses a 12″ aperture with a 30-45″ background annulus. The calibration is a local linear fit on isolated Gaia DR3 stars within 1.5 mag of the star's plate magnitude, with a BP-RP colour term. The comparison magnitudes are Gaia DR3 synthetic Johnson B and Cousins R and I. The error is the comparison stars' leave-one-out scatter.

| Plate | ID | Date | Band | Plate mag | 8″ / 16″ checks | Δ vs 2000-03 level | B-equiv. |
|---|---|---|---|---|---|---|---|
| POSS-I E | E1010 | 1954 Mar 26 | R | 11.08 ± 0.14 | 11.02 / 10.83 | +0.90 | 12.69 |
| POSS-I O | O1010 | 1954 Mar 26 | B | 12.62 ± 0.16 | 12.71 / 12.36 | +0.97 | 12.62 |
| SERC-I | I4786 | 1979 Jan 20 | I | 11.02 ± 0.11 | 10.98 / 10.74 | +0.27 | 13.33 |
| SERC-J | J4894 | 1979 Mar 27 | B | 13.39 ± 0.08 | 13.34 / 13.17 | +0.21 | 13.39 |
| AAO-SES R | OR16501 | 1995 Feb 3 | R | 11.50 ± 0.10 | 11.53 / 11.32 | +0.48 | 13.11 |

Δ is the 2000-2003 level minus the plate magnitude. A positive Δ means the star was brighter than in 2000-2003. The 2000-2003 level in each band is Gaia DR3 synthetic photometry shifted by DR3 V minus the ASAS-3 2000-2003 V (0.368 mag). The B-equivalent column adds the star's DR3 colour.

- **1954: B 12.62 and R 11.08.** This agrees with the DASCH level (12.69) independently, from different plates and a different calibration (Gaia rather than APASS).
- **1979: 0.77 mag fainter in B than in 1954.** The SERC-I plate, converted to B, agrees (13.33). The 1979 plates are measured with the same method as the 1954 plates.
- **1995: R 0.42 mag fainter than in 1954, but 0.48 mag brighter than in 2000-2003.**
- **Caveats.** The 16″ aperture takes in the 14.6″ and 19.5″ neighbours and reads 0.2-0.3 mag brighter. The 8″ aperture excludes them and agrees with the 12″ result to within 0.09 mag. On these saturated plates, stars with close neighbours (within 15″) read too bright. The star's neighbours lie outside 14″, so the effect is smaller for it, but the absolute DSS levels carry systematics of a few tenths of a magnitude. The plate-to-plate changes come from the same method and are more secure.

## What the plates can and cannot detect

- The DASCH detections reach about 2 mag below the star, so a fade of up to about 1.5 mag would still be detected on typical plates. However, there are only 25 plates after 1955, and none from 1955 to 1970 or after 1989. The DSS adds 3 epochs between 1979 and 1995.
- The plates cannot resolve a step like the 2004 one (0.25 mag within a year) after 1955. They can show the average level per decade and a steady century-long baseline before 1955.
- DASCH is photographic B. The DSS R and I plates and the modern V, g and i data are converted to B with the star's Gaia DR3 colour. This assumes grey dimming, as the main analysis found for 2014-2019.

## Files

- `dasch_lightcurve.py` opens the daschlab session in `dasch/` (git-ignored; the DASCH light curves are not committed). It selects the comparison stars and writes `dasch_lightcurve_raw.csv`, `dasch_comparison_stars.csv` and `dasch_target_nondetections.csv`.
- `dss_plates.py` fetches the DSS cutouts and the Gaia DR3 field into `dss/` (git-ignored; the DSS images are licensed CC BY-NC-SA 4.0) and writes `dss_plates.json`.
- `modern_baseline.py` writes `modern_b_equivalent.csv` and `modern_baseline.json`.
- `dasch_analysis.py` writes `dasch_lightcurve.csv` (with the per-exposure zero points) and `dasch_results.json`.
- `make_century_figure.py` writes `century_lightcurve.png`.

Run from the repository root, in this order:

```bash
uv run --no-project -q --with daschlab,psutil python plates/dasch_lightcurve.py
uv run --no-project -q --with astroquery,astropy,photutils,numpy,requests,scipy python plates/dss_plates.py
uv run --no-project -q --with astroquery,astropy,numpy,scipy,requests python plates/modern_baseline.py
uv run --no-project -q --with astropy,numpy,scipy python plates/dasch_analysis.py
uv run --no-project -q --with numpy,matplotlib,astropy python plates/make_century_figure.py
```

DASCH: Grindlay et al., Harvard College Observatory; `daschlab` 1.1.0. DSS: STScI Digitized Sky Survey (POSS-I by Caltech/Palomar; UK Schmidt plates by the UK Schmidt Telescope and the Anglo-Australian Observatory).
