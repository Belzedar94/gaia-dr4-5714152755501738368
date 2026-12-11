"""Analysis of the DASCH light curves written by dasch_lightcurve.py.

0. Comparison stars whose DASCH median differs from their APASS B by more than 0.2 mag are dropped
   (blends or misidentifications).
1. Per-exposure zero point: every star's residual from its own median; the median comparison-star
   residual on an exposure (if at least 3 comparison stars are detected on it) is subtracted from all
   stars on that exposure.
2. Levels: the star's median DASCH magnitude (roughly B) is compared with three modern B levels:
   APASS DR9 (2010-2012, B = 14.17, the DASCH reference catalogue value), Gaia DR3 synthetic B
   (2014.6-2017.4) and the 2000-2003 bright level (DR3 B shifted by DR3 V minus the ASAS-3 2000-2003
   mean V; from dss_plates.json). The comparison stars' medians minus their APASS B show the
   calibration offset.
3. Excursions: the star's faintest points, as residuals from its median, against the scatter of the
   comparison stars within 0.6 mag of the star, and the fraction of their points at least as faint.
4. Non-detections: exposures on which the star is not detected although the local limiting magnitude
   is fainter than its median by at least 0.5 mag, and whether the comparison stars of similar
   brightness are detected on the same plate.
5. Trend: a weighted straight line through the star's points (1890-1989), with a bootstrap error, and
   the same for each comparison star; and the median of the 1970-1989 points (Damon series) minus the
   median of the 1890-1954 points, for the star and each comparison star.
6. Blending check: the summed B of Gaia DR3 neighbours within 20 and 45 arcsec, and the star's median DASCH centroid offset and image size against the comparison
   stars, and its median magnitude in each plate series.

Writes plates/dasch_lightcurve.csv (corrected photometry) and plates/dasch_results.json.
Run from the repository root:
    uv run --no-project -q --with astropy,numpy,scipy python plates/dasch_analysis.py
"""

import json
from pathlib import Path

import numpy as np
from astropy.table import Table

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(42)
APASS_B_TARGET = 14.17


def robust_sd(x):
    x = np.asarray(x, float)
    return float(1.4826 * np.median(np.abs(x - np.median(x))))


def wline(yr, m, e, nboot=2000):
    w = 1 / e**2
    A = np.c_[np.ones(yr.size), yr - 1940]
    sol = np.linalg.lstsq(A * np.sqrt(w)[:, None], m * np.sqrt(w), rcond=None)[0]
    boots = []
    for _ in range(nboot):
        k = RNG.integers(0, yr.size, yr.size)
        boots.append(np.linalg.lstsq(A[k] * np.sqrt(w[k])[:, None], m[k] * np.sqrt(w[k]), rcond=None)[0][1])
    return float(sol[1] * 100), float(np.std(boots) * 100)  # mag per century


def main():
    t = Table.read(HERE / "dasch_lightcurve_raw.csv")
    comps = Table.read(HERE / "dasch_comparison_stars.csv")
    dss = json.loads((HERE / "dss_plates.json").read_text())["target"]
    b_bright, b_dr3 = dss["bright_level"]["b"], dss["dr3_synthetic"]["b"]
    key = np.array([f"{s}{p}_{m}_{so}_{x}" for s, p, m, so, x in
                    zip(t["series"], t["platenum"], t["mosnum"], t["solnum"], t["expnum"])])
    mag = np.asarray(t["mag"], float)
    star = np.asarray(t["star"])
    is_t = np.asarray(t["is_target"]) == 1
    med = {s: float(np.median(mag[star == s])) for s in np.unique(star)}
    # drop comparison stars whose DASCH median is more than 0.2 mag from APASS B (blends, misidentified)
    bad = [r["name"] for r in comps if abs(med[r["name"]] - r["B"]) > 0.2]
    print("comparison stars dropped (|DASCH median - APASS B| > 0.2 mag):", bad)
    keep = ~np.isin(star, bad)
    t, mag, star, is_t, key = t[keep], mag[keep], star[keep], is_t[keep], key[keep]
    comps = comps[~np.isin(np.asarray(comps["name"]), bad)]
    res = mag - np.array([med[s] for s in star])
    zp, ncz = np.zeros(len(t)), np.zeros(len(t), int)
    for k in np.unique(key):
        on = key == k
        cr = res[on & ~is_t]
        if cr.size >= 3:
            zp[on], ncz[on] = np.median(cr), cr.size
    t["zp"], t["n_comp_on_exposure"] = np.round(zp, 3), ncz
    t["mag_corr"] = np.round(mag - zp, 3)
    t.write(HERE / "dasch_lightcurve.csv", overwrite=True)
    mc = mag - zp

    out = dict(n_rows_target_all=2199, comparison_dropped=bad)
    T = t[is_t]
    mt, et, yt = mc[is_t], np.asarray(T["mag_rms"], float), np.asarray(T["yr"], float)
    zp_ok = np.asarray(T["n_comp_on_exposure"]) >= 3
    out["target"] = dict(n_det=int(is_t.sum()), n_with_zp=int(zp_ok.sum()), yr_range=[round(float(yt.min()), 1),
                         round(float(yt.max()), 1)], median=round(float(np.median(mt)), 3),
                         median_err=round(1.2533 * robust_sd(mt) / np.sqrt(mt.size), 3),
                         median_uncorrected=round(med["APASS_J080230.0-191128"], 3),
                         median_zp_only=round(float(np.median(mt[zp_ok])), 3), robust_sd=round(robust_sd(mt), 3),
                         median_lim_mag=round(float(np.median(T["lim_mag"])), 2))
    # comparison stars: calibration offsets and scatter
    cres, crows, cmatch = [], [], []
    for r in comps:
        s = r["name"]
        on = star == s
        m = mc[on]
        cres.append(m - np.median(m))
        if abs(r["B"] - np.median(mt)) < 0.6:
            cmatch.append(m - np.median(m))
        crows.append(dict(name=s, apass_b=round(float(r["B"]), 2), apass_bv=round(float(r["BV"]), 2), n=int(on.sum()),
                          median=round(float(np.median(m)), 3), median_minus_apass=round(float(np.median(m) - r["B"]), 3),
                          robust_sd=round(robust_sd(m), 3), rms=round(float(np.std(m)), 3),
                          dra_median=round(float(np.median(t["dra_arcsec"][on])), 2),
                          ddec_median=round(float(np.median(t["ddec_arcsec"][on])), 2),
                          fwhm_median=round(float(np.median(t["fwhm_arcsec"][on])), 1)))
    cres = np.concatenate(cres)
    cmatch = np.concatenate(cmatch)
    n_match = int(sum(abs(c["apass_b"] - np.median(mt)) < 0.6 for c in crows))
    offs = np.array([c["median_minus_apass"] for c in crows])
    out["comparison"] = dict(stars=crows, n_points=int(cres.size), pooled_robust_sd=round(robust_sd(cres), 3),
                             pooled_rms=round(float(np.std(cres)), 3),
                             median_minus_apass_mean=round(float(np.mean(offs)), 3),
                             median_minus_apass_sd=round(float(np.std(offs)), 3),
                             n_matched_stars=n_match, matched_n_points=int(cmatch.size),
                             matched_robust_sd=round(robust_sd(cmatch), 3), matched_rms=round(float(np.std(cmatch)), 3))
    sd_c = robust_sd(cmatch)
    cres = cmatch  # excursion statistics use the comparison stars within 0.6 mag of the star
    # levels
    lev = dict(apass_2010_2012=APASS_B_TARGET, gaia_dr3_synthetic=b_dr3, bright_2000_2003=b_bright)
    cal = float(np.mean(offs))
    out["levels"] = {k: dict(B=v, dasch_minus_level=round(float(np.median(mt)) - v, 3),
                             dasch_minus_level_calcorr=round(float(np.median(mt)) - cal - v, 3)) for k, v in lev.items()}
    # by decade
    dec = []
    for d in range(1880, 1990, 10):
        s = (yt >= d) & (yt < d + 10)
        if s.sum():
            dec.append(dict(decade=d, n=int(s.sum()), median=round(float(np.median(mt[s])), 3),
                            err=round(1.2533 * max(robust_sd(mt[s]), sd_c) / np.sqrt(s.sum()), 3)))
    out["target"]["by_decade"] = dec
    # by series
    ser = np.asarray(T["series"])
    out["target"]["by_series"] = {s: dict(n=int((ser == s).sum()), median=round(float(np.median(mt[ser == s])), 3),
                                          fwhm_median=round(float(np.median(T["fwhm_arcsec"][ser == s])), 1))
                                  for s in np.unique(ser) if (ser == s).sum() >= 3}
    cser = np.asarray(t["series"])
    out["comparison"]["median_minus_apass_by_series"] = {
        s: round(float(np.median([np.median(mc[(star == c["name"]) & (cser == s)]) - c["apass_b"]
                                  for c in crows if ((star == c["name"]) & (cser == s)).sum()])), 3)
        for s in out["target"]["by_series"]}
    # blending check
    out["target"]["dra_median"] = round(float(np.median(T["dra_arcsec"])), 2)
    out["target"]["ddec_median"] = round(float(np.median(T["ddec_arcsec"])), 2)
    out["target"]["fwhm_median"] = round(float(np.median(T["fwhm_arcsec"])), 1)
    # excursions
    rt = mt - np.median(mt)
    o = np.argsort(-rt)
    out["excursions"] = [dict(yr=round(float(yt[k]), 3), series=str(ser[k]), plate=int(T["platenum"][k]),
                              resid=round(float(rt[k]), 3), mag_rms=round(float(et[k]), 3),
                              lim_mag=round(float(T["lim_mag"][k]), 2), n_comp_on_exposure=int(T["n_comp_on_exposure"][k]),
                              sigma_vs_comp_scatter=round(float(rt[k] / sd_c), 1),
                              frac_comp_points_as_faint=round(float(np.mean(cres >= rt[k])), 4))
                         for k in o[:8]]
    out["fraction_fainter_than"] = {f"{x:.1f}": dict(target=round(float(np.mean(rt >= x)), 4),
                                                     comparison=round(float(np.mean(cres >= x)), 4))
                                    for x in (0.2, 0.3, 0.5)}
    out["fraction_brighter_than"] = {f"{x:.1f}": dict(target=round(float(np.mean(rt <= -x)), 4),
                                                      comparison=round(float(np.mean(cres <= -x)), 4))
                                     for x in (0.2, 0.3, 0.5)}
    # non-detections that should have been detections
    nd = Table.read(HERE / "dasch_target_nondetections.csv")
    deep = np.asarray(nd["limiting_mag_local"] > np.median(mt) + 0.5)
    plate_id = np.array([f"{a}{b}" for a, b in zip(t["series"], t["platenum"])])
    bright = [c["name"] for c in crows if abs(c["apass_b"] - np.median(mt)) < 0.6]
    n_bright_det = [int(len(set(star[(plate_id == f"{r['series']}{r['platenum']}")]) & set(bright)))
                    for r in nd[deep]]
    out["nondetections"] = dict(n=len(nd), n_lim_fainter_than_median_plus_0p5=int(deep.sum()),
                                lim_mag_max=round(float(np.max(nd["limiting_mag_local"])), 2),
                                lim_mag_median=round(float(np.median(nd["limiting_mag_local"])), 2),
                                deep=[dict(yr=round(float(r["yr"]), 3), series=str(r["series"]), plate=int(r["platenum"]),
                                           lim=round(float(r["limiting_mag_local"]), 2), n_matched_comps_detected=n)
                                      for r, n in zip(nd[deep], n_bright_det)],
                                n_matched_comps=len(bright),
                                n_deep_with_no_matched_comp_detected=int(sum(n == 0 for n in n_bright_det)),
                                n_deep_with_ge3_matched_comps_detected=int(sum(n >= 3 for n in n_bright_det)))
    # trends
    e_eff = np.hypot(et, 0.05)
    slope, slope_err = wline(yt, mt, e_eff)
    cs = []
    for c in crows:
        on = star == c["name"]
        if on.sum() >= 30 and np.ptp(t["yr"][on]) > 40:
            s_, se_ = wline(np.asarray(t["yr"][on], float), mc[on], np.hypot(np.asarray(t["mag_rms"][on], float), 0.05))
            cs.append(dict(name=c["name"], slope=round(s_, 3), err=round(se_, 3)))
    late = yt >= 1950
    # 1970-1989 (Damon series) minus 1890-1955, for the star and for each comparison star
    def late_early(y, m):
        a, b = m[(y >= 1970)], m[(y < 1955)]
        if a.size < 5 or b.size < 5:
            return None
        return round(float(np.median(a) - np.median(b)), 3), round(float(1.2533 * np.hypot(
            robust_sd(a) / np.sqrt(a.size), robust_sd(b) / np.sqrt(b.size))), 3), int(a.size)
    le_t = late_early(yt, mt)
    le_c = []
    for c in crows:
        on = star == c["name"]
        r = late_early(np.asarray(t["yr"][on], float), mc[on])
        if r:
            le_c.append(dict(name=c["name"], apass_b=c["apass_b"], diff=r[0], err=r[1], n_late=r[2]))
    cslopes = np.array([c["slope"] for c in cs])
    cdiff = np.array([c["diff"] for c in le_c])
    out["trend"] = dict(target_mag_per_century=round(slope, 3), target_err=round(slope_err, 3),
                        comparison=cs, comparison_sd=round(float(np.std(cslopes)), 3),
                        comparison_median_abs=round(float(np.median(np.abs(cslopes))), 3),
                        n_comparison_abs_slope_ge_target=int((np.abs(cslopes) >= abs(slope)).sum()),
                        late_minus_early_target=dict(diff=le_t[0], err=le_t[1], n_late=le_t[2]),
                        late_minus_early_comparison=le_c,
                        late_minus_early_comparison_mean=round(float(np.mean(cdiff)), 3),
                        late_minus_early_comparison_sd=round(float(np.std(cdiff)), 3),
                        target_1950_1989_median=round(float(np.median(mt[late])), 3), n_1950_1989=int(late.sum()),
                        target_pre1950_median=round(float(np.median(mt[~late])), 3), n_pre1950=int((~late).sum()))
    # light of the Gaia DR3 neighbours (synthetic B; G + 1.0 where there is no XP spectrum) within 20 and 45 arcsec
    from astropy.coordinates import SkyCoord
    g = Table.read(HERE / "dss" / "gaia_dr3_gspc.ecsv")
    f = lambda k: np.asarray(g[k].filled(np.nan) if hasattr(g[k], "filled") else g[k], float)
    sep = SkyCoord(f("ra"), f("dec"), unit="deg").separation(SkyCoord(120.6248, -19.1912, unit="deg")).arcsec
    bn = np.where(np.isfinite(f("b_jkc_mag")), f("b_jkc_mag"), f("gmag") + 1.0)
    out["neighbours"] = {}
    for rad in (20, 45):
        s_ = (sep > 1) & (sep < rad)
        bsum = float(-2.5 * np.log10(np.sum(10 ** (-0.4 * bn[s_]))))
        out["neighbours"][f"{rad}arcsec"] = dict(n=int(s_.sum()), B_total=round(bsum, 2),
                                                 blend_brightening_at_dasch_median=round(float(
                                                     2.5 * np.log10(1 + 10 ** (-0.4 * (bsum - np.median(mt))))), 3))
    (HERE / "dasch_results.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k not in ("comparison",)}, indent=1)[:6000])
    print(json.dumps(out["comparison"], indent=1)[:4000])


if __name__ == "__main__":
    main()
