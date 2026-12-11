"""DASCH (Harvard plates) light curve of Gaia DR4 5714152755501738368 and of comparison stars.

Opens a daschlab session in plates/dasch/ (not committed), takes the APASS reference catalogue around
the star, and downloads the DASCH light curve of the star and of comparison stars of similar brightness
and colour. Comparison stars: isolated APASS
stars within 20 arcmin with B = 12.0-15.0, B-V = 0.70-1.40 and at least 200 DASCH
matches; the 16 with the most matches are used (COMP below). The magnitudes are DASCH
`magcal_magdep` (calibrated to APASS B, so roughly B / photographic).

Cleaning (the same for every star):
- daschlab's standard rejections (AFLAGS: high background, large ISO or local-smooth rms, close to the
  limiting magnitude, unknown bin radius);
- `local_bin_reject_flag` = 0 and `magcal_magdep_rms` < 0.5 mag;
- detections only (finite `magcal_magdep`).

Per-exposure zero point. For each exposure the median residual of the comparison stars detected on it
(each star's residual from its own median) is subtracted from every star. Exposures with fewer than 3
comparison stars keep no correction and are flagged.

Writes plates/dasch_lightcurve.csv (target and comparison detections) and plates/dasch_exposures.csv.
Run from the repository root:
    uv run --no-project -q --with daschlab python plates/dasch_lightcurve.py
"""

import os
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.table import Table

HERE = Path(__file__).resolve().parent
RA, DEC = 120.6248, -19.1912
COMP = dict(mag=(12.0, 15.0), color=(0.70, 1.40), max_sep_arcmin=20.0, min_matches=200, n_max=16,
            iso_arcsec=30.0, iso_dmag=3.0)


def col(t, name):
    c = t[name]
    return np.asarray(c.filled(np.nan) if hasattr(c, "filled") else c, float)


def clean(lc):
    lc.apply_standard_rejections()
    t = lc.drop.rejected(verbose=False)
    keep = np.isfinite(col(t, "magcal_magdep")) & (col(t, "magcal_magdep_rms") < 0.5)
    keep &= np.asarray(t["local_bin_reject_flag"]) == 0
    return t[keep]


def main():
    import daschlab
    try:
        import psutil
        psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    except Exception:
        pass
    os.chdir(HERE)
    sess = daschlab.open_session("dasch")
    sess.select_target(coords=SkyCoord(RA, DEC, unit="deg"))
    sess.select_refcat("apass")
    rc = sess.refcat()
    pos = rc["pos"]
    target = SkyCoord(RA, DEC, unit="deg")
    sep = pos.separation(target).arcmin
    mag, color, nm = col(rc, "stdmag"), col(rc, "color"), np.asarray(rc["num_matches"])
    assert sep[0] * 60 < 2, "row 0 is not the target"
    print(f"target refcat row 0: {rc['ref_text'][0]}, sep {sep[0] * 60:.1f} arcsec, B {mag[0]}, B-V {color[0]}")
    # isolation: no refcat star within iso_arcsec brighter than (mag + iso_dmag)
    idx1, idx2, _, _ = pos.search_around_sky(pos, COMP["iso_arcsec"] / 3600 * pos.ra.unit)
    iso = np.ones(len(rc), bool)
    for a, b in zip(idx1, idx2):
        if a != b and np.isfinite(mag[b]) and mag[b] < mag[a] + COMP["iso_dmag"]:
            iso[a] = False
    ok = (mag > COMP["mag"][0]) & (mag < COMP["mag"][1]) & (color > COMP["color"][0]) & (color < COMP["color"][1])
    ok &= (sep < COMP["max_sep_arcmin"]) & (nm >= COMP["min_matches"]) & iso
    ok[0] = False
    cand = np.where(ok)[0]
    cand = cand[np.argsort(-nm[cand])][: COMP["n_max"]]
    print(f"target isolated: {iso[0]}; {ok.sum()} comparison candidates, using {len(cand)}")

    rows, comps = [], []
    for i in [0, *cand]:
        lc = sess.lightcurve(int(i))
        t = clean(lc)
        name = str(rc["ref_text"][i])
        is_t = i == 0
        if not is_t:
            comps.append(dict(name=name, refcat_row=int(i), B=float(mag[i]), BV=float(color[i]),
                              sep_arcmin=round(float(sep[i]), 2), n_det=len(t)))
        print(f"{name}: {len(lc)} rows, {len(t)} clean detections; B {mag[i]:.2f}, B-V {color[i]:.2f}, "
              f"sep {sep[i]:.1f} arcmin")
        yr = t["time"].decimalyear
        jd = t["time"].jd
        mg, mr, lm = col(t, "magcal_magdep"), col(t, "magcal_magdep_rms"), col(t, "limiting_mag_local")
        ser = [str(v) for v in t["series"]]
        cra, cde = col(t, "catalog_ra"), col(t, "catalog_dec")
        dra = (t["pos"].ra.deg - cra) * np.cos(np.radians(cde)) * 3600
        dde = (t["pos"].dec.deg - cde) * 3600
        fwhm = col(t, "fwhm_world") * 3600
        ints = {k: np.asarray(t[k], int) for k in ("platenum", "mosnum", "solnum", "expnum")}
        for k in range(len(t)):
            rows.append((name, int(is_t), float(jd[k]), float(yr[k]), ser[k], ints["platenum"][k],
                         ints["mosnum"][k], ints["solnum"][k], ints["expnum"][k], mg[k], mr[k], lm[k],
                         round(float(dra[k]), 2), round(float(dde[k]), 2), round(float(fwhm[k]), 1)))
        if is_t:  # also keep the target's non-detections with their limiting magnitudes
            lc.apply_standard_rejections()
            nd = lc.drop.rejected(verbose=False)
            nd = nd[~np.isfinite(col(nd, "magcal_magdep")) & np.isfinite(col(nd, "limiting_mag_local"))]
            Table(dict(jd=nd["time"].jd, yr=nd["time"].decimalyear,
                       series=[str(s) for s in nd["series"]], platenum=np.asarray(nd["platenum"], int),
                       limiting_mag_local=col(nd, "limiting_mag_local"))).write(
                HERE / "dasch_target_nondetections.csv", overwrite=True)
            print(f"target non-detections with a limiting magnitude: {len(nd)}")
    t = Table(rows=rows, names=("star", "is_target", "jd", "yr", "series", "platenum", "mosnum", "solnum",
                                "expnum", "mag", "mag_rms", "lim_mag", "dra_arcsec", "ddec_arcsec",
                                "fwhm_arcsec"))
    t.write(HERE / "dasch_lightcurve_raw.csv", overwrite=True)
    Table(comps).write(HERE / "dasch_comparison_stars.csv", overwrite=True)


if __name__ == "__main__":
    main()
