"""Brightness of Gaia DR4 5714152755501738368 on the POSS-I and UK Schmidt plates in the DSS (1954-1995).

Adapted from the POSS-plate check for Gaia DR4 728670102601913728
(https://github.com/Belzedar94/gaia-dr4-728670102601913728/pull/6).

Fetches 20 arcmin cutouts of every Digitized Sky Survey plate that covers the star from the STScI DSS
server into plates/dss/ (not committed: the DSS images are licensed CC BY-NC-SA 4.0). The distinct
plates are POSS-I O and E (1954 Mar 26), SERC-J and SERC-I (1979) and AAO-SES R (1995). The
phase2_gsc1 and phase2_gsc2 products repeat SERC-J and AAO-SES and are not counted twice. The DSS has
no Quick-V plate here.

Photometry. The star (G ~ 12.5) is saturated on every plate, so the photometry follows the method used
for saturated stars: a large aperture (adopted radius 12 arcsec, checks at 8 and 16 arcsec; background
is the median in a 30-45 arcsec annulus) and a local linear calibration on comparison stars within
1.5 mag of the star's plate magnitude (the window is re-centred until it settles), with a linear
colour term. The comparison magnitudes are Gaia DR3 synthetic
photometry from the XP spectra (gaiadr3.synthetic_photometry_gspc): Johnson B for the blue plates
(O, J), Cousins R for the red plates (E, R) and Cousins I for SERC-I. The colour is Gaia BP-RP.
Comparison stars are isolated (no Gaia DR3 source within 15 arcsec brighter than 4 mag fainter than
the star). The error is the scatter of the comparison stars' leave-one-out residuals.

Reference levels. The plate magnitude is compared with two modern levels in the same band:
- the Gaia DR3 level (the target's synthetic magnitude; DR3 averages 2014.6-2017.4, near the
  2014 minimum of the dimming);
- the 2000-2003 bright level, which is the DR3 level shifted by the V-band difference between DR3
  synthetic V and the ASAS-3 2000-2003 mean (V = 12.598 +/- 0.005, from this repository's
  data/asas3_gradeA_vband.csv). The dimming is nearly grey, so the same shift is applied in B, R and I.
dmag = reference minus plate magnitude; negative means the star was fainter on the plate.

Writes plates/dss_plates.json. Run from the repository root:
    uv run --no-project -q --with astroquery,astropy,photutils,numpy,requests,scipy python plates/dss_plates.py
"""

import json
import time
from pathlib import Path

import astropy.units as u
import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.wcs import WCS
from photutils.aperture import CircularAnnulus, CircularAperture, aperture_photometry

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DSS = HERE / "dss"
SOURCE_ID = 5714152755501738368
RA, DEC = 120.6248, -19.1912
SIZE_ARCMIN = 20
# DSS survey -> (plate series, synthetic band)
SURVEYS = {
    "poss1_blue": ("POSS-I O", "b"),
    "poss1_red": ("POSS-I E", "r"),
    "quickv": ("Quick V", "v"),
    "poss2ukstu_blue": ("SERC-J", "b"),
    "poss2ukstu_red": ("AAO-SES R", "r"),
    "poss2ukstu_ir": ("SERC-I", "i"),
    "phase2_gsc1": (None, None),
    "phase2_gsc2": (None, None),
}
APERTURES = (12.0, 8.0, 16.0)  # arcsec; the first is adopted
ANNULUS = (30.0, 45.0)


def fetch():
    DSS.mkdir(exist_ok=True)
    for name in SURVEYS:
        out = DSS / f"{name}.fits"
        if out.exists():
            continue
        for attempt in range(4):
            try:
                r = requests.get("https://archive.stsci.edu/cgi-bin/dss_search", timeout=300, params=dict(
                    v=name, r=f"{RA}", d=f"{DEC}", e="J2000", h=SIZE_ARCMIN, w=SIZE_ARCMIN, f="fits"))
                r.raise_for_status()
                break
            except requests.RequestException:
                time.sleep(5 * (attempt + 1))
        if r.content[:6] != b"SIMPLE":
            print(f"{name}: no FITS returned")
            continue
        out.write_bytes(r.content)


def header_info(name):
    h = fits.open(DSS / f"{name}.fits")[0].header
    return (h["DATE-OBS"], str(h.get("PLATEID", "")).strip(), str(h.get("PLTLABEL", "")).strip(),
            str(h.get("SURVEY", "")).strip(), str(h.get("EMULSION", "")).strip(), str(h.get("FILTER", "")).strip(),
            float(h.get("EXPOSURE", np.nan)))


def mid_time(name):
    """Mid-exposure UT. POSS-I: DATE-OBS clock is the start in decimal hours; UK Schmidt: mid-exposure hh:mm."""
    dobs, _, _, survey, _, _, exp = header_info(name)
    hh, mm = (int(x) for x in dobs[11:16].split(":"))
    jd0 = Time(dobs[:10], scale="utc").jd
    if survey.startswith("POSSI-"):
        return Time(jd0 + (hh + mm / 100) / 24 + exp / 2 / 1440, format="jd")
    return Time(jd0 + (hh + mm / 60) / 24, format="jd")


def plates():
    seen, out = set(), {}
    for name, (series, band) in SURVEYS.items():
        if not (DSS / f"{name}.fits").exists():
            continue
        dobs, pid, label, survey, emul, filt, exp = header_info(name)
        print(f"{name:16s} {dobs} plate {pid} {label} survey {survey} emulsion {emul} filter {filt} exp {exp} min")
        if (pid, dobs[:10]) in seen or series is None:
            continue
        seen.add((pid, dobs[:10]))
        out[name] = (series, band)
    return dict(sorted(out.items(), key=lambda kv: mid_time(kv[0]).jd))


def gaia_field():
    cache = DSS / "gaia_dr3_gspc.ecsv"
    if not cache.exists():
        from astroquery.gaia import Gaia
        Gaia.ROW_LIMIT = -1
        q = f"""SELECT g.source_id, g.ra, g.dec, g.phot_g_mean_mag AS gmag, g.bp_rp,
                   s.b_jkc_mag, s.v_jkc_mag, s.r_jkc_mag, s.i_jkc_mag
            FROM gaiadr3.gaia_source AS g
            LEFT OUTER JOIN gaiadr3.synthetic_photometry_gspc AS s ON s.source_id = g.source_id
            WHERE 1=CONTAINS(POINT(g.ra, g.dec), CIRCLE({RA}, {DEC}, 0.2)) AND g.phot_g_mean_mag < 20"""
        Gaia.launch_job_async(q).get_results().write(cache, overwrite=True)
    t = Table.read(cache)
    f = lambda c: np.asarray(t[c].filled(np.nan) if hasattr(t[c], "filled") else t[c], float)
    mags = {b: f(f"{b}_jkc_mag") for b in "bvri"}
    return t, SkyCoord(f("ra"), f("dec"), unit="deg"), f("gmag"), f("bp_rp"), mags


def background(img, annulus):
    out = []
    for mk in annulus.to_mask():
        v = mk.multiply(img)
        out.append(np.nan if v is None else np.median(v[mk.data > 0]))
    return np.array(out)


def phot_plate(img, w, c, mag, colr, it, iso, rarc):
    """Calibrated plate magnitude of the star. The comparison window (+/- 1.5 mag) is centred first on
    the star's catalogue magnitude, then re-centred on its plate magnitude until it settles."""
    centre = mag[it]
    for _ in range(5):
        r = _phot(img, w, c, mag, colr, it, iso, rarc, centre)
        if abs(r["plate_mag"] - centre) < 0.05:
            break
        centre = r["plate_mag"]
    r["window_centre"] = round(float(centre), 3)
    return r


def _phot(img, w, c, mag, colr, it, iso, rarc, centre):
    x, y = w.world_to_pixel(c)
    pix = abs(w.proj_plane_pixel_scales()[0].to(u.arcsec).value)
    edge = ANNULUS[1] / pix + 2
    inside = (x > edge) & (y > edge) & (x < img.shape[1] - edge) & (y < img.shape[0] - edge)
    pos = np.c_[x, y]
    ap, an = CircularAperture(pos, rarc / pix), CircularAnnulus(pos, ANNULUS[0] / pix, ANNULUS[1] / pix)
    flux = np.asarray(aperture_photometry(img, ap)["aperture_sum"]) - background(img, an) * ap.area
    m = -2.5 * np.log10(np.clip(flux, 1e-3, None))
    good = inside & iso & np.isfinite(mag) & np.isfinite(colr) & (flux > 0)
    good[it] = False
    design = lambda mm, cc: np.c_[np.ones(np.size(mm)), mm, cc]
    sel = good & (np.abs(mag - centre) < 1.5)
    for _ in range(6):
        coef, *_ = np.linalg.lstsq(design(m[sel], colr[sel]), mag[sel], rcond=None)
        res = mag - design(m, colr) @ coef
        sel &= np.abs(res) < 3 * max(1.4826 * np.median(np.abs(res[sel])), 0.03)
    plate_mag = float((design(np.array([m[it]]), np.array([colr[it]])) @ coef)[0])
    loo = []
    for k in np.where(sel)[0]:
        s2 = sel.copy()
        s2[k] = False
        cf, *_ = np.linalg.lstsq(design(m[s2], colr[s2]), mag[s2], rcond=None)
        loo.append(mag[k] - (design(np.array([m[k]]), np.array([colr[k]])) @ cf)[0])
    loo = np.array(loo)
    return dict(plate_mag=round(plate_mag, 3), err=round(float(np.std(loo)), 3), n_comp=int(sel.sum()),
                slope=round(float(coef[1]), 2), colour_coef=round(float(coef[2]), 3), pix=pix,
                loo_resid=[round(float(v), 3) for v in loo])


def main():
    fetch()
    use = plates()
    t, c, g, bprp, mags = gaia_field()
    it = int(np.argmin(c.separation(SkyCoord(RA, DEC, unit="deg"))))
    assert int(t["source_id"][it]) == SOURCE_ID
    iso = np.ones(len(c), bool)
    a1, a2, _, _ = c.search_around_sky(c, 15 * u.arcsec)
    for a, b in zip(a1, a2):
        if a != b and g[b] < g[a] + 4:
            iso[a] = False
    sep = c.separation(c[it]).arcsec
    neigh = [dict(source_id=int(t["source_id"][k]), sep_arcsec=round(float(sep[k]), 1), g=round(float(g[k]), 2))
             for k in np.argsort(sep) if 0 < sep[k] < 45]
    asas = Table.read(ROOT / "data" / "asas3_gradeA_vband.csv")
    sel = (asas["yr"] >= 2000) & (asas["yr"] < 2004)
    v_bright = float(np.mean(asas["v_mag0"][sel]))
    v_bright_err = float(np.std(asas["v_mag0"][sel]) / np.sqrt(sel.sum()))
    shift = float(mags["v"][it] - v_bright)
    dr3 = {b: round(float(mags[b][it]), 3) for b in "bvri"}
    print(f"target G {g[it]:.3f}, BP-RP {bprp[it]:.3f}, DR3 synthetic {dr3}; isolated {iso[it]}; "
          f"neighbours within 45 arcsec: {neigh}")
    print(f"ASAS-3 2000-2003 V = {v_bright:.3f} +/- {v_bright_err:.3f} ({sel.sum()} epochs); "
          f"DR3 V minus bright V = {shift:+.3f}")
    out = dict(target=dict(source_id=SOURCE_ID, gaia_dr3_g=round(float(g[it]), 3), bp_rp=round(float(bprp[it]), 3),
                           dr3_synthetic=dr3, asas_bright_v=round(v_bright, 3), asas_bright_v_err=round(v_bright_err, 3),
                           n_asas_bright=int(sel.sum()), dr3_minus_bright_v=round(shift, 3),
                           bright_level={b: round(dr3[b] - shift, 3) for b in "bvri"},
                           neighbours_within_45arcsec=neigh), plates={})
    for name, (series, band) in use.items():
        h = fits.open(DSS / f"{name}.fits")[0]
        img, w = h.data.astype(float), WCS(h.header)
        dobs, pid, label, survey, emul, filt, exp = header_info(name)
        tm = mid_time(name)
        x, y = w.world_to_pixel(c[it])
        yi, xi = int(round(float(y))), int(round(float(x)))
        peak = float(img[yi - 2:yi + 3, xi - 2:xi + 3].max())
        res = {f"{r:g}arcsec": phot_plate(img, w, c, mags[band], bprp, it, iso, r) for r in APERTURES}
        a = res[f"{APERTURES[0]:g}arcsec"]
        row = dict(series=series, plate=pid, label=label, emulsion=emul, filter=filt, exposure_min=exp,
                   date_obs=dobs, jd_mid=round(tm.jd, 4), yr=round(tm.decimalyear, 3), band=band.upper(),
                   pixel_arcsec=round(a["pix"], 3), peak_over_plate_max=round(peak / float(img.max()), 3),
                   plate_mag=a["plate_mag"], err=a["err"], n_comp=a["n_comp"], slope=a["slope"],
                   colour_coef=a["colour_coef"], comp_window_centre=a["window_centre"],
                   dmag_vs_dr3=round(dr3[band] - a["plate_mag"], 3),
                   dmag_vs_bright=round(dr3[band] - shift - a["plate_mag"], 3),
                   comp_loo_resid=a["loo_resid"],
                   checks={k: dict(plate_mag=v["plate_mag"], err=v["err"], n_comp=v["n_comp"])
                           for k, v in res.items() if k != f"{APERTURES[0]:g}arcsec"})
        out["plates"][name] = row
        print(f"{series:10s} {dobs[:10]} {pid}: {band.upper()} = {a['plate_mag']:.3f} +/- {a['err']:.3f} "
              f"({a['n_comp']} comps, slope {a['slope']}); vs DR3 {row['dmag_vs_dr3']:+.3f}, vs bright "
              f"{row['dmag_vs_bright']:+.3f}; checks " +
              ", ".join(f"{k}: {v['plate_mag']:.3f}" for k, v in res.items()) + f"; peak/max {peak / img.max():.2f}")
    (HERE / "dss_plates.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
