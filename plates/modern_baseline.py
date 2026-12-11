"""Modern (2000-2025) photometry of Gaia DR4 5714152755501738368 put on a B-equivalent scale.

The dimming is nearly grey (Delta BP / Delta RP = 1.08 over 2014.8-2019.9), so each modern band is shifted to
B with the star's own Gaia DR3 synthetic colour (gaiadr3.synthetic_photometry_gspc):
- ASAS-3 V (data/asas3_gradeA_vband.csv): B = V + (B - V)_DR3;
- ZTF g and i (data/ztf_clean_lc.csv; ZTF is calibrated to PS1): B = g + (B - g_PS1), B = i + (B - i_PS1), with
  B - g_PS1 and B - i_PS1 at the star's BP-RP from a fit to field stars (Gaia DR3 synthetic B against PS1 DR2);
- APASS DR9 B = 14.17 (2010-2012; the DASCH reference-catalogue value);
- Gaia DR3 synthetic B itself (mean of 2014.6-2017.4).
A colour change during the dimming would shift these by about 10 per cent of the dimming depth.

Writes plates/modern_b_equivalent.csv (yearly bins) and plates/modern_baseline.json.
Run from the repository root:
    uv run --no-project -q --with astroquery,astropy,numpy,scipy,requests python plates/modern_baseline.py
"""

import json
from pathlib import Path

import numpy as np
from astropy.table import Table

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SOURCE_ID = 5714152755501738368


def dr3_colours():
    cache = HERE / "dr3_synthetic_target.json"
    if not cache.exists():
        from astroquery.gaia import Gaia
        r = Gaia.launch_job(f"""SELECT s.b_jkc_mag, s.v_jkc_mag, s.r_jkc_mag, s.i_jkc_mag, s.b_jkc_flux_error,
            s.b_jkc_flux, g.bp_rp FROM gaiadr3.synthetic_photometry_gspc AS s
            JOIN gaiadr3.gaia_source AS g ON g.source_id = s.source_id WHERE s.source_id = {SOURCE_ID}""").get_results()
        d = {k: float(r[k][0]) for k in r.colnames}
        cache.write_text(json.dumps(d, indent=1))
    return json.loads(cache.read_text())


def ps1_offsets(bp_rp):
    """B - g_PS1 and B - i_PS1 at the star's BP-RP, from field stars: Gaia DR3 synthetic B (dss/gaia_dr3_gspc.ecsv,
    written by dss_plates.py) against PS1 DR2 mean PSF magnitudes, fitted with a line in BP-RP over 1.1-1.8."""
    import requests
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    cache = HERE / "dss" / "ps1_mean.csv"
    if not cache.exists():
        r = requests.get("https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv", timeout=90, params=dict(
            ra=120.6248, dec=-19.1912, radius=0.17, nDetections_gt=4, pagesize=50000,
            columns="objID,raMean,decMean,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,iMeanKronMag"))
        r.raise_for_status()
        cache.write_bytes(r.content)
    p = Table.read(cache, format="csv")
    gaia = Table.read(HERE / "dss" / "gaia_dr3_gspc.ecsv")
    f = lambda t, k: np.asarray(t[k].filled(np.nan) if hasattr(t[k], "filled") else t[k], float)
    cp, cg = SkyCoord(f(p, "raMean"), f(p, "decMean"), unit="deg"), SkyCoord(f(gaia, "ra"), f(gaia, "dec"), unit="deg")
    idx, d2, _ = cg.match_to_catalog_sky(cp)
    b, col = f(gaia, "b_jkc_mag"), f(gaia, "bp_rp")
    out = {}
    for band in ("g", "i"):
        m = f(p, f"{band}MeanPSFMag")[idx]
        ok = (d2.arcsec < 1) & np.isfinite(b) & (m > 14) & (m < 17.5) & (col > 1.1) & (col < 1.8)
        ok &= (f(p, "iMeanPSFMag")[idx] - f(p, "iMeanKronMag")[idx]) < 0.05
        y = b - m
        for _ in range(4):
            cf = np.polyfit(col[ok], y[ok], 1)
            rs = y - np.polyval(cf, col)
            ok &= np.abs(rs) < 3 * 1.4826 * np.median(np.abs(rs[ok]))
        out[band] = float(np.polyval(cf, bp_rp))
        out[f"{band}_n"], out[f"{band}_sd"] = int(ok.sum()), float(np.std(rs[ok]))
    return out


def yearly(yr, m, src, band):
    rows = []
    for y in np.unique(np.floor(yr)):
        s = np.floor(yr) == y
        if s.sum() >= 3:
            rows.append((src, band, float(np.mean(yr[s])), float(np.median(m[s])),
                         float(1.2533 * np.std(m[s]) / np.sqrt(s.sum())), int(s.sum())))
    return rows


def main():
    c = dr3_colours()
    off = dict(V=c["b_jkc_mag"] - c["v_jkc_mag"], **ps1_offsets(c["bp_rp"]))
    rows = []
    a = Table.read(ROOT / "data" / "asas3_gradeA_vband.csv")
    rows += yearly(np.asarray(a["yr"], float), np.asarray(a["v_mag0"], float) + off["V"], "ASAS-3", "V")
    z = Table.read(ROOT / "data" / "ztf_clean_lc.csv")
    zyr = 2000.0 + (np.asarray(z["mjd"], float) - 51544.5) / 365.25
    for f, b in (("zg", "g"), ("zi", "i")):
        s = np.asarray(z["filtercode"]) == f
        rows += yearly(zyr[s], np.asarray(z["mag"], float)[s] + off[b], "ZTF", b)
    rows.append(("APASS DR9", "B", 2011.0, 14.17, float("nan"), 0))
    rows.append(("Gaia DR3 synthetic", "B", 2016.0, round(c["b_jkc_mag"], 3),
                 round(1.0857 * c["b_jkc_flux_error"] / c["b_jkc_flux"], 3), 0))
    t = Table(rows=rows, names=("source", "band", "yr", "b_equiv", "err", "n"),
              dtype=("U20", "U2", float, float, float, int))
    t["yr"].format, t["b_equiv"].format, t["err"].format = ".3f", ".3f", ".3f"
    t.write(HERE / "modern_b_equivalent.csv", overwrite=True)
    s = (np.asarray(a["yr"]) >= 2000) & (np.asarray(a["yr"]) < 2004)
    out = dict(dr3_synthetic=c, offsets_to_B={k: round(v, 3) for k, v in off.items()},
               asas_2000_2003_v=round(float(np.mean(a["v_mag0"][s])), 3),
               asas_2000_2003_b_equiv=round(float(np.mean(a["v_mag0"][s]) + off["V"]), 3),
               ztf_latest={b: dict(yr=round(float(t["yr"][(t["source"] == "ZTF") & (t["band"] == b)][-1]), 2),
                                   b_equiv=round(float(t["b_equiv"][(t["source"] == "ZTF") & (t["band"] == b)][-1]), 3))
                           for b in ("g", "i")},
               b_equiv_min=round(float(np.nanmax(t["b_equiv"])), 3))
    (HERE / "modern_baseline.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
    t.pprint(max_lines=60)


if __name__ == "__main__":
    main()
