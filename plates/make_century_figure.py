"""Century light curve of Gaia DR4 5714152755501738368: DASCH, DSS plates and the modern baseline.

Reads dasch_lightcurve.csv, dasch_results.json, dss_plates.json and modern_b_equivalent.csv; writes
plates/century_lightcurve.png. Run from the repository root:
    uv run --no-project -q --with numpy,matplotlib,astropy python plates/make_century_figure.py
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table

HERE = Path(__file__).resolve().parent


def main():
    t = Table.read(HERE / "dasch_lightcurve.csv")
    res = json.loads((HERE / "dasch_results.json").read_text())
    dss = json.loads((HERE / "dss_plates.json").read_text())
    mod = Table.read(HERE / "modern_b_equivalent.csv")
    tgt = dss["target"]
    dr3 = tgt["dr3_synthetic"]
    is_t = t["is_target"] == 1
    T = t[is_t]
    med = res["target"]["median"]

    fig = plt.figure(figsize=(11, 8.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.6, 1], hspace=0.42, wspace=0.28)
    ax = fig.add_subplot(gs[0, :])
    ax.scatter(T["yr"], T["mag_corr"], s=7, c="0.6", lw=0, label=f"DASCH, single plates ({len(T)})", zorder=1)
    for d in res["target"]["by_decade"]:
        sel = (T["yr"] >= d["decade"]) & (T["yr"] < d["decade"] + 10)
        ax.errorbar(np.mean(T["yr"][sel]), d["median"], d["err"], fmt="s", ms=6, color="k", capsize=2, zorder=3,
                    label="DASCH, decade medians" if d["decade"] == 1890 else None)
    mk = {"B": ("o", "tab:blue"), "R": ("D", "tab:red"), "I": ("^", "darkred")}
    shown = set()
    for p in dss["plates"].values():
        band = p["band"]
        off = dr3["b"] - dr3[band.lower()]  # B-equivalent, assuming the star's DR3 colour
        m, c = mk[band]
        lab = f"DSS {band} plates (B-equiv.)" if band not in shown else None
        shown.add(band)
        ax.errorbar(p["yr"], p["plate_mag"] + off, p["err"], fmt=m, ms=8, mfc=c, mec="k", ecolor=c, capsize=3,
                    zorder=5, label=lab)
        ax.annotate(p["series"], (p["yr"], p["plate_mag"] + off), xytext=(6, 6 if band != "B" else -12),
                    textcoords="offset points", fontsize=7)
    sty = {"ASAS-3": ("v", "tab:green"), "ZTF": ("*", "tab:purple"), "APASS DR9": ("P", "tab:orange"),
           "Gaia DR3 synthetic": ("X", "tab:cyan")}
    for src, (m, c) in sty.items():
        s = mod["source"] == src
        if s.sum():
            lab = {"ASAS-3": "ASAS-3 V (B-equiv., yearly)", "ZTF": "ZTF g, i (B-equiv., yearly)"}.get(src, src + " B")
            ax.errorbar(mod["yr"][s], mod["b_equiv"][s], np.nan_to_num(mod["err"][s]), fmt=m, ms=7, color=c,
                        mec="k", mew=0.4, capsize=2, zorder=4, label=lab)
    ax.axhline(med, color="k", ls="--", lw=0.8)
    ax.text(1886, med - 0.05, f"DASCH median 1890-1989: B = {med:.2f}", fontsize=8, va="bottom")
    bb = tgt["bright_level"]["b"]
    ax.axhline(bb, color="tab:green", ls=":", lw=0.9)
    ax.text(1886, bb - 0.05, f"2000-2003 ASAS-3 level: B = {bb:.2f}", fontsize=8, va="bottom", color="tab:green")
    ax.set_xlim(1884, 2028)
    ax.set_ylim(14.6, 11.8)
    ax.set_xlabel("Year")
    ax.set_ylabel("B (or B-equivalent) [mag]")
    ax.set_title("Gaia DR4 5714152755501738368: 1890-2025", fontsize=11)
    ax.legend(fontsize=7, ncol=3, loc="lower left", framealpha=0.9)

    # (b) residual distributions
    ax2 = fig.add_subplot(gs[1, 0])
    names = [c["name"] for c in res["comparison"]["stars"] if abs(c["apass_b"] - med) < 0.6]
    cr = np.concatenate([np.asarray(t["mag_corr"][t["star"] == n]) - np.median(t["mag_corr"][t["star"] == n])
                         for n in names])
    rt = np.asarray(T["mag_corr"]) - med
    bins = np.arange(-1.2, 1.21, 0.05)
    ax2.hist(cr, bins, density=True, histtype="stepfilled", color="0.8",
             label=f"{len(names)} comparison stars, B within 0.6 mag ({cr.size})")
    ax2.hist(rt, bins, density=True, histtype="step", color="k", lw=1.4, label=f"Gaia DR4 5714... ({rt.size})")
    ax2.axvline(bb - med, color="tab:green", ls=":", lw=1)
    ax2.text(bb - med + 0.02, ax2.get_ylim()[1] * 0.8, "2000-03\nlevel", fontsize=7, color="tab:green")
    ax2.set_yscale("log")
    ax2.set_xlabel("DASCH residual from own median [mag] (positive = fainter)")
    ax2.set_ylabel("Density")
    ax2.legend(fontsize=7, loc="upper left")

    # (c) 1970-89 minus 1890-1954
    ax3 = fig.add_subplot(gs[1, 1])
    le = res["trend"]["late_minus_early_comparison"]
    x = np.array([c["apass_b"] for c in le])
    ax3.errorbar(x, [c["diff"] for c in le], [c["err"] for c in le], fmt="o", color="0.5", capsize=2,
                 label="comparison stars")
    lt = res["trend"]["late_minus_early_target"]
    ax3.errorbar(med, lt["diff"], lt["err"], fmt="o", color="k", ms=8, capsize=3, label="Gaia DR4 5714...")
    ax3.axhline(0, color="k", lw=0.6)
    ax3.set_xlabel("B (APASS; DASCH median for the star) [mag]")
    ax3.set_title("DASCH median change, late vs early", fontsize=9)
    ax3.set_ylabel("1970-89 minus 1890-1954 [mag]", fontsize=9)
    ax3.legend(fontsize=7)
    fig.savefig(HERE / "century_lightcurve.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
