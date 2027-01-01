"""Model as it is against published measurements. Nothing is fitted or tuned.

    python validation/measured/compare.py                 # tables + assets/measured_comparison.png
    python validation/measured/compare.py --brown X.csv   # adds the dry-specimen check (file not redistributed)
"""
from __future__ import annotations

import argparse
import csv
import math
import statistics as st
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))

from src import constants as C                                   # noqa: E402
from src.corrosion_norsok import corrosion_rate                  # noqa: E402
from src.erosion_dnv import (characteristic_bend_angle, erosion_bend,  # noqa: E402
                             f_alpha, sand_mass_flow)

ELBOW_ID_M = 0.0508      # Khan 2019 / 2020
ELBOW_R_OVER_D = 1.5     # papers say "long radius"; 1.5 is the usual meaning, not a stated number
STEEL_DENSITY = 7870.0   # kg/m3, Khan 2020 Sec. 2, used only to convert the measured mass flux
SECONDS_PER_YEAR = 3.156e7


def load(name):
    with open(HERE / name, encoding="utf-8") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def stats(ratios):
    return {"n": len(ratios), "mean": st.mean(ratios), "median": st.median(ratios),
            "min": min(ratios), "max": max(ratios),
            "factor2": sum(0.5 <= r <= 2.0 for r in ratios) / len(ratios)}


def show(label, ratios):
    s = stats(ratios)
    cov = f", COV {st.stdev(ratios) / s['mean']:.2f}" if s["n"] > 1 else ""
    print(f"  {label}: n={s['n']} predicted/measured mean {s['mean']:.2f}, median {s['median']:.2f}, "
          f"range {s['min']:.2f}-{s['max']:.2f}, within x2 {100 * s['factor2']:.0f}%{cov}")


def khan():
    out, seen = [], set()
    for r in load("khan_slug_elbow.csv"):
        key = (r["elbow_deg"], r["sand_wt_pct"])
        if key in seen:              # same value published in both papers
            continue
        seen.add(key)
        vsl = float(r["vsl_m_s"])
        u_m = vsl + float(r["vsg_m_s"])
        q_l = vsl * math.pi * ELBOW_ID_M ** 2 / 4.0
        mdot = sand_mass_flow(float(r["sand_wt_pct"]) * 1e4, q_l)
        pred = erosion_bend(mdot, u_m, ELBOW_ID_M, ELBOW_R_OVER_D)
        meas = float(r["mass_loss_kg_m2_s"]) / STEEL_DENSITY * 1000.0 * SECONDS_PER_YEAR
        out.append({"elbow": int(r["elbow_deg"]), "sand": float(r["sand_wt_pct"]),
                    "pred": pred, "meas": meas})
    return out


def co2():
    out = []
    for r in load("co2_x65_rates.csv"):
        t, ph, p = float(r["temp_C"]), float(r["pH"]), float(r["pco2_bar"])
        # total pressure is not given: taken equal to pCO2 (1 bar glass cell)
        lo, hi = (corrosion_rate(t, p, p, s, ph) for s in (C.NORSOK_S_MIN, C.NORSOK_S_MAX))
        group = ("pH above 6.5" if ph > C.NORSOK_PH_MAX else
                 "static, shear below 1 Pa" if r["flow"] == "Static" else
                 "rotating cylinder, shear unknown")
        out.append({"run": r["run_id"], "group": group, "lo": lo, "hi": hi,
                    "peak": float(r["peak_mm_yr"]), "final": float(r["final_mm_yr"])})
    return out


def wang_exponent():
    """Slope of log(loss) vs log(velocity) at equal duration, sand content and size."""
    groups = {}
    for r in load("wang_copper_bend.csv"):
        if r["flag"]:
            continue
        key = (int(r["time_h"]), float(r["sand_wt_pct"]), float(r["sand_mm"]))
        groups.setdefault(key, []).append((float(r["velocity_m_s"]), float(r["loss_g_m2"])))
    out = {}
    for key, pts in sorted(groups.items()):
        if len({v for v, _ in pts}) > 1:
            x, y = np.log(sorted(pts)).T
            out[key] = (float(np.polyfit(x, y, 1)[0]), sorted(pts))
    return out


def brown(path):
    """Velocity exponent, angle function and K on room-temperature steel rows."""
    import pandas as pd
    d = pd.read_csv(path)
    temp = d.iloc[:, [c.startswith("Temperature") for c in d.columns]].iloc[:, 0].astype(str)
    room = (temp == "RT") | pd.to_numeric(temp, errors="coerce").between(15, 35)
    d = d[d["Eroded Material"].astype(str).str.startswith("Steel") & room].copy()
    size = next(c for c in d.columns if c.startswith("Size (") and "range" not in c and "mesh" not in c)
    d["size"] = d[size]
    d["v"], d["a"] = d["Velocity (m/s)"], d["Incident angle"]
    d["e"] = d["Erosion Rate (mg/g)"] / 1000.0           # kg metal per kg particles
    d = d.dropna(subset=["v", "a", "e"])
    d = d[(d.v > 0) & (d.e > 0) & (d.a > 0) & (d.a <= 90)]
    keys = ["Source", "Eroded Material", "Erodent", "size"]
    silica = d["Erodent"].isin(["SiO2", "Quartz"])
    for label, s in (("silica sand", d[silica]), ("other erodents", d[~silica])):
        if not len(s):
            continue
        print(f" {label}: {len(s)} rows, {s['Source'].nunique()} sources")
        show("E = K v^2.6 F(a)", [C.DNV_K_STEEL * v ** C.DNV_N_STEEL * f_alpha(a) / e
                                  for v, a, e in zip(s.v, s.a, s.e)])
        n = [float(np.polyfit(np.log(g.v), np.log(g.e), 1)[0])
             for _, g in s.groupby(keys + ["a"], dropna=False) if g.v.nunique() >= 3]
        if n:
            print(f"  velocity exponent: {len(n)} sweeps, median {st.median(n):.2f}, "
                  f"range {min(n):.2f}-{max(n):.2f} (model {C.DNV_N_STEEL})")
        err, peak = [], []
        for _, g in s.groupby(keys + ["v"], dropna=False):
            g = g.groupby("a").e.mean()
            if len(g) >= 4:
                f = np.array([f_alpha(a) for a in g.index])
                err += list(np.abs(f / f.max() - g.values / g.values.max()))
                peak.append(g.idxmax())
        if peak:
            model_peak = max(range(1, 91), key=f_alpha)
            print(f"  angle shape: {len(peak)} sweeps, mean |difference| of normalised curves "
                  f"{st.mean(err):.2f}, measured peak angle median {st.median(peak):.0f} deg "
                  f"(model {model_peak} deg)")


def figure(kh, cr, wg, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    navy, red, teal = C.PALETTE["navy"], C.PALETTE["dark_red"], C.PALETTE["teal"]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.8))

    def parity(a, lim):
        a.plot(lim, lim, color="k", lw=1)
        for f in (0.5, 2.0):
            a.plot(lim, [f * x for x in lim], color="k", lw=0.8, ls=":")
        a.set(xscale="log", yscale="log", xlim=lim, ylim=lim,
              xlabel="measured [mm/yr]", ylabel="predicted [mm/yr]")

    parity(ax[0], [0.5, 40])
    for deg, m in ((90, "o"), (60, "s"), (30, "^")):
        pts = [r for r in kh if r["elbow"] == deg]
        ax[0].scatter([r["meas"] for r in pts], [r["pred"] for r in pts], marker=m,
                      color=navy if deg == 90 else "none", edgecolors=navy, s=55,
                      label=f"{deg} deg" + ("" if deg == 90 else " (not a model input)"))
    ax[0].set_title("Sand erosion, slug-flow elbows (Khan)\nmeasured = erosion + corrosion")

    parity(ax[1], [0.2, 8])
    for axis in (ax[1].xaxis, ax[1].yaxis):
        axis.set_major_locator(matplotlib.ticker.FixedLocator([0.2, 0.5, 1, 2, 5]))
        axis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
        axis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    for group, col, m in (("rotating cylinder, shear unknown", teal, "D"),
                          ("static, shear below 1 Pa", navy, "o"), ("pH above 6.5", red, "x")):
        pts = [r for r in cr if r["group"] == group]
        x = np.array([r["peak"] for r in pts])
        ax[1].vlines(x, [r["lo"] for r in pts], [r["hi"] for r in pts], color=col, alpha=0.25)
        ax[1].scatter(x, [r["lo"] for r in pts], color=col, marker=m, s=30, label=f"{group} (n={len(pts)})")
    ax[1].set_title("NORSOK M-506 vs peak LPR rate (X65)\ndot: S = 1 Pa, line: up to 150 Pa")

    v = np.array([2.0, 8.0])
    for (hours, _, _), (slope, pts) in wg.items():
        x, y = np.array(pts).T
        ax[2].plot(x, y / hours, "o-", label=f"{hours} h: slope {slope:.2f}")
    ref = next(pts[0][1] / k[0] for k, (_, pts) in wg.items() if k[0] == 24)  # 2 m/s, 24 h
    ax[2].plot(v, ref * (v / 2.0) ** C.DNV_N_STEEL, "k--", label=f"model n = {C.DNV_N_STEEL}")
    ax[2].set(xscale="log", yscale="log", xlabel="velocity [m/s]", ylabel="loss / time [g/m2/h]")
    ax[2].set_title("Velocity exponent only (Wang)\ncopper bend, not steel")
    ax[2].set_xticks([2, 4, 8], ["2", "4", "8"])
    ax[2].minorticks_off()
    for a in ax:
        a.legend(fontsize=8)
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--brown", help="Metals_full_database CSV from github.com/stebrown/MLforSPE")
    ap.add_argument("--figure", default=str(ROOT / "assets" / "measured_comparison.png"))
    args = ap.parse_args(argv)

    kh = khan()
    print(f"DNV-RP-O501 bend model vs Khan slug-flow elbows (alpha = "
          f"{characteristic_bend_angle(ELBOW_R_OVER_D):.1f} deg, particle velocity = mixture velocity)")
    for r in kh:
        print(f"  {r['elbow']:>2} deg, {r['sand']:>2.0f} wt%: measured {r['meas']:6.2f}  "
              f"predicted {r['pred']:5.2f} mm/yr  ratio {r['pred'] / r['meas']:.2f}")
    show("90 deg", [r["pred"] / r["meas"] for r in kh if r["elbow"] == 90])
    show("30 and 60 deg (bend angle not a model input)",
         [r["pred"] / r["meas"] for r in kh if r["elbow"] != 90])

    cr = co2()
    print("\nNORSOK M-506 vs X65 LPR rates (33 runs, digitised)")
    for group in ("rotating cylinder, shear unknown", "static, shear below 1 Pa", "pH above 6.5"):
        g = [r for r in cr if r["group"] == group]
        print(f" {group}")
        show("peak, S = 1 Pa", [r["lo"] / r["peak"] for r in g])
        show("peak, S = 150 Pa", [r["hi"] / r["peak"] for r in g])
        nz = [r for r in g if r["final"] > 0]
        show(f"final, S = 1 Pa ({len(g) - len(nz)} runs with final 0 left out)",
             [r["lo"] / r["final"] for r in nz])

    wg = wang_exponent()
    print("\nVelocity exponent, Wang copper bend (model n = 2.6 for steel)")
    for (hours, wt, mm), (slope, pts) in wg.items():
        print(f"  {hours} h, {wt:g} wt%, {mm} mm, v = {[int(p[0]) for p in pts]}: n = {slope:.2f}")

    figure(kh, cr, wg, args.figure)
    if args.brown:
        print("\nDry specimens, room-temperature steels (Brown et al. 2025)")
        brown(args.brown)


if __name__ == "__main__":
    main()
