#!/usr/bin/env python3
"""T8 · How much of the river NO3-N comes from the year's loads?

Two openWQ cases generated with the template from the same model config, differing
ONLY in ss_method ("based_on_lulc" vs "none"), replayed over the same LISFLOOD
recording with the same parameters. Share of channel NO3-N due to the loads:
(C_on - C_off) / C_on, per channel cell and day.

usage: python verify_loads.py CASE_ON CASE_OFF RIVER_CELLS_NPY_OR_- OUT_DIR
"""
import os
import sys

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

INK, MUTED, GRID, C1, C2 = "#1f2328", "#6e7781", "#d0d7de", "#2f6f9f", "#c2410c"
plt.rcParams.update({"font.size": 8.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "figure.dpi": 130})


def read(case):
    with h5py.File(os.path.join(case, "openwq_out", "HDF5", "CHANNEL@NO3-N#MG|L-main.h5"), "r") as f:
        return np.asarray(f["concentrations"]), np.asarray(f["cell"]).astype(str)


def main():
    on_case, off_case, cells_arg, out = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    con, cell = read(on_case)
    coff, _ = read(off_case)
    n = min(len(con), len(coff))
    con, coff = con[1:n], coff[1:n]              # drop the start row
    ok = (con > -9000) & (coff > -9000) & (con > 1e-6)
    share = np.where(ok, (con - coff) / np.where(ok, con, 1), np.nan)
    days = np.arange(1, share.shape[0] + 1)
    med = np.nanmedian(share, axis=1)
    p90 = np.nanquantile(share, 0.9, axis=1)
    p10 = np.nanquantile(share, 0.1, axis=1)
    # scored window 1 Mar - 31 Dec 2015 = days 59..364 of the 2015 run (step 1 = 2 Jan)
    w = slice(58, None)
    s_win = share[w]
    res = dict(days=int(share.shape[0]), median_share_scored_window=float(np.nanmedian(s_win)),
               p90_share_scored_window=float(np.nanquantile(s_win, 0.9)),
               max_share=float(np.nanmax(s_win)),
               mean_conc_on=float(np.nanmean(np.where(ok, con, np.nan)[w])),
               mean_conc_off=float(np.nanmean(np.where(ok, coff, np.nan)[w])))
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
    ax[0].fill_between(days, 100 * p10, 100 * p90, color=C1, alpha=0.25, lw=0, label="10–90 % of channel cells")
    ax[0].plot(days, 100 * med, color=C1, lw=1.6, label="median channel cell")
    ax[0].axvspan(59, days[-1], color=GRID, alpha=0.35, lw=0, label="calibration window (1 Mar – 31 Dec)")
    ax[0].set_xlabel("day of 2015"); ax[0].set_ylabel("% of channel NO3-N due to the 2015 loads")
    ax[0].legend(fontsize=7, frameon=False)
    ax[0].set_title("Share of river nitrate that comes from the year's loads", fontsize=9)
    m_on = np.nanmean(np.where(ok, con, np.nan), axis=1)
    m_off = np.nanmean(np.where(ok, coff, np.nan), axis=1)
    ax[1].plot(days, m_on, color=C2, lw=1.4, label="loads on (template LULC loads)")
    ax[1].plot(days, m_off, color=INK, lw=1.0, ls="--", label="loads off (ss_method = \"none\")")
    ax[1].set_xlabel("day of 2015"); ax[1].set_ylabel("mean channel NO3-N (mg/L)")
    ax[1].legend(fontsize=7, frameon=False)
    ax[1].set_title("Mean over channel cells: the starting water dominates", fontsize=9)
    fig.suptitle("T8 · Columbia 2015, template defaults, same LISFLOOD recording: "
                 f"median share of river NO3-N from the loads in the calibration window = "
                 f"{100 * res['median_share_scored_window']:.2g} % (90th percentile {100 * res['p90_share_scored_window']:.2g} %)", fontsize=9.5)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(os.path.join(out, "T8_loads_share.png")); plt.close(fig)
    import json
    with open(os.path.join(out, "results_loads.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
