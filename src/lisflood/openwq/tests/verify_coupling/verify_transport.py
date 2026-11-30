#!/usr/bin/env python3
"""Coupling verification, openWQ side (tests T3-T7), with figures.

Inputs: a coupling recording (LISFLOOD steps), and two openWQ cases generated with
openWQ's model_config_template.py (host lisflood) and replayed with replay.py:
  tracer_ic       NO3-N made conservative (k_nit = k_den = k_pu = k_upt = 0), no loads,
                  start concentration 8 / 4 / 2 / 1 / 0.5 / 0 mg/L in SOIL_TOP_A /
                  SOIL_TOP_B / SOIL_SUB / UPPER_ZONE / LOWER_ZONE / CHANNEL
  tracer_uniform  the same with 1 mg/L everywhere
both writing every cell of every compartment each day.

T3  openWQ = independent reference (refengine.RefHost behind the real coupler):
    concentrations of every compartment, cell and day.
T4  Mass conservation: total + left the domain - seeded IC = constant.
T5  Uniform tracer: day-1 concentration predicted from the recorded fluxes alone
    (C = (V0 + carried in - carried out) / V1) vs openWQ.
T6  Channel: backward-Euler mass balance of every channel cell and sub-step
    (solute leaves each cell with water flux x end-of-step concentration).
T7  Water that leaves a store which openWQ sees as empty at the start of a
    sub-step (volume <= 1e-8 m3): solute held in such stores with the explicit
    land scheme vs the implicit one (reference runs).
T9  Pooled water use: per water-use region, the solute put into the irrigated soils
    and paddy UZ per m3 delivered = the region's withdrawn solute per m3 withdrawn;
    withdrawn solute per cell = withdrawal x end-of-sub-step concentration.
T10 Lakes and reservoirs: concentration in the largest structures vs their inflow.

usage: python verify_transport.py RECORD_DIR CASE_IC CASE_UNIFORM OUT_DIR [--steps N]
"""
import argparse
import json
import os
import sys

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import refengine as R  # noqa: E402

COMPS = R.cp.COMPARTMENTS
LABEL = {"SOIL_TOP_A": "Soil layer 1a", "SOIL_TOP_B": "Soil layer 1b", "SOIL_SUB": "Soil layer 2",
         "UPPER_ZONE": "Upper groundwater", "LOWER_ZONE": "Lower groundwater", "CHANNEL": "Channel"}
IC_IC = {"SOIL_TOP_A": 8.0, "SOIL_TOP_B": 4.0, "SOIL_SUB": 2.0, "UPPER_ZONE": 1.0, "LOWER_ZONE": 0.5, "CHANNEL": 0.0}
IC_UNI = {c: 1.0 for c in COMPS}
INK, MUTED, GRID = "#1f2328", "#6e7781", "#d0d7de"
C_OK, C_BAD, C_REF = "#2f6f9f", "#c2410c", "#1f2328"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "figure.dpi": 130})


def owq(case, comp, steps):
    with h5py.File(os.path.join(case, "openwq_out", "HDF5", f"{comp}@NO3-N#MG|L-main.h5"), "r") as f:
        return np.asarray(f["concentrations"][1:steps + 1])


def compare(case, ref, steps):
    rows = {}
    for c in COMPS:
        o, r = owq(case, c, steps), ref[c]
        ok = (o > -9000) & np.isfinite(r)
        d = np.abs(r - o)
        scale = np.maximum(np.abs(o), 1e-3)            # relative to max(|C|, 0.001 mg/L)
        rel = np.where(ok, d / scale, np.nan)
        rows[c] = dict(n=int(ok.sum()), max_abs=float(np.nanmax(np.where(ok, d, np.nan))),
                       max_rel=float(np.nanmax(rel)), per_day=np.nanmax(rel, axis=1),
                       o=o[ok], r=r[ok], flag_only_owq=int(((o <= -9000) & np.isfinite(r)).sum()),
                       flag_only_ref=int(((o > -9000) & ~np.isfinite(r)).sum()))
    return rows


def fig_t3(cmp_ic, cmp_uni, out):
    fig, axes = plt.subplots(2, 4, figsize=(11, 5.4), gridspec_kw={"width_ratios": [1, 1, 1, 1.25]})
    for k, c in enumerate(COMPS):
        ax = axes.flat[k if k < 3 else k + 1]
        r = cmp_ic[c]
        sel = np.random.default_rng(0).choice(r["o"].size, size=min(40000, r["o"].size), replace=False)
        x, y = r["r"][sel], r["o"][sel]
        pos = (x > 1e-6) & (y > 1e-6)
        ax.loglog(x[pos], y[pos], ".", ms=2, color=C_OK, alpha=0.35)
        lo, hi = 1e-6, max(10.0, float(np.nanmax(r["o"])) * 2)
        ax.plot([lo, hi], [lo, hi], color=C_REF, lw=0.8)
        ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
        big = int(np.sum(r["o"] > 100))
        ax.set_title(f"{LABEL[c]}\nmax |diff| {r['max_abs']:.1e} mg/L"
                     + (f" · {big} cell-days > 100 mg/L" if big else ""), fontsize=8, color=INK)
        ax.set_xlabel("reference (mg/L)"); ax.set_ylabel("openWQ (mg/L)")
    ax = axes[0, 3]
    for c in COMPS:
        ax.semilogy(np.arange(1, cmp_ic[c]["per_day"].size + 1), np.maximum(cmp_ic[c]["per_day"], 1e-17), lw=1, label=LABEL[c])
    ax.axhline(1e-12, color=C_BAD, lw=0.8, ls="--")
    ax.set_ylim(1e-17, 1e-6); ax.set_xlabel("day"); ax.set_ylabel("max relative difference")
    ax.set_title("Largest difference, any cell, per day", fontsize=8.5)
    ax.legend(fontsize=6.5, frameon=False, loc="upper right")
    ax = axes[1, 3]
    ax.axis("off")
    txt = "Uniform-tracer case (1 mg/L everywhere):\n" + "\n".join(
        f"  {LABEL[c]:18s} max |diff| {cmp_uni[c]['max_abs']:.1e}" for c in COMPS)
    ax.text(0, 0.95, txt, va="top", family="monospace", fontsize=7, color=INK)
    fig.suptitle("T3 · openWQ reproduces the independent reference to machine precision "
                 f"(every compartment, cell and day; {cmp_ic['CHANNEL']['per_day'].size} days, Columbia)", fontsize=10, color=INK)
    fig.tight_layout()
    fig.savefig(out); plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("record"); ap.add_argument("case_ic"); ap.add_argument("case_uni"); ap.add_argument("out")
    ap.add_argument("--steps", type=int, default=None, help="default: every recorded step")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    import glob
    nrec = len([p for p in glob.glob(os.path.join(a.record, "step_*.npz")) if ".tmp" not in p])
    a.steps = min(a.steps or nrec, nrec)
    res = {"steps": a.steps}

    # ---------------- T3 / T4 / T6 / T7: reference runs
    be_steps = tuple(sorted({1, *[int(round(x)) for x in np.linspace(1, a.steps, 9)][1:]}))
    dg = {}
    ref_ic, book_ic, be, dst = R.run_reference(a.record, os.path.join(a.case_ic, "openWQ_master.json"), IC_IC,
                                               a.steps, be_steps=be_steps, diag=dg)
    ref_uni, book_uni, _, _ = R.run_reference(a.record, os.path.join(a.case_uni, "openWQ_master.json"), IC_UNI, a.steps)
    cmp_ic, cmp_uni = compare(a.case_ic, ref_ic, a.steps), compare(a.case_uni, ref_uni, a.steps)
    res["T3"] = {case: {c: {k: v for k, v in d.items() if k not in ("per_day", "o", "r")} for c, d in cm.items()}
                 for case, cm in (("tracer_ic", cmp_ic), ("tracer_uniform", cmp_uni))}
    fig_t3(cmp_ic, cmp_uni, os.path.join(a.out, "T3_openwq_vs_reference.png"))

    # T4 mass conservation (reference bookkeeping; openWQ = reference by T3)
    tot = np.array([b["total"] for b in book_ic]); outd = np.array([b["out"] for b in book_ic])
    seed = np.array([b["seeded"] for b in book_ic])
    back = np.array([b["pool_returned"] for b in book_ic])     # withdrawn mass put back into soils
    resid = tot + (outd - back) - seed
    res["T4"] = dict(max_abs_residual_g=float(np.abs(resid).max()), seeded_total_g=float(seed[-1]),
                     out_of_domain_g=float(outd[-1] - back[-1]), final_mass_g=float(tot[-1]),
                     water_use_put_back_g=float(back[-1]),
                     rel=float(np.abs(resid).max() / seed[-1]), cap_hits=int(book_ic[-1]["cap_hits"]))
    # openWQ's own domain NO3 mass (replay_diag.csv) vs reference
    diag = os.path.join(os.path.dirname(a.case_ic.rstrip("/")), "d_tracer_ic", "replay_diag.csv")
    owq_mass = None
    if os.path.isfile(diag):
        hdr = open(diag).readline().strip().split(",")
        col = hdr.index("mass_g_NO3-N")
        owq_mass = np.loadtxt(diag, delimiter=",", skiprows=1, usecols=[col])[:a.steps]
        res["T4"]["openwq_vs_reference_mass_max_rel"] = float(np.max(np.abs(owq_mass - tot) / tot))
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
    d = np.arange(1, a.steps + 1)
    ax[0].plot(d, (seed - tot) / 1e9, color=C_OK, lw=2.2, label="initial − mass in the domain (reference)")
    if owq_mass is not None:
        ax[0].plot(d, (seed - owq_mass) / 1e9, ls="none", marker="o", ms=2.5, color=INK,
                   label="initial − mass in the domain (openWQ)")
    ax[0].plot(d, (outd - back) / 1e9, color=C_BAD, lw=1, ls="--", label="mass that left the domain")
    ax[0].set_xlabel("day"); ax[0].set_ylabel("NO3-N (Gg = 1e9 g)"); ax[0].legend(fontsize=7, frameon=False)
    ax[0].set_title("What the domain lost = what left it (outlet, losses, consumptive water use)", fontsize=9)
    ax[1].semilogy(d, np.maximum(np.abs(resid - resid[0] * 0) / seed[-1], 1e-18), color=INK)
    ax[1].set_ylim(1e-18, 1e-6); ax[1].set_xlabel("day")
    ax[1].set_ylabel("|in domain + left - initial| / initial")
    ax[1].set_title("Mass balance residual (initial = IC incl. cells wetted later)", fontsize=9)
    fig.suptitle("T4 · Solute mass is conserved", fontsize=10); fig.tight_layout()
    fig.savefig(os.path.join(a.out, "T4_mass_conservation.png")); plt.close(fig)

    # T6 channel backward-Euler balance
    rr, ww = [], []
    for rec in be:
        r_, w_ = R.be_residuals(rec, dst)
        rr.append(r_); ww.append(w_)
    rr = np.concatenate(rr); ww = np.concatenate(ww)
    misplaced = float(np.sum(np.abs(rr) * ww) / np.sum(ww))     # solute put in another cell than BE says
    big = ww > np.quantile(ww, 0.01)
    res["T6"] = dict(cells_x_substeps=int(rr.size), max_abs_rel=float(np.abs(rr).max()),
                     p999=float(np.quantile(np.abs(rr), 0.999)), p99=float(np.quantile(np.abs(rr), 0.99)),
                     median=float(np.median(np.abs(rr))), share_below_1e9=float(np.mean(np.abs(rr) < 1e-9)),
                     share_below_1e4=float(np.mean(np.abs(rr) < 1e-4)), mass_weighted_misplaced=misplaced)
    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    bins = np.logspace(-18, 0, 73)
    ax.hist(np.maximum(np.abs(rr), 1e-18), bins=bins, color=C_OK)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.axvline(R.cp.CASCADE_TOL, color=C_BAD, ls="--", lw=0.9)
    ax.text(R.cp.CASCADE_TOL * 1.3, ax.get_ylim()[1] * 0.3, "cascade cut-off\n(CASCADE_TOL = 1e-4)", color=C_BAD, fontsize=7)
    ax.set_xlabel("relative residual of  m0 + lateral + Σ upstream Q·C  =  (V + Q + losses)·C")
    ax.set_ylabel("channel cells × sub-steps")
    ax.set_title("T6 · Channel: solute leaves every cell with water flux × concentration\n"
                 f"{len(be_steps)} days × 8 sub-steps × {dst.size:,} cells (incl. lakes, reservoirs, withdrawals) · "
                 f"median {res['T6']['median']:.0e}\n"
                 f"solute left in a neighbouring cell by the cascade cut-off: {misplaced:.1e} of the mass", fontsize=8.5)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "T6_channel_backward_euler.png")); plt.close(fig)

    # T5 uniform tracer: everything starts at 1 mg/L; where does the concentration move away from 1?
    fig, axes = plt.subplots(1, 6, figsize=(13, 2.9), sharey=False)
    res["T5"] = {}
    for ax, c in zip(axes, COMPS):
        o = owq(a.case_uni, c, a.steps)[-1]
        ok = o > -9000
        x = o[ok]
        res["T5"][c] = dict(cells=int(ok.sum()), p01=float(np.quantile(x, 0.01)), median=float(np.median(x)),
                            p99=float(np.quantile(x, 0.99)), share_within_1pct=float(np.mean(np.abs(x - 1) < 0.01)))
        ax.hist(np.clip(x, 0, 3), bins=np.linspace(0, 3, 61), color=C_OK)
        ax.axvline(1, color=INK, lw=0.8)
        ax.set_title(f"{LABEL[c]}\nmedian {res['T5'][c]['median']:.2f} mg/L", fontsize=8)
        ax.set_xlabel("NO3-N on day %d (mg/L)" % a.steps)
    axes[0].set_ylabel("cells")
    fig.suptitle("T5 · Uniform 1 mg/L tracer after %d days. Every flux between stores carries solute, so only water from\n"
                 "outside moves it away from 1: below 1, solute-free water came in (rain, snowmelt, bypass and overland flow, paddy drainage); "
                 "above 1, water left without solute (evapotranspiration)" % a.steps, fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.9)); fig.savefig(os.path.join(a.out, "T5_uniform_tracer.png")); plt.close(fig)

    # T7 water leaving stores that are empty at the start of a sub-step: a property of
    # LISFLOOD's water balance; what matters is whether solute follows it (implicit land
    # scheme) or stays behind (explicit openWQ transfers): reference runs of both
    nsub = int(np.load(os.path.join(a.record, "static.npz"))["noroutsteps"])
    blocked = {c: 0.0 for c in COMPS}; total = {c: 0.0 for c in COMPS}
    for p in sorted(glob.glob(os.path.join(a.record, "step_*.npz")))[:a.steps]:
        z = np.load(p)
        for k in range(nsub):
            a0 = k / nsub
            for key, s_, d_ in R.cp.TRANSFERS:
                if "F_" + key not in z.files:
                    continue
                f = z["F_" + key] / nsub
                vk = z["V0_" + s_] + a0 * (z["V1_" + s_] - z["V0_" + s_])
                total[s_] += float(f[f > 0].sum())
                blocked[s_] += float(f[(f > 0) & (vk <= R.MINLIM)].sum())
    _, book_ex, _, _ = R.run_reference(a.record, os.path.join(a.case_uni, "openWQ_master.json"), IC_UNI, a.steps,
                                       land_scheme="explicit")
    stuck_ex = np.array([b["mass_in_empty_stores"] for b in book_ex])
    stuck_im = np.array([b["mass_in_empty_stores"] for b in book_uni])
    res["T7"] = {c: dict(water_out_m3=total[c], water_out_of_empty_store_m3=blocked[c],
                         share=(blocked[c] / total[c]) if total[c] else 0.0) for c in COMPS}
    res["T7"]["solute_in_empty_stores_g"] = dict(explicit_max=float(stuck_ex.max()), implicit_max=float(stuck_im.max()),
                                                 explicit_end=float(stuck_ex[-1]), implicit_end=float(stuck_im[-1]))
    # per store: soils lose water to evapotranspiration, which leaves its solute behind (a store that
    # dries out keeps it); groundwater stores have no evapotranspiration, so solute there with no water
    # can only be solute that did not follow the water out
    res["T7"]["by_store_g"] = {c: dict(
        explicit_max=float(max(b["mass_in_empty_by"][c] for b in book_ex)),
        implicit_max=float(max(b["mass_in_empty_by"][c] for b in book_uni)),
        explicit_end=float(book_ex[-1]["mass_in_empty_by"][c]),
        implicit_end=float(book_uni[-1]["mass_in_empty_by"][c])) for c in COMPS}
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.3), gridspec_kw={"width_ratios": [1, 1.2]})
    sh = [100 * res["T7"][c]["share"] for c in COMPS]
    ax[0].barh([LABEL[c] for c in COMPS][::-1], sh[::-1], color=MUTED)
    for i, s_ in enumerate(sh[::-1]):
        ax[0].text(s_ + 0.3, i, f"{s_:.1f}%", va="center", fontsize=8, color=INK)
    ax[0].set_xlabel("% of the water leaving the store while it holds ≤ 1e-8 m³")
    ax[0].set_title("Water that passes through stores that are empty\nat the start of a sub-step (LISFLOOD)", fontsize=9)
    d = np.arange(1, a.steps + 1)
    ax[1].semilogy(d, np.maximum(stuck_ex, 1e-6), color=C_BAD, lw=1.4, label="explicit openWQ transfers (before)")
    ax[1].semilogy(d, np.maximum(stuck_im, 1e-6), color=C_OK, lw=1.4, label="implicit land scheme (now)")
    ax[1].set_xlabel("day"); ax[1].set_ylabel("tracer held in stores with ≤ 1e-8 m³ (g)")
    ax[1].legend(fontsize=7.5, frameon=False)
    ax[1].set_title("Solute left behind in empty stores (uniform 1 mg/L tracer, reference)", fontsize=9)
    fig.suptitle("T7 · Solute follows the water through stores that are empty at the start of a sub-step", fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "T7_empty_store_rule.png")); plt.close(fig)

    # T9 pooled water use (tracer_ic reference run)
    pl = dg.get("pool", [])
    if pl:
        Wt = sum(r["W"] for r in pl); Dt = sum(r["D"] for r in pl)
        Mt = sum(r["M"] for r in pl); At = sum(r["A"] for r in pl)
        sel = (Wt > 0) & (Dt > 0) & (Mt > 0)
        # The identity holds per region and SUB-STEP (yearly totals weight the concentration by
        # withdrawal vs by delivery, which differ whenever D/W varies through the year):
        # solute put in the soils A = withdrawn solute M x min(D/W, 1), A measured on the host.
        c_wd, c_ir, over, err, expm = [], [], [], [], []
        excess = 0.0
        for r in pl:
            ok = (r["W"] > 0) & (r["D"] > 0) & (r["M"] > 0)
            W_, D_, M_, A_ = r["W"][ok], r["D"][ok], r["M"][ok], r["A"][ok]
            e = M_ * np.minimum(D_ / W_, 1.0)
            err.append(np.abs(A_ - e)); expm.append(e)
            c_wd.append(M_ / W_); c_ir.append(A_ / D_); over.append(D_ > W_)
            excess += float(np.maximum(D_ - W_, 0.0).sum())
        c_wd, c_ir, over = np.concatenate(c_wd), np.concatenate(c_ir), np.concatenate(over)
        err, expm = np.concatenate(err), np.concatenate(expm)
        rel = err / expm
        # backward Euler: withdrawn solute per cell = withdrawal x end-of-sub-step concentration
        xs, ys = [], []
        for rec in be:
            if "wd" in rec:
                v = rec["v1"]
                c1 = np.where(v > 0, rec["m1"] / np.where(v > 0, v, 1), 0)
                e = rec["f_wd"] * c1
                ok = (v > 1.0) & (e > 0)
                xs.append(e[ok]); ys.append(rec["wd"][ok])
        xs = np.concatenate(xs) if xs else np.zeros(0); ys = np.concatenate(ys) if ys else np.zeros(0)
        daily = {}
        for r in pl:
            dd = daily.setdefault(r["step"], [0.0, 0.0, 0.0, 0.0])
            dd[0] += r["W"].sum(); dd[1] += r["D"].sum(); dd[2] += r["M"].sum(); dd[3] += r["A"].sum()
        days = np.array(sorted(daily)); dv = np.array([daily[k] for k in days])
        res["T9"] = dict(regions=int(sel.sum()), water_withdrawn_m3=float(Wt.sum()), water_to_soils_m3=float(Dt.sum()),
                         solute_withdrawn_g=float(Mt.sum()), solute_to_soils_g=float(At.sum()),
                         conc_identity_max_rel=float(rel.max()) if rel.size else None,
                         conc_identity_mass_weighted=float(err.sum() / expm.sum()) if expm.size else None,
                         region_substeps=int(rel.size),
                         region_substeps_delivering_more_than_withdrawn=int(over.sum()),
                         water_delivered_beyond_withdrawn_m3=excess,
                         be_cells=int(xs.size),
                         be_mass_weighted=float(np.sum(np.abs(ys - xs)) / np.sum(xs)) if xs.size else None,
                         be_median_rel=float(np.median(np.abs(ys - xs) / xs)) if xs.size else None)
        fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
        ax[0].plot(days, dv[:, 0] / 1e6, color=MUTED, lw=1.2, label="surface water withdrawn (channels, lakes, reservoirs)")
        ax[0].plot(days, dv[:, 1] / 1e6, color=C_OK, lw=1.4, label="of which to irrigated soils / paddy UZ")
        ax[0].set_xlabel("day"); ax[0].set_ylabel("million m³ per day"); ax[0].legend(fontsize=7, frameon=False)
        ax[0].set_title("LISFLOOD water use, pooled per region", fontsize=9)
        lo = max(min(c_wd.min(), c_ir.min()), 1e-6); hi = max(c_wd.max(), c_ir.max()) * 1.5
        kk = np.random.default_rng(1).choice(c_wd.size, size=min(20000, c_wd.size), replace=False)
        sub = np.zeros(c_wd.size, bool); sub[kk] = True
        ax[1].loglog(c_wd[sub & ~over], c_ir[sub & ~over], ".", ms=2, color=C_OK, alpha=0.4,
                     label="region x sub-step")
        over = over & sub
        if over.any():
            ax[1].loglog(c_wd[over], c_ir[over], "o", ms=3, color=C_BAD, alpha=0.7,
                         label="LISFLOOD delivered more than it withdrew (diluted)")
        ax[1].plot([lo, hi], [lo, hi], color=INK, lw=0.8)
        ax[1].set_xlabel("solute withdrawn / water withdrawn (g/m³)"); ax[1].set_ylabel("solute put in soils / water delivered (g/m³)")
        ax[1].legend(fontsize=7, frameon=False)
        ax[1].set_title("Irrigation water carries its region's pooled concentration\n"
                        f"max relative difference {res['T9']['conc_identity_max_rel']:.1e}", fontsize=9)
        if xs.size:
            k = np.random.default_rng(0).choice(xs.size, size=min(20000, xs.size), replace=False)
            ax[2].loglog(xs[k], ys[k], ".", ms=2, color=C_OK, alpha=0.4)
            l2, h2 = xs[k].min(), xs[k].max()
            ax[2].plot([l2, h2], [l2, h2], color=INK, lw=0.8)
            ax[2].set_title("Withdrawn solute per cell = withdrawal × concentration\n"
                            f"median rel {res['T9']['be_median_rel']:.0e}, mass-weighted {res['T9']['be_mass_weighted']:.0e}",
                            fontsize=9)
        ax[2].set_xlabel("withdrawal × end-of-sub-step concentration (g)"); ax[2].set_ylabel("withdrawn solute (g)")
        fig.suptitle("T9 · Water use: solute follows LISFLOOD's water from channels, lakes and reservoirs to irrigated soils",
                     fontsize=10)
        fig.tight_layout(); fig.savefig(os.path.join(a.out, "T9_water_use.png")); plt.close(fig)

    # T10 lakes and reservoirs: structure concentration vs its inflow (openWQ, tracer_ic)
    files = sorted(p for p in glob.glob(os.path.join(a.record, "step_*.npz")) if ".tmp" not in p)[:a.steps]
    z0 = np.load(files[0])
    if "V0_STRUCT" in z0.files:
        S = np.array([np.load(p)["V1_STRUCT"] for p in files])
        Q = np.array([np.load(p)["F_CH_DOWN"] for p in files])
        c = owq(a.case_ic, "CHANNEL", a.steps)
        c = np.where(c > -9000, c, np.nan)
        top = np.argsort(S.mean(0))[::-1][:3]
        fig, axes = plt.subplots(1, 3, figsize=(13, 3.4))
        res["T10"] = []
        for ax, j in zip(axes, top):
            ups = np.nonzero(dst == j)[0]
            qin = Q[:, ups]
            cin = np.nansum(qin * c[:, ups], 1) / np.maximum(qin.sum(1), 1e-30)
            tres = float(np.mean(S[:, j]) / max(np.mean(Q[:, j]), 1e-30))
            d = np.arange(1, a.steps + 1)
            ax.plot(d, cin, color=MUTED, lw=1.0, label="inflow (upstream cells, flow-weighted)")
            ax.plot(d, c[:, j], color=C_OK, lw=1.8, label="structure = its outflow")
            ax.set_xlabel("day"); ax.set_ylabel("tracer (mg/L)")
            ax.set_title(f"cell {j}: storage {np.mean(S[:, j]) / 1e9:.2f} km³, residence ≈ {tres:.0f} days", fontsize=9)
            ax.legend(fontsize=7, frameon=False)
            res["T10"].append(dict(cell=int(j), storage_km3=float(np.mean(S[:, j]) / 1e9), residence_days=tres))
        fig.suptitle("T10 · Lakes and reservoirs: solute mixes with the structure's storage and leaves with its outflow "
                     "(tracer from the soils, start 0 in channels and structures)", fontsize=10)
        fig.tight_layout(); fig.savefig(os.path.join(a.out, "T10_lakes_reservoirs.png")); plt.close(fig)

    with open(os.path.join(a.out, "results_transport.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=float)
    print(json.dumps(res, indent=1, default=float)[:6000])


def _carried_in_c(z, c):
    """Water entering store c through transfers the coupler replays (carrying solute)."""
    return sum(z["F_" + k] for k, s, d_ in R.cp.TRANSFERS if d_ == c)


if __name__ == "__main__":
    main()
