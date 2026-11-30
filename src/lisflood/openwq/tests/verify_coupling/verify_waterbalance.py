#!/usr/bin/env python3
"""Coupling verification, LISFLOOD side (tests T1, T2), with figures.

Input: a probe recording (run_probe.py): the coupler's own fields (V0_/V1_/F_) plus
every term of each store's water balance as LISFLOOD computed it (D_*).

T0  The probe run reproduces the production recording bit for bit (same LISFLOOD).
T1  Flux inventory: for every store, cell and step, the change of the store the
    coupler sees (V1 - V0) equals the sum of LISFLOOD's own terms (closure), and
    every term is classified by what the coupler does with it.
T2  The transfers the coupler hands openWQ (F_*) are LISFLOOD's terms (identity).

usage: python verify_waterbalance.py PROBE_RECORD PRODUCTION_RECORD OUT_DIR
"""
import glob
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

INK, MUTED, GRID = "#1f2328", "#6e7781", "#d0d7de"
CLS = {  # what the coupler does with a LISFLOOD water term
    "carried": ("#2f6f9f", "replayed: solute moves with the water"),
    "ewf": ("#7fa7c9", "rain / snowmelt infiltration: enters with the topsoil EWF concentration"),
    "rain": ("#c9d6e3", "rain / snowmelt water: carries no solute by origin"),
    "nosrc": ("#d9c9a8", "water with no source in LISFLOOD (paddy drainage): carries no solute"),
    "et": ("#b8b8b8", "evapo(transpi)ration: water leaves, solute stays"),
    "missing": ("#c2410c", "LISFLOOD moves water between stores, solute NOT moved"),
}
plt.rcParams.update({"font.size": 8.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "figure.dpi": 130})

# store -> list of (label, sign, expression on the step's fields, class). CHANNEL is the
# coupler's CHANNEL compartment: the channel plus, on lake/reservoir pixels, the
# structure's storage (coupler structures="storage"), so the diverted inflow and the
# structure's outflow are internal to it.
TERMS = {
    "SOIL_TOP_A": [
        ("infiltration staying in 1a", +1, "D_INF-D_OVF_1A_1B", "ewf"),
        ("irrigation stored in 1a", +1, "D_IRR_dW1a", "carried"),
        ("rice irrigation", +1, "D_RICE_dW1a", "missing"),
        ("seepage 1a -> 1b", -1, "D_SEEP_1A_1B", "carried"),
        ("soil evaporation", -1, "D_ES1A", "et"),
        ("transpiration", -1, "D_TA1A", "et"),
    ],
    "SOIL_TOP_B": [
        ("seepage 1a -> 1b", +1, "D_SEEP_1A_1B", "carried"),
        ("infiltration overflowing 1a into 1b", +1, "D_OVF_1A_1B", "ewf"),
        ("irrigation stored in 1b", +1, "D_IRR_dW1b", "carried"),
        ("rice irrigation", +1, "D_RICE_dW1b", "missing"),
        ("seepage 1b -> 2", -1, "D_SEEP_1B_2", "carried"),
        ("soil evaporation", -1, "D_ES1B", "et"),
        ("transpiration", -1, "D_TA1B", "et"),
    ],
    "SOIL_SUB": [
        ("seepage 1b -> 2", +1, "D_SEEP_1B_2", "carried"),
        ("irrigation / rice", +1, "D_IRR_dW2+D_RICE_dW2", "missing"),
        ("seepage 2 -> upper groundwater (incl. drains -> channel)", -1, "D_SEEP_2_UZ", "carried"),
    ],
    "UPPER_ZONE": [
        ("seepage from layer 2", +1, "D_SEEP_2_UZ", "carried"),
        ("preferential (bypass) flow", +1, "D_PREF", "rain"),
        ("paddy-rice percolation", +1, "F_RICE_PERC_UZ", "carried"),
        ("paddy-rice drainage", +1, "D_RICE_dUZ+D_IRR_dUZ-F_RICE_PERC_UZ", "nosrc"),
        ("outflow to channel", -1, "D_UZOUT", "carried"),
        ("percolation to lower groundwater", -1, "D_PERC_UZ_LZ", "carried"),
    ],
    "LOWER_ZONE": [
        ("percolation from upper groundwater", +1, "D_LZ_IN_PERC", "carried"),
        ("outflow to channel", -1, "D_LZOUT", "carried"),
        ("groundwater loss", -1, "D_GWLOSS", "carried"),
        ("groundwater abstraction: irrigation of the cell's soil", -1, "F_LZ_IRR_TOPA+F_LZ_IRR_TOPB", "carried"),
        ("groundwater abstraction: consumption + return flow", +1, "D_ABS_dLZ+D_RICE_dLZ+F_LZ_IRR_TOPA+F_LZ_IRR_TOPB", "carried"),
    ],
    "CHANNEL": [
        ("inflow from upstream cells", +1, "UPIN", "carried"),
        ("upper + lower groundwater outflow", +1, "D_UZOUT+D_LZOUT", "carried"),
        ("overland flow / direct runoff", +1, "D_OF_TO_CH", "rain"),
        ("groundwater-abstraction return flow", +1, "F_LZ_ABS_CH", "carried"),
        ("outflow to the downstream cell", -1, "F_CH_DOWN", "carried"),
        ("open-water evaporation", -1, "D_EVA_CH", "et"),
        ("channel withdrawals (water use, pooled per region)", -1, "F_CH_ABS_OUT", "carried"),
        ("lake + reservoir abstraction (water use, pooled)", -1, "F_CH_WDS_OUT", "carried"),
        ("transmission loss", -1, "F_CH_TRANS_OUT", "carried"),
    ],
}
LABEL = {"SOIL_TOP_A": "Soil layer 1a", "SOIL_TOP_B": "Soil layer 1b", "SOIL_SUB": "Soil layer 2",
         "UPPER_ZONE": "Upper groundwater", "LOWER_ZONE": "Lower groundwater",
         "CHANNEL": "Channel (+ lake / reservoir storage)"}
# coupler transfer -> the LISFLOOD term(s) it must equal
IDENT = [
    ("F_INFIL_TOPA+F_INFIL_TOPB", "D_INF", "infiltration"),
    ("F_INFIL_TOPB", "D_OVF_1A_1B", "overflow 1a->1b"),
    ("F_TOPA_TOPB", "D_SEEP_1A_1B", "seepage 1a->1b"),
    ("F_TOPB_SUB", "D_SEEP_1B_2", "seepage 1b->2"),
    ("F_SUB_UZ+F_SUB_CH", "D_SEEP_2_UZ", "seepage 2->UZ (+drains)"),
    ("F_UZ_LZ", "D_PERC_UZ_LZ", "percolation UZ->LZ"),
    ("F_UZ_CH+F_SUB_CH", "D_UZOUT", "UZ outflow (+drains)"),
    ("F_LZ_CH", "D_LZOUT", "LZ outflow"),
    ("F_LZ_OUT", "D_GWLOSS", "groundwater loss"),
    ("F_LZ_ABS_OUT+F_LZ_ABS_CH+F_LZ_IRR_TOPA+F_LZ_IRR_TOPB", "-D_ABS_dLZ", "groundwater abstraction"),
    ("V0_STRUCT", "D_STRUCT_STORAGE0", "lake + reservoir storage"),
    ("IRR_1A_COUPLER", "D_IRR_dW1a", "irrigation split 1a/1b"),
]
# fields the coupler defines differently from the recordings made before 2026-11-28
# (T0 compares them through these sums)
T0_SUMS = {"F_INFIL_TOPA": "F_INFIL_TOPA+F_INFIL_TOPB",
           "F_LZ_ABS_OUT": "F_LZ_ABS_OUT+F_LZ_IRR_TOPA+F_LZ_IRR_TOPB"}


def ev(z, expr, extra):
    """Sum of '+'/'-' separated field names (z: step fields, extra: derived arrays)."""
    import re
    tot = 0.0
    for sign, part in re.findall(r"([+-]?)([A-Za-z0-9_]+)", expr):
        if part in extra:
            v = extra[part]
        elif part in z.files if hasattr(z, "files") else part in z:
            v = z[part]
        else:
            v = 0.0                      # term absent in this recording (option off)
        tot = tot + (-v if sign == "-" else v)
    return tot


def main():
    probe, prod, out = sys.argv[1], sys.argv[2], sys.argv[3]
    os.makedirs(out, exist_ok=True)
    files = sorted(p for p in glob.glob(os.path.join(probe, "step_*.npz")) if ".tmp" not in p)
    st = np.load(os.path.join(probe, "static.npz"))
    dst = np.asarray(st["dst_ix"]).astype(np.int64)
    n = int(st["ncells"])
    res = {"T0": {}, "T1": {}, "T2": {}}

    # T0: the new run (new LISFLOOD hooks + probe) reproduces LISFLOOD of the earlier
    # production recording: every field it has, bit for bit (two fields the coupler now
    # splits: through their sums)
    same, nsum, maxrel = 0, 0, 0.0
    for p in files:
        q = os.path.join(prod, os.path.basename(p))
        if not os.path.isfile(q):
            continue
        a, b = np.load(p), np.load(q)
        ok = True
        for k in b.files:
            if k in T0_SUMS:
                x, y = ev(a, T0_SUMS[k], {}), b[k]
                maxrel = max(maxrel, float(np.max(np.abs(x - y) / np.maximum(np.abs(y), 1e-6))))
                nsum += 1
            else:
                ok &= bool(np.array_equal(a[k], b[k]))
        same += ok
    res["T0"] = dict(steps=len(files), bitwise_identical_steps=int(same), split_fields_max_rel=maxrel)

    # structure pixels (lakes, reservoirs): outflow or storage seen during the run
    struct = np.zeros(n, bool)
    for p in files:
        z = np.load(p)
        struct |= (z["D_LAKE_OUT"] > 0) | (z["D_RES_OUT"] > 0) | (z["D_STRUCT_STORAGE0"] > 0)
    dates = [tuple(np.load(p)["date"][:3]) for p in (files[0], files[-1])]
    period = "%d/%d – %d/%d/%d" % (dates[0][2], dates[0][1], dates[1][2], dates[1][1], dates[1][0])

    tot = {s: {t[0]: 0.0 for t in TERMS[s]} for s in TERMS}
    clo = {s: dict(abs_res=0.0, abs_flux=0.0, max_cell_rel=0.0) for s in TERMS}
    clo_ns = dict(abs_res=0.0, abs_flux=0.0)
    clo_st = dict(abs_res=0.0, abs_flux=0.0)
    ident = {k[2]: dict(max_abs=0.0, max_rel=0.0, x=[], y=[]) for k in IDENT}
    rng = np.random.default_rng(0)
    START_UP = 3     # LISFLOOD's own cold-start transient (first steps after initialisation)
    clo_su = {s_: dict(abs_res=0.0, abs_flux=0.0) for s_ in TERMS}
    for istep, p in enumerate(files, 1):
        z = np.load(p)
        q = z["F_CH_DOWN"]
        up = np.bincount(dst[dst >= 0], weights=q[dst >= 0], minlength=n)
        # the coupler moves solute with the upstream inflow into every cell; at lake and
        # reservoir cells LISFLOOD puts that water into the structure's storage instead
        extra = {"UPIN": up, "STRUCT_IN": np.where(struct, up, 0.0)}
        irr = z["F_IRR_SW_TOPA"] + z["F_IRR_SW_TOPB"] + z["F_LZ_IRR_TOPA"] + z["F_LZ_IRR_TOPB"]
        with np.errstate(divide="ignore", invalid="ignore"):
            wa = np.where(irr > 0, (z["F_IRR_SW_TOPA"] + z["F_LZ_IRR_TOPA"]) / irr, 0.0)
        extra["IRR_1A_COUPLER"] = wa * (z["D_IRR_dW1a"] + z["D_IRR_dW1b"])
        for s, terms in TERMS.items():
            dv = z["V1_" + s] - z["V0_" + s]
            if s == "CHANNEL":
                dv = dv + z["V1_STRUCT"] - z["V0_STRUCT"]
            ssum = np.zeros(n); sabs = np.zeros(n)
            for lab, sg, expr, cls in terms:
                v = sg * ev(z, expr, extra)
                ssum += v; sabs += np.abs(v)
                tot[s][lab] += float(np.sum(v))
            r = dv - ssum
            if istep <= START_UP:
                clo_su[s]["abs_res"] += float(np.abs(r).sum()); clo_su[s]["abs_flux"] += float(sabs.sum())
                continue
            clo[s]["abs_res"] += float(np.abs(r).sum()); clo[s]["abs_flux"] += float(sabs.sum())
            scale = np.maximum(sabs, np.abs(z["V0_" + s]) * 1e-12 + 1e-6)
            clo[s]["max_cell_rel"] = max(clo[s]["max_cell_rel"], float(np.max(np.abs(r) / scale)))
            if s == "CHANNEL":
                clo_ns["abs_res"] += float(np.abs(r[~struct]).sum()); clo_ns["abs_flux"] += float(sabs[~struct].sum())
                clo_st["abs_res"] += float(np.abs(r[struct]).sum()); clo_st["abs_flux"] += float(sabs[struct].sum())
        for cexp, dexp, lab in IDENT:
            c, d = ev(z, cexp, extra), ev(z, dexp, extra)
            dd = np.abs(c - d)
            ident[lab]["max_abs"] = max(ident[lab]["max_abs"], float(dd.max()))
            sel = d > 1.0
            if sel.any():
                ident[lab]["max_rel"] = max(ident[lab]["max_rel"], float(np.max(dd[sel] / d[sel])))
                k = rng.choice(np.nonzero(sel)[0], size=min(300, int(sel.sum())), replace=False)
                ident[lab]["x"].append(d[k]); ident[lab]["y"].append(c[k])
    for s in TERMS:
        res["T1"][s] = dict(terms_m3=tot[s], closure_rel=clo[s]["abs_res"] / max(clo[s]["abs_flux"], 1e-300),
                            max_cell_rel=clo[s]["max_cell_rel"],
                            closure_rel_startup_days=clo_su[s]["abs_res"] / max(clo_su[s]["abs_flux"], 1e-300))
    res["T1"]["CHANNEL_non_structure"] = dict(closure_rel=clo_ns["abs_res"] / max(clo_ns["abs_flux"], 1e-300),
                                             structure_pixels=int(struct.sum()))
    res["T1"]["CHANNEL_structure"] = dict(closure_rel=clo_st["abs_res"] / max(clo_st["abs_flux"], 1e-300))
    for lab in ident:
        res["T2"][lab] = dict(max_abs_m3=ident[lab]["max_abs"], max_rel=ident[lab]["max_rel"])

    # ---- figure T1: every term of every store, coloured by what the coupler does with it
    area = float(np.sum(st["pixel_area_m2"])) if "pixel_area_m2" in st.files else None
    fig, axes = plt.subplots(3, 2, figsize=(12, 10.5))
    for ax, s in zip(axes.flat, TERMS):
        labs = [t[0] for t in TERMS[s]]
        vals = np.array([tot[s][l] for l in labs])
        mm = vals / area * 1e3 if area else vals
        cols = [CLS[t[3]][0] for t in TERMS[s]]
        y = np.arange(len(labs))[::-1]
        ax.barh(y, mm, color=cols)
        ax.set_yticks(y); ax.set_yticklabels(labs, fontsize=7.5)
        ax.axvline(0, color=INK, lw=0.6)
        unit = "mm over the basin" if area else "m3"
        ax.set_xlabel(f"{len(files)}-day total, {unit}  (+ into the store, − out)")
        ax.set_title(f"{LABEL[s]} · closure {res['T1'][s]['closure_rel']:.1e}"
                     + (f"\n(lake/reservoir cells {res['T1']['CHANNEL_structure']['closure_rel']:.1e}, "
                        f"other cells {res['T1']['CHANNEL_non_structure']['closure_rel']:.1e})" if s == "CHANNEL" else ""),
                     fontsize=9, color=INK)
        if s == "CHANNEL":
            ax.set_xscale("symlog", linthresh=1.0)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c, _ in CLS.values()]
    fig.legend(handles, [l for _, l in CLS.values()], loc="lower center", ncol=2, frameon=False, fontsize=8.5)
    fig.suptitle(f"T1 · Every LISFLOOD water term of every store the coupler maps (Columbia, {period})\n"
                 "closure = Σ|ΔV − Σ terms| / Σ|terms| from day 4 (days 1–3: LISFLOOD cold start)", fontsize=10, color=INK)
    fig.tight_layout(rect=(0, 0.05, 1, 0.97))
    fig.savefig(os.path.join(out, "T1_flux_inventory.png")); plt.close(fig)

    # ---- figure T2: coupler transfers vs LISFLOOD terms
    fig, axes = plt.subplots(3, 4, figsize=(12, 8.4))
    for ax, (cexp, dexp, lab) in zip(axes.flat, IDENT):
        if ident[lab]["x"]:
            x = np.concatenate(ident[lab]["x"]); y = np.concatenate(ident[lab]["y"])
            ax.loglog(x, y, ".", ms=2, color=CLS["carried"][0], alpha=0.5)
            lo, hi = x.min(), x.max()
            ax.plot([lo, hi], [lo, hi], color=INK, lw=0.7)
        ax.set_title(f"{lab}\nmax rel diff {res['T2'][lab]['max_rel']:.1e}", fontsize=8)
        ax.set_xlabel(f"LISFLOOD ({dexp})", fontsize=7); ax.set_ylabel(f"coupler ({cexp})", fontsize=7)
    fig.suptitle("T2 · What the coupler hands openWQ is exactly what LISFLOOD computed (m³ per cell and day)",
                 fontsize=10, color=INK)
    fig.tight_layout(); fig.savefig(os.path.join(out, "T2_coupler_equals_lisflood.png")); plt.close(fig)

    with open(os.path.join(out, "results_waterbalance.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps(res, indent=1)[:5000])


if __name__ == "__main__":
    main()
