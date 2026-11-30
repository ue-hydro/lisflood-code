#!/usr/bin/env python3
"""Assemble the coupling-verification figures and results into one HTML page.

usage: python build_report.py FIG_DIR OUT_HTML
"""
import base64
import json
import os
import sys

FIG, OUT = sys.argv[1], sys.argv[2]


def img(name):
    p = os.path.join(FIG, name)
    if not os.path.isfile(p):
        return f'<p class="missing">{name} not produced</p>'
    b = base64.b64encode(open(p, "rb").read()).decode()
    return f'<img src="data:image/png;base64,{b}" alt="{name}">'


def load(name):
    p = os.path.join(FIG, name)
    return json.load(open(p)) if os.path.isfile(p) else {}


wb, tr, ld = load("results_waterbalance.json"), load("results_transport.json"), load("results_loads.json")
T = lambda v, f="{:.1e}": (f.format(v) if isinstance(v, (int, float)) else "—")
nan = float("nan")
t1 = wb.get("T1", {})
land = ["SOIL_TOP_A", "SOIL_TOP_B", "SOIL_SUB", "UPPER_ZONE", "LOWER_ZONE"]
land_closure = max((t1.get(s, {}).get("closure_rel", nan) for s in land), default=nan)
ch_other = t1.get("CHANNEL_non_structure", {}).get("closure_rel", nan)
ch_struct = t1.get("CHANNEL_structure", {}).get("closure_rel", nan)
t2max = max((v.get("max_rel", 0.0) for v in wb.get("T2", {}).values()), default=nan)
t3max = max((v.get("max_abs", 0.0) for case in tr.get("T3", {}).values() for v in case.values()), default=nan)
t0 = wb.get("T0", {})
t4 = tr.get("T4", {})
t6 = tr.get("T6", {})
t7 = tr.get("T7", {}).get("solute_in_empty_stores_g", {})
t9 = tr.get("T9", {})
_t7s = tr.get("T7", {}).get("by_store_g", {})
t7_lz = _t7s.get("LOWER_ZONE", {}).get("implicit_max", nan)
t7_other = sum(v.get("implicit_max", 0.0) for k, v in _t7s.items() if k != "LOWER_ZONE") if _t7s else nan
t10 = tr.get("T10", [])
SHORT = {"SOIL_TOP_A": "topsoil 1a", "SOIL_TOP_B": "soil 1b", "SOIL_SUB": "soil layer 2", "UPPER_ZONE": "upper groundwater",
         "LOWER_ZONE": "lower groundwater", "CHANNEL": "rivers"}
steps = tr.get("steps", t0.get("steps", "—"))


def verdict(ok):
    return "pass" if ok else "fail"


rows = [
    ("T0", "The new LISFLOOD hooks and the probe leave LISFLOOD's hydrology unchanged",
     f"{t0.get('bitwise_identical_steps', '—')} of {t0.get('steps', '—')} days identical, bit for bit, to the earlier "
     f"production recording (the two fields the coupler now splits: through their sums, max rel. "
     f"{T(t0.get('split_fields_max_rel'))})",
     verdict(t0.get("bitwise_identical_steps") == t0.get("steps"))),
    ("T1", "Every LISFLOOD water term of every mapped store is accounted for (closure)",
     f"land stores ≤ {T(land_closure)}; channel {T(ch_other)}; lake/reservoir cells {T(ch_struct)} "
     "(LISFLOOD's own inflow lag at structures, see T1)", verdict(land_closure < 1e-10 and ch_other < 1e-8)),
    ("T2", "The transfers handed to openWQ equal LISFLOOD's own terms",
     f"max relative difference {T(t2max)} over {len(wb.get('T2', {}))} identities", verdict(t2max < 1e-8)),
    ("T3", "openWQ moves exactly the solute the coupler asks for (independent reference)",
     f"max |difference| {T(t3max)} mg/L over {steps} days, every compartment and cell", verdict(t3max < 1e-6)),
    ("T4", "Solute mass is conserved", f"residual {T(t4.get('rel'))} of the initial mass",
     verdict(isinstance(t4.get("rel"), float) and t4["rel"] < 1e-12)),
    ("T6", "Channel, lakes and reservoirs: solute leaves each cell with water flux × concentration",
     f"median residual {T(t6.get('median'))}; {T(t6.get('mass_weighted_misplaced'))} of the mass deposited one cell "
     "early by the cascade cut-off (1e-4)", verdict(isinstance(t6.get("median"), float) and t6["median"] < 1e-9)),
    ("T7", "Solute follows water through stores that are empty at the start of a sub-step",
     f"tracer left in empty stores: {T(t7.get('explicit_max'), '{:.2g}')} g with the explicit transfers, "
     f"{T(t7_other, '{:.2g}')} g now in soils, upper groundwater and rivers; lower groundwater "
     f"{T(t7_lz, '{:.2g}')} g, all in cells LISFLOOD has pumped to ≤ 0 storage (see T7)",
     verdict(isinstance(t7_other, float) and t7_other < 1.0)),
    ("T9", "Water use: solute goes where LISFLOOD's abstracted water goes",
     f"per region and sub-step, the solute put into the irrigated soils = the region's withdrawn solute × the share of "
     f"its water delivered (mass-weighted rel. {T(t9.get('conc_identity_mass_weighted'))}, max {T(t9.get('conc_identity_max_rel'))} "
     f"on tiny additions); "
     f"withdrawn solute = withdrawal × concentration (median {T(t9.get('be_median_rel'), '{:.0e}')})",
     verdict(isinstance(t9.get("conc_identity_mass_weighted"), float) and t9["conc_identity_mass_weighted"] < 1e-9)),
    ("T10", "Lakes and reservoirs hold solute with their storage",
     "; ".join(f"{d['storage_km3']:.1f} km³, residence ≈ {d['residence_days']:.0f} d" for d in t10[:3]) or "—", "info"),
    ("T5", "Uniform 1 mg/L tracer: only water entering or leaving the domain moves it away from 1",
     "median after the year: " + ", ".join(f"{SHORT.get(k, k)} {v['median']:.2f}"
                                           for k, v in tr.get("T5", {}).items()), "info"),
    ("T8", "How much of the river NO3-N comes from the year's loads",
     f"median {100 * ld.get('median_share_scored_window', nan):.2g} %, 90th percentile "
     f"{100 * ld.get('p90_share_scored_window', nan):.2g} % (1 Mar–31 Dec): in one year the loads hardly reach the rivers "
     "(soil layer 2 turns over in ≈ 18 years, see T8)", "info"),
]
badge = {"pass": "Holds", "fail": "Does not hold", "info": "Diagnostic"}
table = "\n".join(f'<tr class="{c}"><td class="id">{i}</td><td>{q}</td><td>{r}</td>'
                  f'<td><span class="b {c}">{badge[c]}</span></td></tr>' for i, q, r, c in rows)
n_fail = sum(1 for r in rows if r[3] == "fail")

html = f"""<title>Coupling Verification</title>
<meta name="claude:viewport-fit-sides" content="cover">
<style>
:root {{ --bg:#fbfaf7; --fg:#1f2328; --mut:#5d6670; --line:#e3e0d8; --card:#ffffff; --ok:#1f7a4d; --okbg:#e5f3ea;
        --bad:#b4410f; --badbg:#fbeadf; --inf:#2f5f8f; --infbg:#e6eef7; --acc:#2f6f9f; }}
@media (prefers-color-scheme: dark) {{ :root:not([data-theme="light"]) {{ --bg:#14171a; --fg:#e8e6e1; --mut:#9aa3ad;
        --line:#2b3036; --card:#1b1f23; --ok:#5fc48f; --okbg:#173326; --bad:#f08a55; --badbg:#3a2216; --inf:#8fb8e0;
        --infbg:#1b2a3a; --acc:#7fb3dd; color-scheme: dark }} }}
:root[data-theme="dark"] {{ --bg:#14171a; --fg:#e8e6e1; --mut:#9aa3ad; --line:#2b3036; --card:#1b1f23; --ok:#5fc48f;
        --okbg:#173326; --bad:#f08a55; --badbg:#3a2216; --inf:#8fb8e0; --infbg:#1b2a3a; --acc:#7fb3dd; color-scheme: dark }}
body {{ background:var(--bg); color:var(--fg); font:15px/1.55 Inter, system-ui, -apple-system, sans-serif; }}
main {{ max-width:1060px; margin:0 auto; padding-block:28px 64px;
        padding-left:max(16px, env(safe-area-inset-left, 0px)); padding-right:max(16px, env(safe-area-inset-right, 0px)); }}
h1 {{ font-size:1.7rem; margin:0 0 .3rem; text-wrap:balance; }}
h2 {{ font-size:1.15rem; margin:2.2rem 0 .5rem; text-wrap:balance; }}
p {{ max-width:72ch; }}
.sub {{ color:var(--mut); margin:0 0 1.4rem; }}
.tbl {{ overflow-x:auto; border:1px solid var(--line); border-radius:10px; background:var(--card); }}
table {{ border-collapse:collapse; width:100%; min-width:640px; font-size:.9rem; }}
td {{ padding:.55rem .7rem; border-top:1px solid var(--line); vertical-align:top; }}
tr:first-child td {{ border-top:0; }}
td.id {{ font-weight:600; color:var(--acc); white-space:nowrap; }}
.b {{ display:inline-block; padding:.1rem .5rem; border-radius:999px; font-size:.78rem; font-weight:600; white-space:nowrap; }}
.b.pass {{ color:var(--ok); background:var(--okbg); }} .b.fail {{ color:var(--bad); background:var(--badbg); }}
.b.info {{ color:var(--inf); background:var(--infbg); }}
figure {{ margin:1rem 0 0; background:#fff; border:1px solid var(--line); border-radius:10px; padding:10px; overflow-x:auto; }}
figure img {{ display:block; max-width:100%; height:auto; margin:0 auto; }}
.missing {{ color:var(--bad); }}
ul {{ max-width:74ch; padding-left:1.2rem; }} li {{ margin:.3rem 0; }}
code {{ font-size:.85em; }}
</style>
<main>
<h1>LISFLOOD × openWQ coupling verification</h1>
<p class="sub">Columbia at Beaver Army Terminal · 30,454 LISFLOOD cells · 2 Jan – 31 Dec 2015 ({steps} daily steps,
8 openWQ sub-steps) · coupler with the implicit land scheme, lake/reservoir storage and pooled water use ·
tests and figures produced by <code>src/lisflood/openwq/tests/verify_coupling/</code> in the lisflood-code fork</p>

<h2>Result</h2>
<p>{"Every test holds." if n_fail == 0 else f"{n_fail} test(s) do not hold; see the table."} Solute now moves along every
path LISFLOOD's water takes between stores: through soil layers and groundwater stores even when they start a
sub-step empty, into layer 1b with the infiltration that overflows 1a, through lakes and reservoirs with their
storage, and from channels, lakes and reservoirs to the irrigated soils and paddy fields of each water-use region
(pooled, as LISFLOOD pools the water), and from groundwater to the soil it irrigates. openWQ moves exactly what the
coupler asks for, and mass is conserved. Water from outside the stores (rain, snowmelt, bypass and overland flow, paddy
drainage) carries no solute, and evapotranspiration leaves solute behind, as LISFLOOD's water does.</p>
<div class="tbl"><table>{table}</table></div>

<h2>T1 · Every LISFLOOD water term of every store, and what the coupler does with it</h2>
<p>Captured inside LISFLOOD by a read-only probe that wraps its modules at run time (no LISFLOOD file edited).
Each store's change equals the sum of its terms to machine precision, so no term is missing; no term is orange
(water moving between stores without solute). The CHANNEL compartment of a lake or reservoir pixel is the channel plus
the structure's storage. At those 50 pixels LISFLOOD takes a structure's inflow from the previous routing sub-step
(<code>reservoir.py</code>, <code>lakes.py</code>), so some inflow is in transit at the end of every day. Fitted on the
whole year, the day-to-day residual follows a lag of 1.01 routing sub-steps at the 34 reservoir pixels (r = 0.81) and
0.80 sub-steps at the 16 lake pixels (r = 0.67); taking that lag out removes about half of the residual. The rest is
not attributed with daily records (inflow changing within the day is the likely cause). Solute mass is not affected
(openWQ never moves more than a store holds); only the concentration at these 50 pixels is.</p>
<figure>{img("T1_flux_inventory.png")}</figure>

<h2>T2 · The coupler hands openWQ LISFLOOD's own numbers</h2>
<figure>{img("T2_coupler_equals_lisflood.png")}</figure>

<h2>T3 · openWQ against an independent reference</h2>
<p>A pure-numpy stand-in for the openWQ host (openWQ's advection rule as written in <code>native_adv.cpp</code>, its
1e-8 m³ minimum-volume rule, and the same mass access the coupler uses for pooled water use) runs behind the real
coupler on the same recording. NO3-N is made conservative by setting the four rates that touch it to zero through the
template (<code>bgc_global_parameter_overrides</code>).</p>
<figure>{img("T3_openwq_vs_reference.png")}</figure>

<h2>T4 · Mass conservation</h2>
<figure>{img("T4_mass_conservation.png")}</figure>

<h2>T6 · River network, lakes and reservoirs: backward-Euler transport</h2>
<figure>{img("T6_channel_backward_euler.png")}</figure>

<h2>T7 · Stores that are empty at the start of a sub-step</h2>
<p>openWQ skips any transfer whose source holds ≤ 1e-8 m³ (<code>couplercalls/CC_runspace.cpp</code>). The implicit land
scheme moves the solute of the stores upstream straight to where it ends the sub-step, so water passing through an
empty store carries it.</p>
<figure>{img("T7_empty_store_rule.png")}</figure>
<p>The solute still held without water sits in the lower groundwater of cells LISFLOOD has pumped to zero or below:
groundwater abstraction can take the lower zone below zero and LISFLOOD lets it stay there ("LZ can be indefinitely
negative", <code>waterabstraction.py</code>; there is no lateral groundwater flow). Water percolating into such a cell
refills the deficit, so its solute stays; groundwater pumped from it carries none (openWQ sees no water); when the
store turns positive again the solute it gathered leaves with the first water. In the Columbia recording 198 cells
(0.7%) go below zero at some point in 2015 (33 at the end of the year).</p>

<h2>T9 · Water use</h2>
<p>LISFLOOD pools each water-use region's channel withdrawals and lake/reservoir abstractions and serves the region's
irrigation, paddy rice and consumptive uses from that pool (<code>waterabstraction.py</code>). openWQ removes the withdrawn
solute with the water; the coupler adds up what each region withdrew and puts the irrigation and paddy share into the
destination cells in proportion to their water, before the sub-step closes. Groundwater irrigation is an openWQ
transfer from the cell's lower groundwater to its soil.</p>
<figure>{img("T9_water_use.png")}</figure>

<h2>T10 · Lakes and reservoirs</h2>
<figure>{img("T10_lakes_reservoirs.png")}</figure>

<h2>T5 · Uniform-tracer test</h2>
<figure>{img("T5_uniform_tracer.png")}</figure>

<h2>T8 · Do the year's loads reach the rivers?</h2>
<p>RN with the loads switched on and off through the template, same recording, same initial conditions: the share of
river NO3-N that comes from the year's loads is tiny (median {100 * ld.get('median_share_scored_window', nan):.2g} %;
mean channel NO3-N {ld.get('mean_conc_on', nan):.4f} vs {ld.get('mean_conc_off', nan):.4f} mg/L). The loads go into the
topsoil; the water that leaves the topsoil for the rivers does so through soil layer 2, which in LISFLOOD's water
balance holds ≈ 551 km³ and passes on ≈ 30 km³ a year (turnover ≈ 18 years over the basin; layer 1b ≈ 1.5 years, of
which most leaves as transpiration; groundwater ≈ 1 year). Rain, snowmelt, bypass and overland flow, the fast paths,
carry no solute. So one year from the initial conditions measures the initial conditions, not the loads: the
nitrogen stores need a spin-up before calibration (multi-year cycling of the recording, being measured).</p>
<figure>{img("T8_loads_share.png")}</figure>

<h2>Choices that remain</h2>
<ul>
<li>Rain, snowmelt, preferential (bypass) flow and overland flow carry no solute: in LISFLOOD they are new water from
  the atmosphere, not water leaving a store (the topsoil EWF can give infiltration a concentration).</li>
<li>Evapotranspiration leaves solute behind, including irrigation water LISFLOOD counts as transpired immediately.</li>
<li>Paddy-rice drainage water has no source in LISFLOOD and so carries no solute.</li>
<li>The channel cascade deposits the last 1e-4 of a travelling share in the cell it has reached (T6).</li>
<li>Lower groundwater that LISFLOOD pumps to zero or below keeps the solute that percolates into it and releases it
  when it refills (T7); kept as LISFLOOD's water has it (decided 28 Nov), to be watched in the observed-vs-simulated
  check.</li>
</ul>
</main>
"""
open(OUT, "w").write(html)
print("wrote", OUT, os.path.getsize(OUT) // 1024, "kB")
