"""OpenWQ coupler for OS-LISFLOOD (the JRC/GloFAS hydrological model).

Forward (one-way) coupling: the LISFLOOD water balance drives the OpenWQ solute
balance. The hydrology is NOT modified -- the hooks only *read* LISFLOOD state
and flux variables (``self.var.*``) and replay the water transfers into OpenWQ,
as the other OpenWQ hosts (SUMMA, CRHM, mizuRoute, FLUXOS, dHBV) do.

Because the coupling is one-way, the SAME transfers can be replayed either
  * in-process  (settings option ``OpenWQ``: LISFLOOD -> openwq_py every step), or
  * offline     (option ``OpenWQRecord``: LISFLOOD writes the coupling fields of
                 every step to ``OpenWQRecordDir``; ``replay.py`` then drives
                 openWQ from them).
Both paths go through ``collect_fields`` (what is read from LISFLOOD) and
``LisfloodOpenWQCoupler.advance`` (what is sent to openWQ), so they are
identical by construction. The offline path keeps LISFLOOD's and openWQ's
memory peaks apart (global GloFAS domain: 6.2 M cells x 6 compartments).

OpenWQ cells = LISFLOOD *compressed* (masked) 1-D pixels; each compartment is
declared with nx = number of pixels, ny = nz = 1.

Compartments and transfers (verified against OS-LISFLOOD v5.0.0 source:
soilloop.py, soil.py, groundwater.py, surface_routing.py, routing.py, lakes.py,
reservoir.py, riceirrigation.py, waterabstraction.py, Lisflood_dynamic.py).
LISFLOOD keeps soil/UZ stores PER VEGETATION FRACTION (dims vegetation x pixel);
every store and flux is reduced to a pixel average with LISFLOOD's own weighting
(``var.deffraction`` = sum over soil fractions weighted by SoilFraction, i.e. the
``*Pixel`` variables LISFLOOD itself uses for its water balance), then converted
mm -> m3 with ``var.MMtoM3``.

  OpenWQ compartment  LISFLOOD store            transfers replayed (per step)
  ------------------  ------------------------  ----------------------------------
  SOIL_TOP_A          deffraction(W1a)          in : Infiltration that stays in 1a (EWF, topsoil)
                                                     irrigation (water use, see below)
                                                     [rain_paths "through_topsoil": + PrefFlowPixel
                                                      + soil surface runoff, which leave again:]
                                                out: SeepTopToSubPixelA -> SOIL_TOP_B
                                                     PrefFlowPixel -> UPPER_ZONE      (rain_paths)
                                                     sum(SurfaceRunSoil) -> CHANNEL   (rain_paths)
  SOIL_TOP_B          deffraction(W1b)          in : Infiltration that overflows 1a (EWF, topsoil;
                                                     soilloop.py: W1b += max(W1a + Infiltration - WS1a, 0))
                                                     irrigation (water use)
                                                out: SeepTopToSubPixelB -> SOIL_SUB
  SOIL_SUB            deffraction(W2)           out: SeepSubToGWPixel   -> UPPER_ZONE
                                                     (drained-irrigation part -> CHANNEL)
  UPPER_ZONE          deffraction(UZ)           in : paddy-rice percolation (water use)
                                                out: GwPercUZLZPixel    -> LOWER_ZONE
                                                     UZOutflowPixel     -> CHANNEL
  LOWER_ZONE          LZ                        out: LZOutflowToChannelPixel -> CHANNEL
                                                     GwLossPixel        -> out of domain
                                                     groundwater abstraction (water use):
                                                       irrigation part -> SOIL_TOP_A/B of the cell,
                                                       return-flow part -> CHANNEL, rest out
  CHANNEL             ChanM3 (m3)               out: withdrawal_CH_actual_M3 (water use)
                      + lake / reservoir             LakeAbstractionM3 + ReservoirAbstractionM3 (water use)
                        storage on structure         TransLossWBM3 -> out (transmission loss)
                        pixels                       ChanQAvg*DtSec -> downstream pixel
                                                     (var.downstruct, LddChan); pits
                                                     -> out of domain (sea / sink)

Lakes and reservoirs (``structures``): LISFLOOD diverts the inflow of a structure
pixel (bincount of ChanQAvgDt over var.downstruct) into the lake/reservoir store
and releases the store's outflow into the pixel's channel (routing.py,
lakes.py, reservoir.py). With ``structures="storage"`` (default) the CHANNEL
volume of a structure pixel is ChanM3 + LakeStorageM3 + ReservoirStorageM3, so the
solute that reaches a structure mixes with its storage and leaves with its
outflow (residence time = storage / outflow). ``"passthrough"`` keeps the runs
made before 2026-11-28 (structure storage ignored: zero residence time).

Water use (``water_use``, option wateruse, waterabstraction.py/riceirrigation.py):
LISFLOOD pools the surface water of every water-use region (var.WUseRegionC):
channel withdrawals of all the region's pixels and lake/reservoir abstractions
are one supply, of which the irrigation of each irrigated pixel (put into its
W1a/W1b) and the percolation of each paddy-rice pixel (put into its UZ) take a
share; the rest (domestic, industry, livestock, energy consumption and the
paddy-rice flooding/evaporation) leaves the system. Groundwater abstraction is
per pixel: the irrigation part goes into the pixel's own W1a/W1b, the rest leaves
(return flow to the channel, when LISFLOOD has any). With ``water_use="pooled"``
(default) the solute follows exactly these paths: openWQ removes the withdrawn
solute with the channel's water (backward Euler, below); the coupler adds up,
per region, the mass of every mobile species withdrawn in the sub-step (the
same fractions of the same start-of-sub-step masses openWQ moves, including its
1e-8 m3 skip rule) and puts the region's irrigation/percolation share into the
destination cells (``set_mass_array``, before the sub-step's time_end), in
proportion to the water each receives. Groundwater irrigation is an openWQ
transfer LOWER_ZONE -> SOIL_TOP_A/B. Irrigation water that LISFLOOD does not store
in the soil (added to Ta when 1a/1b are at their fill level) evaporates; as for all
evapotranspiration, its solute stays (split 1a/1b as the stored irrigation water,
all to 1a when none is stored). ``"out"`` keeps the runs made before 2026-11-28
(withdrawn solute leaves the domain, irrigation water carries none).

Water that changes a store without a solute transfer -- rain/snow on open water,
overland flow, preferential flow (rain and snowmelt that bypass the soil matrix),
evapotranspiration, open-water evaporation, paddy-rice drainage water (no source
in LISFLOOD), the groundwater-body smoothing of LZ -- only changes the volume
OpenWQ gets from LISFLOOD each sub-step (solute is conserved; concentration
follows).

Intra-step terms (``StepCapture``): the overflow of infiltration into 1b and the
irrigation/percolation amounts are local variables of soilloop.py and
waterabstraction.py; Lisflood_dynamic calls ``before_soil``, ``before_wateruse``
and ``after_wateruse`` of the coupler/recorder (only when option OpenWQ or
OpenWQRecord is on) to snapshot the stores around those modules and obtain them
with LISFLOOD's own formulas. Without these hooks the coupler falls back to the
earlier behaviour (all infiltration into 1a, no irrigation solute).

Time stepping: OpenWQ advances in ``substeps`` equal parts of the LISFLOOD
step (default: LISFLOOD's own channel-routing sub-steps, ``NoRoutSteps``), so
solute can travel as many pixels per LISFLOOD day as LISFLOOD's routing has
sub-steps. Per sub-step: volumes interpolated linearly between the start and
end of the LISFLOOD step, fluxes = step total / substeps, source volume for
the exported fraction = start-of-sub-step volume (openWQ convention), volume at
time_end = end-of-sub-step volume (so output concentration = mass / volume).

Channel transport (``channel_scheme``): openWQ's native advection is explicit
upwind (a cell exports min(Q dt/V, 1) of its START-of-step mass and receives
mass only at the end of the step), which is consistent only for a Courant
number Q dt/V <= 1. LISFLOOD's kinematic routing is implicit and moves water
through many small channel cells per routing sub-step (median daily Q/V ~10,
p99 ~60 in the Columbia), so with the explicit scheme the mass that arrives in
a cell cannot leave in the same sub-step, piles up in the cell's small volume
and inflates concentrations by up to the Courant number (dissolved O2 above
saturation, NO3 x2 at typical stations), and solute travels one cell per
sub-step. The default ``"implicit"`` scheme therefore routes the channel with
backward-Euler upwind weights, issued as openWQ moves: of the mass that enters
channel cell j in a sub-step (the cell's own start-of-step mass, or the
lateral inflow from SOIL_SUB / UPPER_ZONE / LOWER_ZONE), the fraction
V_j/(V_j+F_j) stays, F_down_j/(V_j+F_j) passes to the downstream cell (and is
split there in the same way) and F_loss_j/(V_j+F_j) leaves the domain
(withdrawals, transmission losses, and the downstream share at outlets/pits),
with V_j the end-of-sub-step volume and F_j = F_down_j + F_loss_j. This is
mass-conserving, keeps concentrations within the range of the inflows at any
Courant number, and lets solute travel as far per sub-step as the water does.
``"explicit"`` keeps the plain openWQ transfers (runs made before this change).

Land transport (``land_scheme``): openWQ moves no solute out of a store that
holds <= 1e-8 m3 at the start of a sub-step (couplercalls/CC_runspace.cpp), and
the upper groundwater store is often empty while water passes through it. The
default ``"implicit"`` scheme routes the soil and groundwater stores of every
cell with the same backward-Euler weights as the channel, joined to the channel
cascade (``_route_land_implicit``), so throughflow carries solute even when the
store starts empty. ``"explicit"`` keeps the plain transfers (runs before
2026-11-28).
"""
from __future__ import annotations

import contextlib
import datetime
import json
import os
import warnings

import numpy as np


def read_owq_json(path):
    """Read an openWQ JSON file (openWQ allows full-line ``//`` comments, as
    written by openWQ's supporting-scripts generator)."""
    with open(path) as fh:
        txt = "\n".join(l for l in fh.read().splitlines()
                        if not l.lstrip().startswith("//"))
    return json.loads(txt)


def ewf_names_from_master(master_json):
    """External-water-flux names declared in a generated openWQ master file
    (EXTERNAL_INPUTFLUX_NAME of each OPENWQ_INPUT/EXTERNAL_WATER_FLUXES file).
    Paths in the master are relative to its own folder (openWQ's convention)."""
    base = os.path.dirname(os.path.abspath(master_json))
    master = read_owq_json(master_json)
    names = []
    for entry in master.get("OPENWQ_INPUT", {}).get("EXTERNAL_WATER_FLUXES", {}).values():
        ewf = read_owq_json(os.path.join(base, entry["FILEPATH"]))
        for k, block in ewf.items():
            if k != "METADATA" and isinstance(block, dict):
                n = block.get("EXTERNAL_INPUTFLUX_NAME")
                if n and n not in names:
                    names.append(n)
    return names


def mobile_species_from_master(master_json):
    """(species names in openWQ's order, indices of the mobile ones) from the
    generated biogeochemistry file (CHEMICAL_SPECIES LIST + BGC_GENERAL_MOBILE_SPECIES):
    openWQ's advection moves only the mobile species. None if not determinable.
    PHREEQC module: openWQ's species are the PhreeqcRM components in PhreeqcRM's
    order (H2O, H, O, Charge, then the elements alphabetically, as the engine log
    lists them); the mobile ones are BGC_GENERAL_MOBILE_SPECIES."""
    try:
        case = os.path.dirname(os.path.abspath(master_json))
        bgc = read_owq_json(master_json)["MODULES"]["BIOGEOCHEMISTRY"]
        mod = read_owq_json(os.path.join(case, bgc["MODULE_CONFIG_FILEPATH"]))
        if str(bgc.get("MODULE_NAME", "")).upper() == "PHREEQC":
            mobile = list(mod["BGC_GENERAL_MOBILE_SPECIES"])
            species = ["H2O", "H", "O", "Charge"] + sorted(m for m in mobile if m not in ("H2O", "H", "O", "Charge"))
            return species, [species.index(s) for s in mobile]
        cs = mod["CHEMICAL_SPECIES"]
        species = [cs["LIST"][k] for k in sorted(cs["LIST"], key=int)]
        mobile = cs.get("BGC_GENERAL_MOBILE_SPECIES", species)
        return species, [species.index(s) for s in mobile]
    except Exception:
        return None


# Ordered so the index is stable across declare/set/move calls. Must equal the
# LISFLOOD compartments of openWQ's generator (Gen_Input_Driver.LISFLOOD_COMPARTMENTS,
# hostmodel = "lisflood"); tests/deep_test_nitrogen.py checks the two agree.
COMPARTMENTS = [
    "SOIL_TOP_A",
    "SOIL_TOP_B",
    "SOIL_SUB",
    "UPPER_ZONE",
    "LOWER_ZONE",
    "CHANNEL",
]

# (flux key, source compartment, recipient compartment or None = out of domain)
# in the order they are replayed within a sub-step. CH_DOWN is the per-pixel
# downstream transfer (recipient pixel = downstream pixel).
TRANSFERS = [
    ("TOPA_TOPB", "SOIL_TOP_A", "SOIL_TOP_B"),
    ("PREF_UZ",   "SOIL_TOP_A", "UPPER_ZONE"),   # preferential (bypass) flow (rain_paths "through_topsoil")
    ("RUNOFF_CH", "SOIL_TOP_A", "CHANNEL"),      # soil surface runoff     (rain_paths "through_topsoil")
    ("TOPB_SUB",  "SOIL_TOP_B", "SOIL_SUB"),
    ("SUB_UZ",    "SOIL_SUB",   "UPPER_ZONE"),
    ("SUB_CH",    "SOIL_SUB",   "CHANNEL"),
    ("UZ_LZ",     "UPPER_ZONE", "LOWER_ZONE"),
    ("UZ_CH",     "UPPER_ZONE", "CHANNEL"),
    ("LZ_CH",     "LOWER_ZONE", "CHANNEL"),
    ("LZ_OUT",    "LOWER_ZONE", None),
    ("LZ_ABS_CH", "LOWER_ZONE", "CHANNEL"),     # groundwater abstraction returned to channel
    ("LZ_ABS_OUT", "LOWER_ZONE", None),         # groundwater abstraction (water use) leaving
    ("LZ_IRR_TOPA", "LOWER_ZONE", "SOIL_TOP_A"),  # groundwater irrigation stored in / applied to 1a
    ("LZ_IRR_TOPB", "LOWER_ZONE", "SOIL_TOP_B"),  # ... and 1b of the same pixel
    ("CH_ABS_OUT", "CHANNEL",   None),          # channel withdrawal (water use, pooled per region)
    ("CH_WDS_OUT", "CHANNEL",   None),          # lake + reservoir abstraction (water use, pooled)
    ("CH_TRANS_OUT", "CHANNEL", None),          # channel transmission loss (option TransLoss)
    ("CH_DOWN",   "CHANNEL",    "CHANNEL"),
]
# infiltration (carrier of the topsoil external water flux) and where it goes
INFLOW_KEY = "INFIL_TOPA"
INFLOWS = [("INFIL_TOPA", "SOIL_TOP_A"), ("INFIL_TOPB", "SOIL_TOP_B")]
# destinations of the region-pooled surface water (water_use="pooled"): m3 per step
# each destination cell receives from its water-use region's supply
POOL_KEYS = [("IRR_SW_TOPA", "SOIL_TOP_A"), ("IRR_SW_TOPB", "SOIL_TOP_B"),
             ("RICE_PERC_UZ", "UPPER_ZONE")]
WITHDRAWAL_KEYS = ("CH_ABS_OUT", "CH_WDS_OUT")      # the region's surface-water supply
FLUX_KEYS = [k for k, _ in INFLOWS] + [t[0] for t in TRANSFERS] + [k for k, _ in POOL_KEYS]

# Channel transfers routed by the implicit cascade (channel_scheme="implicit"):
# lateral inflows into CHANNEL (flux keys grouped by source compartment) and the
# channel's outflows (downstream routing, withdrawals, transmission losses).
CHANNEL_INFLOWS = [("SOIL_TOP_A", ("RUNOFF_CH",)),
                   ("SOIL_SUB", ("SUB_CH",)), ("UPPER_ZONE", ("UZ_CH",)),
                   ("LOWER_ZONE", ("LZ_CH", "LZ_ABS_CH"))]
CHANNEL_LOSSES = ("CH_ABS_OUT", "CH_WDS_OUT", "CH_TRANS_OUT")
CASCADE_KEYS = {"RUNOFF_CH", "SUB_CH", "UZ_CH", "LZ_CH", "LZ_ABS_CH", "CH_DOWN"} | set(CHANNEL_LOSSES)
RAIN_KEYS = ("PREF_UZ", "RUNOFF_CH")      # rain-origin flows routed through SOIL_TOP_A (rain_paths)
# Soil and groundwater stores in LISFLOOD's drainage order (each drains only to later
# ones, to its cell's channel or out of the domain -- except groundwater irrigation,
# LOWER_ZONE -> SOIL_TOP_A/B, closed in _route_land_implicit) and the transfers routed by
# the implicit land scheme (land_scheme="implicit").
LAND = ["SOIL_TOP_A", "SOIL_TOP_B", "SOIL_SUB", "UPPER_ZONE", "LOWER_ZONE"]
LAND_KEYS = {k for k, s, d in TRANSFERS if s in LAND}
BACK_KEYS = {"LZ_IRR_TOPA", "LZ_IRR_TOPB"}        # land transfers to an earlier store
CASCADE_TOL = 1e-4        # deposit the travelling share where it is once < this fraction would go on
CASCADE_KMAX = 5000       # safety cap on cells followed per sub-step (remainder stays there)
MINLIM = 1e-8             # openWQ skips a transfer with wflux or source volume <= this [m3]
                          # (OpenWQ_hostModelConfig.hpp watervol_minlim / waterflux_minlim)

# Dependency variables declared to openWQ (symbols the BGC templates can use in
# their kinetics). All come from LISFLOOD's daily mean air temperature Tavg
# [deg C], the only temperature LISFLOOD has; no state is kept, so they are the
# same in the in-process run (option OpenWQ), the replay and a forecast run.
#   T        air temperature [deg C]      e.g. nitrogen_simple.json: 1.08^(T - 20)
#   Tair_K   air temperature [K]          e.g. RN templates: stream temperature
#                                         a_Tw + b_Tw*(Tair_K - 273.15)
#   Tsoil_K  air temperature not below    LISFLOOD has no soil thermal model, so
#            0 deg C [K]                  soil and groundwater reactions use the
#                                         daily air temperature with the 0 deg C
#                                         floor the RN templates also apply to
#                                         plant uptake, O2 saturation and stream
#                                         temperature
T_K0 = 273.15
DEPENDENCIES = ["T", "Tair_K", "Tsoil_K"]


def temperature_dependencies(tavg_degc):
    """Values of DEPENDENCIES (same order) from LISFLOOD's Tavg [deg C]."""
    t = np.ascontiguousarray(tavg_degc, dtype=float)
    return [t, np.ascontiguousarray(t + T_K0), np.ascontiguousarray(np.maximum(t, 0.0) + T_K0)]


# ---------------------------------------------------------------------------
# What is read from LISFLOOD
# ---------------------------------------------------------------------------
def _pix(var, x):
    """Pixel average (mm over the pixel) of a LISFLOOD store/flux: arrays with a
    'vegetation' dimension are reduced with LISFLOOD's own ``deffraction``
    (sum over soil fractions weighted by SoilFraction); a bare (vegetation,
    pixel) array that lost its dims label gets the identical weighting."""
    dims = getattr(x, "dims", None)
    if dims is not None and "vegetation" in tuple(dims):
        return np.asarray(var.deffraction(x), dtype=float)
    a = np.asarray(x, dtype=float)
    if a.ndim == 2:
        return (np.asarray(var.SoilFraction, dtype=float) * a).sum(0)
    return a


def _vals(x):
    """Plain float array of a LISFLOOD variable (labelled arrays keep it in .values)."""
    return np.asarray(getattr(x, "values", x), dtype=float)


def _veg_copy(var, name):
    """Copy of a (vegetation, pixel) LISFLOOD store [mm]."""
    return np.array(_vals(getattr(var, name)), dtype=float, copy=True)


def _ncells(var):
    return int(np.asarray(var.LZ).shape[-1])


def _option(name):
    try:
        from lisflood.global_modules.settings import LisSettings
        return bool(LisSettings.instance().options.get(name, False))
    except Exception:
        return False


def store_volumes(var):
    """Water volume (m3) of every OpenWQ compartment from the current LISFLOOD
    state (pixel averages, LISFLOOD's own fraction weighting). CHANNEL is the
    channel alone; lake/reservoir storage is ``structure_storage``."""
    mm = np.asarray(var.MMtoM3, dtype=float)
    n = _ncells(var)
    v = {
        "SOIL_TOP_A": _pix(var, var.W1a) * mm,
        "SOIL_TOP_B": _pix(var, var.W1b) * mm,
        "SOIL_SUB":   _pix(var, var.W2) * mm,
        "UPPER_ZONE": _pix(var, var.UZ) * mm,
        "LOWER_ZONE": np.asarray(var.LZ, dtype=float) * mm,
        "CHANNEL":    np.asarray(var.ChanM3, dtype=float),
    }
    return {k: np.ascontiguousarray(np.broadcast_to(a, (n,)), dtype=float) for k, a in v.items()}


def structure_storage(var):
    """Lake and reservoir storage [m3] on their pixels (0 elsewhere): the full-pixel
    arrays LakeStorageM3 / ReservoirStorageM3 LISFLOOD keeps between steps (and
    waterabstraction.py draws from), else the compressed ones put back on
    LakeIndex / ReservoirIndex. Zero when lakes/reservoirs are not simulated."""
    n = _ncells(var)
    s = np.zeros(n)
    for idx, full, cc in (("LakeIndex", "LakeStorageM3", "LakeStorageM3CC"),
                          ("ReservoirIndex", "ReservoirStorageM3", "ReservoirStorageM3CC")):
        i = getattr(var, idx, None)
        for name in (full, cc):
            x = getattr(var, name, None)
            if x is None:
                continue
            x = np.nan_to_num(np.asarray(x, dtype=float).ravel())
            if x.size == n:
                s += x
                break
            if i is not None and np.size(i) == x.size:
                np.add.at(s, np.asarray(i, dtype=np.int64).ravel(), x)
                break
    return s


def infiltration_overflow_mm(var, w1a_before_soil):
    """Infiltration that LISFLOOD puts into layer 1b because 1a is full
    (soilloop.soilColumnsWaterBalance: after soil evaporation is taken from 1a,
    W1a = min(WS1a, W1a + Infiltration), W1b += max(W1a + Infiltration - WS1a, 0)),
    per (vegetation, pixel) in mm, from W1a just before soilloop.dynamic_soil."""
    sl = var.soilloop_module
    lu = np.asarray(sl.index_landuse_all)
    g = lambda name: _vals(getattr(var, name))[lu]           # (landuse, pix) -> (veg, pix)
    wres1a, ws1a = g("WRes1a"), g("WS1a")
    es, inf = _veg_copy(var, "ESAct"), _veg_copy(var, "Infiltration")
    frozen = np.broadcast_to(np.asarray(getattr(var, "isFrozenSoil", False), dtype=bool), es.shape[-1:])
    es1a = np.minimum(es, w1a_before_soil - wres1a)
    w1a_e = np.where(frozen, w1a_before_soil, np.maximum(w1a_before_soil - es1a, wres1a))
    return np.maximum(w1a_e + inf - ws1a, 0.0)


class StepCapture:
    """LISFLOOD terms of one step that the end-of-step state does not keep.

    Called from Lisflood_dynamic (through the coupler/recorder hooks of the same
    names): ``begin_step`` before any hydrology, ``before_soil`` right before
    soilloop.dynamic_soil, ``before_wateruse`` right before
    riceirrigation.dynamic and ``after_wateruse`` right after
    waterabstraction.dynamic. ``extra`` then holds (pixel m3 per step):
      INFIL_OVF   infiltration put into 1b because 1a is full
      IRR_SW      irrigation water from the region's surface water applied to the pixel
      IRR_GW      irrigation water from the pixel's groundwater (LZ)
      IRR_WA      share of the pixel's irrigation stored in 1a (rest 1b; 1 if none stored)
      RICE_PERC   paddy-rice percolation into UZ (taken from the region's surface water)
      WD_STRUCT   lake + reservoir abstraction (part of the region's surface water)
    """

    def __init__(self, var):
        self.var = var
        self.v_start = None
        self.s_start = None
        self.extra = {}
        self.calls = set()
        self._w1a_soil = None
        self._pre_wu = None
        self._warned = False

    def begin_step(self):
        v = self.var
        self.v_start = store_volumes(v)
        self.s_start = structure_storage(v)
        self.extra = {}
        self.calls = {"begin_step"}
        self._w1a_soil = None
        self._pre_wu = None

    def before_soil(self):
        self._w1a_soil = _veg_copy(self.var, "W1a")
        self.calls.add("before_soil")

    def before_wateruse(self):
        v = self.var
        mm = np.asarray(v.MMtoM3, dtype=float)
        if self._w1a_soil is not None:
            self.extra["INFIL_OVF"] = _pix(v, infiltration_overflow_mm(v, self._w1a_soil)) * mm
        self._pre_wu = {k: _veg_copy(v, k) for k in ("W1a", "W1b", "UZ")}
        self.calls.add("before_wateruse")

    def after_wateruse(self):
        v = self.var
        self.calls.add("after_wateruse")
        if self._pre_wu is None:
            return
        n = _ncells(v)
        mm = np.asarray(v.MMtoM3, dtype=float)
        d1a = np.maximum(_pix(v, _veg_copy(v, "W1a") - self._pre_wu["W1a"]) * mm, 0.0)
        d1b = np.maximum(_pix(v, _veg_copy(v, "W1b") - self._pre_wu["W1b"]) * mm, 0.0)
        duz = np.maximum(_pix(v, _veg_copy(v, "UZ") - self._pre_wu["UZ"]) * mm, 0.0)
        z = np.zeros(n)
        irr_sw, irr_gw = z, z
        if _option("wateruse"):
            if _option("cropsEPIC"):
                raise NotImplementedError("openWQ coupling: water use with option cropsEPIC "
                                          "(EPIC irrigation) is not mapped")
            irr = np.broadcast_to(np.asarray(getattr(v, "abstraction_SwGw_actual_irrigation_M3", 0.0),
                                             dtype=float), (n,))
            # waterabstraction.py: groundwater-fed irrigation = GWfed_fraction_irrigation x
            # abstraction_SwGw_required_irrigation_M3 (= required - re-used water); the
            # surface-water part is what the region's supply delivered
            gwfed = np.asarray(getattr(v.waterabstraction_module, "GWfed_fraction_irrigation", 0.0), dtype=float)
            req = (np.asarray(getattr(v, "abstraction_required_irrigation_M3", 0.0), dtype=float)
                   - np.asarray(getattr(v, "abstraction_Reuse_irrigation_M3", 0.0), dtype=float))
            irr_gw = np.clip(np.broadcast_to(gwfed * req, (n,)), 0.0, irr)
            irr_sw = np.maximum(irr - irr_gw, 0.0)
            wds = (np.nan_to_num(np.asarray(getattr(v, "LakeAbstractionM3", 0.0), dtype=float))
                   + np.nan_to_num(np.asarray(getattr(v, "ReservoirAbstractionM3", 0.0), dtype=float)))
            self.extra["WD_STRUCT"] = np.ascontiguousarray(np.broadcast_to(wds, (n,)), dtype=float)
        rice = z
        if _option("riceIrrigation") and _option("wateruse"):
            # riceirrigation.py: RicePercolationM3 (part of the paddy-rice abstraction from the
            # region's surface water) is added to UZ of the Rainfed_prescribed fraction during
            # planting <= day < harvest - 20 (with the drainage water, which has no source)
            iveg = list(v.vegetation).index("Rainfed_prescribed")
            sf = _vals(v.SoilFraction)[iveg]
            ha20 = np.asarray(v.RiceHarvestDay1, dtype=float) - 20
            ha20 = np.where(ha20 < 0, 365 + ha20, ha20)
            day = float(v.CalendarDay)
            perc = np.where((day >= np.asarray(v.RicePlantingDay1, dtype=float)) & (day < ha20),
                            np.asarray(v.RicePercolation, dtype=float) * np.asarray(v.RiceFraction, dtype=float)
                            * mm * float(v.DtDay), 0.0)
            rice = np.minimum(np.where(sf > 0, np.broadcast_to(perc, (n,)), 0.0), duz)
        tot = d1a + d1b
        with np.errstate(divide="ignore", invalid="ignore"):
            wa = np.where(tot > 0, d1a / tot, 1.0)
        self.extra.update(IRR_SW=np.ascontiguousarray(irr_sw, dtype=float),
                          IRR_GW=np.ascontiguousarray(irr_gw, dtype=float),
                          IRR_WA=np.ascontiguousarray(wa, dtype=float),
                          RICE_PERC=np.ascontiguousarray(rice, dtype=float))

    def check(self):
        missing = {"before_soil", "before_wateruse", "after_wateruse"} - self.calls
        if missing and not self._warned:
            warnings.warn("openWQ coupling: LISFLOOD did not call %s; infiltration overflow and "
                          "water-use solute are not carried (earlier behaviour)" % sorted(missing))
            self._warned = True


def _drained_seepage_mm(var):
    """Part of SeepSubToGW that LISFLOOD sends straight to the channel through
    drainage systems (option drainedIrrigation: soilloop.py adds
    DrainedFraction*SeepSubToGW to UZOutflow of IRRIGATED, non-paddy vegetation
    fractions). Returned as a pixel average in mm."""
    n = _ncells(var)
    df = np.asarray(getattr(var, "DrainedFraction", 0.0), dtype=float)
    seep = np.asarray(var.SeepSubToGW, dtype=float)
    if not np.any(df > 0) or seep.ndim != 2:
        return np.zeros(n)
    veg = list(var.vegetation)
    is_irr = np.array([var.VEGETATION_LANDUSE[v] == "Irrigated" for v in veg])
    crop = getattr(var, "crop_module", None)
    paddy = list(getattr(crop, "paddy_crops", [])) if crop is not None else []
    is_irr &= ~np.array([v in paddy for v in veg])
    sf = np.asarray(var.SoilFraction, dtype=float)   # (vegetation, pixel), as deffraction
    drained = np.zeros(n)
    for i, irr in enumerate(is_irr):
        if irr:
            drained += sf[i] * np.where(df > 0, df * seep[i], 0.0)
    return drained


def step_fluxes(var, extra=None):
    """Water transfers of the LISFLOOD step just computed (m3 per step).
    ``extra``: the intra-step terms of StepCapture (absent -> earlier behaviour)."""
    extra = extra or {}
    mm = np.asarray(var.MMtoM3, dtype=float)
    n = _ncells(var)
    z = np.zeros(n)
    dr = _drained_seepage_mm(var)
    # water use (option wateruse, waterabstraction.py): groundwater abstraction
    # (m3/step, removed from LZ) of which a part returns to the channel within
    # the step (returnflow_GwAbs2Channel_M3_routStep per routing sub-step), a part
    # irrigates the pixel's soil (IRR_GW) and the rest is consumed; channel
    # withdrawal (m3/step). Absent when water use is off -> zero.
    gw_abs = np.asarray(getattr(var, "abstraction_GW_actual_M3", 0.0), dtype=float)
    gw_ret = (np.asarray(getattr(var, "returnflow_GwAbs2Channel_M3_routStep", 0.0), dtype=float)
              * float(getattr(var, "NoRoutSteps", 1)))
    infil = np.asarray(var.InfiltrationPixel, dtype=float) * mm
    ovf = np.minimum(extra.get("INFIL_OVF", z), np.maximum(infil, 0.0))
    irr_gw, irr_sw = extra.get("IRR_GW", z), extra.get("IRR_SW", z)
    wa = extra.get("IRR_WA", 1.0)
    # rain-origin flows that bypass the soil matrix (rain_paths): preferential flow
    # (soil.py: PrefFlowPixel = deffraction(PrefFlow), added to UZ in soilloop.py) and
    # the soil fractions' surface runoff (surface_routing.py: SurfaceRunSoil, landuse x
    # pixel, already weighted by SoilFraction), mm -> m3. DirectRunoff (sealed areas,
    # open water) is not included: it never touches a soil.
    pref = np.asarray(getattr(var, "PrefFlowPixel", 0.0), dtype=float) * mm
    srs = getattr(var, "SurfaceRunSoil", None)
    if srs is None:
        runoff_soil = z
    else:
        runoff_soil = np.sum(np.asarray(srs.values, dtype=float), axis=srs.dims.index("landuse")) * mm
    f = {
        "INFIL_TOPA": infil - ovf,
        "INFIL_TOPB": ovf,
        "TOPA_TOPB":  np.asarray(var.SeepTopToSubPixelA, dtype=float) * mm,
        "PREF_UZ":    pref,
        "RUNOFF_CH":  runoff_soil,
        "TOPB_SUB":   np.asarray(var.SeepTopToSubPixelB, dtype=float) * mm,
        "SUB_UZ":     (np.asarray(var.SeepSubToGWPixel, dtype=float) - dr) * mm,
        "SUB_CH":     dr * mm,
        "UZ_LZ":      np.asarray(var.GwPercUZLZPixel, dtype=float) * mm,
        "UZ_CH":      (np.asarray(var.UZOutflowPixel, dtype=float) - dr) * mm,
        "LZ_CH":      np.asarray(var.LZOutflowToChannelPixel, dtype=float) * mm,
        "LZ_OUT":     np.asarray(var.GwLossPixel, dtype=float) * mm,
        "LZ_ABS_CH":  gw_ret,
        "LZ_ABS_OUT": np.maximum(gw_abs - gw_ret - irr_gw, 0.0),
        "LZ_IRR_TOPA": irr_gw * wa,
        "LZ_IRR_TOPB": irr_gw * (1.0 - wa),
        "CH_ABS_OUT": np.asarray(getattr(var, "withdrawal_CH_actual_M3", 0.0), dtype=float),
        "CH_WDS_OUT": extra.get("WD_STRUCT", z),
        # transmission.py: daily total of the routing sub-steps' losses (m3/step),
        # water that leaves the domain through the river bed (option TransLoss)
        "CH_TRANS_OUT": np.asarray(getattr(var, "TransLossWBM3", 0.0), dtype=float),
        "CH_DOWN":    np.asarray(var.ChanQAvg, dtype=float) * float(var.DtSec),
        "IRR_SW_TOPA": irr_sw * wa,
        "IRR_SW_TOPB": irr_sw * (1.0 - wa),
        "RICE_PERC_UZ": extra.get("RICE_PERC", z),
    }
    return {k: np.ascontiguousarray(np.broadcast_to(a, (n,)), dtype=float) for k, a in f.items()}


def downstream_index(var):
    """Recipient pixel of each pixel's channel outflow: LISFLOOD's
    ``var.downstruct`` (downstream pixel on LddChan; pits are set to N), with
    pits mapped to -1 (= out of the domain: sea or endorheic sink)."""
    ds = np.asarray(var.downstruct).astype(np.int64)
    n = ds.size
    out = np.where((ds < 0) | (ds >= n), -1, ds)
    return np.ascontiguousarray(out, dtype=np.int32)


def wuse_regions(var):
    """Water-use region of every pixel (var.WUseRegionC, option wateruse) or None."""
    r = getattr(var, "WUseRegionC", None)
    if r is None:
        return None
    return np.ascontiguousarray(np.broadcast_to(np.asarray(r, dtype=np.int64), (_ncells(var),)))


def collect_fields(var, v_start, capture=None):
    """Everything the coupler needs from one LISFLOOD step. ``capture``: the
    StepCapture of the step (intra-step terms and structure storage); None ->
    the fields of the runs made before 2026-11-28."""
    d = var.CalendarDate
    n = _ncells(var)
    fields = {"date": np.array([d.year, d.month, d.day, d.hour, d.minute], dtype=np.int64),
              "T": np.ascontiguousarray(np.broadcast_to(np.asarray(var.Tavg, dtype=float), (n,)))}
    v_end = store_volumes(var)
    for c in COMPARTMENTS:
        fields["V0_" + c] = v_start[c]
        fields["V1_" + c] = v_end[c]
    extra = None
    if capture is not None:
        capture.check()
        extra = capture.extra
        fields["V0_STRUCT"] = np.ascontiguousarray(capture.s_start, dtype=float)
        fields["V1_STRUCT"] = np.ascontiguousarray(structure_storage(var), dtype=float)
    for k, a in step_fluxes(var, extra).items():
        fields["F_" + k] = a
    return fields


# ---------------------------------------------------------------------------
# What is sent to openWQ
# ---------------------------------------------------------------------------
class LisfloodOpenWQCoupler:
    """One-way LISFLOOD -> OpenWQ coupler (in-process or replay).

    Parameters
    ----------
    var : LISFLOOD variable container (``self.var``), read-only; None in replay.
    master_json : OpenWQ master JSON generated by openWQ's template generator
        (hostmodel = "lisflood").
    host_factory : optional callable(master_basename) -> host (tests inject a fake).
    ext_flux_names : EWFs to declare; default = the ones the generated master lists.
    topsoil_ewf : EWF applied to the infiltration into SOIL_TOP_A/B; default = the
        first EWF of the generated master (None if it declares none).
    substeps : OpenWQ sub-steps per LISFLOOD step; default = LISFLOOD's
        channel-routing sub-steps (var.NoRoutSteps), 1 if unknown.
    channel_scheme : "implicit" (default, backward-Euler upwind cascade, see the
        module docstring) or "explicit" (plain openWQ transfers, earlier runs).
    land_scheme : "implicit" (default with the implicit channel: the soil and groundwater stores of each cell
        are routed with the same backward-Euler weights as the channel, joined to
        the channel cascade, see the module docstring) or "explicit" (plain openWQ
        transfers of start-of-sub-step mass, runs made before 2026-11-28).
        "implicit" requires channel_scheme "implicit".
    structures : "storage" (default: lake/reservoir storage is part of the CHANNEL
        volume of its pixel) or "passthrough" (runs made before 2026-11-28).
    water_use : "pooled" (default with the implicit channel: withdrawn surface water's solute goes, pooled per
        water-use region, to the irrigated soils and paddy-rice UZ as LISFLOOD's
        water does; groundwater irrigation moves LZ -> soil) or "out" (runs made
        before 2026-11-28: all abstracted solute leaves the domain).
        "pooled" requires channel_scheme "implicit".
    pool_species : openWQ species indices pooled by water use; default = the mobile
        species of the generated biogeochemistry file (the ones openWQ moves).
    rain_paths : "through_topsoil" (default with the implicit land scheme, Diogo
        2026-11-29) or "solute_free" (runs made before 2026-11-29). LISFLOOD splits
        the water reaching the soil surface (AvailableWaterForInfiltration) into
        infiltration, preferential (bypass) flow PrefFlow = RelSat1^PowerPrefFlow x
        that water (soilloop.py, straight to UZ) and soil surface runoff
        SurfaceRunSoil (surface_routing.py, the soil fractions' excess, routed to the
        pixel's channel). "through_topsoil": both pass through SOIL_TOP_A within the
        sub-step (they enter with the infiltration, carrying the topsoil EWF, and
        leave as PREF_UZ -> UPPER_ZONE and RUNOFF_CH -> CHANNEL), so they carry
        topsoil 1a solute with the implicit land scheme's backward-Euler weights;
        SOIL_TOP_A's volume is unchanged (what enters leaves in the same sub-step).
        Runoff from sealed areas and open water (DirectRunoff) never touches a soil
        and stays solute-free. "solute_free": these flows carry no solute (their
        water only dilutes UZ and the channel). Recordings made before 2026-11-29
        have no PREF_UZ/RUNOFF_CH fields and replay as "solute_free".
        "through_topsoil" requires land_scheme "implicit".
    """

    def __init__(self, var, master_json, host_factory=None, ext_flux_names=None,
                 topsoil_ewf="__default__", substeps=None, channel_scheme="implicit",
                 land_scheme=None, structures="storage", water_use=None,
                 pool_species=None, rain_paths=None):
        # defaults follow the channel scheme: the implicit land scheme and pooled water
        # use need the implicit channel cascade
        if land_scheme is None:
            land_scheme = "implicit" if channel_scheme == "implicit" else "explicit"
        if water_use is None:
            water_use = "pooled" if channel_scheme == "implicit" else "out"
        if rain_paths is None:
            rain_paths = "through_topsoil" if land_scheme == "implicit" else "solute_free"
        if rain_paths not in ("through_topsoil", "solute_free"):
            raise ValueError("rain_paths must be 'through_topsoil' or 'solute_free'")
        if rain_paths == "through_topsoil" and land_scheme != "implicit":
            raise ValueError("rain_paths 'through_topsoil' needs land_scheme 'implicit'")
        if channel_scheme not in ("implicit", "explicit"):
            raise ValueError("channel_scheme must be 'implicit' or 'explicit'")
        if land_scheme not in ("implicit", "explicit"):
            raise ValueError("land_scheme must be 'implicit' or 'explicit'")
        if land_scheme == "implicit" and channel_scheme != "implicit":
            raise ValueError("land_scheme 'implicit' needs channel_scheme 'implicit' (one cascade)")
        if structures not in ("storage", "passthrough"):
            raise ValueError("structures must be 'storage' or 'passthrough'")
        if water_use not in ("pooled", "out"):
            raise ValueError("water_use must be 'pooled' or 'out'")
        if water_use == "pooled" and channel_scheme != "implicit":
            raise ValueError("water_use 'pooled' needs channel_scheme 'implicit'")
        self.var = var
        self.channel_scheme = channel_scheme
        self.land_scheme = land_scheme
        self.structures = structures
        self.water_use = water_use
        self.rain_paths = rain_paths
        self.cascade_out = None  # implicit: per source compartment, fraction of its start mass leaving the domain
        self.master_json = os.path.abspath(str(master_json))
        # openWQ resolves the generated (relative) paths and writes openwq_out/
        # relative to the CWD: the coupler enters this folder around its openWQ
        # calls only, so LISFLOOD's own file I/O is unaffected.
        self._case_dir = os.path.dirname(self.master_json)
        self.host_factory = host_factory
        self.ext_flux_names = ext_flux_names
        self._topsoil_ewf = topsoil_ewf
        self._substeps = substeps
        self._pool_species_arg = pool_species
        self._pool_species = None
        self._region = None      # water-use region of each cell, 0..R-1 (pooled water use)
        self._nreg = 0
        self._host = None
        self._icmp = {}
        self._iewf = {}
        self._idep = []
        self._primed = False
        self._restore = None     # state file to restore right after priming (chunked runs)
        self._pool_now = False
        self._wd_cell = None
        self.capture = StepCapture(var) if var is not None else None
        self.pool_returned = None    # cumulative mass put back by pooled water use, per pooled species [g]
        self.last_lateral = None     # last sub-step: per land compartment, share of its start mass to the channel
        self.diag = []           # per-LISFLOOD-step diagnostics (dicts)

    @contextlib.contextmanager
    def _in_case(self):
        prev = os.getcwd()
        os.chdir(self._case_dir)
        try:
            yield
        finally:
            os.chdir(prev)

    # -- setup -----------------------------------------------------------
    def setup(self, ncells, dst_ix, dtsec, substeps=None, wuse_region=None):
        if self.host_factory is not None:
            make_host = self.host_factory
        else:
            # pybind11 module built from OpenWQ_hydrolink + openwq/ into this
            # folder (src/lisflood/openwq). replay.py puts the folder on the path
            # itself; inside LISFLOOD (option OpenWQ) it is not, so add it here.
            try:
                import openwq_py
            except ModuleNotFoundError:
                import sys
                sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
                import openwq_py
            make_host = openwq_py.Host
        self._ncells = int(ncells)
        self._dst_ix = np.ascontiguousarray(dst_ix, dtype=np.int32)
        self._dtsec = float(dtsec)
        self._n_sub = max(1, int(substeps if substeps is not None else
                                 (self._substeps if self._substeps is not None else 1)))
        if wuse_region is not None:
            _, inv = np.unique(np.asarray(wuse_region).ravel(), return_inverse=True)
            self._region = np.ascontiguousarray(inv, dtype=np.int64)
            self._nreg = int(self._region.max()) + 1 if self._region.size else 0
        names = (self.ext_flux_names if self.ext_flux_names is not None
                 else ewf_names_from_master(self.master_json))
        if self._topsoil_ewf == "__default__":
            self._topsoil_ewf = names[0] if names else None
        with self._in_case():
            self._host = make_host(os.path.basename(self.master_json))
            for name in COMPARTMENTS:
                self._icmp[name] = self._host.add_compartment(name, self._ncells, 1, 1)
            for name in names:
                self._iewf[name] = self._host.add_ext_flux(name, self._ncells, 1, 1)
            # temperatures the BGC templates may use in their kinetics (DEPENDENCIES)
            self._idep = [self._host.add_depend(name, self._ncells, 1, 1) for name in DEPENDENCIES]
            self._host.init()
        if self.water_use == "pooled" and self._region is not None:
            if self._pool_species_arg is not None:
                self._pool_species = [int(i) for i in self._pool_species_arg]
            else:
                ms = mobile_species_from_master(self.master_json)
                self._pool_species = ms[1] if ms is not None else list(range(self._host.num_species()))
            self.pool_returned = np.zeros(len(self._pool_species))

    def _sub_times(self, date_end):
        """End time of each sub-step of the LISFLOOD step that ends at date_end
        (LISFLOOD/GloFAS stamp a daily step with the END of the interval)."""
        t_end = datetime.datetime(*[int(x) for x in date_end])
        dt = datetime.timedelta(seconds=self._dtsec / self._n_sub)
        t0 = t_end - datetime.timedelta(seconds=self._dtsec)
        return t0, [t0 + (k + 1) * dt for k in range(self._n_sub)]

    @staticmethod
    def _tt(t):
        return t.year, t.month, t.day, t.hour, t.minute

    def _set_volumes(self, vols):
        for c, arr in vols.items():
            self._host.set_water_volume_array(self._icmp[c], arr)

    def _set_depends(self, deps):
        for idep, arr in zip(self._idep, deps):
            self._host.set_depend_array(idep, arr)

    # -- core: one LISFLOOD step ----------------------------------------------
    def advance(self, fields, on_substep=None):
        """Replay one LISFLOOD step (fields from ``collect_fields``) in OpenWQ.
        ``on_substep(k, vk, flux)`` (optional, diagnostics) is called after each
        sub-step's transfers are registered and before its time_end (and before
        the pooled water use is put into its destinations), when the host's
        masses are still the start-of-sub-step masses."""
        n_sub = self._n_sub
        t0, tsub = self._sub_times(fields["date"])
        v0 = {c: fields["V0_" + c] for c in COMPARTMENTS}
        v1 = {c: fields["V1_" + c] for c in COMPARTMENTS}
        if self.structures == "storage" and "V0_STRUCT" in fields:
            v0["CHANNEL"] = v0["CHANNEL"] + fields["V0_STRUCT"]
            v1["CHANNEL"] = v1["CHANNEL"] + fields["V1_STRUCT"]
        deps = temperature_dependencies(fields["T"])
        zero = np.zeros(self._ncells)
        with self._in_case():
            if not self._primed:
                # OpenWQ ignores fluxes on its first interaction step: seed the
                # initial conditions (IC conc x volume) at the start of the run.
                self._set_volumes(v0)
                self._set_depends(deps)
                self._host.time_start(*self._tt(t0))
                self._host.time_end(*self._tt(t0))
                self._primed = True
                if self._restore is not None:            # continue a previous run exactly
                    self._apply_state(self._restore)
                    self._restore = None
            I = self._icmp
            flux = {k: np.ascontiguousarray(fields.get("F_" + k, zero) / n_sub) for k in FLUX_KEYS}
            if self.structures != "storage":
                flux["CH_WDS_OUT"] = zero          # lake/reservoir water is not in CHANNEL
            if self.rain_paths == "through_topsoil":
                # bypass flow and soil surface runoff pass through SOIL_TOP_A: they enter
                # with the infiltration (topsoil EWF) and leave as PREF_UZ / RUNOFF_CH
                flux["INFIL_TOPA"] = np.ascontiguousarray(
                    flux["INFIL_TOPA"] + sum(np.maximum(flux[k], 0.0) for k in RAIN_KEYS))
            else:
                for k in RAIN_KEYS:
                    flux[k] = zero
            pool = (self.water_use == "pooled" and self._region is not None
                    and any(np.any(flux[k] > 0) for k, _ in POOL_KEYS))
            clamp = 0
            kmax = 0
            implicit = self.channel_scheme == "implicit"
            land_implicit = self.land_scheme == "implicit"
            for k, t in enumerate(tsub):
                a0, a1 = k / n_sub, (k + 1) / n_sub
                vk = {c: np.ascontiguousarray(v0[c] + a0 * (v1[c] - v0[c])) for c in COMPARTMENTS}
                vk1 = {c: np.ascontiguousarray(v0[c] + a1 * (v1[c] - v0[c])) for c in COMPARTMENTS}
                tt = self._tt(t)
                self._set_volumes(vk)
                self._set_depends(deps)
                self._host.time_start(*tt)
                if self._topsoil_ewf is not None:
                    for key, comp in INFLOWS:
                        if np.any(flux[key] > 0):
                            self._host.inflow_array(self._topsoil_ewf, I[comp], flux[key], *tt)
                clamp = max(clamp, int(np.count_nonzero(flux["CH_DOWN"] > vk["CHANNEL"])))
                for key, src, dst in TRANSFERS:
                    if implicit and key in CASCADE_KEYS:
                        continue
                    if land_implicit and key in LAND_KEYS:
                        continue
                    if key == "CH_DOWN":
                        self._host.move_array_to(I[src], I[dst], self._dst_ix,
                                                 flux[key], vk[src], *tt)
                    else:
                        self._host.move_array(I[src], -1 if dst is None else I[dst],
                                              flux[key], vk[src], *tt)
                self._pool_now = pool
                if land_implicit:
                    kmax = max(kmax, self._route_land_implicit(flux, vk, vk1, tt))
                elif implicit:
                    kmax = max(kmax, self._route_channel_implicit(flux, vk, vk1, tt))
                if on_substep is not None:
                    # transfers only register mass changes (applied at time_end), so the
                    # host's masses are still the start-of-sub-step masses here
                    on_substep(k, vk, flux)
                if pool:
                    self._distribute_pool(flux)
                self._pool_now = False
                self._set_volumes(vk1)
                self._host.time_end(*tt)
        self.diag.append({"date": "%04d-%02d-%02d" % tuple(fields["date"][:3]),
                          "substeps": n_sub, "channel_cfl_gt1_cells": clamp,
                          "channel_scheme": self.channel_scheme, "cascade_max_cells": kmax})

    # -- implicit land routing -------------------------------------------------
    def _route_land_implicit(self, flux, vk, vk1, tt):
        """Route one sub-step through the soil and groundwater stores of every cell
        with backward-Euler weights, then on through the channel network.

        Every store x of a cell keeps V_x/(V_x+F_x) of the solute that is in it or
        reaches it during the sub-step and passes F_xy/(V_x+F_x) on along each of
        its outflows y (V_x: end-of-sub-step volume, F_x: total outflow). In
        LISFLOOD's own order SOIL_TOP_A -> SOIL_TOP_B -> SOIL_SUB -> UPPER_ZONE ->
        LOWER_ZONE each store drains to later stores, to the cell's CHANNEL or out
        of the domain; groundwater irrigation (LOWER_ZONE -> SOIL_TOP_A/B) closes a
        loop, solved exactly: with R(x) the throughput of every store per unit of
        solute starting in x along the forward paths and b_y the share of the LZ
        throughput irrigating y, the LZ throughput per unit starting in src is
        T_LZ = R_LZ(src) / (1 - sum_y b_y R_LZ(y)) and the throughput of every store
        is R(src) + T_LZ sum_y b_y R(y). The solute a store holds at the start of
        the sub-step is moved, as openWQ moves of fractions of that start mass,
        straight to every store and channel cell where it ends the sub-step; the
        share that reaches the cell's channel joins the channel cascade
        (``_route_channel_implicit``). So water passing through a store that is
        empty at the start of the sub-step carries solute (openWQ moves nothing out
        of a store holding <= 1e-8 m3), and no store exports more than it holds.
        Returns the number of channel cells followed."""
        h, I = self._host, self._icmp
        sig, frac, back = {}, {}, []
        for c in LAND:
            V = np.maximum(vk1[c], 0.0)
            outs = [(k, d, np.maximum(flux[k], 0.0)) for k, s, d in TRANSFERS if s == c and k in LAND_KEYS]
            den = V + sum(w for _, _, w in outs)
            with np.errstate(divide="ignore", invalid="ignore"):
                sig[c] = np.where(den > 0, V / den, 1.0)
                fr = [(k, d, np.where(den > 0, w / den, 0.0)) for k, d, w in outs]
            frac[c] = [(d, f) for k, d, f in fr if k not in BACK_KEYS]
            back += [(d, f) for k, d, f in fr if k in BACK_KEYS and np.any(f > 0)]
        # forward paths: throughput of every store, share to the channel and out of the
        # domain, per unit of solute starting in each store
        R, TO_CH, GONE = {}, {}, {}
        for i, src in enumerate(LAND):
            reach = {src: np.ones_like(sig[src])}
            to_ch = np.zeros_like(sig[src])
            gone = np.zeros_like(sig[src])
            for c in LAND[i:]:
                r = reach.get(c)
                if r is None:
                    continue
                for d, f in frac[c]:
                    if d is None:
                        gone = gone + r * f
                    elif d == "CHANNEL":
                        to_ch = to_ch + r * f
                    else:
                        reach[d] = reach.get(d, 0.0) + r * f
            R[src], TO_CH[src], GONE[src] = reach, to_ch, gone
        if back:                                   # groundwater irrigation: close the loop
            loop = sum(f * R[d].get("LOWER_ZONE", 0.0) for d, f in back)
            gain = 1.0 / np.maximum(1.0 - loop, 1e-12)
            Rn, CHn, GOn = {}, {}, {}
            for src in LAND:
                t_lz = R[src].get("LOWER_ZONE", 0.0) * gain
                reach = dict(R[src])
                to_ch, gone = TO_CH[src], GONE[src]
                for d, f in back:
                    w = t_lz * f
                    for c, r in R[d].items():
                        reach[c] = reach.get(c, 0.0) + w * r
                    to_ch = to_ch + w * TO_CH[d]
                    gone = gone + w * GONE[d]
                Rn[src], CHn[src], GOn[src] = reach, to_ch, gone
            R, TO_CH, GONE = Rn, CHn, GOn
        self.cascade_out = {}
        lateral = {}
        for src in LAND:
            vs = np.maximum(vk[src], 0.0)
            for c, r in R[src].items():
                if c != src:
                    h.move_array(I[src], I[c], np.ascontiguousarray(r * sig[c] * vs), vs, *tt)
            if np.any(GONE[src] > 0):
                h.move_array(I[src], -1, np.ascontiguousarray(GONE[src] * vs), vs, *tt)
            self.cascade_out[I[src]] = GONE[src]
            lateral[src] = TO_CH[src]
        self.last_lateral = lateral
        return self._route_channel_implicit(flux, vk, vk1, tt, lateral=lateral)

    # -- implicit channel routing ------------------------------------------
    def _route_channel_implicit(self, flux, vk, vk1, tt, lateral=None):
        """Route one sub-step through the channel network with backward-Euler
        upwind weights (module docstring), as openWQ moves of fractions of the
        sources' start-of-step mass. Returns the number of cells followed.
        ``lateral`` (land_scheme "implicit"): per land compartment, the share of its
        start mass that reaches its cell's channel this sub-step; without it the
        lateral inflows are the explicit fractions min(F/V, 1) of CHANNEL_INFLOWS.
        With pooled water use (``self._pool_now``) the mass of every pooled species
        withdrawn in each cell this sub-step is left in ``self._wd_cell``."""
        h, I, dst = self._host, self._icmp, self._dst_ix
        ich = I["CHANNEL"]
        V = np.maximum(vk1["CHANNEL"], 0.0)
        f_down = np.maximum(flux["CH_DOWN"], 0.0)
        f_loss = np.zeros_like(V)
        for key in CHANNEL_LOSSES:
            f_loss += np.maximum(flux[key], 0.0)
        den = V + f_down + f_loss
        with np.errstate(divide="ignore", invalid="ignore"):
            a = np.where(den > 0, f_down / den, 0.0)
            b = np.where(den > 0, f_loss / den, 0.0)
        pit = dst < 0
        stay = np.clip(1.0 - a - b, 0.0, 1.0)
        loss = np.where(pit, a + b, b)           # downstream share leaves at outlets/pits
        pas = np.where(pit, 0.0, a)
        track = self._pool_now
        if track:
            f_wd = sum(np.maximum(flux[key], 0.0) for key in WITHDRAWAL_KEYS)
            with np.errstate(divide="ignore", invalid="ignore"):
                bwd = np.where(den > 0, f_wd / den, 0.0)   # withdrawn share of what passes a cell
            hist = []
        # sources injecting into channel cell i: (compartment index, fraction of its
        # start mass entering the channel this sub-step, its start volume)
        srcs = [(ich, np.ones_like(V), np.maximum(vk["CHANNEL"], 0.0))]
        if lateral is not None:
            for comp, f in lateral.items():
                srcs.append((I[comp], f, np.maximum(vk[comp], 0.0)))
        else:
            self.cascade_out = {}
            for comp, keys in CHANNEL_INFLOWS:
                vs = np.maximum(vk[comp], 0.0)
                fl = sum(np.maximum(flux[key], 0.0) for key in keys)
                with np.errstate(divide="ignore", invalid="ignore"):
                    f = np.where(vs > 0, np.minimum(fl / vs, 1.0), 0.0)
                srcs.append((I[comp], f, vs))
        # k = 0: the share that stays in the cell it entered (lateral sources only;
        # the channel's own staying share is simply not moved)
        for icmp, f, vs in srcs[1:]:
            h.move_array(icmp, ich, np.ascontiguousarray(f * stay * vs), vs, *tt)
        lsum = loss.copy()                       # unit-mass fraction leaving the domain
        P = pas.copy()                           # unit-mass fraction still travelling
        D = dst.copy()                           # cell reached after k steps (-1: gone)
        k = 0
        while True:
            act = (P > 0.0) & (D >= 0)
            if not act.any():
                break
            k += 1
            j = np.where(D >= 0, D, 0)
            nxt = P * pas[j]
            # the share that would travel on is deposited here once it is negligible
            # (or at the safety cap), so every unit of mass ends in a cell or outside
            tail = (nxt <= CASCADE_TOL) | (k >= CASCADE_KMAX)
            w = np.where(act, np.where(tail, P * (stay[j] + pas[j]), P * stay[j]), 0.0)
            Dm = np.ascontiguousarray(np.where(act, D, -1), dtype=np.int32)
            for icmp, f, vs in srcs:
                h.move_array_to(icmp, ich, Dm, np.ascontiguousarray(f * w * vs), vs, *tt)
            if track:
                ia = np.nonzero(act)[0]
                hist.append((ia, j[ia], P[ia] * bwd[j[ia]]))
            lsum += np.where(act, P * loss[j], 0.0)
            P = np.where(act & ~tail, nxt, 0.0)
            D = np.where(act & ~tail, dst[j], -1).astype(np.int32)
        valid = []
        for icmp, f, vs in srcs:
            out = f * lsum
            h.move_array(icmp, -1, np.ascontiguousarray(out * vs), vs, *tt)
            # per source compartment: fraction of its start mass leaving the domain this sub-step
            self.cascade_out[icmp] = self.cascade_out.get(icmp, 0.0) + out
            # openWQ books this move only where flux and source volume exceed MINLIM
            valid.append((vs > MINLIM) & (out * vs > MINLIM))
        if track:
            # mass of every pooled species withdrawn in each cell: what enters channel cell
            # i this sub-step (its own start mass, the lateral shares) times the withdrawn
            # share of every cell it passes -- the same fractions of the same start masses
            # openWQ moves out of the domain above
            n, ns = V.size, len(self._pool_species)
            inj = np.zeros((ns, n))
            for (icmp, f, vs), ok in zip(srcs, valid):
                if not ok.any():
                    continue
                for s, isp in enumerate(self._pool_species):
                    m = np.maximum(np.asarray(h.mass_array(icmp, isp), dtype=float).ravel(), 0.0)
                    inj[s] += np.where(ok, f * m, 0.0)
            wd = inj * bwd
            for ia, ja, wgt in hist:
                for s in range(ns):
                    wd[s] += np.bincount(ja, weights=inj[s, ia] * wgt, minlength=n)
            self._wd_cell = wd
        return k

    # -- pooled water use ---------------------------------------------------
    def _distribute_pool(self, flux):
        """Put each water-use region's withdrawn solute (``self._wd_cell``, all of
        which openWQ has removed with the withdrawn water) into the destinations of
        the region's surface water, in proportion to the water each receives
        (POOL_KEYS); the rest -- the region's consumptive use -- has left. Done on
        the start-of-sub-step masses before time_end, so the added mass is part of
        this sub-step's balance and output."""
        if self._wd_cell is None:
            return
        h, I, reg, R = self._host, self._icmp, self._region, self._nreg
        wd_water = sum(np.maximum(flux[key], 0.0) for key in WITHDRAWAL_KEYS)
        dest = {key: np.maximum(flux[key], 0.0) for key, _ in POOL_KEYS}
        W = np.bincount(reg, weights=wd_water, minlength=R)
        Dr = np.bincount(reg, weights=sum(dest.values()), minlength=R)
        with np.errstate(divide="ignore", invalid="ignore"):
            # share of the region's withdrawn solute that reaches its destinations,
            # per m3 delivered (all of it if LISFLOOD delivered more than it withdrew)
            per_m3 = np.where((W > 0) & (Dr > 0), np.minimum(Dr / W, 1.0) / Dr, 0.0)
        M = np.array([np.bincount(reg, weights=self._wd_cell[s], minlength=R)
                      for s in range(len(self._pool_species))])
        for key, comp in POOL_KEYS:
            share = dest[key] * per_m3[reg]
            if not np.any(share > 0):
                continue
            for s, isp in enumerate(self._pool_species):
                add = M[s][reg] * share
                if not np.any(add > 0):
                    continue
                m = np.asarray(h.mass_array(I[comp], isp), dtype=float).ravel()
                h.set_mass_array(I[comp], isp, np.ascontiguousarray(m + add))
                self.pool_returned[s] += float(add.sum())
        self._wd_cell = None

    # -- state carry-over (chunked runs) ----------------------------------
    def save_state(self, path):
        """Solute state between two steps: mass of every species in every cell
        of every compartment + the cells whose initial condition is still
        pending (dry when the IC was seeded)."""
        h, ns, st = self._host, self._host.num_species(), {}
        for c, i in self._icmp.items():
            for k in range(ns):
                st[f"m|{c}|{k}"] = np.asarray(h.mass_array(i, k), dtype=float).ravel()
                st[f"p|{c}|{k}"] = np.asarray(h.pending_ic_array(i, k), dtype=np.int32).ravel()
        np.savez(path, **st)

    def restore_state_after_prime(self, path):
        self._restore = str(path)

    def _apply_state(self, path):
        st = np.load(path)
        for key in st.files:
            kind, c, k = key.split("|")
            if kind == "m":
                self._host.set_mass_array(self._icmp[c], int(k), np.ascontiguousarray(st[key]))
            else:
                self._host.set_pending_ic_array(self._icmp[c], int(k), np.ascontiguousarray(st[key]))

    # -- in-process LISFLOOD hooks ---------------------------------------
    def begin_step(self):
        """Hook at the START of Lisflood_dynamic.dynamic(): start-of-step stores."""
        self.capture.begin_step()

    def before_soil(self):
        """Hook right before soilloop.dynamic_soil (Lisflood_dynamic)."""
        self.capture.before_soil()

    def before_wateruse(self):
        """Hook right before riceirrigation.dynamic (Lisflood_dynamic)."""
        self.capture.before_wateruse()

    def after_wateruse(self):
        """Hook right after waterabstraction.dynamic (Lisflood_dynamic)."""
        self.capture.after_wateruse()

    def step(self):
        """Hook at the END of the hydrology of Lisflood_dynamic.dynamic()."""
        v = self.var
        if self._host is None:
            self.setup(_ncells(v), downstream_index(v), v.DtSec,
                       substeps=self._substeps if self._substeps is not None
                       else int(getattr(v, "NoRoutSteps", 1)),
                       wuse_region=wuse_regions(v))
        if self.capture.v_start is None:
            raise RuntimeError("begin_step() was not called at the start of the step")
        self.advance(collect_fields(v, self.capture.v_start, self.capture))
        self.capture.v_start = None

    def finalize(self):
        pass


class LisfloodOpenWQRecorder:
    """Writes, for every LISFLOOD step, exactly the fields the coupler replays
    (``collect_fields``) to <out_dir>/step_NNNNN.npz, plus static.npz once
    (pixel count, downstream index, DtSec, routing sub-steps, mask, pixel area,
    water-use regions)."""

    def __init__(self, var, out_dir, dtype="float64"):
        self.var = var
        self.out_dir = os.path.abspath(str(out_dir))
        os.makedirs(self.out_dir, exist_ok=True)
        self.capture = StepCapture(var)
        self._n = 0
        # float32 + compression halves/thirds the disk for long runs (a global
        # day is ~1.3 GB in float64); the replay casts back to float64.
        self.dtype = np.dtype(dtype)

    def _write_static(self):
        v = self.var
        static = dict(ncells=np.int64(_ncells(v)),
                      dst_ix=downstream_index(v),
                      dtsec=np.float64(v.DtSec),
                      noroutsteps=np.int64(getattr(v, "NoRoutSteps", 1)),
                      pixel_area_m2=np.asarray(v.PixelArea, dtype=float))
        reg = wuse_regions(v)
        if reg is not None:
            static["wuse_region"] = reg
        try:
            from lisflood.global_modules.settings import MaskInfo
            static["mask"] = np.asarray(MaskInfo.instance().info.mask)
        except Exception:
            pass
        np.savez(os.path.join(self.out_dir, "static.npz"), **static)

    def begin_step(self):
        self.capture.begin_step()

    def before_soil(self):
        self.capture.before_soil()

    def before_wateruse(self):
        self.capture.before_wateruse()

    def after_wateruse(self):
        self.capture.after_wateruse()

    def fields(self):
        """The coupling fields of the step just computed."""
        return collect_fields(self.var, self.capture.v_start, self.capture)

    def write(self, f):
        if self.dtype != np.float64:
            f = {k: (v.astype(self.dtype) if v.dtype == np.float64 else v) for k, v in f.items()}
        dst = os.path.join(self.out_dir, "step_%05d.npz" % self._n)
        tmp = dst + ".tmp.npz"                 # atomic: readers never see a partial day
        (np.savez if self.dtype == np.float64 else np.savez_compressed)(tmp, **f)
        os.replace(tmp, dst)

    def step(self):
        if self._n == 0:
            self._write_static()
        self._n += 1
        self.write(self.fields())
        self.capture.v_start = None

    def finalize(self):
        pass
