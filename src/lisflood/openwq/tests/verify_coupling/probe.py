"""Read-only probe of LISFLOOD's water balance, for the coupling verification.

Imported before LISFLOOD runs (see run_probe.py), it wraps - at run time, without
editing any LISFLOOD file - the module methods that change the stores the openWQ
coupler maps, and adds every term of each store's water balance, per pixel and
LISFLOOD step, to the coupling recording (step_NNNNN.npz gets "D_*" fields next to
the coupler's own V0_/V1_/F_ fields, which are written exactly as the normal
recorder writes them).

All D_* terms are pixel averages with LISFLOOD's own fraction weighting
(var.deffraction, as the coupler) converted to m3 per step with var.MMtoM3.

Soil terms that LISFLOOD only keeps as local variables (transpiration and soil
evaporation per layer, the infiltration that overflows layer 1a into 1b) are
recovered from snapshots of W1a/W1b/W2/UZ taken around soilloop.dynamic_canopy and
soilloop.dynamic_soil, with soilloop.py's own formulas; each store's terms are then
checked to close its balance (D_R_* residuals)."""
from __future__ import annotations

import os

import numpy as np

from lisflood.hydrological_modules import groundwater as _gw
from lisflood.hydrological_modules import riceirrigation as _ri
from lisflood.hydrological_modules import routing as _rt
from lisflood.hydrological_modules import soilloop as _sl
from lisflood.hydrological_modules import waterabstraction as _wa
from lisflood.openwq import coupler as _cp

ACC: dict = {}
SOIL = ("W1a", "W1b", "W2", "UZ")


def _acc(k, a):
    a = np.asarray(a, dtype=float)
    ACC[k] = ACC[k] + a if k in ACC else a.copy()


def _veg(var, name):
    return np.array(np.asarray(getattr(var, name).values), dtype=float, copy=True)


def _m3(var, like, arr):
    """(vegetation, pixel) mm -> pixel m3 with LISFLOOD's own weighting: the
    operation of var.deffraction (Lisflood_initial._vegSum: sum over the
    vegetation axis of SoilFraction * value), applied to a plain array shaped like
    the store `like` (LISFLOOD's labelled arrays cannot be copied with new data)."""
    from lisflood.Lisflood_initial import _vegSum
    ax = list(getattr(var, like).dims).index("vegetation")
    a = np.ascontiguousarray(arr, dtype=float)
    return np.asarray(_vegSum(ax, a, np.asarray(var.SoilFraction.values, dtype=float)),
                      dtype=float) * np.asarray(var.MMtoM3, dtype=float)


def _snap(var):
    s = {k: _veg(var, k) for k in SOIL}
    s["LZ"] = np.array(var.LZ, dtype=float, copy=True)
    return s


ERRORS: list = []


def _wrap(cls, name, fn):
    orig = getattr(cls, name)

    def wrapper(self, *a, **k):
        done = {}

        def orig_once(s, *aa, **kk):          # the LISFLOOD method runs exactly once
            done["out"] = orig(s, *aa, **kk)
            return done["out"]
        try:
            return fn(self, orig_once, *a, **k)
        except Exception as e:                # probe failure: report, keep LISFLOOD going
            msg = f"probe {cls.__name__}.{name}: {type(e).__name__}: {e}"
            if msg not in ERRORS:
                ERRORS.append(msg)
                print("PROBE-ERROR", msg, flush=True)
            if "out" in done:
                return done["out"]
            return orig(self, *a, **k)

    wrapper.__wrapped__ = orig
    setattr(cls, name, wrapper)


# ---------------------------------------------------------------- soil and groundwater stores
def _canopy(self, orig, *a, **k):
    """Transpiration (soilloop.dynamic_canopy takes it from W1a and W1b)."""
    v = self.var
    s0 = _snap(v)
    out = orig(self, *a, **k)
    s1 = _snap(v)
    _acc("D_TA1A", -_m3(v, "W1a", s1["W1a"] - s0["W1a"]))
    _acc("D_TA1B", -_m3(v, "W1b", s1["W1b"] - s0["W1b"]))
    _acc("D_R_CANOPY_W2", _m3(v, "W2", s1["W2"] - s0["W2"]))      # expected 0
    _acc("D_R_CANOPY_UZ", _m3(v, "UZ", s1["UZ"] - s0["UZ"]))      # expected 0
    return out


def _soil(self, orig, *a, **k):
    """soilloop.dynamic_soil: soil evaporation (1a then 1b), preferential flow,
    infiltration (overflow of 1a into 1b), seepage 1a->1b->2->UZ, UZ outflow and
    percolation; formulas of soilloop.soilColumnsWaterBalance."""
    v = self.var
    s0 = _snap(v)
    out = orig(self, *a, **k)
    s1 = _snap(v)
    lu = np.asarray(self.index_landuse_all)
    g = lambda name: np.asarray(getattr(v, name).values, dtype=float)[lu]  # (landuse,pix) -> (veg,pix)
    wres1a, wres1b, ws1a = g("WRes1a"), g("WRes1b"), g("WS1a")
    es, inf = _veg(v, "ESAct"), _veg(v, "Infiltration")
    sa, sb, s2 = _veg(v, "SeepTopToSubA"), _veg(v, "SeepTopToSubB"), _veg(v, "SeepSubToGW")
    pf, uzo, perc = _veg(v, "PrefFlow"), _veg(v, "UZOutflow"), _veg(v, "GwPercUZLZ")
    supply1a = s0["W1a"] - wres1a
    es1a = np.minimum(es, supply1a)
    es1b = np.maximum(es - supply1a, 0.0)
    w1a_e = np.maximum(s0["W1a"] - es1a, wres1a)
    w1b_e = np.maximum(s0["W1b"] - es1b, wres1b)
    e1a, e1b = s0["W1a"] - w1a_e, s0["W1b"] - w1b_e        # evaporation actually removed
    ovf = np.maximum(w1a_e + inf - ws1a, 0.0)                # infiltration overflowing 1a into 1b
    d = {kk: s1[kk] - s0[kk] for kk in SOIL}
    terms = {"D_INF": ("W1a", inf), "D_ES1A": ("W1a", e1a), "D_ES1B": ("W1b", e1b),
             "D_OVF_1A_1B": ("W1a", ovf), "D_SEEP_1A_1B": ("W1a", sa), "D_SEEP_1B_2": ("W1b", sb),
             "D_SEEP_2_UZ": ("W2", s2), "D_PREF": ("UZ", pf), "D_UZOUT": ("UZ", uzo),
             "D_PERC_UZ_LZ": ("UZ", perc)}
    for key, (like, arr) in terms.items():
        _acc(key, _m3(v, like, arr))
    # closure of each store over this method, per vegetation fraction, then pixel-averaged
    _acc("D_R_SOIL_W1a", _m3(v, "W1a", d["W1a"] - (-e1a + inf - ovf - sa)))
    _acc("D_R_SOIL_W1b", _m3(v, "W1b", d["W1b"] - (-e1b + ovf + sa - sb)))
    _acc("D_R_SOIL_W2", _m3(v, "W2", d["W2"] - (sb - s2)))
    _acc("D_R_SOIL_UZ", _m3(v, "UZ", d["UZ"] - (s2 + pf - uzo - perc)))
    return out


def _rice(self, orig, *a, **k):
    v = self.var
    s0 = _snap(v)
    out = orig(self, *a, **k)
    s1 = _snap(v)
    for kk in SOIL:
        _acc("D_RICE_d" + kk, _m3(v, kk, s1[kk] - s0[kk]))
    _acc("D_RICE_dLZ", (s1["LZ"] - s0["LZ"]) * np.asarray(v.MMtoM3, dtype=float))
    return out


def _abstraction(self, orig, *a, **k):
    """Irrigation water put into W1a/W1b of irrigated fractions; groundwater abstraction
    (and the groundwater-body smoothing, when on) change LZ."""
    v = self.var
    s0 = _snap(v)
    out = orig(self, *a, **k)
    s1 = _snap(v)
    for kk in SOIL:
        _acc("D_IRR_d" + kk, _m3(v, kk, s1[kk] - s0[kk]))
    _acc("D_ABS_dLZ", (s1["LZ"] - s0["LZ"]) * np.asarray(v.MMtoM3, dtype=float))
    return out


def _groundwater(self, orig, *a, **k):
    v = self.var
    lz0 = np.array(v.LZ, dtype=float, copy=True)
    out = orig(self, *a, **k)
    mm = np.asarray(v.MMtoM3, dtype=float)
    lzo = np.asarray(v.LZOutflow, dtype=float)
    pin = np.asarray(v.GwPercUZLZPixel, dtype=float)
    loss = np.asarray(v.GwLossLZ, dtype=float)
    _acc("D_LZOUT", lzo * mm)
    _acc("D_LZ_IN_PERC", pin * mm)
    _acc("D_GWLOSS", loss * mm)
    _acc("D_R_GW_LZ", (np.asarray(v.LZ, dtype=float) - lz0 - (pin - lzo - loss)) * mm)
    return out


# ---------------------------------------------------------------- channel (per routing sub-step)
def _routing(self, orig, *a, **k):
    v = self.var
    out = orig(self, *a, **k)
    n = int(np.asarray(v.LZ).shape[-1])
    for name, key in (("QLakeOutM3Dt", "D_LAKE_OUT"), ("QResOutM3Dt", "D_RES_OUT")):
        x = getattr(v, name, None)
        _acc(key, np.zeros(n) if x is None else np.broadcast_to(np.asarray(x, dtype=float), (n,)))
    return out


def _structure_storage(v):
    """Lake and reservoir storage [m3] on their pixels (0 elsewhere): the full-pixel
    arrays LakeStorageM3 / ReservoirStorageM3 when LISFLOOD keeps them so, else the
    compressed ones put back on LakeIndex / ReservoirIndex."""
    n = int(np.asarray(v.LZ).shape[-1])
    s = np.zeros(n)
    for idx, full, cc in (("LakeIndex", "LakeStorageM3", "LakeStorageM3CC"),
                          ("ReservoirIndex", "ReservoirStorageM3", "ReservoirStorageM3CC")):
        i = getattr(v, idx, None)
        for name in (full, cc):
            x = getattr(v, name, None)
            if x is None:
                continue
            x = np.asarray(x, dtype=float).ravel()
            if x.size == n:
                s += x
                break
            if i is not None and np.size(i) == x.size:
                np.add.at(s, np.asarray(i, dtype=np.int64).ravel(), x)
                break
    return s


# ---------------------------------------------------------------- recorder: add the D_* fields
def _begin_step(self, orig, *a, **k):
    ACC.clear()
    out = orig(self, *a, **k)
    self._struct0 = _structure_storage(self.var)
    return out


def _step(self, orig, *a, **k):
    """As LisfloodOpenWQRecorder.step, plus the D_* terms of the step."""
    v = self.var
    if self._n == 0:
        self._write_static()
    self._n += 1
    f = self.fields()
    n = int(np.asarray(v.LZ).shape[-1])
    extra = {kk: np.ascontiguousarray(np.broadcast_to(a_, (n,)), dtype=float) for kk, a_ in ACC.items()}
    for name, key in (("OFToChanM3", "D_OF_TO_CH"), ("EvaAddM3", "D_EVA_CH")):
        x = getattr(v, name, None)
        extra[key] = np.zeros(n) if x is None else np.ascontiguousarray(np.broadcast_to(np.asarray(x, dtype=float), (n,)))
    extra["D_STRUCT_STORAGE0"] = self._struct0
    extra["D_STRUCT_STORAGE1"] = _structure_storage(v)
    self.write({**f, **extra})
    self.capture.v_start = None


def install():
    _wrap(_sl.soilloop, "dynamic_canopy", _canopy)
    _wrap(_sl.soilloop, "dynamic_soil", _soil)
    _wrap(_ri.riceirrigation, "dynamic", _rice)
    _wrap(_wa.waterabstraction, "dynamic", _abstraction)
    _wrap(_gw.groundwater, "dynamic", _groundwater)
    _wrap(_rt.routing, "dynamic", _routing)
    _wrap(_cp.LisfloodOpenWQRecorder, "begin_step", _begin_step)
    _wrap(_cp.LisfloodOpenWQRecorder, "step", _step)
