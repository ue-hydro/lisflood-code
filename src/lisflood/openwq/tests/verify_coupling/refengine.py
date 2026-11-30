"""Independent reference for the openWQ transport the LISFLOOD coupler drives.

RefHost is a pure-numpy stand-in for ``openwq_py.Host`` (same calls) that applies
openWQ's native advection rule as written in
``openwq/src/models_TD/native_adv/native_adv.cpp`` to ONE conservative species:

  for every transfer of wflux m3 out of a source cell whose water volume is wmass m3
      moved mass = min(wflux / wmass, 1) * max(start-of-step mass, 0),
      capped at the source's live mass (start mass + changes already booked),
  booked mass changes are applied at time_end;
  a transfer is skipped when wflux <= 1e-8 m3 or wmass <= 1e-8 m3
  (couplercalls/CC_runspace.cpp, OpenWQ_hostModelConfig.hpp watervol_minlim /
  waterflux_minlim): solute is NOT moved out of a store that holds no water at
  the start of the sub-step, even if water flows through it.

Initial condition: IC (mg/L = g/m3) x volume when the run is primed; a cell that
is dry then gets IC x its volume the first time it is wet (openWQ's deferred IC).

``run_reference`` drives RefHost with the REAL coupler (LisfloodOpenWQCoupler, the
class the replay and the in-process coupling use) over a coupling recording, so
the reference receives exactly the calls openWQ receives. It also records, per
sub-step, what is needed to check the channel's backward-Euler mass balance:
start and end channel mass, end volume, the water fluxes, and the lateral
solute each cell's land compartments send to the channel.
"""
from __future__ import annotations

import glob
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))   # src/lisflood/openwq
import coupler as cp  # noqa: E402


MINLIM = 1e-8     # openWQ watervol_minlim = waterflux_minlim [m3]


class RefHost:
    def __init__(self, master_basename, ic):
        self.ic = dict(ic)
        self.names, self.nx = [], []
        self.M, self.D, self.V, self.seeded = [], [], [], []
        self.primed = False
        self.out_of_domain = 0.0          # cumulative mass leaving the domain [g]
        self.seeded_mass = 0.0            # mass added by IC seeding [g]
        self.cap_hits = 0                 # moves where the live-mass cap changed the amount
        self.on_time_end = None
        self.blocked_flux_m3 = 0.0        # water moved by the coupler out of stores openWQ treats as empty
        self.blocked = []                 # per call: (src compartment, water m3 skipped)

    # --- set-up -----------------------------------------------------------
    def add_compartment(self, name, nx, ny, nz):
        self.names.append(name)
        self.nx.append(int(nx))
        return len(self.names) - 1

    def add_ext_flux(self, name, nx, ny, nz):
        return 0

    def add_depend(self, name, nx, ny, nz):
        return 0

    def init(self):
        for n in self.nx:
            self.M.append(np.zeros(n))
            self.D.append(np.zeros(n))
            self.V.append(np.zeros(n))
            self.seeded.append(np.zeros(n, dtype=bool))

    def set_water_volume_array(self, icmp, arr):
        self.V[icmp] = np.array(arr, dtype=float)

    def set_depend_array(self, idep, arr):
        pass

    def time_start(self, *t):
        pass

    def inflow_array(self, ewf_name, dst, wflux, *t):
        pass                                # no external water flux in the verification cases

    # --- transport ----------------------------------------------------------
    def _move(self, src, ix, flux):
        """Mass moved out of cells ix of compartment src for water fluxes `flux`."""
        m0 = self.M[src][ix]
        cur = np.maximum(m0, 0.0)
        return cur, np.maximum(m0 + self.D[src][ix], 0.0)

    def move_array(self, src, dst, wflux, wmass, *t):
        wflux = np.asarray(wflux, dtype=float)
        wmass = np.asarray(wmass, dtype=float)
        skip = (wflux > 0.0) & (wmass <= MINLIM)
        self.blocked_flux_m3 += float(wflux[skip].sum())
        ix = np.nonzero((wflux > MINLIM) & (wmass > MINLIM))[0]
        if ix.size == 0:
            return
        with np.errstate(divide="ignore", invalid="ignore"):
            cf = np.fmin(wflux[ix] / wmass[ix], 1.0)
        cur, live = self._move(src, ix, wflux)
        dm = cf * cur
        capped = np.minimum(dm, live)
        self.cap_hits += int(np.count_nonzero(capped < dm))
        self.D[src][ix] -= capped
        if dst == -1:
            self.out_of_domain += float(capped.sum())
        else:
            self.D[dst][ix] += capped

    def move_array_to(self, src, dst, dst_ix, wflux, wmass, *t):
        wflux = np.asarray(wflux, dtype=float)
        wmass = np.asarray(wmass, dtype=float)
        dst_ix = np.asarray(dst_ix)
        skip = (wflux > 0.0) & (wmass <= MINLIM)
        self.blocked_flux_m3 += float(wflux[skip].sum())
        ix = np.nonzero((wflux > MINLIM) & (wmass > MINLIM))[0]
        if ix.size == 0:
            return
        with np.errstate(divide="ignore", invalid="ignore"):
            cf = np.fmin(wflux[ix] / wmass[ix], 1.0)
        cur, live = self._move(src, ix, wflux)
        dm = cf * cur
        capped = np.minimum(dm, live)
        self.cap_hits += int(np.count_nonzero(capped < dm))
        np.subtract.at(self.D[src], ix, capped)
        j = dst_ix[ix]
        gone = j < 0
        self.out_of_domain += float(capped[gone].sum())
        np.add.at(self.D[dst], j[~gone], capped[~gone])

    def time_end(self, *t):
        for c in range(len(self.M)):
            self.M[c] = self.M[c] + self.D[c]
            self.D[c][:] = 0.0
            ic = self.ic.get(self.names[c], 0.0)
            new = (~self.seeded[c]) & (self.V[c] > 0.0)
            if new.any():                       # IC of cells wet for the first time
                add = ic * self.V[c][new]
                self.M[c][new] += add
                self.seeded_mass += float(add.sum())
                self.seeded[c][new] = True
        self.primed = True
        if self.on_time_end is not None:
            self.on_time_end(self)

    # --- state access (openwq_py.Host API) -------------------------------------
    def num_species(self):
        return 1

    def mass_array(self, icmp, ichem):
        return self.M[icmp].reshape(-1, 1, 1).copy()

    def set_mass_array(self, icmp, ichem, arr):
        self.M[icmp] = np.array(arr, dtype=float).ravel()

    def total_mass(self, ichem):
        return self.total()

    # --- read-out -------------------------------------------------------------
    def conc(self, icmp):
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(self.V[icmp] > 0, self.M[icmp] / self.V[icmp], np.nan)

    def total(self):
        return float(sum(m.sum() for m in self.M))


def run_reference(record_dir, master_json, ic, steps, channel_scheme="implicit",
                  be_steps=(), substeps=None, land_scheme="implicit", structures="storage",
                  water_use="pooled", first_step=1, diag=None):
    """Replay `steps` LISFLOOD steps through the real coupler with RefHost.
    Returns daily concentrations {compartment: (steps+1, ncells)} (row 0 = start),
    mass bookkeeping per step, and the backward-Euler records of `be_steps`."""
    st = np.load(os.path.join(record_dir, "static.npz"))
    files = sorted(p for p in glob.glob(os.path.join(record_dir, "step_*.npz")) if ".tmp" not in p)
    files = files[first_step - 1:first_step - 1 + steps]
    nsub = int(substeps or st["noroutsteps"])
    dst = np.asarray(st["dst_ix"]).astype(np.int32)
    hosts = []

    def factory(name):
        h = RefHost(name, ic)
        hosts.append(h)
        return h

    cpl = cp.LisfloodOpenWQCoupler(None, master_json, host_factory=factory,
                                   ext_flux_names=[], channel_scheme=channel_scheme,
                                   land_scheme=land_scheme, structures=structures,
                                   water_use=water_use, pool_species=[0])
    region = np.asarray(st["wuse_region"]) if "wuse_region" in st.files else None
    cpl.setup(int(st["ncells"]), dst, float(st["dtsec"]), substeps=nsub, wuse_region=region)
    h = hosts[0]
    comps = cp.COMPARTMENTS
    cur = {"step": 0}
    if diag is not None:
        # pooled water use, per sub-step: water and solute withdrawn per region, water
        # delivered to the region's soils / paddy UZ and the solute put there
        diag["pool"] = []
        diag["ncells"] = int(st["ncells"])
        orig_dist = cpl._distribute_pool

        def dist(fl):
            wd = cpl._wd_cell[0].copy() if cpl._wd_cell is not None else None
            back0 = cpl.pool_returned.copy()
            dest_m0 = {c: h.M[cpl._icmp[c]].copy() for _, c in cp.POOL_KEYS}
            orig_dist(fl)
            if wd is None:
                return
            reg, R = cpl._region, cpl._nreg
            f_wd = sum(np.maximum(fl[k], 0.0) for k in cp.WITHDRAWAL_KEYS)
            dest = sum(np.maximum(fl[k], 0.0) for k, _ in cp.POOL_KEYS)
            added = sum(h.M[cpl._icmp[c]] - dest_m0[c] for _, c in cp.POOL_KEYS)
            diag["pool"].append(dict(
                step=cur["step"], W=np.bincount(reg, f_wd, R), D=np.bincount(reg, dest, R),
                M=np.bincount(reg, wd, R), A=np.bincount(reg, added, R),
                returned=float((cpl.pool_returned - back0).sum())))
            r = state.get("rec")
            if r is not None:
                r["wd"], r["f_wd"] = wd, f_wd
        cpl._distribute_pool = dist
    out = {c: [] for c in comps}
    book = []
    be = []
    ich = cpl._icmp["CHANNEL"]
    state = {}

    for istep, p in enumerate(files, 1):
        cur["step"] = istep
        f = dict(np.load(p))
        v0 = {c: f["V0_" + c] for c in comps}
        v1 = {c: f["V1_" + c] for c in comps}
        if structures == "storage" and "V0_STRUCT" in f:
            v0["CHANNEL"] = v0["CHANNEL"] + f["V0_STRUCT"]
            v1["CHANNEL"] = v1["CHANNEL"] + f["V1_STRUCT"]
        rec_be = istep in be_steps

        def on_substep(k, vk, fl, _f=f):
            if not rec_be:
                return
            a1 = (k + 1) / nsub
            vk1 = v0["CHANNEL"] + a1 * (v1["CHANNEL"] - v0["CHANNEL"])
            lat = np.zeros_like(vk1)
            if cpl.land_scheme == "implicit":
                # lateral share the implicit land scheme sent to the channel (moves of
                # fractions of the land stores' start mass, skipped where openWQ skips them)
                for comp, fr in cpl.last_lateral.items():
                    vs = np.maximum(vk[comp], 0.0)
                    lat += np.where(vs > MINLIM, fr, 0.0) * np.maximum(h.M[cpl._icmp[comp]], 0.0)
            else:
                for comp, keys in cp.CHANNEL_INFLOWS:
                    vs = np.maximum(vk[comp], 0.0)
                    fl_c = sum(np.maximum(fl[key], 0.0) for key in keys)
                    with np.errstate(divide="ignore", invalid="ignore"):
                        fr = np.where(vs > 0, np.minimum(fl_c / vs, 1.0), 0.0)
                    lat += fr * np.maximum(h.M[cpl._icmp[comp]], 0.0)
            f_loss = sum(np.maximum(fl[key], 0.0) for key in cp.CHANNEL_LOSSES)
            state["rec"] = dict(step=istep, k=k, m0=h.M[ich].copy(), lat=lat, v1=np.maximum(vk1, 0.0),
                                f_down=np.maximum(fl["CH_DOWN"], 0.0), f_loss=f_loss,
                                seeded_before=h.seeded[ich].copy())

        def on_end(host):
            r = state.pop("rec", None)
            if r is not None:
                r["m1"] = host.M[ich].copy()
                r["fresh_seed"] = host.seeded[ich] & ~r["seeded_before"]
                be.append(r)

        if istep == 1:
            out_start = None
        h.on_time_end = on_end
        cpl.advance(f, on_substep=on_substep)
        if out_start is None and istep == 1:
            pass
        for c in comps:
            out[c].append(h.conc(cpl._icmp[c]))
        dry_by = {c: float(h.M[cpl._icmp[c]][h.V[cpl._icmp[c]] <= MINLIM].sum()) for c in comps}
        if diag is not None:
            # cells holding solute with no water at the end of the step, per store
            for c in comps:
                ic_ = cpl._icmp[c]
                ix = np.flatnonzero((h.V[ic_] <= MINLIM) & (h.M[ic_] > 0))
                if ix.size:
                    diag.setdefault("dry_mass", []).append((istep, c, ix, h.M[ic_][ix].copy(), h.V[ic_][ix].copy()))
        dry = sum(dry_by.values())
        back = float(np.sum(cpl.pool_returned)) if cpl.pool_returned is not None else 0.0
        book.append(dict(step=istep, total=h.total(), out=h.out_of_domain, seeded=h.seeded_mass,
                         cap_hits=h.cap_hits, mass_in_empty_stores=dry, mass_in_empty_by=dry_by,
                         pool_returned=back))
    return {c: np.array(v) for c, v in out.items()}, book, be, dst


def be_residuals(rec, dst):
    """Backward-Euler mass balance of every channel cell in one sub-step:
      m0_j + lateral_j + sum_{i->j} F_down_i C_i  =  (V_j + F_down_j + F_loss_j) C_j,
    C = m1 / V (end of sub-step). Returns relative residuals of wet cells that were
    not seeded in this sub-step."""
    v, m1 = rec["v1"], rec["m1"]
    with np.errstate(divide="ignore", invalid="ignore"):
        c = np.where(v > 0, m1 / v, 0.0)
    up = np.zeros_like(v)
    ok = dst >= 0
    np.add.at(up, dst[ok], (rec["f_down"] * c)[ok])
    lhs = rec["m0"] + rec["lat"] + up
    rhs = (v + rec["f_down"] + rec["f_loss"]) * c
    wet = (v > 0) & ~rec["fresh_seed"]
    scale = np.maximum(lhs, 1e-300)
    return (lhs - rhs)[wet] / scale[wet], lhs[wet]
