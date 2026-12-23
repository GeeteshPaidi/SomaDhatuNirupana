"""
Cross-check of the GOES-derived solar spectrum against Chandrayaan-2 XSM for one month.

1. XSM Level-2 1-min spectra (exposure >= 30 s, open filter; XSMDAS 2.0, CALDB 20261106) are
   fitted in 1.3-10 keV (chi-square with statistical + systematic errors) with the same CHIANTI
   table used for CLASS: isothermal (T, EM) and two-temperature (T1, EM1, T2, EM2). The fit range
   was fixed from the XSM spectra alone, before the CLASS spectra were refitted.
2. Mapping-set CLASS spectra (quality 0, gamma = 0 model) whose mid-time lies in
   an XSM minute are re-fitted with the identical fitter, calibration and
   background, replacing the GOES temperature by the XSM-derived spectrum.
3. Per-spectrum r_XSM / r_GOES for Mg/Si and Al/Si on pairs with both fits at
   quality 0, and T_XSM / T_GOES.

Inputs: data/raw/ (CLASS Level-1), data/xsm_level2/ (from xsm_level2.sh), data/xsm_caldb/ (XSM
CALDB), outputs/months/<month>/.
Outputs: outputs/xsm/.
"""
import argparse
import glob
import json
import os
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy import optimize

from class_xrf.model import solar_spectrum as solar
from class_xrf.pipeline import fit_month as rm

ROOT = rm.ROOT
OUT = os.path.join(ROOT, "outputs", "xsm")
XSM_L2_DIR = os.path.join(ROOT, "data", "xsm_level2")
# activity regimes: flare enhancement = GOES XRS-B / its 12-h running 10th percentile
REGIMES = {"non-flaring (<1.5)": (0, 1.5), "decay/weak (1.5-3)": (1.5, 3.0), "flaring (>=3)": (3.0, np.inf)}


def flare_enhancement(times):
    """XRS-B at each time divided by the local background (centred 12-h rolling 10th percentile)."""
    g = pd.read_parquet(os.path.join(ROOT, "outputs", "solar", "goes_tem.parquet"), columns=["xrsb"])
    t = pd.to_datetime(times)
    g = g.loc[t.min() - pd.Timedelta("1D"): t.max() + pd.Timedelta("1D"), "xrsb"]
    base = g.rolling("12h", center=True, min_periods=60).quantile(0.10)
    i = np.clip(g.index.searchsorted(t), 0, len(g) - 1)
    return g.values[i] / base.values[i]


MET_REF = pd.Timestamp("2017-01-01")  # MJDREF 57754, UTC
# covers the Mg-exciting flux and stays above the 1.01 keV edge of the CHIANTI table
FIT_BAND = (1.3, 10.0)
# CALDB 20261106 (arXiv:2608.01411), public at https://www.prl.res.in/ch2xsm/data_analysis
RSP_FILE = os.path.join(ROOT, "data", "xsm_caldb", "CH2xsmrspwitharea_open20261106v02.rsp")
MIN_EXP = 30.0


# -- XSM data ----------------------------------------------------------------
def load_response(path=RSP_FILE):
    """Response matrix with the on-axis area included, and the channel energies."""
    h = fits.open(path)
    m = h["MATRIX"].data
    R = np.array([np.asarray(row, float) for row in m["MATRIX"]])  # (n_E, 512), cm2 incl. area
    eb = h["EBOUNDS"].data
    return m["ENERG_LO"].astype(float), m["ENERG_HI"].astype(float), R, \
        0.5 * (eb["E_MIN"] + eb["E_MAX"]).astype(float)


def load_spectra(month, l2_dir=XSM_L2_DIR):
    """All XSM Level-2 1-min spectra of a month."""
    y, mo = month.split("/")
    rows = []

    def add(h):
        d = h["SPECTRUM"].data
        for i in range(len(d)):
            rows.append({"t0": float(d["TSTART"][i]), "t1": float(d["TSTOP"][i]),
                         "exposure": float(d["EXPOSURE"][i]), "filt": int(d["FILT_STATUS"][i]),
                         "counts": np.asarray(d["COUNTS"][i], float),
                         "stat_err": np.asarray(d["STAT_ERR"][i], float),
                         "sys_err": np.asarray(d["SYS_ERR"][i], float)})
    # Level-2 1-min spectra generated locally with XSMDAS 2.0 (class_xrf/checks/xsm_level2.sh)
    for f in sorted(glob.glob(os.path.join(l2_dir, f"ch2_xsm_{y}{mo}??_v*_level2.pha"))):
        add(fits.open(f))
    df = pd.DataFrame(rows)
    df["start"] = MET_REF + pd.to_timedelta(df.t0, "s")
    df["stop"] = MET_REF + pd.to_timedelta(df.t1, "s")
    return df.sort_values("start").reset_index(drop=True)


# -- XSM spectral model --------------------------------------------------------
class XsmModel:
    """Count rate per XSM channel for CHIANTI isothermal components."""

    def __init__(self, table, e_lo, e_hi, R, ch_e, band=FIT_BAND):
        self.tab = table
        # table bins (5 eV) -> response bins (10 eV) inside the table range
        te = table.e_edges
        ok = (e_lo >= te[0] - 1e-6) & (e_hi <= te[-1] + 1e-6)
        self.R = R[ok]
        lo, hi = e_lo[ok], e_hi[ok]
        i0 = np.round((lo - te[0]) / 0.005).astype(int)
        self.i0, self.dE = i0, hi - lo
        self.sel = (ch_e >= band[0]) & (ch_e <= band[1])
        # folded rate per unit EM (1e48) at each table temperature
        self.F = np.array([self._fold(table.S[k]) for k in range(len(table.t_mk))])
        self.logF = np.log(np.maximum(self.F, 1e-300))

    def _rebin(self, s):
        return 0.5 * (s[self.i0] + s[self.i0 + 1])

    def _fold(self, s):
        return (self._rebin(s) * self.dE) @ self.R

    def rate1(self, T_mk):
        lt = np.clip(np.log(T_mk), self.tab.lt[0], self.tab.lt[-1])
        i = int(np.clip(np.searchsorted(self.tab.lt, lt) - 1, 0, len(self.tab.lt) - 2))
        w = (lt - self.tab.lt[i]) / (self.tab.lt[i + 1] - self.tab.lt[i])
        return np.exp((1 - w) * self.logF[i] + w * self.logF[i + 1])

    def fit(self, sp):
        c = sp["counts"][self.sel]
        err = np.sqrt(sp["stat_err"][self.sel] ** 2 + (sp["sys_err"][self.sel] * c) ** 2)
        err = np.maximum(err, 1.0)
        t = sp["exposure"]

        def r1(p):
            return (t * 10 ** p[1] * self.rate1(10 ** p[0]) [self.sel] - c) / err

        best = None
        for lt0 in (0.5, 0.8, 1.1):
            g = self.rate1(10 ** lt0)[self.sel] * t
            p0 = [lt0, np.log10(max(c.sum(), 1.0) / max(g.sum(), 1e-30))]
            r = optimize.least_squares(r1, p0, bounds=([np.log10(2.0), -6], [np.log10(40.0), 6]))
            if best is None or r.cost < best.cost:
                best = r
        out = {"T1_mk": 10 ** best.x[0], "EM1_1e48": 10 ** best.x[1],
               "chi2_1t": 2 * best.cost, "dof_1t": int(self.sel.sum() - 2)}

        def r2(p):
            m = t * (10 ** p[1] * self.rate1(10 ** p[0]) + 10 ** p[3] * self.rate1(10 ** p[2]))
            return (m[self.sel] - c) / err

        best2 = None
        for dT, f in ((0.6, 0.5), (0.8, 0.2), (1.4, 0.05)):
            p0 = [np.log10(max(out["T1_mk"] * dT, 2.01)), np.log10(out["EM1_1e48"] * (1 - f) / dT),
                  np.log10(min(out["T1_mk"] / dT * 1.3, 39.0)), np.log10(out["EM1_1e48"] * f)]
            try:
                r = optimize.least_squares(r2, p0, bounds=([np.log10(2.0), -6, np.log10(2.0), -6],
                                                           [np.log10(40.0), 6, np.log10(40.0), 6]))
            except ValueError:
                continue
            if best2 is None or r.cost < best2.cost:
                best2 = r
        p = best2.x
        (Ta, EMa), (Tb, EMb) = sorted([(10 ** p[0], 10 ** p[1]), (10 ** p[2], 10 ** p[3])])
        out.update(Tc_mk=Ta, EMc_1e48=EMa, Th_mk=Tb, EMh_1e48=EMb, chi2_2t=2 * best2.cost,
                   dof_2t=int(self.sel.sum() - 4))
        return out


# -- two-temperature incident spectrum for the CLASS fitter --------------------
class TwoTempTable(solar.SolarTable):
    """SolarTable whose 'temperature' is a tuple (T1, EM1, T2, EM2)."""

    def spectrum(self, key):
        if np.ndim(key) == 0:
            return super().spectrum(key)
        T1, EM1, T2, EM2 = key
        return EM1 * super().spectrum(T1) + EM2 * super().spectrum(T2)


_F = None


_TWO = False


def _init(calib, bkg, two_t):
    """Same fitter configuration as the month run (ARF, TEMP-binned detector, proxy band)."""
    global _TWO
    _TWO = two_t
    rm._init(None, calib, bkg, None, True, calib.get("response", "filter"), tuple(calib.get("hi_band", (8.0, 20.0))))


def _fit(r):
    F, _ = rm._fitter_for(r["temp"])
    if _TWO and not isinstance(F.fm.solar, TwoTempTable):
        F.fm.solar = TwoTempTable()
        F.fm.T_mk = None
    o = F.fit(r["counts"], r["exposure"], r["n_scd"], r["solarang"], T_mk=r["T_key"])
    o.pop("corr", None)
    o["source_file"] = r["source_file"]
    return {k: (str(v) if k == "T_mk" else v) for k, v in o.items()}


def _xsm_fit(sp):
    return _XM.fit(sp)


_XM = None


def _xinit(model):
    global _XM
    _XM = model


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--month", default="2024/12")
    ap.add_argument("--months_root", default=os.path.join(ROOT, "outputs", "months"))
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--limit", type=int, default=None, help="test on a subset of CLASS spectra")
    ap.add_argument("--l2_dir", default=XSM_L2_DIR, help="folder of XSM Level-2 1-min spectra")
    ap.add_argument("--rsp", default=RSP_FILE, help="XSM response file (on-axis area included)")
    ap.add_argument("--band", type=float, nargs=2, default=FIT_BAND, help="XSM fit range (keV)")
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args()
    tag = a.month.replace("/", "_")
    os.makedirs(a.out, exist_ok=True)
    t0 = time.perf_counter()

    # 1. XSM spectra and fits
    xs = load_spectra(a.month, a.l2_dir)
    xs = xs[(xs.exposure >= MIN_EXP) & (xs.filt == 0)].reset_index(drop=True)
    e_lo, e_hi, R, ch_e = load_response(a.rsp)
    model = XsmModel(solar.SolarTable(), e_lo, e_hi, R, ch_e, tuple(a.band))

    # CLASS mapping-set spectra inside XSM minutes
    mdir = os.path.join(a.months_root, tag)
    cf = pd.read_parquet(os.path.join(mdir, "fits.parquet"))
    cf = cf[cf.quality == 0].copy()
    tt = pd.to_datetime(cf.mid_utc).values
    k = np.searchsorted(xs.start.values, tt, side="right") - 1
    inside = (k >= 0) & (tt < xs.stop.values[np.clip(k, 0, None)])
    cf = cf[inside].copy()
    cf["xsm_idx"] = k[inside]
    print(f"XSM minutes: {len(xs)}; CLASS quality-0 spectra inside XSM minutes: {len(cf)}", flush=True)
    if a.limit:
        cf = cf.sample(n=min(a.limit, len(cf)), random_state=0)
    need = sorted(cf.xsm_idx.unique())

    with Pool(a.workers, initializer=_xinit, initargs=(model,)) as p:
        xr = p.map(_xsm_fit, [xs.loc[i, ["counts", "stat_err", "sys_err", "exposure"]].to_dict() for i in need],
                   chunksize=8)
    xf = pd.DataFrame(xr, index=need)
    xf["start"] = xs.loc[need, "start"].values
    xf.to_parquet(os.path.join(a.out, f"xsm_fits_{tag}.parquet"))
    print(f"XSM fits: {len(xf)} minutes ({time.perf_counter()-t0:.0f}s); "
          f"median T1 {xf.T1_mk.median():.2f} MK, median chi2/dof 1T {np.median(xf.chi2_1t/xf.dof_1t):.2f}, "
          f"2T {np.median(xf.chi2_2t/xf.dof_2t):.2f}", flush=True)

    # 2. CLASS re-fits
    calib = json.load(open(os.path.join(mdir, "calib.json")))
    bkg = np.load(os.path.join(mdir, "background.npy"))
    day = os.path.join(ROOT, "data", "raw", *a.month.split("/"))
    rows = []
    for _, c in cf.iterrows():
        d = c.source_file.split("_")[3][6:8]
        r = rm.read_one(os.path.join(day, d, c.source_file))
        if r is None:
            continue
        x = xf.loc[c.xsm_idx]
        r.update(goes_T=c.goes_T_mk, T1=x.T1_mk, two=(x.Tc_mk, x.EMc_1e48, x.Th_mk, x.EMh_1e48))
        rows.append(r)
    print(f"read {len(rows)} CLASS spectra", flush=True)
    res = {}
    for name, key, two in [("goes", "goes_T", False), ("xsm1t", "T1", False), ("xsm2t", "two", True)]:
        for r in rows:
            r["T_key"] = r[key]
        t1 = time.perf_counter()
        with Pool(a.workers, initializer=_init, initargs=(calib, bkg, two)) as p:
            out = list(p.imap(_fit, rows, chunksize=16))
        res[name] = pd.DataFrame(out).set_index("source_file")
        print(f"  {name}: {len(out)} fits in {time.perf_counter()-t1:.0f}s; "
              f"quality 0: {(res[name].quality == 0).mean():.3f}", flush=True)

    # 3. comparison
    m = cf.set_index("source_file")[["r_Mg", "r_Al", "goes_T_mk", "goes_xrsb", "mid_utc", "xsm_idx"]]
    for n, d in res.items():
        m = m.join(d[["r_Mg", "r_Al", "quality"]].add_suffix(f"_{n}"))
    m["T1_xsm"] = xf.T1_mk.reindex(m.xsm_idx).values
    m["flare_enh"] = flare_enhancement(m.mid_utc)
    m.to_parquet(os.path.join(a.out, f"class_refits_{tag}.parquet"))
    summ = {"month": tag, "xsm_fit_band_kev": list(a.band), "xsm_response": os.path.basename(a.rsp),
            "n_xsm_minutes_month": int(len(xs)), "n_class_inside": int(len(cf)),
            "n_xsm_minutes_used": int(len(xf)),
            "xsm_chi2dof_1t_median": float(np.median(xf.chi2_1t / xf.dof_1t)),
            "xsm_chi2dof_2t_median": float(np.median(xf.chi2_2t / xf.dof_2t)),
            "T_xsm1t_over_goes": list(np.nanpercentile(m.T1_xsm / m.goes_T_mk, [16, 50, 84]).round(4)),
            "T_xsm1t_median_mk": float(np.median(m.T1_xsm)), "T_goes_median_mk": float(np.median(m.goes_T_mk))}
    base = m.quality_goes == 0
    summ["goes_refit_reproduces"] = {e: float(np.nanmax(np.abs(m[f"r_{e}_goes"][base] / m[f"r_{e}"][base] - 1)))
                                     for e in ("Mg", "Al")}
    for n in ("xsm1t", "xsm2t"):
        ok = base & (m[f"quality_{n}"] == 0)
        summ[f"{n}_n_pairs"] = int(ok.sum())
        summ[f"{n}_frac_quality0"] = float((m[f"quality_{n}"] == 0).mean())
        for e in ("Mg", "Al"):
            q = (m[f"r_{e}_{n}"][ok] / m[f"r_{e}_goes"][ok]).values
            summ[f"{n}_{e}_ratio_p16_p50_p84"] = list(np.percentile(q, [16, 50, 84]).round(4))
        for rg, (lo, hi) in REGIMES.items():
            sel = ok & (m.flare_enh >= lo) & (m.flare_enh < hi)
            d = {"n": int(sel.sum())}
            if sel.sum() >= 10:
                d["T_ratio_p50"] = float(np.median(m.T1_xsm[sel] / m.goes_T_mk[sel]))
                for e in ("Mg", "Al"):
                    q = (m[f"r_{e}_{n}"][sel] / m[f"r_{e}_goes"][sel]).values
                    d[f"{e}_p16_p50_p84"] = list(np.percentile(q, [16, 50, 84]).round(4))
            summ[f"{n}_regime_{rg}"] = d
    summ["wall_s"] = time.perf_counter() - t0
    with open(os.path.join(a.out, f"summary_{tag}{'_test' if a.limit else ''}.json"), "w") as f:
        json.dump(summ, f, indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
