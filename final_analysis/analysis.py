"""Faraday rotation (LLF1, 520 nm) - final report figures and tables.
Reads the lab CSVs and writes English figures (PNG + PDF) and a results dict."""
import os, json
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

import pathlib
HERE = pathlib.Path(__file__).resolve().parent
D = D2 = str(HERE / "data")
OUT = str(HERE / "output")
os.makedirs(OUT + "/figures", exist_ok=True)

C1, C2, C3, INK, INK2 = "#257de0", "#f47230", "#00b894", "#191919", "#666666"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.edgecolor": INK2,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.8,
                     "savefig.dpi": 300, "savefig.bbox": "tight"})

# ---------------- constants ----------------
L_GLASS = 0.184             # m
INTB = 1.0563e-3           # T m / A, integral of B over the glass per amp, from field_integral.py
SELL_B = [1.216401250, 0.133664540, 0.883399468]          # Schott LLF1 datasheet
SELL_C = [0.008578072, 0.0420143003, 107.59306000]
LAM = 0.520                 # um
def n_llf1(l): return np.sqrt(1 + sum(b*l*l/(l*l-c) for b, c in zip(SELL_B, SELL_C)))
h = 1e-5
DNDL = (n_llf1(LAM+h) - n_llf1(LAM-h))/(2*h)      # 1/um
e, me, c = 1.602176634e-19, 9.1093837015e-31, 2.99792458e8
V_BEC = e/(2*me*c)*LAM*abs(DNDL)                   # rad/(T m)  (lambda in um, dn/dl in 1/um cancel)
R = {"n_520": n_llf1(LAM), "dn_dlambda_per_um": DNDL, "V_becquerel_rad_Tm": V_BEC}

def malus(t, A, t0, B): return A*np.cos(np.radians(t - t0))**2 + B

def wfit(x, y, s):
    """weighted linear fit, error scaled by sqrt(chi2_red) if >1"""
    p, cov = np.polyfit(x, y, 1, w=1/s, cov="unscaled")
    res = (y - np.polyval(p, x))/s
    chi2r = np.sum(res**2)/(len(x)-2)
    err = np.sqrt(np.diag(cov))*np.sqrt(max(chi2r, 1))
    return p, err, chi2r

def save(fig, name):
    fig.savefig(f"{OUT}/figures/{name}.png"); fig.savefig(f"{OUT}/figures/{name}.pdf"); plt.close(fig)

# ================= 1. Malus calibration =================
m = pd.read_csv(f"{D2}/faraday_faz_20261216_173916_ham.csv")
m = m[m.adim_no == 0].reset_index(drop=True)   # I = 0 scan that opens the main phase run
p, cov = curve_fit(malus, m.aci_derece, m.V, p0=[0.6, -45, 0.01])
A, t0, B = p; dA, dt0, dB = np.sqrt(np.diag(cov))
t0 = ((t0 + 90) % 180) - 90
resid = m.V - malus(m.aci_derece, *p)
R["malus"] = dict(A=A, dA=dA, theta0=t0, dtheta0=dt0, B=B, dB=dB, extinction=B/(A+B),
                  rms_resid_mV=1e3*np.std(resid), sens_45_mV_per_deg=1e3*A*np.pi/180)
fig, (ax, axr) = plt.subplots(2, 1, figsize=(7, 5.2), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
tt = np.linspace(0, 360, 1000)
ax.plot(m.aci_derece, m.V, "o", ms=4, color=C1, label="Measured", zorder=3)
ax.plot(tt, malus(tt, *p), "-", color=INK, lw=1.5, label=r"Fit: $V=A\cos^2(\theta-\theta_0)+B$")
ax.set_ylabel("Photodiode voltage (V)")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False, fontsize=9,
          title=f"A = {A:.4f} V,  B = {1e3*B:.1f} mV,  " + r"$\theta_0$" + f" = {t0:.2f}°,  B/(A+B) = {100*B/(A+B):.1f}%",
          title_fontsize=9)
axr.plot(m.aci_derece, 1e3*resid, "o", ms=3, color=C1)
axr.axhline(0, color=INK2, lw=0.8)
axr.set_ylabel("Resid. (mV)"); axr.set_xlabel(r"Analyzer angle $\theta$ (deg)")
axr.set_xticks(range(0, 361, 45))
save(fig, "fig1_malus_calibration")

# ================= 2. Phase method, +-1.5 A =================
fz = pd.read_csv(f"{D2}/faraday_faz_20261216_173916.csv")
raw = pd.read_csv(f"{D2}/faraday_faz_20261216_173916_ham.csv")
rows = []
for k, g in raw.groupby("adim_no"):
    I = g.I_A.iloc[0]
    q, cv = curve_fit(malus, g.aci_derece, g.V, p0=[0.6, fz.deger[k], 0.01])
    rows.append(dict(scan=k, I_A=I, t_s=fz.t_s[k], A=q[0], theta0=q[1], dtheta0=np.sqrt(cv[1, 1]), B=q[2],
                     theta0_logged=fz.deger[k]))
ph = pd.DataFrame(rows)
# bring fitted theta0 onto the same branch as the logged value (fit is 180-periodic)
ph["theta0"] = ph.theta0 - 180*np.round((ph.theta0 - ph.theta0_logged)/180)
z = ph[ph.I_A == 0]
ph["ref"] = np.interp(ph.t_s, z.t_s, z.theta0)           # linear-in-time zero reference
ph["dtheta"] = ph.theta0 - ph.ref
nz = ph[ph.I_A != 0]
pp, pe, chi = wfit(nz.I_A.values, nz.dtheta.values, nz.dtheta0.values)
R["phase"] = dict(slope=pp[0], dslope=pe[0], intercept=pp[1], dintercept=pe[1], chi2r=chi,
                  zero_drift_deg=float(z.theta0.iloc[-1]-z.theta0.iloc[0]),
                  max_check_vs_logged=float(np.max(np.abs(ph.theta0-ph.theta0_logged))))
fig, ax = plt.subplots(figsize=(6.5, 4.5))
ii = np.linspace(-1.7, 1.7, 10)
ax.plot(ii, np.polyval(pp, ii), "-", color=INK, lw=1.3,
        label=f"Linear fit: slope = {pp[0]:.3f} ± {pe[0]:.3f} °/A")
ax.errorbar(nz.I_A, nz.dtheta, yerr=nz.dtheta0, fmt="o", ms=7, color=C1, ecolor=C1, capsize=3,
            mec="white", mew=1.2, zorder=3, label="Measured (one 360° scan per point)")
ax.axhline(0, color=INK2, lw=0.8); ax.axvline(0, color=INK2, lw=0.8)
ax.set_xlabel("Coil current I (A)"); ax.set_ylabel(r"Malus phase shift $\Delta\theta_0$ (deg)")
ax.legend(frameon=False, fontsize=9, loc="upper right")
save(fig, "fig3_phase_method_shift_vs_current")

# zoom on a minimum to show the shift directly
fig, ax = plt.subplots(figsize=(6.5, 4.5))
cols = {-1.5: C2, 0.0: INK2, 1.5: C1}
for I, col in cols.items():
    k = ph[ph.I_A == I].scan.iloc[0]
    g = raw[raw.adim_no == k]; r_ = ph[ph.scan == k].iloc[0]
    tmin = r_.theta0 + 90
    tmin = tmin - 180*np.floor((tmin - 0)/180)       # first minimum in [0,180)
    sel = (g.aci_derece > tmin-30) & (g.aci_derece < tmin+30)
    tt = np.linspace(tmin-30, tmin+30, 300)
    ax.plot(g.aci_derece[sel], 1e3*g.V[sel], "o", ms=5, color=col, mec="white", mew=0.8)
    ax.plot(tt, 1e3*malus(tt, r_.A, r_.theta0, r_.B), "-", color=col, lw=1.5, label=f"I = {I:+.1f} A")
ax.set_xlabel(r"Analyzer angle $\theta$ (deg)"); ax.set_ylabel("Photodiode voltage (mV)")
ax.legend(frameon=False, fontsize=9)
save(fig, "fig4_phase_method_minimum_zoom")

# ================= 3. Fixed analyzer (45 deg), +-1.5 A =================
fx = pd.read_csv(f"{D}/faraday_repeat_20261216_184653_result.csv", nrows=6)
pf, ef, chif = wfit(fx.I_A.values, fx.theta_deg.values, fx.error_deg.values)
R["fixed"] = dict(slope=pf[0], dslope=ef[0], intercept=pf[1], dintercept=ef[1], chi2r=chif)
fig, ax = plt.subplots(figsize=(6.5, 4.5))
ax.plot(ii, np.polyval(pf, ii), "-", color=INK, lw=1.3,
        label=f"Linear fit: slope = {pf[0]:.3f} ± {ef[0]:.3f} °/A")
ax.errorbar(fx.I_A, fx.theta_deg, yerr=fx.error_deg, fmt="o", ms=7, color=C1, ecolor=C1, capsize=3,
            mec="white", mew=1.2, zorder=3, label="Measured (30 s average per point)")
ax.axhline(0, color=INK2, lw=0.8); ax.axvline(0, color=INK2, lw=0.8)
ax.set_xlabel("Coil current I (A)"); ax.set_ylabel(r"Faraday rotation $\theta_F$ (deg)")
ax.legend(frameon=False, fontsize=9, loc="upper left")
save(fig, "fig2_fixed_analyzer_rotation_vs_current")

# ================= 4. Verdet comparison =================
def verdet(slope_deg, dslope_deg):
    v = np.radians(abs(slope_deg))/INTB; return v, v*dslope_deg/abs(slope_deg)
R["V_fixed"], R["dV_fixed"] = verdet(pf[0], ef[0])
R["V_phase"], R["dV_phase"] = verdet(pp[0], pe[0])
fig, ax = plt.subplots(figsize=(6, 3.6))
labels = ["Fixed analyzer", "Malus phase", "Becquerel (theory)"]
vals = [R["V_fixed"], R["V_phase"], V_BEC]; errs = [R["dV_fixed"], R["dV_phase"], 0.58]
ax.barh(labels[::-1], vals[::-1], xerr=errs[::-1], color=[INK2, C1, C1], height=0.5,
        error_kw=dict(ecolor=INK, capsize=4))
for y, (v, dv) in enumerate(zip(vals[::-1], errs[::-1])):
    ax.text(v + dv + 0.3, y, f"{v:.2f} ± {dv:.2f}", va="center", fontsize=9, color=INK)
ax.set_xlabel(r"Verdet constant of LLF1 at 520 nm  (rad T$^{-1}$ m$^{-1}$)")
ax.set_xlim(0, 18); ax.grid(axis="y", visible=False)
save(fig, "fig5_verdet_comparison")

# ================= 5. Drift test before/after bearing =================
# theta0 of each scan is re-fitted from the raw scans and checked against the logged value
def drift_theta0(name, n_scans=None):
    log = pd.read_csv(f"{D}/{name}.csv")
    raw = pd.read_csv(f"{D}/{name}_ham.csv")
    if n_scans is not None:
        log = log.iloc[:n_scans]
    fit = []
    for k, g in raw.groupby("tarama_no"):   # raw scan k (0-based) = logged scan k + 1
        if k >= len(log):
            break
        q, _ = curve_fit(malus, g.aci_derece, g.V, p0=[0.6, log.theta0_derece[k], 0.01])
        fit.append(q[1] - 180 * np.round((q[1] - log.theta0_derece[k]) / 180))
    fit = np.array(fit)
    assert np.max(np.abs(fit - log.theta0_derece.values)) < 1e-3, name
    return log.tarama_no.values, fit

# Idler on a bare M4 screw: first six scans of the 11 Dec test. After scan 6 the
# analyzer mount loosened mechanically and the test was stopped, so scans 7-10 are not used.
n0, t0d = drift_theta0("faraday_kayma_20261211_181354", n_scans=6)
n1, t1d = drift_theta0("faraday_kayma_20261212_124926")   # idler on ball bearing
fig, ax = plt.subplots(figsize=(6.5, 4.2))
ax.plot(n0, t0d - t0d[0], "o-", color=C2, ms=7, lw=1.5, mec="white", mew=1, label="Idler gear on a bare M4 screw")
ax.plot(n1, t1d - t1d[0], "o-", color=C1, ms=7, lw=1.5, mec="white", mew=1, label="Idler gear on a ball bearing")
ax.axhline(0, color=INK2, lw=0.8)
ax.set_xlabel("Consecutive 360° scan number (I = 0)"); ax.set_xticks(range(1, 11))
ax.set_ylabel(r"$\theta_0 - \theta_0^{(1)}$ (deg)")
ax.legend(frameon=False, fontsize=9, loc="upper left")
save(fig, "fig6_drift_test_bearing")
for tag, n, t in (("before", n0, t0d), ("after", n1, t1d)):
    p = np.polyfit(n, t, 1)
    R[f"drift_{tag}_fit_slope"] = float(p[0])
    R[f"drift_{tag}_total"] = float(t[-1] - t[0])
    R[f"drift_{tag}_steps"] = np.diff(t).tolist()
    R[f"drift_{tag}_scatter"] = float(np.std(t - np.polyval(p, n), ddof=2))

# ================= 7. raw fixed-analyzer time trace =================
old = pd.read_csv(f"{D}/faraday_sirali_20261216_181956_ham.csv")
new = pd.read_csv(f"{D}/faraday_repeat_20261216_184653_new_raw.csv")
t_end_old = 1797435336.055     # file mtime of the old _ham.csv (end of run)
old["t_abs"] = t_end_old - old.t_s.iloc[-1] + old.t_s
keep = old[~old.adim_no.isin([3, 8])]
t0abs = keep.t_abs.min()
trace = pd.concat([keep.assign(t=keep.t_abs - t0abs)[["I_A", "t", "V"]],
                   new.assign(t=new.t_unix - t0abs)[["I_A", "t", "V"]]]).sort_values("t").reset_index(drop=True)
trace["block"] = (trace.I_A != trace.I_A.shift()).cumsum()

json.dump(R, open(f"{OUT}/results.json", "w"), indent=2, default=float)
for k, v in R.items(): print(k, v)
ph.to_csv(f"{OUT}/phase_method_scan_fits.csv", index=False)
trace.to_csv(f"{OUT}/fixed_analyzer_trace.csv", index=False)
