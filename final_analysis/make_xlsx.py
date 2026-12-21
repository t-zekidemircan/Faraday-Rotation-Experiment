import json, numpy as np, pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.comments import Comment
from openpyxl.utils import get_column_letter

import pathlib
HERE = pathlib.Path(__file__).resolve().parent
D = D2 = str(HERE / "data"); OUT = str(HERE / "output")
R = json.load(open(f"{OUT}/results.json"))
F = "Arial"
H = Font(name=F, bold=True, color="FFFFFF"); HF = PatternFill("solid", fgColor="257DE0")
BLUE = Font(name=F, color="0000FF"); BLK = Font(name=F); GRN = Font(name=F, color="008000")
B = Font(name=F, bold=True); T = Font(name=F, bold=True, size=13)
YEL = PatternFill("solid", fgColor="FFFF00")
NOTE = Font(name=F, italic=True, color="666666", size=9)
wb = Workbook()

def header(ws, row, names, col=1):
    for i, n in enumerate(names):
        c = ws.cell(row, col+i, n); c.font = H; c.fill = HF; c.alignment = Alignment(horizontal="center", wrap_text=True)

def widths(ws, w):
    for i, x in enumerate(w, 1): ws.column_dimensions[get_column_letter(i)].width = x

def table(ws, r0, df, fmts, fonts=None):
    header(ws, r0, list(df.columns))
    for i, row in enumerate(df.itertuples(index=False), r0+1):
        for j, v in enumerate(row, 1):
            c = ws.cell(i, j, float(v) if isinstance(v, (np.floating, np.integer)) else v)
            c.font = (fonts[j-1] if fonts else BLUE); c.number_format = fmts[j-1]
    return r0+1, r0+len(df)

def wfit_block(ws, r, x, y, s, n_label_col=6):
    """weighted linear fit with formulas; x,y,s are ranges. writes at column F/G starting row r"""
    L = get_column_letter(n_label_col); V = get_column_letter(n_label_col+1)
    w = f"1/{s}^2"
    items = [
        ("Sum w", f"=SUMPRODUCT(1/({s})^2)"),
        ("Sum w x", f"=SUMPRODUCT({x}/({s})^2)"),
        ("Sum w y", f"=SUMPRODUCT({y}/({s})^2)"),
        ("Sum w x^2", f"=SUMPRODUCT({x}^2/({s})^2)"),
        ("Sum w x y", f"=SUMPRODUCT({x}*{y}/({s})^2)"),
        ("Delta", f"={V}{r}*{V}{r+3}-{V}{r+1}^2"),
        ("Slope (deg/A)", f"=({V}{r}*{V}{r+4}-{V}{r+1}*{V}{r+2})/{V}{r+5}"),
        ("Intercept (deg)", f"=({V}{r+3}*{V}{r+2}-{V}{r+1}*{V}{r+4})/{V}{r+5}"),
        ("chi2_red", f"=SUMPRODUCT((({y})-({V}{r+6}*{x}+{V}{r+7}))^2/({s})^2)/(COUNT({x})-2)"),
        ("Slope error (deg/A), scaled by sqrt(max(chi2_red,1))", f"=SQRT({V}{r}/{V}{r+5})*SQRT(MAX({V}{r+8},1))"),
        ("Intercept error (deg), scaled", f"=SQRT({V}{r+3}/{V}{r+5})*SQRT(MAX({V}{r+8},1))"),
    ]
    for k, (lab, f) in enumerate(items):
        ws.cell(r+k, n_label_col, lab).font = B if "Slope" in lab else BLK
        c = ws.cell(r+k, n_label_col+1, f); c.font = BLK; c.number_format = "0.0000"
    return f"{V}{r+6}", f"{V}{r+9}"

# ---------------- Constants ----------------
wc = wb.active; wc.title = "Constants"
wc["A1"] = "Physical constants, sample, coil and LLF1 dispersion"; wc["A1"].font = T
rows = [
    ("Electron charge e (C)", 1.602176634e-19, "CODATA exact", "0.000000000E+00"),
    ("Electron mass m_e (kg)", 9.1093837015e-31, "CODATA 2018", "0.0000000000E+00"),
    ("Speed of light c (m/s)", 299792458, "exact", "0"),
    ("Laser wavelength lambda (um)", 0.520, "520 nm green diode laser", "0.000"),
    ("Glass length L (m)", 0.184, "LLF1 rod, 18.4 cm, measured", "0.000"),
    ("Coil turns N", 960, "7 layers, 960 +- 10 turns in total (counted), 135 in the outer layer", "0"),
    ("Line integral of B through glass per amp (T m/A)", 1.0563e-3, "Finite multilayer solenoid model (field_integral.py): 7 layers on a 34 mm OD barrel, one paper layer under and between the layers, 1.33 mm layer spacing, 190 mm winding, over the 18.4 cm glass", "0.0000E+00"),
    ("Mean B in glass per amp (T/A)", "=B10/B8", "integral divided by L", "0.00000"),
    ("Sellmeier B1", 1.216401250, "Schott datasheet LLF1", "0.000000000"),
    ("Sellmeier B2", 0.133664540, "Schott datasheet LLF1", "0.000000000"),
    ("Sellmeier B3", 0.883399468, "Schott datasheet LLF1", "0.000000000"),
    ("Sellmeier C1 (um^2)", 0.008578072, "Schott datasheet LLF1", "0.000000000"),
    ("Sellmeier C2 (um^2)", 0.0420143003, "Schott datasheet LLF1", "0.000000000"),
    ("Sellmeier C3 (um^2)", 107.59306000, "Schott datasheet LLF1", "0.000000"),
    ("Finite-difference step h (um)", 1e-4, "numerical derivative step", "0.0000"),
]
header(wc, 3, ["Quantity", "Value", "Source / note"])
for i, (a, b, s, f) in enumerate(rows, 4):
    wc.cell(i, 1, a).font = BLK; c = wc.cell(i, 2, b); c.number_format = f
    c.font = BLK if isinstance(b, str) else BLUE; wc.cell(i, 3, s).font = NOTE
# n(lambda) formulas
def nf(l): return (f"SQRT(1+$B$12*{l}^2/({l}^2-$B$15)+$B$13*{l}^2/({l}^2-$B$16)+$B$14*{l}^2/({l}^2-$B$17))")
r = 20
wc.cell(r, 1, "Derived: Becquerel theory").font = B
der = [("n(520 nm)", "=" + nf("$B$7"), "0.00000"),
       ("n(lambda+h)", "=" + nf("($B$7+$B$18)"), "0.0000000"),
       ("n(lambda-h)", "=" + nf("($B$7-$B$18)"), "0.0000000"),
       ("dn/dlambda (1/um)", "=(B22-B23)/(2*$B$18)", "0.00000"),
       ("Becquerel Verdet V = (e/2 m_e c) lambda |dn/dlambda|  (rad/(T m))", "=$B$4/(2*$B$5*$B$6)*$B$7*ABS(B24)", "0.00"),
       ("Becquerel Verdet (deg/(T m))", "=DEGREES(B25)", "0.0"),
       ("Expected rotation per amp (deg/A)", "=B26*$B$10", "0.000")]
for i, (a, f, fm) in enumerate(der, r+1):
    wc.cell(i, 1, a).font = BLK; c = wc.cell(i, 2, f); c.font = BLK; c.number_format = fm
wc.cell(29, 1, "Check: datasheet gives n_d(587.6 nm)=1.54814, n_e(546.1 nm)=1.55099; this Sellmeier reproduces both to 1e-5.").font = NOTE
widths(wc, [60, 18, 80])

# ---------------- Fixed analyzer ----------------
ws = wb.create_sheet("Fixed_analyzer")
ws["A1"] = "Method A: fixed analyzer at 45° from extinction, ±1.5 A (final data set)"; ws["A1"].font = T
ws["A2"] = ("theta_F from V via Malus calibration; each point = 30 s average (~150 samples at 5 Hz); laser-intensity drift "
            "removed by linear-in-time interpolation of the 0 A readings. Errors are statistical (std. error of the mean).").replace("  ", " ")
ws["A2"].font = NOTE
fx = pd.read_csv(f"{D}/faraday_repeat_20261216_184653_result.csv", nrows=6)[["I_A", "dV_mV", "theta_deg", "error_deg"]]
fx = fx.sort_values("I_A").reset_index(drop=True)
fx.columns = ["I (A)", "dV (mV)", "theta_F (deg)", "sigma (deg)"]
a, b = table(ws, 4, fx, ["0.0", "0.000", "0.0000", "0.0000"])
sl, sle = wfit_block(ws, 4, f"A{a}:A{b}", f"C{a}:C{b}", f"D{a}:D{b}")
ws["F17"] = "Malus calibration used: A (V)"; ws["G17"] = 0.5923671940112802; ws["G17"].font = BLUE
ws["F18"] = "Malus calibration used: B (V)"; ws["G18"] = 0.0222660529191092; ws["G18"].font = BLUE
ws["F19"] = "Sensitivity at 45° (mV/deg) = 1000*A*pi/180"; ws["G19"] = "=1000*G17*PI()/180"
for c in ("G17", "G18", "G19"): ws[c].number_format = "0.0000"
widths(ws, [10, 12, 15, 13, 3, 52, 14])

# ---------------- Phase method ----------------
wp = wb.create_sheet("Phase_method")
wp["A1"] = "Method B: Malus phase shift, one full 360° scan (2° steps) per current, ±1.5 A"; wp["A1"].font = T
wp["A2"] = ("theta0 from least-squares fit V = A cos^2(theta-theta0)+B of each scan. Zero reference = linear interpolation in time "
            "between the three I = 0 scans (removes slow mechanical/thermal drift).")
wp["A2"].font = NOTE
ph = pd.read_csv(f"{OUT}/phase_method_scan_fits.csv")
pt = ph[["scan", "t_s", "I_A", "A", "B", "theta0", "dtheta0", "ref"]].copy()
pt.columns = ["Scan", "t (s)", "I (A)", "A (V)", "B (V)", "theta0 (deg)", "sigma theta0 (deg)", "Zero ref. (deg)"]
a, b = table(wp, 4, pt, ["0", "0.0", "0.0", "0.0000", "0.0000", "0.0000", "0.0000", "0.0000"])
wp.cell(4, 9, "Delta theta0 (deg)").font = H; wp.cell(4, 9).fill = HF
for i in range(a, b+1):
    c = wp.cell(i, 9, f"=F{i}-H{i}"); c.number_format = "0.0000"; c.font = BLK
wp.cell(a, 8).comment = Comment("Zero-reference values are linear interpolations in time between the I=0 scans (rows with I=0).", "analysis")
# fit only on nonzero currents -> copy to helper block
r0 = b+3
wp.cell(r0-1, 1, "Non-zero currents used in the fit").font = B
header(wp, r0, ["I (A)", "Delta theta0 (deg)", "sigma (deg)"])
nz = [i for i in range(a, b+1) if ph.I_A[i-a] != 0]
for k, i in enumerate(nz):
    rr = r0+1+k
    wp.cell(rr, 1, f"=C{i}").font = BLK; wp.cell(rr, 2, f"=I{i}").font = BLK; wp.cell(rr, 3, f"=G{i}").font = BLK
    for col in (1, 2, 3): wp.cell(rr, col).number_format = "0.0000"
x0, x1 = r0+1, r0+len(nz)
psl, psle = wfit_block(wp, r0, f"A{x0}:A{x1}", f"B{x0}:B{x1}", f"C{x0}:C{x1}", n_label_col=11)
widths(wp, [8, 9, 8, 9, 9, 13, 13, 13, 15, 3, 52, 14])

# ---------------- Verdet summary ----------------
wv = wb.create_sheet("Verdet_summary", 0)
wv["A1"] = "Faraday rotation in LLF1 glass at 520 nm: summary of results"; wv["A1"].font = T
header(wv, 3, ["Quantity", "Fixed analyzer", "Malus phase", "Theory (Becquerel)"])
lines = [
    ("Slope dtheta/dI (deg/A)", f"=Fixed_analyzer!{sl}", f"=Phase_method!{psl}", "=Constants!B27"),
    ("Slope error (deg/A)", f"=Fixed_analyzer!{sle}", f"=Phase_method!{psle}", None),
    ("Verdet constant (rad/(T m))", "=RADIANS(ABS(B4))/Constants!$B$10", "=RADIANS(ABS(C4))/Constants!$B$10", "=Constants!B25"),
    ("Verdet error (rad/(T m))", "=B6*B5/ABS(B4)", "=C6*C5/ABS(C4)", None),
    ("Verdet constant (deg/(T m))", "=DEGREES(B6)", "=DEGREES(C6)", "=DEGREES(D6)"),
    ("Ratio to Becquerel", "=B6/$D$6", "=C6/$D$6", 1),
    ("Deviation from theory (sigma)", "=(D6-B6)/B7", "=(D6-C6)/C7", None),
]
for i, row in enumerate(lines, 4):
    wv.cell(i, 1, row[0]).font = B if "Verdet constant (rad" in row[0] else BLK
    for j, v in enumerate(row[1:], 2):
        if v is None: continue
        c = wv.cell(i, j, v); c.font = GRN if isinstance(v, str) and "!" in v else BLK
        c.number_format = "0.000" if i in (4, 5, 9) else "0.00" if i in (6, 7, 10) else "0.0"
wv["A12"] = "Sign of the slope depends only on the analyzer-angle convention (fixed method: rotation toward increasing V; phase method: shift of the Malus phase). Magnitudes are compared."
wv["A13"] = "Theory uses the Becquerel formula with LLF1 dispersion from the Schott datasheet (Constants sheet); it neglects the magneto-optical anomaly factor, so measured values are expected slightly below it."
wv["A14"] = "Font colours: blue = measured/hard-coded input, black = formula, green = link to another sheet."
for c in ("A12", "A13", "A14"): wv[c].font = NOTE
widths(wv, [34, 18, 18, 20])

# ---------------- Malus calibration ----------------
wm = wb.create_sheet("Malus_calibration")
wm["A1"] = "Malus calibration: the I = 0 scan opening the phase-method run (2° steps, 0-360°)"; wm["A1"].font = T
mm = R["malus"]
wm["F3"], wm["G3"] = "A (V)", mm["A"]; wm["F4"], wm["G4"] = "theta0 (deg)", mm["theta0"]; wm["F5"], wm["G5"] = "B (V)", mm["B"]
wm["F6"], wm["G6"] = "Extinction ratio B/(A+B)", "=G5/(G3+G5)"; wm["F7"], wm["G7"] = "RMS residual (mV)", None
wm["F8"], wm["G8"] = "Sensitivity at 45° (mV/deg)", "=1000*G3*PI()/180"
for c in ("G3", "G4", "G5"): wm[c].font = BLUE; wm[c].number_format = "0.0000"
wm["G3"].comment = Comment("Least-squares fit parameters (scipy curve_fit).", "analysis")
wm["G6"].number_format = "0.0%"; wm["G8"].number_format = "0.00"
raw = pd.read_csv(f"{D2}/faraday_faz_20261216_173916_ham.csv")
m0 = raw[raw.adim_no == 0][["aci_derece", "V"]]; m0.columns = ["Angle (deg)", "V (V)"]
a, b = table(wm, 3, m0, ["0.0", "0.0000"])
wm.cell(3, 3, "Fit (V)").font = H; wm.cell(3, 3).fill = HF; wm.cell(3, 4, "Residual (mV)").font = H; wm.cell(3, 4).fill = HF
for i in range(a, b+1):
    wm.cell(i, 3, f"=$G$3*COS(RADIANS(A{i}-$G$4))^2+$G$5").number_format = "0.0000"
    wm.cell(i, 4, f"=1000*(B{i}-C{i})").number_format = "0.00"
wm["G7"] = f"=SQRT(SUMSQ(D{a}:D{b})/COUNT(D{a}:D{b}))"; wm["G7"].number_format = "0.00"
widths(wm, [12, 10, 10, 13, 3, 30, 12])

# ---------------- Drift test ----------------
wd = wb.create_sheet("Drift_test")
wd["A1"] = "Mechanical drift test: consecutive 360° scans at I = 0"; wd["A1"].font = T
wd["A2"] = ("Bare M4 screw: faraday_kayma_20261211_181354, first 6 scans (the mount loosened after scan 6 and the test "
            "was stopped). Ball bearing: faraday_kayma_20261212_124926, 10 scans."); wd["A2"].font = NOTE
d0 = pd.read_csv(f"{D}/faraday_kayma_20261211_181354.csv").iloc[:6]
d1 = pd.read_csv(f"{D}/faraday_kayma_20261212_124926.csv")
header(wd, 4, ["Scan", "theta0, bare M4 screw (deg)", "theta0, ball bearing (deg)"])
for k in range(10):
    r = 5 + k
    wd.cell(r, 1, int(d1.tarama_no[k])).font = BLUE
    if k < 6:
        c = wd.cell(r, 2, float(d0.theta0_derece[k])); c.font = BLUE; c.number_format = "0.000"
    c = wd.cell(r, 3, float(d1.theta0_derece[k])); c.font = BLUE; c.number_format = "0.000"
wd["E4"], wd["F4"] = "Drift, bare screw (deg/scan, linear fit)", "=SLOPE(B5:B10,A5:A10)"
wd["E5"], wd["F5"] = "Total change, bare screw (deg, scans 1-6)", "=B10-B5"
wd["E6"], wd["F6"] = "Drift, ball bearing (deg/scan, linear fit)", "=SLOPE(C5:C14,A5:A14)"
wd["E7"], wd["F7"] = "Total change, ball bearing (deg, scans 1-10)", "=C14-C5"
wd["E8"], wd["F8"] = "Scatter about trend, ball bearing (deg)", "=STEYX(C5:C14,A5:A14)"
for c in ("F4", "F5", "F6", "F7", "F8"): wd[c].number_format = "0.000"
widths(wd, [7, 26, 26, 3, 44, 10])

# ---------------- 0-3 A ----------------
w3 = wb.create_sheet("0-3A_supplementary")
w3["A1"] = "Supplementary: 0 to 3 A runs (single zero at the start, so drift is less well controlled)"; w3["A1"].font = T
s3 = pd.read_csv(f"{D}/faraday_sirali_20261216_164152_sonuc.csv", nrows=6)
f3 = pd.read_csv(f"{D}/faraday_faz_20261216_160439.csv")
t3 = pd.DataFrame({"I (A)": s3.I_A, "Fixed: theta_F (deg)": s3.theta_derece, "Fixed: sigma (deg)": s3.hata_derece})
a, b = table(w3, 3, t3, ["0.0", "0.0000", "0.0000"])
w3.cell(3, 5, "Phase: I (A)").font = H; w3.cell(3, 5).fill = HF
w3.cell(3, 6, "Phase: theta0 (deg)").font = H; w3.cell(3, 6).fill = HF
w3.cell(3, 7, "Phase: Delta theta0 vs first 0 A (deg)").font = H; w3.cell(3, 7).fill = HF
for k, rr in f3.iterrows():
    i = 4+k
    w3.cell(i, 5, float(rr.I_A)).font = BLUE; w3.cell(i, 6, float(rr.deger)).font = BLUE
    w3.cell(i, 6).number_format = "0.0000"
    c = w3.cell(i, 7, f"=F{i}-$F$4"); c.number_format = "0.0000"
w3["A12"] = ("Fixed-analyzer |theta_F| grows sublinearly above ~1.5 A (quadratic term about -0.14 deg/A^2). Possible causes: power supply not delivering the set current at "
             "high load, coil heating (R rises, CC limit), or uncorrected intensity drift. The phase-method 3 A point is anomalous. Not used for the Verdet constant.")
w3["A12"].font = NOTE
widths(w3, [8, 18, 16, 3, 12, 16, 26])

# ---------------- raw data ----------------
wr = wb.create_sheet("Raw_phase_scans")
rr = raw.copy(); rr.columns = ["Scan", "I (A)", "Angle (deg)", "V (V)"]
table(wr, 1, rr, ["0", "0.0", "0.0", "0.0000"]); widths(wr, [7, 7, 11, 9])
wf = wb.create_sheet("Raw_fixed_analyzer")
tr = pd.read_csv(f"{OUT}/fixed_analyzer_trace.csv")[["I_A", "t", "V"]]; tr.columns = ["I (A)", "t (s)", "V (V)"]
table(wf, 1, tr, ["0.0", "0.00", "0.0000"]); widths(wf, [8, 10, 9])
wf["E1"] = "Photodiode samples at 5 Hz, analyzer fixed 45° from extinction. Time from start of the run."; wf["E1"].font = NOTE
w0 = wb.create_sheet("Raw_zero_noise")
z = pd.read_csv(f"{D}/sifir_20261216_171500.csv"); z.columns = ["t (s)", "V (V)"]
a, b = table(w0, 1, z, ["0.00", "0.0000"])
w0["D1"], w0["E1"] = "Mean (V)", f"=AVERAGE(B{a}:B{b})"; w0["D2"], w0["E2"] = "Std (mV)", f"=1000*STDEV(B{a}:B{b})"
w0["D3"], w0["E3"] = "Noise in angle (deg) = std / sensitivity", f"=E2/Fixed_analyzer!G19"
for c in ("E1", "E2", "E3"): w0[c].number_format = "0.0000"
widths(w0, [8, 9, 3, 38, 10])

for s in wb.worksheets:
    s.freeze_panes = None
    for row in s.iter_rows():
        for c in row:
            if c.font and c.font.name != F:
                c.font = Font(name=F, bold=c.font.bold, italic=c.font.italic, color=c.font.color, size=c.font.size)
wb.save(f"{OUT}/Faraday_LLF1_data_and_analysis.xlsx")
print("saved")
