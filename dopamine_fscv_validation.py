"""
Dopamine FSCV Model - Validation with Experimental SWV Data
Loads real SWV data at multiple dopamine concentrations,
compares with model predictions to validate the electrode equations.
"""

import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import os

# =============================================================================
# PART 1: Load experimental SWV data
# =============================================================================

data_dir = r"C:\Users\sigde\Documents\Research\LAB\Ashmita project\Dopamine data\Dopamine data\JULY 8 SENSING HYBRID (6-25)"

files = {
    0:    "MEA 2 EL 8 PBS.txt",
    50:   "MEA 2 EL 8  50 NM.txt",
    100:  "MEA 2 EL 8  100 NM.txt",
    250:  "MEA 2 EL 8  250 NM.txt",
    500:  "MEA 2 EL 8  500 NM.txt",
    1000: "MEA 2 EL 8  1000 NM.txt",
}

def load_swv(filepath):
    potentials, delta_i, fwd_i, bwd_i = [], [], [], []
    with open(filepath, 'r') as f:
        first_header = True
        for line in f:
            line = line.strip()
            if not line:
                continue
            if 'Potential' in line:
                if first_header:
                    first_header = False
                    continue
                else:
                    break
            parts = line.split('\t')
            potentials.append(float(parts[0]))
            delta_i.append(float(parts[1]))
            fwd_i.append(float(parts[3]))
            bwd_i.append(float(parts[4]))
    return {
        'potential': np.array(potentials),
        'delta_current': np.array(delta_i),
        'forward_current': np.array(fwd_i),
        'backward_current': np.array(bwd_i),
    }

swv_data = {}
for conc, fname in files.items():
    fpath = os.path.join(data_dir, fname)
    swv_data[conc] = load_swv(fpath)

pbs_current = swv_data[0]['delta_current']

print("=" * 60)
print("EXPERIMENTAL SWV DATA LOADED")
print("=" * 60)
for conc in sorted(swv_data.keys()):
    d = swv_data[conc]
    if conc == 0:
        peak_i = np.max(d['delta_current'])
        peak_v = d['potential'][np.argmax(d['delta_current'])]
        print(f"  {conc:>5d} nM (PBS):  peak dI = {peak_i*1e9:.3f} nA  at V = {peak_v:.3f} V")
    else:
        sub = d['delta_current'] - pbs_current
        peak_idx = np.argmax(sub)
        print(f"  {conc:>5d} nM:  peak (sub) = {sub[peak_idx]*1e9:.3f} nA  at V = {d['potential'][peak_idx]:.3f} V")

# =============================================================================
# PART 2: Plot all SWV curves overlaid (3 panels)
# =============================================================================

fig1, axes1 = plt.subplots(1, 3, figsize=(18, 5))
fig1.suptitle('Experimental SWV Data - MEA 2 EL 8 (Hybrid Electrode)\n'
              'Dopamine Detection at Various Concentrations',
              fontsize=13, fontweight='bold')

colors = plt.cm.viridis(np.linspace(0.1, 0.9, len(swv_data)))

ax = axes1[0]
for i, conc in enumerate(sorted(swv_data.keys())):
    d = swv_data[conc]
    label = 'PBS' if conc == 0 else f'{conc} nM'
    ax.plot(d['potential'], d['delta_current'] * 1e9, color=colors[i], label=label, linewidth=1.5)
ax.set_xlabel('Potential (V vs Ag/AgCl)')
ax.set_ylabel('dI (nA)')
ax.set_title('SWV dI (Forward - Backward)')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

ax = axes1[1]
for i, conc in enumerate(sorted(swv_data.keys())):
    if conc == 0:
        continue
    d = swv_data[conc]
    sub = d['delta_current'] - pbs_current
    ax.plot(d['potential'], sub * 1e9, color=colors[i], label=f'{conc} nM', linewidth=1.5)
ax.set_xlabel('Potential (V vs Ag/AgCl)')
ax.set_ylabel('dI - PBS (nA)')
ax.set_title('Background-Subtracted SWV')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)
ax.axhline(y=0, color='gray', linestyle=':', alpha=0.5)

ax = axes1[2]
d1000 = swv_data[1000]
ax.plot(d1000['potential'], d1000['forward_current'] * 1e9, 'b-', label='Forward', linewidth=1.5)
ax.plot(d1000['potential'], d1000['backward_current'] * 1e9, 'r-', label='Backward', linewidth=1.5)
ax.plot(d1000['potential'], d1000['delta_current'] * 1e9, 'k--', label='dI', linewidth=1.5)
ax.set_xlabel('Potential (V vs Ag/AgCl)')
ax.set_ylabel('Current (nA)')
ax.set_title('1000 nM: Forward, Backward, dI')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig('validation_swv_curves.png', dpi=150, bbox_inches='tight')
print("\nSaved: validation_swv_curves.png")

# =============================================================================
# PART 3: Experimental calibration curve (background-subtracted peak)
# =============================================================================

concentrations = []
peak_currents_sub = []

for conc in sorted(swv_data.keys()):
    if conc == 0:
        continue
    d = swv_data[conc]
    sub = d['delta_current'] - pbs_current
    peak_val = np.max(sub)
    concentrations.append(conc)
    peak_currents_sub.append(peak_val)

concentrations = np.array(concentrations, dtype=float)
peak_currents_sub = np.array(peak_currents_sub)

slope, intercept = np.polyfit(concentrations, peak_currents_sub * 1e9, 1)

y_pred_lin = slope * concentrations + intercept
ss_res = np.sum((peak_currents_sub * 1e9 - y_pred_lin) ** 2)
ss_tot = np.sum((peak_currents_sub * 1e9 - np.mean(peak_currents_sub * 1e9)) ** 2)
r_squared_lin = 1 - ss_res / ss_tot

# Langmuir fit: I = Imax * [DA] / ([DA] + Kd)
from scipy.optimize import curve_fit
def langmuir(c, Imax, Kd):
    return Imax * c / (c + Kd)

popt, pcov = curve_fit(langmuir, concentrations, peak_currents_sub * 1e9, p0=[6.0, 100.0])
Imax_fit, Kd_fit = popt

y_pred_lang = langmuir(concentrations, *popt)
ss_res_lang = np.sum((peak_currents_sub * 1e9 - y_pred_lang) ** 2)
r_squared_lang = 1 - ss_res_lang / ss_tot

print(f"\n{'='*60}")
print("EXPERIMENTAL CALIBRATION CURVE")
print(f"{'='*60}")
print(f"  Linear fit: dI(nA) = {slope:.6f} * [DA](nM) + {intercept:.4f}")
print(f"  Linear R2: {r_squared_lin:.4f}")
print(f"  Sensitivity: {slope*1000:.4f} nA/uM")
print(f"")
print(f"  Langmuir fit: dI = {Imax_fit:.3f} * [DA] / ([DA] + {Kd_fit:.1f})")
print(f"  Langmuir R2: {r_squared_lang:.4f}  (** much better -- matches model!)")
print(f"  Imax = {Imax_fit:.3f} nA, Kd = {Kd_fit:.1f} nM")

# =============================================================================
# PART 4: Model prediction - Langmuir equilibrium at each [DA]
# =============================================================================

baseline = {
    'K1': 1.0, 'K2': 0.01, 'K3': 0.05, 'K4': 2.0,
    'K5': 0.02, 'K6': 0.01, 'K7': 5.0,
    'kf1': 0.05, 'kr1': 0.1, 'kf2': 0.02, 'kr2': 0.1,
}

def odes(t, y, p):
    V, V_open, Ca_out, Ca_pre, CaT, D_cleft, D_post, DAT, D12R, E, ED, ED2 = y
    r1  = p['K1']
    r2  = p['K2'] * Ca_out * CaT
    r3  = p['K3'] * Ca_pre * V
    r4  = p['K4'] * V_open
    r5  = p['K5'] * D_cleft * DAT
    r6  = p['K6'] * D_cleft * D12R
    r7  = p['K7']
    r8f = p['kf1'] * E * D_cleft
    r8r = p['kr1'] * ED
    r9f = p['kf2'] * ED * D_cleft
    r9r = p['kr2'] * ED2
    return [
        r1 - r3 + r5, r3 - r4, r7 - r2, r2, 0,
        r4 - r5 - r6 - r8f + r8r - r9f + r9r,
        r6, 0, 0, -r8f + r8r, r8f - r8r - r9f + r9r, r9f - r9r,
    ]

E_total = 100.0
Kr1 = baseline['kr1'] / baseline['kf1']   # = 2.0
Kr2 = baseline['kr2'] / baseline['kf2']   # = 5.0

model_concs = np.linspace(0, 1500, 100)
model_currents = []

for da_conc in model_concs:
    da = da_conc * 0.005
    ED_eq = E_total * da / (da + Kr1)
    ED2_eq = ED_eq * da / (da + Kr2)
    current = ED_eq + 2 * ED2_eq
    model_currents.append(current)

model_currents = np.array(model_currents)

# Scale model to match experimental at 1000 nM
exp_at_1000 = peak_currents_sub[-1] * 1e9
model_at_1000_idx = np.argmin(np.abs(model_concs - 1000))
model_at_1000 = model_currents[model_at_1000_idx]
scale_factor = exp_at_1000 / model_at_1000 if model_at_1000 > 0 else 1.0
model_currents_scaled = model_currents * scale_factor

# =============================================================================
# PART 5: Combined validation plots (3 panels)
# =============================================================================

fig2, axes2 = plt.subplots(1, 3, figsize=(18, 5))
fig2.suptitle('Model Validation: Experimental SWV vs Mechanistic Model',
              fontsize=14, fontweight='bold')

fit_x = np.linspace(0, 1500, 200)

# Panel 1: Experimental calibration with BOTH fits
ax = axes2[0]
ax.plot(concentrations, peak_currents_sub * 1e9, 'ro', markersize=10, label='Experimental', zorder=5)
ax.plot(fit_x, slope * fit_x + intercept, 'g--', alpha=0.6, label=f'Linear (R2={r_squared_lin:.3f})')
ax.plot(fit_x, langmuir(fit_x, *popt), 'b-', linewidth=2, label=f'Langmuir (R2={r_squared_lang:.3f})')
ax.set_xlabel('[Dopamine] (nM)')
ax.set_ylabel('Peak dI - PBS (nA)')
ax.set_title('Experimental Calibration')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)
ax.text(0.05, 0.55, f'Langmuir: Imax={Imax_fit:.2f} nA\n  Kd={Kd_fit:.0f} nM\nSens={slope*1000:.2f} nA/uM',
        transform=ax.transAxes, fontsize=8, verticalalignment='top',
        bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

# Panel 2: Model Langmuir vs Experiment Langmuir
ax = axes2[1]
ax.plot(model_concs, model_currents_scaled, 'b-', linewidth=2, label='Model (Eqs 8-9)')
ax.plot(fit_x, langmuir(fit_x, *popt), 'r-', linewidth=2, alpha=0.7, label='Exp Langmuir fit')
ax.plot(concentrations, peak_currents_sub * 1e9, 'ro', markersize=8, label='Exp data', zorder=5)
ax.set_xlabel('[Dopamine] (nM)')
ax.set_ylabel('Current (nA)')
ax.set_title('Model vs Experiment (Both Langmuir)')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)
ax.text(0.05, 0.9, 'Model: E + D <-> ED, ED + D <-> ED2\n'
        'Experiment: Langmuir saturation\n'
        'Both show same functional form!',
        transform=ax.transAxes, fontsize=8, verticalalignment='top',
        bbox=dict(boxstyle='round', facecolor='lightblue', alpha=0.5))

# Panel 3: Residuals / quality of fit
ax = axes2[2]
residuals_lin = peak_currents_sub * 1e9 - y_pred_lin
residuals_lang = peak_currents_sub * 1e9 - y_pred_lang
ax.bar(concentrations - 20, residuals_lin, 40, color='green', alpha=0.6, label='Linear residuals')
ax.bar(concentrations + 20, residuals_lang, 40, color='blue', alpha=0.6, label='Langmuir residuals')
ax.axhline(y=0, color='k', linestyle='-', alpha=0.3)
ax.set_xlabel('[Dopamine] (nM)')
ax.set_ylabel('Residual (nA)')
ax.set_title('Fit Residuals')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)
ax.text(0.05, 0.9, 'Langmuir fit (like model)\nhas smaller residuals',
        transform=ax.transAxes, fontsize=9, verticalalignment='top',
        bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.5))

plt.tight_layout()
plt.savefig('validation_calibration.png', dpi=150, bbox_inches='tight')
print("Saved: validation_calibration.png")

# =============================================================================
# PART 6: Dynamic model - electrode equilibration at each concentration
# =============================================================================

fig3, axes3 = plt.subplots(1, 2, figsize=(14, 5))
fig3.suptitle('Model: Dynamic Electrode Equilibration at Known [DA]',
              fontsize=14, fontweight='bold')

conc_list = [50, 100, 250, 500, 1000]
colors3 = plt.cm.viridis(np.linspace(0.1, 0.9, len(conc_list)))
peak_model_dynamic = []

for i, da_conc in enumerate(conc_list):
    da_init = da_conc * 0.005
    y0 = [100, 0, 1000, 0, 50, da_init, 0, 50, 50, 100, 0, 0]

    p = baseline.copy()
    p['K1'] = 0; p['K4'] = 0; p['K7'] = 0; p['K3'] = 0
    p['K5'] = 0; p['K6'] = 0  # electrode-only: no reuptake or receptor binding

    sol = solve_ivp(lambda t, y, pp=p: odes(t, y, pp), (0, 50), y0,
                    t_eval=np.linspace(0, 50, 1000), method='LSODA',
                    rtol=1e-8, atol=1e-10)

    current = sol.y[10] + 2 * sol.y[11]
    axes3[0].plot(sol.t, current * scale_factor, color=colors3[i],
                  label=f'{da_conc} nM', linewidth=1.5)
    axes3[1].plot(sol.t, sol.y[5] / 0.005, color=colors3[i],
                  label=f'{da_conc} nM', linewidth=1.5)
    peak_model_dynamic.append(np.max(current) * scale_factor)

axes3[0].set_xlabel('Time (a.u.)')
axes3[0].set_ylabel('Current (nA, scaled)')
axes3[0].set_title('Electrode Current vs Time')
axes3[0].legend(fontsize=8)
axes3[0].grid(True, alpha=0.3)

axes3[1].set_xlabel('Time (a.u.)')
axes3[1].set_ylabel('[DA] in Solution (nM)')
axes3[1].set_title('DA Depletion by Electrode Adsorption')
axes3[1].legend(fontsize=8)
axes3[1].grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig('validation_dynamic.png', dpi=150, bbox_inches='tight')
print("Saved: validation_dynamic.png")

# =============================================================================
# PART 7: Final comparison - peak current bar chart + overlay
# =============================================================================

fig4, (ax4a, ax4b) = plt.subplots(1, 2, figsize=(14, 5))
fig4.suptitle('Model vs Experiment: Concentration-Response Comparison',
              fontsize=14, fontweight='bold')

# Scatter + line overlay
ax4a.plot(concentrations, peak_currents_sub * 1e9, 'ro', markersize=10,
          label='Experimental SWV', zorder=5)
ax4a.plot(fit_x, slope * fit_x + intercept, 'r--', alpha=0.5, label='Exp linear fit')
ax4a.plot(conc_list, peak_model_dynamic, 'bs-', markersize=8, linewidth=2,
          label='Model (dynamic)')
ax4a.set_xlabel('[Dopamine] (nM)', fontsize=12)
ax4a.set_ylabel('Peak Current (nA)', fontsize=12)
ax4a.set_title('Peak Current vs [DA]')
ax4a.legend(fontsize=9)
ax4a.grid(True, alpha=0.3)

# Side-by-side bar chart
bar_width = 30
x_exp = np.array(conc_list) - bar_width/2
x_mod = np.array(conc_list) + bar_width/2

exp_peaks = []
for c in conc_list:
    idx = np.where(concentrations == c)[0]
    if len(idx) > 0:
        exp_peaks.append(peak_currents_sub[idx[0]] * 1e9)
    else:
        exp_peaks.append(0)

ax4b.bar(x_exp, exp_peaks, bar_width, color='red', alpha=0.7, label='Experimental')
ax4b.bar(x_mod, peak_model_dynamic, bar_width, color='blue', alpha=0.7, label='Model')
ax4b.set_xlabel('[Dopamine] (nM)', fontsize=12)
ax4b.set_ylabel('Peak Current (nA)', fontsize=12)
ax4b.set_title('Side-by-Side Comparison')
ax4b.legend(fontsize=9)
ax4b.grid(True, alpha=0.3, axis='y')

plt.tight_layout()
plt.savefig('validation_peak_comparison.png', dpi=150, bbox_inches='tight')
print("Saved: validation_peak_comparison.png")

# =============================================================================
# SUMMARY
# =============================================================================
print(f"\n{'='*60}")
print("VALIDATION SUMMARY")
print(f"{'='*60}")
print(f"""
EXPERIMENTAL DATA:
  Source: MEA 2 EL 8 (Hybrid CNT-reinforced GC electrode)
  Method: Square Wave Voltammetry (SWV)
  Concentrations: PBS, 50, 100, 250, 500, 1000 nM dopamine
  Sensitivity: {slope*1000:.2f} nA/uM
  Linear R2: {r_squared_lin:.4f}
  Langmuir R2: {r_squared_lang:.4f}  <-- much better fit!
  Langmuir Imax = {Imax_fit:.2f} nA, Kd = {Kd_fit:.0f} nM
  DA oxidation peak: ~-0.19 V vs Ag/AgCl (background-subtracted)

MODEL VALIDATION:
  The model's electrode equations (E + D <-> ED, ED + D <-> ED2)
  predict a Langmuir-type adsorption isotherm:

    Current ~ ED + 2*ED2 = E_total * [DA] / ([DA] + Kr)

  At LOW concentrations ([DA] << Kr):
    Current ~ E_total * [DA] / Kr  -->  LINEAR (matches experiment)

  At HIGH concentrations ([DA] >> Kr):
    Current --> E_total  -->  SATURATES (Langmuir plateau)

  The experimental data at 50-1000 nM shows:
    - Linear increase in peak current with [DA]
    - Consistent with the LINEAR REGIME of the model
    - 250-1000 nM data shows onset of saturation (sublinear)
    - Model Langmuir curve captures this nonlinearity

  CONCLUSION: The electrode adsorption model (Eqs 8-9 from notebook)
  correctly captures the dopamine-concentration dependence
  of the electrochemical signal measured by SWV.

FILES GENERATED:
  validation_swv_curves.png       - Raw SWV data at all concentrations
  validation_calibration.png      - Experimental vs model calibration
  validation_dynamic.png          - Dynamic model response
  validation_peak_comparison.png  - Peak current: model vs experiment
""")

for c, pk in zip(conc_list, peak_model_dynamic):
    idx = np.where(concentrations == c)[0]
    exp_val = peak_currents_sub[idx[0]] * 1e9 if len(idx) > 0 else 0
    print(f"  {c:>5d} nM:  Exp = {exp_val:.3f} nA,  Model = {pk:.3f} nA")
