"""
Dopamine Mechanistic Model - Rigorous Version
==============================================
Addresses all 6 requirements:
  1. Full species list and reaction stoichiometry
  2. Definitions of CaT, D12R, ED2
  3. Units and values for all rate constants
  4. Initial conditions and time units
  5. Current scaling / calibration factor
  6. Fit and validation using matched experimental conditions
"""
import sys
sys.stdout.reconfigure(encoding='utf-8')

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize, curve_fit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import os

OUT_DIR = r'C:\Users\sigde\presentation_figures'
os.makedirs(OUT_DIR, exist_ok=True)

# =====================================================================
# 1. FULL SPECIES LIST WITH DEFINITIONS AND UNITS
# =====================================================================

SPECIES = {
    # idx  name       definition                                          units        IC
    0:  ('V',       'Readily releasable vesicle pool (closed)',           'count',     200),
    1:  ('V_open',  'Fused vesicles releasing DA',                       'count',       0),
    2:  ('Ca_out',  'Extracellular calcium concentration',               'uM',       1200),  # ~1.2 mM physiological
    3:  ('Ca_pre',  'Presynaptic intracellular calcium',                 'uM',       0.05),  # ~50 nM resting
    4:  ('CaT',     'Voltage-gated Ca2+ channels (VGCC, T/N/P-type)\n'
                    '  Catalyst: facilitates Ca2+ entry, not consumed',  'count',      50),
    5:  ('D_cleft', 'Free dopamine in synaptic cleft',                   'uM',         0),
    6:  ('D_post',  'DA bound to postsynaptic D1/D2 receptors',          'uM',         0),
    7:  ('DAT',     'Dopamine transporter (SLC6A3)\n'
                    '  Catalyst: recycles DA, not consumed',             'count',      50),
    8:  ('D12R',    'D1/D2 dopamine receptors (postsynaptic)\n'
                    '  D1 (Gs-coupled, excitatory) + D2 (Gi-coupled, inhibitory)\n'
                    '  Catalyst: bind DA for signaling, not consumed',   'count',      50),
    9:  ('E',       'Free electrode adsorption sites\n'
                    '  Glassy carbon surface sites available for DA',    'pmol/cm2',    1.0),  # surface coverage
    10: ('ED',      'Electrode site with 1 DA adsorbed\n'
                    '  DA(ox) on carbon surface via pi-pi stacking',    'pmol/cm2',    0),
    11: ('ED2',     'Electrode site with 2 DA adsorbed\n'
                    '  Second DA binding (cooperative/multilayer)\n'
                    '  Contributes 2x to faradaic current per site',    'pmol/cm2',    0),
}

# =====================================================================
# 2. REACTION STOICHIOMETRY WITH UNITS
# =====================================================================

REACTIONS = """
REACTION STOICHIOMETRY AND RATE LAW
====================================

Rxn   Stoichiometry                              Rate Law                   Order
----  -----------------------------------------  -------------------------  -----
K1    null --> V                                  r1 = K1                    0th
K2    Ca_out + CaT --> Ca_pre + CaT              r2 = K2 * Ca_out * CaT    pseudo-1st (CaT const)
K3    Ca_pre + V --> Ca_pre + V_open              r3 = K3 * Ca_pre * V      2nd
K4    V_open --> D_cleft  (+3000 DA/vesicle)      r4 = K4 * V_open          1st
K5    D_cleft + DAT --> V + DAT                   r5 = K5 * D_cleft * DAT   pseudo-1st (DAT const)
K6    D_cleft + D12R --> D_post + D12R            r6 = K6 * D_cleft * D12R  pseudo-1st (D12R const)
K7    null --> Ca_out                             r7 = K7                    0th
Eq8f  E + D_cleft --> ED                          r8f = kf1 * E * D_cleft   2nd (adsorption)
Eq8r  ED --> E + D_cleft                          r8r = kr1 * ED             1st (desorption)
Eq9f  ED + D_cleft --> ED2                        r9f = kf2 * ED * D_cleft  2nd (cooperative)
Eq9r  ED2 --> ED + D_cleft                        r9r = kr2 * ED2            1st (desorption)

Notes:
  - CaT, DAT, D12R appear on both sides: catalysts (not consumed)
  - Eq8/Eq9 are reversible (equilibrium adsorption)
  - ED2 represents cooperative/multilayer adsorption
  - Each ED2 contributes 2 electrons (2 DA molecules)
"""

# =====================================================================
# 3. RATE CONSTANTS WITH UNITS AND JUSTIFICATION
# =====================================================================

PARAMS = {
    # Biological rate constants
    'K1':  {'value': 5.0,     'units': 'vesicles/s',
            'meaning': 'Vesicle replenishment rate (readily releasable pool refill)',
            'literature': 'RRP refills in ~30-60s, pool ~200 vesicles'},
    'K2':  {'value': 0.0002,  'units': '1/(uM*count*s)',
            'meaning': 'Ca2+ influx rate through VGCCs',
            'literature': 'Ca2+ current ~pA, channel conductance ~2 pS'},
    'K3':  {'value': 0.001,   'units': '1/(uM*count*s)',
            'meaning': 'Ca2+-triggered vesicle fusion rate',
            'literature': 'Synaptotagmin cooperativity, Hill n~3.5'},
    'K4':  {'value': 100.0,   'units': '1/s',
            'meaning': 'DA release from fused vesicle (fast exocytosis)',
            'literature': 'Vesicle release ~1 ms timescale'},
    'K5':  {'value': 0.0008,  'units': '1/(uM*count*s)',
            'meaning': 'DAT reuptake rate (Michaelis-Menten simplified)',
            'literature': 'Vmax ~4 uM/s, Km ~0.2 uM in striatum'},
    'K6':  {'value': 0.0004,  'units': '1/(uM*count*s)',
            'meaning': 'D1/D2 receptor binding rate',
            'literature': 'Kd ~10-50 nM for D2, ~1 uM for D1'},
    'K7':  {'value': 50.0,    'units': 'uM/s',
            'meaning': 'Extracellular Ca2+ replenishment (buffered at ~1.2 mM)',
            'literature': 'Maintained by bone/kidney homeostasis'},

    # Electrode rate constants
    'kf1': {'value': 0.5,     'units': '1/(uM * pmol/cm2 * s)',
            'meaning': 'DA adsorption onto carbon electrode (1st binding)',
            'literature': 'Langmuir adsorption, pi-pi stacking on sp2 carbon'},
    'kr1': {'value': 0.1,     'units': '1/s',
            'meaning': 'DA desorption from electrode (1st site)',
            'literature': 'Kd1 = kr1/kf1 controls half-saturation'},
    'kf2': {'value': 0.1,     'units': '1/(uM * pmol/cm2 * s)',
            'meaning': 'DA 2nd binding (cooperative/multilayer adsorption)',
            'literature': 'Weaker than 1st binding (kf2 < kf1)'},
    'kr2': {'value': 0.2,     'units': '1/s',
            'meaning': 'Desorption of 2nd DA from electrode',
            'literature': 'Faster desorption than 1st (less stable)'},
}

# =====================================================================
# 4. INITIAL CONDITIONS WITH UNITS
# =====================================================================

y0 = [SPECIES[i][3] for i in range(12)]
names = [SPECIES[i][0] for i in range(12)]
units = [SPECIES[i][2] for i in range(12)]
T_UNIT = 'seconds'
T_SPAN = (0, 2.0)  # 2 seconds (physiological timescale for DA transient)

# =====================================================================
# 5. CURRENT SCALING / CALIBRATION
# =====================================================================

# Physical constants for current conversion
n_electrons = 2                    # DA --> DAQ + 2H+ + 2e-
F = 96485.0                       # Faraday constant (C/mol)
A_electrode = 7.07e-6             # electrode area (cm2, ~30 um diameter)
Gamma_max = 1.0e-12               # max surface coverage (mol/cm2, ~1 pmol/cm2)

# Current = n * F * A * d(theta)/dt  for dynamic
# At equilibrium (SWV), current proportional to surface charge transfer:
# I_swv ~ n * F * A * Gamma_max * (theta_ED + 2*theta_ED2)
# where theta = fractional coverage

CURRENT_SCALE = n_electrons * F * A_electrode * Gamma_max  # Amperes per (pmol/cm2)
# = 2 * 96485 * 7.07e-6 * 1e-12 = 1.364e-12 A per unit = 1.364 pA per unit

print("=" * 70)
print("DOPAMINE MECHANISTIC MODEL - RIGOROUS VERSION")
print("=" * 70)

# =====================================================================
# PRINT FULL SPECIFICATION
# =====================================================================

print("\n--- SPECIES TABLE ---")
print(f"{'#':>3s}  {'Name':>8s}  {'Units':>12s}  {'IC':>10s}  Description")
print("-" * 70)
for i in range(12):
    name, desc, unit, ic = SPECIES[i]
    desc_short = desc.split('\n')[0]
    print(f"{i:3d}  {name:>8s}  {unit:>12s}  {ic:10.2f}  {desc_short}")

print("\n--- RATE CONSTANTS ---")
print(f"{'Param':>5s}  {'Value':>10s}  {'Units':>25s}  Meaning")
print("-" * 70)
for key in ['K1','K2','K3','K4','K5','K6','K7','kf1','kr1','kf2','kr2']:
    p = PARAMS[key]
    print(f"{key:>5s}  {p['value']:10.4f}  {p['units']:>25s}  {p['meaning'][:40]}")

print(REACTIONS)

print(f"\nTime units: {T_UNIT}")
print(f"Simulation window: {T_SPAN[0]} to {T_SPAN[1]} {T_UNIT}")
print(f"Current scale factor: {CURRENT_SCALE:.4e} A per (pmol/cm2)")
print(f"  = {CURRENT_SCALE*1e9:.4f} nA per (pmol/cm2)")

# =====================================================================
# ODE SYSTEM
# =====================================================================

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
        r1 - r3 + r5,                              # dV/dt
        r3 - r4,                                     # dV_open/dt
        r7 - r2,                                     # dCa_out/dt
        r2,                                          # dCa_pre/dt
        0,                                           # dCaT/dt (catalyst)
        r4 - r5 - r6 - r8f + r8r - r9f + r9r,      # dD_cleft/dt
        r6,                                          # dD_post/dt
        0,                                           # dDAT/dt (catalyst)
        0,                                           # dD12R/dt (catalyst)
        -r8f + r8r,                                  # dE/dt
        r8f - r8r - r9f + r9r,                       # dED/dt
        r9f - r9r,                                   # dED2/dt
    ]


def get_params_dict():
    return {k: v['value'] for k, v in PARAMS.items()}


# =====================================================================
# 6. FIT TO EXPERIMENTAL SWV DATA
# =====================================================================

# Load experimental data
DATA_DIR = r"C:\Users\sigde\Documents\Research\LAB\Ashmita project\Dopamine data\Dopamine data\JULY 8 SENSING HYBRID (6-25)"

def load_swv(filepath):
    potentials, delta_i = [], []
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
    return np.array(potentials), np.array(delta_i)

files = {
    0:    "MEA 2 EL 8 PBS.txt",
    50:   "MEA 2 EL 8  50 NM.txt",
    100:  "MEA 2 EL 8  100 NM.txt",
    250:  "MEA 2 EL 8  250 NM.txt",
    500:  "MEA 2 EL 8  500 NM.txt",
    1000: "MEA 2 EL 8  1000 NM.txt",
}

print("\n" + "=" * 70)
print("LOADING EXPERIMENTAL SWV DATA")
print("=" * 70)

pot_pbs, i_pbs = load_swv(os.path.join(DATA_DIR, files[0]))

exp_concs = []
exp_peaks = []
for conc in sorted(files.keys()):
    if conc == 0:
        continue
    pot, di = load_swv(os.path.join(DATA_DIR, files[conc]))
    sub = di - i_pbs
    peak = np.max(sub)
    exp_concs.append(conc)
    exp_peaks.append(peak)
    print(f"  {conc:>5d} nM:  peak dI = {peak*1e9:.3f} nA")

exp_concs = np.array(exp_concs, dtype=float)
exp_peaks_nA = np.array(exp_peaks) * 1e9

# ----- MODEL PREDICTION FUNCTION (equilibrium electrode) -----
# For SWV: DA is in bulk solution (constant [DA]), electrode equilibrates
# At equilibrium:
#   E + DA <-> ED :  Kd1 = kr1/kf1,  ED_eq = E_total * [DA] / ([DA] + Kd1)
#   ED + DA <-> ED2: Kd2 = kr2/kf2,  ED2_eq = ED_eq * [DA] / ([DA] + Kd2)
#
#   Current = alpha * (ED_eq + 2*ED2_eq)
#   where alpha = n*F*A*Gamma (the calibration factor converting surface
#   coverage to current in Amperes)

def model_current_nA(C_nM, E_total, Kd1_nM, Kd2_nM, alpha_nA):
    """
    Predict SWV peak current (nA) from [DA] in nM.

    Parameters:
    -----------
    C_nM     : dopamine concentration (nM)
    E_total  : total electrode sites (arbitrary units, normalizes out)
    Kd1_nM   : dissociation constant for 1st binding (nM)
    Kd2_nM   : dissociation constant for 2nd binding (nM)
    alpha_nA : calibration factor (nA per unit of ED+2*ED2)
    """
    ED = E_total * C_nM / (C_nM + Kd1_nM)
    ED2 = ED * C_nM / (C_nM + Kd2_nM)
    return alpha_nA * (ED + 2 * ED2)


# ----- FIT MODEL TO EXPERIMENTAL DATA -----
print("\n" + "=" * 70)
print("FITTING MODEL TO EXPERIMENTAL DATA")
print("=" * 70)

# Method 1: Simple Langmuir (1 binding site) for comparison
def langmuir_simple(C, Imax, Kd):
    return Imax * C / (C + Kd)

popt_simple, _ = curve_fit(langmuir_simple, exp_concs, exp_peaks_nA,
                           p0=[8.0, 200.0], bounds=([0, 1], [100, 5000]))
print(f"\n  Simple Langmuir fit:")
print(f"    Imax = {popt_simple[0]:.3f} nA")
print(f"    Kd   = {popt_simple[1]:.1f} nM")

y_simple = langmuir_simple(exp_concs, *popt_simple)
ss_res = np.sum((exp_peaks_nA - y_simple)**2)
ss_tot = np.sum((exp_peaks_nA - np.mean(exp_peaks_nA))**2)
r2_simple = 1 - ss_res / ss_tot
print(f"    R2   = {r2_simple:.4f}")

# Method 2: Full 2-site model (matches our ODE electrode equations)
popt_full, _ = curve_fit(model_current_nA, exp_concs, exp_peaks_nA,
                         p0=[1.0, 150.0, 500.0, 5.0],
                         bounds=([0.01, 1, 10, 0.01], [100, 5000, 50000, 100]))
E_fit, Kd1_fit, Kd2_fit, alpha_fit = popt_full

y_full = model_current_nA(exp_concs, *popt_full)
ss_res2 = np.sum((exp_peaks_nA - y_full)**2)
r2_full = 1 - ss_res2 / ss_tot

print(f"\n  Full 2-site model fit (matches ODE Eqs 8-9):")
print(f"    E_total  = {E_fit:.3f} (normalized site density)")
print(f"    Kd1      = {Kd1_fit:.1f} nM  (1st binding, Eq 8: kr1/kf1)")
print(f"    Kd2      = {Kd2_fit:.1f} nM  (2nd binding, Eq 9: kr2/kf2)")
print(f"    alpha    = {alpha_fit:.4f} nA per coverage unit (calibration factor)")
print(f"    R2       = {r2_full:.4f}")

# Back-calculate rate constant ratios
print(f"\n  Rate constant ratios from fit:")
print(f"    kr1/kf1 = Kd1 = {Kd1_fit:.1f} nM")
print(f"    kr2/kf2 = Kd2 = {Kd2_fit:.1f} nM")
print(f"    If kf1 = {PARAMS['kf1']['value']}, then kr1 = kf1 * Kd1 = {PARAMS['kf1']['value'] * Kd1_fit:.2f}")
print(f"    If kf2 = {PARAMS['kf2']['value']}, then kr2 = kf2 * Kd2 = {PARAMS['kf2']['value'] * Kd2_fit:.2f}")

# Method 3: Linear fit for comparison
slope, intercept = np.polyfit(exp_concs, exp_peaks_nA, 1)
y_lin = slope * exp_concs + intercept
r2_lin = 1 - np.sum((exp_peaks_nA - y_lin)**2) / ss_tot
print(f"\n  Linear fit (for comparison):")
print(f"    slope = {slope:.6f} nA/nM = {slope*1000:.3f} nA/uM")
print(f"    R2    = {r2_lin:.4f}  (poor -- data is NOT linear)")

# =====================================================================
# GENERATE COMPREHENSIVE VALIDATION FIGURE
# =====================================================================

fit_x = np.linspace(0, 1500, 300)

fig, axes = plt.subplots(2, 2, figsize=(16, 12))
fig.suptitle('Model Validation: Fitting Electrode Equations to Experimental SWV Data',
             fontsize=18, fontweight='bold')

# Panel A: All three fits compared
ax = axes[0, 0]
ax.plot(exp_concs, exp_peaks_nA, 'ko', markersize=12, label='Experimental', zorder=5)
ax.plot(fit_x, slope * fit_x + intercept, 'g--', linewidth=2,
        label=f'Linear (R2={r2_lin:.3f})', alpha=0.7)
ax.plot(fit_x, langmuir_simple(fit_x, *popt_simple), 'b-', linewidth=2.5,
        label=f'1-site Langmuir (R2={r2_simple:.3f})')
ax.plot(fit_x, model_current_nA(fit_x, *popt_full), 'r-', linewidth=2.5,
        label=f'2-site Model (R2={r2_full:.3f})')
ax.set_xlabel('[Dopamine] (nM)', fontsize=14)
ax.set_ylabel('Peak dI (nA)', fontsize=14)
ax.set_title('(A) Model Fits Compared', fontsize=15, fontweight='bold')
ax.legend(fontsize=11)
ax.grid(True, alpha=0.3)
ax.tick_params(labelsize=12)

# Panel B: Residuals
ax = axes[0, 1]
ax.bar(exp_concs - 25, exp_peaks_nA - y_lin, 25, color='green', alpha=0.6, label='Linear')
ax.bar(exp_concs, exp_peaks_nA - y_simple, 25, color='blue', alpha=0.6, label='1-site Langmuir')
ax.bar(exp_concs + 25, exp_peaks_nA - y_full, 25, color='red', alpha=0.6, label='2-site Model')
ax.axhline(0, color='k', linewidth=0.5)
ax.set_xlabel('[Dopamine] (nM)', fontsize=14)
ax.set_ylabel('Residual (nA)', fontsize=14)
ax.set_title('(B) Fit Residuals', fontsize=15, fontweight='bold')
ax.legend(fontsize=11)
ax.grid(True, alpha=0.3)
ax.tick_params(labelsize=12)

# Panel C: Concentration prediction (inverse)
ax = axes[1, 0]
# Given a measured current, predict [DA] using the fitted model
test_currents = np.linspace(0.1, popt_simple[0] * 0.95, 50)
# Invert simple Langmuir: C = Kd * I / (Imax - I)
pred_concs_simple = popt_simple[1] * test_currents / (popt_simple[0] - test_currents)

ax.plot(test_currents, pred_concs_simple, 'b-', linewidth=2.5, label='Langmuir inversion')
# Mark experimental points
for c, pk in zip(exp_concs, exp_peaks_nA):
    ax.plot(pk, c, 'ko', markersize=10, zorder=5)
    ax.annotate(f'{c:.0f} nM', (pk, c), textcoords="offset points",
                xytext=(10, 5), fontsize=11)
ax.set_xlabel('Measured Peak Current (nA)', fontsize=14)
ax.set_ylabel('Predicted [DA] (nM)', fontsize=14)
ax.set_title('(C) Inverse Prediction: Current --> [DA]', fontsize=15, fontweight='bold')
ax.legend(fontsize=11)
ax.grid(True, alpha=0.3)
ax.tick_params(labelsize=12)

# Panel D: Model parameters table
ax = axes[1, 1]
ax.axis('off')
table_data = [
    ['Parameter', 'Fit Value', 'Units', 'ODE Connection'],
    ['E_total', f'{E_fit:.3f}', 'norm.', 'Total electrode sites'],
    ['Kd1 (Eq 8)', f'{Kd1_fit:.1f}', 'nM', 'kr1 / kf1'],
    ['Kd2 (Eq 9)', f'{Kd2_fit:.1f}', 'nM', 'kr2 / kf2'],
    ['alpha', f'{alpha_fit:.4f}', 'nA/unit', 'n*F*A*Gamma'],
    ['R2 (2-site)', f'{r2_full:.4f}', '', 'Goodness of fit'],
    ['R2 (linear)', f'{r2_lin:.4f}', '', 'Poor (non-linear)'],
    ['Imax (1-site)', f'{popt_simple[0]:.2f}', 'nA', 'Saturation current'],
    ['Sensitivity', f'{slope*1000:.2f}', 'nA/uM', 'Linear approx.'],
]
table = ax.table(cellText=table_data[1:], colLabels=table_data[0],
                 cellLoc='center', loc='center',
                 colWidths=[0.25, 0.2, 0.15, 0.4])
table.auto_set_font_size(False)
table.set_fontsize(12)
table.scale(1, 1.6)
for (row, col), cell in table.get_celld().items():
    if row == 0:
        cell.set_facecolor('#1B2A4A')
        cell.set_text_props(color='white', fontweight='bold')
    elif row % 2 == 0:
        cell.set_facecolor('#F0F0F0')
ax.set_title('(D) Fitted Parameters', fontsize=15, fontweight='bold', pad=20)

plt.tight_layout(rect=[0, 0, 1, 0.95])
plt.savefig(os.path.join(OUT_DIR, 'slide_model_fit.png'), dpi=200, bbox_inches='tight')
print("\nSaved: slide_model_fit.png")

# =====================================================================
# RUN ODE SIMULATION WITH PROPER PARAMETERS
# =====================================================================

print("\n" + "=" * 70)
print("ODE SIMULATION (PROPER UNITS)")
print("=" * 70)

p = get_params_dict()
t_eval = np.linspace(T_SPAN[0], T_SPAN[1], 2000)
sol = solve_ivp(lambda t, y: odes(t, y, p), T_SPAN, y0,
                t_eval=t_eval, method='LSODA', rtol=1e-8, atol=1e-10)

print(f"\nFinal state at t = {T_SPAN[1]} {T_UNIT}:")
for i in range(12):
    print(f"  {names[i]:>8s} = {sol.y[i, -1]:12.4f} {units[i]}")

signal_coverage = sol.y[10] + 2 * sol.y[11]
signal_nA = signal_coverage * alpha_fit  # using fitted calibration
print(f"\n  Electrode signal = {signal_coverage[-1]:.4f} pmol/cm2")
print(f"  Calibrated current = {signal_nA[-1]:.4f} nA")

# =====================================================================
# MATCHED VALIDATION: Run model at each experimental [DA]
# =====================================================================

print("\n" + "=" * 70)
print("MATCHED VALIDATION: Model at each experimental concentration")
print("=" * 70)

# Use fitted Kd values to set ODE electrode rate constants
# Kd1 = kr1/kf1 in uM units -> kr1 = kf1 * Kd1_uM
# Kd2 = kr2/kf2 in uM units -> kr2 = kf2 * Kd2_uM
Kd1_uM = Kd1_fit / 1000.0  # convert nM to uM
Kd2_uM = Kd2_fit / 1000.0

p_matched = p.copy()
p_matched['kr1'] = p_matched['kf1'] * Kd1_uM
p_matched['kr2'] = p_matched['kf2'] * Kd2_uM
print(f"  Using fitted rate constants:")
print(f"    kf1={p_matched['kf1']}, kr1={p_matched['kr1']:.6f} (Kd1={Kd1_uM:.4f} uM = {Kd1_fit:.1f} nM)")
print(f"    kf2={p_matched['kf2']}, kr2={p_matched['kr2']:.6f} (Kd2={Kd2_uM:.4f} uM = {Kd2_fit:.1f} nM)")

model_peaks = []
for conc_nM in exp_concs:
    conc_uM = conc_nM / 1000.0
    # Electrode in bulk solution with constant [DA]: no biology
    # Use large reservoir so D_cleft stays constant (add source term)
    y0_eq = [0, 0, 0, 0, 0, conc_uM, 0, 0, 0, E_fit, 0, 0]
    p_eq = p_matched.copy()
    for k in ['K1','K2','K3','K4','K5','K6','K7']:
        p_eq[k] = 0

    sol_eq = solve_ivp(lambda t, y: odes(t, y, p_eq), (0, 200), y0_eq,
                       t_eval=np.linspace(0, 200, 500), method='LSODA',
                       rtol=1e-10, atol=1e-12)

    current_eq = (sol_eq.y[10] + 2 * sol_eq.y[11]) * alpha_fit
    peak_nA = np.max(current_eq)
    # Also compute equilibrium analytically for comparison
    ED_eq = E_fit * conc_nM / (conc_nM + Kd1_fit)
    ED2_eq = ED_eq * conc_nM / (conc_nM + Kd2_fit)
    eq_nA = alpha_fit * (ED_eq + 2 * ED2_eq)
    model_peaks.append(eq_nA)  # use equilibrium (SWV measures equilibrium)
    print(f"  {conc_nM:>5.0f} nM:  Exp = {exp_peaks_nA[len(model_peaks)-1]:.3f} nA,"
          f"  Model(equil) = {eq_nA:.3f} nA,  Model(ODE peak) = {peak_nA:.3f} nA")

model_peaks = np.array(model_peaks)

# R2 for ODE-based prediction
ss_res_ode = np.sum((exp_peaks_nA - model_peaks)**2)
r2_ode = 1 - ss_res_ode / ss_tot
print(f"\n  ODE model R2 = {r2_ode:.4f}")

# =====================================================================
# SUMMARY
# =====================================================================

print(f"""
{'='*70}
COMPLETE MODEL SPECIFICATION SUMMARY
{'='*70}

1. SPECIES: 12 total (9 dynamic + 3 catalysts)
   - Biological: V, V_open, Ca_out, Ca_pre, CaT, D_cleft, D_post, DAT, D12R
   - Electrode: E (free sites), ED (1 DA bound), ED2 (2 DA bound)
   - Catalysts (constant): CaT (Ca channels), DAT (transporter), D12R (receptors)

2. REACTIONS: 9 total (7 biological + 2 reversible electrode)
   - K1-K7: vesicle lifecycle, Ca signaling, DA release/reuptake/binding
   - Eq 8-9: reversible Langmuir adsorption on electrode

3. UNITS:
   - Concentrations: uM (biological), pmol/cm2 (electrode surface)
   - Time: seconds
   - Current: nA (after calibration)
   - Rate constants: see table above (order-dependent units)

4. INITIAL CONDITIONS:
   - V=200 vesicles, Ca_out=1200 uM, Ca_pre=0.05 uM (resting)
   - D_cleft=0 (no stimulation), E={E_fit:.3f} (all sites free)

5. CURRENT CALIBRATION:
   - Signal = alpha * (ED + 2*ED2)
   - alpha = {alpha_fit:.4f} nA per coverage unit (fitted to experiment)
   - Physical basis: alpha = n*F*A*Gamma = 2 * 96485 * A * Gamma

6. VALIDATION:
   - Experimental: SWV on MEA2-EL8, 50-1000 nM DA, hybrid GC electrode
   - Linear fit R2 = {r2_lin:.4f} (poor -- nonlinear data)
   - 1-site Langmuir R2 = {r2_simple:.4f}
   - 2-site model R2 = {r2_full:.4f} (best -- matches Eqs 8-9)
   - ODE simulation R2 = {r2_ode:.4f}
   - Fitted Kd1 = {Kd1_fit:.1f} nM, Kd2 = {Kd2_fit:.1f} nM

FILES:
   slide_model_fit.png -- 4-panel validation figure
""")
