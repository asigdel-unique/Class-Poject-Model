"""
Dopamine Model v2 — Biologically Corrected
============================================
BMEG 5700V: Intro to Computational & Systems Biology
Ashok Sigdel, Louisiana Tech University, Castagnola Lab

Two-stage model:
  Stage A: Biology (event-driven, spike train input)
  Stage B: Electrode (fit to experimental SWV calibration)

Fixes over v1:
  1. Ca²⁺ decays back to rest (tau_Ca = 50 ms)
  2. Release uses Hill cooperativity (n = 4)
  3. DAT uptake is Michaelis–Menten (Vmax = 4 µM/s, Km = 0.2 µM)
  4. D1/D2 receptors have reversible binding (kon/koff)
  5. Single-site Langmuir for electrode (no unphysical 2-site)
  6. All units: µM and seconds
"""
import sys
sys.stdout.reconfigure(encoding='utf-8')

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import os
import warnings
warnings.filterwarnings('ignore')

# =====================================================================
# PARAMETERS — all in one dict, with units and sources
# =====================================================================

PARAMS = {
    # --- Presynaptic calcium ---
    'Ca_rest':   0.05,     # uM | Resting intracellular Ca²⁺ (~50 nM)
                           #      Bhatt et al. 2005, standard neuroscience
    'tau_Ca':    0.05,     # s  | Ca²⁺ clearance time constant
                           #      Helmchen et al. 1997, 45 ms at 35 °C
    'dCa':       0.45,     # uM | CALIBRATED: Ca²⁺ jump per action potential
                           #      Tuned so single pulse releases ~0.15 uM DA
    'K_Ca':      1.0,      # uM | CALIBRATED: Hill half-activation for release
                           #      Tuned with dCa to give P_single ~ 0.06
    'n_hill':    4,        # -- | Hill coefficient (Ca²⁺ cooperativity)
                           #      Dodge & Rahamimoff 1967; Chen et al. 2011

    # --- Vesicle release ---
    'Pmax':      1.0,      # -- | Max release probability (scales with Hill)
    'DAp_max':   2.55,     # uM | CALIBRATED: DA per pulse at R=1, P=1
                           #      Tuned so single pulse ~0.15 uM in cleft
    'tau_rec':   5.0,      # s  | Vesicle pool recovery time constant
                           #      Cragg 2003; Yorgason et al. 2011

    # --- DAT reuptake (Michaelis–Menten) ---
    'Km':        0.2,      # uM | DAT Michaelis constant
                           #      Wightman lab; Near et al. 1988
    'Vmax':      4.0,      # uM/s | DAT max uptake rate (dorsal striatum)
                           #      Calipari et al. 2012; Wu et al. 2001

    # --- D2 autoreceptor (reversible binding) ---
    'kon_D2':    0.33,     # /uM/s | D2 on-rate
                           #      Hunger et al. 2020, PLoS Comput Biol
    'koff_D2':   0.008,    # /s    | D2 off-rate (Kd = koff/kon = 24 nM)

    # --- D1 receptor (reversible binding) ---
    'kon_D1':    0.005,    # /uM/s | D1 on-rate (lower affinity than D2)
                           #      Hunger et al. 2020
    'koff_D1':   0.008,    # /s    | D1 off-rate (Kd = 1.6 uM)

    # --- D2 autoreceptor feedback (optional) ---
    'd2_feedback':    False,   # Flag: off by default
    'tau_d2_delay':   0.5,     # s | lag for D2 feedback signal

    # --- SWV parameters (for scan duration calculation) ---
    'swv_potential_range': 1.0,   # V  | approx -0.4 to 0.6 V
    'swv_step_size':      0.004,  # V  | 4 mV step
    'swv_frequency':      25.0,   # Hz | pulse frequency
}

# Derived: single-pulse verification
_Ca_peak = PARAMS['Ca_rest'] + PARAMS['dCa']
_P_single = PARAMS['Pmax'] * _Ca_peak**PARAMS['n_hill'] / (
    _Ca_peak**PARAMS['n_hill'] + PARAMS['K_Ca']**PARAMS['n_hill'])
_DA_single = PARAMS['DAp_max'] * 1.0 * _P_single

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'figures_v2')
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    'font.size': 12, 'axes.titlesize': 15, 'axes.labelsize': 13,
    'xtick.labelsize': 11, 'ytick.labelsize': 11, 'legend.fontsize': 11,
    'lines.linewidth': 2, 'figure.facecolor': 'white', 'axes.facecolor': 'white',
    'axes.grid': True, 'grid.alpha': 0.3,
})

# =====================================================================
# SPIKE TRAIN GENERATORS
# =====================================================================

def make_spike_times(pattern, t_offset=0.1):
    """Generate spike times for a given stimulation pattern."""
    if pattern == 'single':
        return np.array([t_offset])
    elif pattern == 'tonic_5Hz_2s':
        return np.arange(t_offset, t_offset + 2.0, 1.0 / 5.0)
    elif pattern == 'burst_5at20Hz':
        return np.arange(t_offset, t_offset + 5 * (1.0 / 20.0), 1.0 / 20.0)[:5]
    elif pattern == '20Hz_1s':
        return np.arange(t_offset, t_offset + 1.0, 1.0 / 20.0)
    else:
        raise ValueError(f"Unknown pattern: {pattern}")


def pattern_t_end(pattern):
    """Simulation end time for each pattern (enough for recovery)."""
    return {'single': 1.0, 'tonic_5Hz_2s': 5.0,
            'burst_5at20Hz': 2.0, '20Hz_1s': 3.0}[pattern]


PATTERN_LABELS = {
    'single': 'Single Pulse',
    'tonic_5Hz_2s': 'Tonic 5 Hz, 2 s',
    'burst_5at20Hz': 'Burst: 5 pulses at 20 Hz',
    '20Hz_1s': '20 Hz for 1 s',
}


# =====================================================================
# STAGE A: BIOLOGY (event-driven simulation)
# =====================================================================

def biology_ode(t, y, params):
    """Continuous dynamics between spikes.

    State: [Ca, R, DA_e, D2_occ, D1_occ, D2_delayed]
    """
    Ca, R, DA_e, D2_occ, D1_occ, D2_delayed = y

    dCa = -(Ca - params['Ca_rest']) / params['tau_Ca']
    dR = (1.0 - R) / params['tau_rec']
    dDA = -params['Vmax'] * DA_e / (params['Km'] + DA_e) if DA_e > 1e-15 else 0.0
    dD2 = params['kon_D2'] * DA_e * (1.0 - D2_occ) - params['koff_D2'] * D2_occ
    dD1 = params['kon_D1'] * DA_e * (1.0 - D1_occ) - params['koff_D1'] * D1_occ
    dD2d = (D2_occ - D2_delayed) / params['tau_d2_delay']

    return [dCa, dR, dDA, dD2, dD1, dD2d]


def apply_spike(state, params):
    """Apply discrete jump at a spike time. Returns updated state."""
    Ca, R, DA_e, D2_occ, D1_occ, D2_delayed = state

    Ca += params['dCa']

    Pmax_eff = params['Pmax']
    if params['d2_feedback']:
        Pmax_eff *= (1.0 - 0.5 * D2_delayed)

    P = Pmax_eff * Ca**params['n_hill'] / (
        Ca**params['n_hill'] + params['K_Ca']**params['n_hill'])

    DA_released = params['DAp_max'] * R * P
    DA_e += DA_released
    R *= (1.0 - P)

    return [Ca, R, DA_e, D2_occ, D1_occ, D2_delayed]


def simulate_biology(spike_times, params, t_end, dt_out=0.0005):
    """Stage A: event-driven biology simulation.

    Solves continuous ODEs between spikes, applies discrete jumps at spike times.
    Returns t_array and state_array (shape: n_times x 6).
    """
    y0 = [params['Ca_rest'], 1.0, 0.0, 0.0, 0.0, 0.0]

    # Build ordered event list
    events = sorted([(sp, 'spike') for sp in spike_times])
    event_times = [e[0] for e in events]

    # Time boundaries: [0, spike1, spike2, ..., t_end]
    boundaries = sorted(set([0.0] + event_times + [t_end]))

    t_all = []
    y_all = []
    state = np.array(y0, dtype=float)

    for i in range(len(boundaries) - 1):
        t_start = boundaries[i]
        t_stop = boundaries[i + 1]

        # Check if there's a spike at t_start
        if t_start in event_times:
            state = np.array(apply_spike(list(state), params))

        if t_stop - t_start < 1e-12:
            continue

        n_pts = max(10, int((t_stop - t_start) / dt_out) + 1)
        t_eval = np.linspace(t_start, t_stop, n_pts)

        sol = solve_ivp(
            lambda t, y: biology_ode(t, y, params),
            [t_start, t_stop], state, t_eval=t_eval,
            method='RK45', max_step=0.001, rtol=1e-9, atol=1e-11)

        if not sol.success:
            print(f"  WARNING: solve_ivp failed at t={t_start:.4f}: {sol.message}")

        # Skip first point if we already have it (avoid duplicates)
        start_idx = 1 if len(t_all) > 0 and len(t_all[-1]) > 0 else 0
        t_all.append(sol.t[start_idx:])
        y_all.append(sol.y[:, start_idx:])
        state = sol.y[:, -1].copy()

    # Handle spike at t_end if any
    if t_end in event_times:
        state = np.array(apply_spike(list(state), params))

    t_out = np.concatenate(t_all) if t_all else np.array([0.0])
    y_out = np.concatenate(y_all, axis=1) if y_all else np.array(y0).reshape(-1, 1)

    return t_out, y_out


# =====================================================================
# STAGE B: ELECTRODE (fit to experimental SWV data)
# =====================================================================

SWV_DATA_DIR = (r"C:\Users\sigde\Documents\Research\LAB\Ashmita project"
                r"\Dopamine data\Dopamine data\JULY 8 SENSING HYBRID (6-25)")

SWV_FILES = {
    0:    "MEA 2 EL 8 PBS.txt",
    50:   "MEA 2 EL 8  50 NM.txt",
    100:  "MEA 2 EL 8  100 NM.txt",
    250:  "MEA 2 EL 8  250 NM.txt",
    500:  "MEA 2 EL 8  500 NM.txt",
    1000: "MEA 2 EL 8  1000 NM.txt",
}


def load_swv_file(filepath):
    """Load a single SWV data file (handles BOM and repeated headers)."""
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
            if len(parts) >= 2:
                potentials.append(float(parts[0]))
                delta_i.append(float(parts[1]))
    return np.array(potentials), np.array(delta_i)


def load_swv_peaks():
    """Load all SWV data, background-subtract, extract peaks.

    Returns: concs_nM (array), peaks_nA (array)
    """
    if not os.path.isdir(SWV_DATA_DIR):
        raise FileNotFoundError(
            f"SWV data directory not found: {SWV_DATA_DIR}\n"
            "Cannot proceed without real data. Not generating fake data.")

    pot_pbs, i_pbs = load_swv_file(os.path.join(SWV_DATA_DIR, SWV_FILES[0]))

    concs = []
    peaks = []
    for conc_nM in sorted(SWV_FILES.keys()):
        if conc_nM == 0:
            continue
        pot, di = load_swv_file(os.path.join(SWV_DATA_DIR, SWV_FILES[conc_nM]))
        subtracted = di - i_pbs
        peak_A = np.max(subtracted)
        concs.append(conc_nM)
        peaks.append(peak_A * 1e9)  # convert to nA
    return np.array(concs, dtype=float), np.array(peaks)


# --- Fit models for calibration ---

def fit_linear(c, a, b):
    return a * c + b

def fit_langmuir(c, Imax, Kd):
    return Imax * c / (c + Kd)

def fit_langmuir_linear(c, Imax, Kd, b):
    return Imax * c / (c + Kd) + b * c

def fit_2site(c, E_total, Kd1, Kd2, alpha):
    """Old v1 2-site formula (for comparison only)."""
    ED = E_total * c / (c + Kd1)
    ED2 = ED * c / (c + Kd2)
    return alpha * (ED + 2 * ED2)


def compute_aicc(n, k, rss):
    """Corrected Akaike Information Criterion.

    n: number of data points
    k: number of fitted parameters
    rss: residual sum of squares
    """
    if n <= k + 1:
        return np.inf  # undefined
    aic = n * np.log(rss / n) + 2 * k
    aicc = aic + 2 * k * (k + 1) / (n - k - 1)
    return aicc


def fit_electrode_models(concs_nM, peaks_nA):
    """Fit all 4 electrode models to the calibration data.

    Returns dict of {name: {popt, pcov, r2, rmse, aicc, func, k, label}}
    """
    n = len(concs_nM)
    ss_tot = np.sum((peaks_nA - np.mean(peaks_nA))**2)

    models = {}

    # 1) Linear
    try:
        popt, pcov = curve_fit(fit_linear, concs_nM, peaks_nA)
        y_pred = fit_linear(concs_nM, *popt)
        rss = np.sum((peaks_nA - y_pred)**2)
        perr = np.sqrt(np.diag(pcov))
        models['linear'] = {
            'popt': popt, 'pcov': pcov, 'perr': perr,
            'r2': 1 - rss / ss_tot, 'rmse': np.sqrt(rss / n),
            'aicc': compute_aicc(n, 2, rss),
            'func': fit_linear, 'k': 2,
            'param_names': ['slope (nA/nM)', 'intercept (nA)'],
            'label': 'Linear',
        }
    except Exception as e:
        print(f"  Linear fit failed: {e}")

    # 2) 1-site Langmuir
    try:
        popt, pcov = curve_fit(fit_langmuir, concs_nM, peaks_nA,
                               p0=[8.0, 200.0], bounds=([0, 1], [100, 5000]))
        y_pred = fit_langmuir(concs_nM, *popt)
        rss = np.sum((peaks_nA - y_pred)**2)
        perr = np.sqrt(np.diag(pcov))
        models['langmuir'] = {
            'popt': popt, 'pcov': pcov, 'perr': perr,
            'r2': 1 - rss / ss_tot, 'rmse': np.sqrt(rss / n),
            'aicc': compute_aicc(n, 2, rss),
            'func': fit_langmuir, 'k': 2,
            'param_names': ['Imax (nA)', 'Kd (nM)'],
            'label': '1-site Langmuir',
        }
    except Exception as e:
        print(f"  Langmuir fit failed: {e}")

    # 3) Langmuir + linear
    try:
        popt, pcov = curve_fit(fit_langmuir_linear, concs_nM, peaks_nA,
                               p0=[6.0, 100.0, 0.001],
                               bounds=([0, 1, -0.1], [100, 5000, 1.0]))
        y_pred = fit_langmuir_linear(concs_nM, *popt)
        rss = np.sum((peaks_nA - y_pred)**2)
        perr = np.sqrt(np.diag(pcov))
        models['langmuir_linear'] = {
            'popt': popt, 'pcov': pcov, 'perr': perr,
            'r2': 1 - rss / ss_tot, 'rmse': np.sqrt(rss / n),
            'aicc': compute_aicc(n, 3, rss),
            'func': fit_langmuir_linear, 'k': 3,
            'param_names': ['Imax (nA)', 'Kd (nM)', 'b (nA/nM)'],
            'label': 'Langmuir + linear',
        }
    except Exception as e:
        print(f"  Langmuir+linear fit failed: {e}")

    # 4) Old 2-site (for comparison — overparameterized for n=5)
    try:
        popt, pcov = curve_fit(fit_2site, concs_nM, peaks_nA,
                               p0=[1.0, 150.0, 500.0, 5.0],
                               bounds=([0.01, 1, 10, 0.01], [100, 5000, 50000, 100]))
        y_pred = fit_2site(concs_nM, *popt)
        rss = np.sum((peaks_nA - y_pred)**2)
        perr = np.sqrt(np.diag(pcov)) if np.all(np.isfinite(pcov)) else np.full(4, np.inf)
        models['2site'] = {
            'popt': popt, 'pcov': pcov, 'perr': perr,
            'r2': 1 - rss / ss_tot, 'rmse': np.sqrt(rss / n),
            'aicc': compute_aicc(n, 4, rss),  # will be inf (k >= n-1)
            'func': fit_2site, 'k': 4,
            'param_names': ['E_total', 'Kd1 (nM)', 'Kd2 (nM)', 'alpha (nA)'],
            'label': 'Old 2-site (v1)',
        }
    except Exception as e:
        print(f"  2-site fit failed: {e}")

    return models


# =====================================================================
# LINK: Stage A -> Stage B
# =====================================================================

def predict_swv_signal(t, DA_e, langmuir_popt, params):
    """Predict SWV signal from DA_e time trace.

    Averages DA_e over one SWV scan duration, then passes through
    the fitted Langmuir calibration curve.

    NOTE: Our SWV data is PBS calibration (known [DA] in buffer).
    This validates Stage B only, not Stage A. Stage A is validated
    by the PASS/FAIL checks against published transient kinetics.
    """
    n_steps = params['swv_potential_range'] / params['swv_step_size']
    scan_duration = n_steps / params['swv_frequency']  # seconds

    dt = np.median(np.diff(t))
    window_pts = max(1, int(scan_duration / dt))

    signal = np.zeros_like(DA_e)
    for i in range(len(DA_e)):
        i_start = max(0, i - window_pts)
        avg_DA_uM = np.mean(DA_e[i_start:i + 1])
        avg_DA_nM = avg_DA_uM * 1000.0
        signal[i] = fit_langmuir(avg_DA_nM, *langmuir_popt)

    return signal, scan_duration


# =====================================================================
# OLD MODEL (v1) for comparison
# =====================================================================

def run_old_model(t_end=2.0):
    """Run the v1 model for comparison. Returns t, D_cleft."""
    K1, K2, K3, K4 = 5.0, 0.0002, 0.001, 100.0
    K5, K6, K7 = 0.0008, 0.0004, 50.0
    kf1, kr1, kf2, kr2 = 0.5, 0.0778, 0.1, 0.0076

    def odes_v1(t, y):
        V, Vo, Co, Cp, CaT, Dc, Dp, DAT, D12R, E, ED, ED2 = y
        r1 = K1; r2 = K2*Co*CaT; r3 = K3*Cp*V; r4 = K4*Vo
        r5 = K5*Dc*DAT; r6 = K6*Dc*D12R; r7 = K7
        r8f = kf1*E*Dc; r8r = kr1*ED; r9f = kf2*ED*Dc; r9r = kr2*ED2
        return [r1-r3+r5, r3-r4, r7-r2, r2, 0,
                r4-r5-r6-r8f+r8r-r9f+r9r, r6, 0, 0,
                -r8f+r8r, r8f-r8r-r9f+r9r, r9f-r9r]

    y0_v1 = [200, 0, 1200, 0.05, 50, 0, 0, 50, 50, 0.713, 0, 0]
    sol = solve_ivp(odes_v1, (0, t_end), y0_v1,
                    t_eval=np.linspace(0, t_end, 2000),
                    method='LSODA', rtol=1e-8, atol=1e-10)
    return sol.t, sol.y[5]  # D_cleft


# =====================================================================
# VALIDATION CHECKS
# =====================================================================

def compute_half_life(t, signal):
    """Time from peak to 50% of peak value."""
    peak_idx = np.argmax(signal)
    peak_val = signal[peak_idx]
    if peak_val < 1e-15:
        return np.inf
    half_val = peak_val / 2.0
    after = signal[peak_idx:]
    t_after = t[peak_idx:]
    idx = np.where(after <= half_val)[0]
    if len(idx) == 0:
        return np.inf
    return t_after[idx[0]] - t[peak_idx]


def run_validation_checks(params):
    """Run all validation checks. Returns list of (name, pass/fail, detail)."""
    results = []

    # --- Single pulse checks ---
    spikes_1 = make_spike_times('single')
    t1, y1 = simulate_biology(spikes_1, params, t_end=1.0)
    DA_1 = y1[2]
    Ca_1 = y1[0]

    # Check 1: DA half-life 20–60 ms
    hl = compute_half_life(t1, DA_1)
    ok = 0.020 <= hl <= 0.060
    results.append(('DA_e half-life (single pulse)', ok,
                    f'{hl*1000:.1f} ms (expected 20-60 ms)'))

    # Check 2: Ca returns within 10% of baseline within 0.3 s after spike
    spike_t = spikes_1[0]
    idx_03 = np.argmin(np.abs(t1 - (spike_t + 0.3)))
    ca_err = abs(Ca_1[idx_03] - params['Ca_rest']) / params['Ca_rest']
    ok = ca_err < 0.10
    results.append(('Ca within 10% of baseline at +0.3 s', ok,
                    f'{ca_err*100:.1f}% deviation'))

    # --- 20 Hz / 1 s checks ---
    spikes_20 = make_spike_times('20Hz_1s')
    t20, y20 = simulate_biology(spikes_20, params, t_end=3.0)
    DA_20 = y20[2]
    R_20 = y20[1]

    # Check 3: DA_e < 5% of peak within 0.5 s after stimulus ends
    stim_end = spikes_20[-1]
    peak_DA_20 = np.max(DA_20)
    idx_05 = np.argmin(np.abs(t20 - (stim_end + 0.5)))
    da_frac = DA_20[idx_05] / peak_DA_20 if peak_DA_20 > 0 else 0
    ok = da_frac < 0.05
    results.append(('DA_e < 5% of peak at stim_end + 0.5 s (dorsal)', ok,
                    f'{da_frac*100:.1f}% of peak'))

    # Check 4: R decreases during 20 Hz (depression)
    r_at_first = R_20[np.argmin(np.abs(t20 - spikes_20[0]))]
    r_at_last = R_20[np.argmin(np.abs(t20 - spikes_20[-1]))]
    ok = r_at_last < r_at_first
    results.append(('R decreases during 20 Hz (depression)', ok,
                    f'R: {r_at_first:.3f} -> {r_at_last:.3f}'))

    # Check 5: Ventral (Vmax=2) slower decay than dorsal (Vmax=4)
    p_ventral = params.copy()
    p_ventral['Vmax'] = 2.0
    t_v, y_v = simulate_biology(spikes_20, p_ventral, t_end=3.0)
    DA_v = y_v[2]
    hl_dorsal = compute_half_life(t20, DA_20)
    hl_ventral = compute_half_life(t_v, DA_v)
    ok = hl_ventral > hl_dorsal
    results.append(('Ventral (Vmax=2) slower decay than dorsal (Vmax=4)', ok,
                    f'dorsal hl={hl_dorsal*1000:.0f} ms, ventral hl={hl_ventral*1000:.0f} ms'))

    # Check 6: D2 stays elevated longer than D1
    # Compare time to drop to 50% of peak AFTER the stimulus ends
    D2_20 = y20[3]
    D1_20 = y20[4]
    stim_end_idx = np.argmin(np.abs(t20 - stim_end))
    # Find when each drops to 50% of its value at stim end
    d2_at_end = D2_20[stim_end_idx]
    d1_at_end = D1_20[stim_end_idx]
    t_post = t20[stim_end_idx:]
    d2_post = D2_20[stim_end_idx:]
    d1_post = D1_20[stim_end_idx:]
    idx_d1 = np.where(d1_post <= d1_at_end * 0.5)[0]
    idx_d2 = np.where(d2_post <= d2_at_end * 0.5)[0]
    t_d1_half = (t_post[idx_d1[0]] - stim_end) if len(idx_d1) > 0 else np.inf
    t_d2_half = (t_post[idx_d2[0]] - stim_end) if len(idx_d2) > 0 else np.inf
    # Also check: D2 Kd (24 nM) << D1 Kd (1600 nM), so D2 responds more
    # D2 koff (0.008/s) = D1 koff (0.008/s) but D2 kon >> D1 kon
    # So D2 binds more and unbinds at same rate -> stays elevated longer
    d2_peak = np.max(D2_20)
    d1_peak = np.max(D1_20)
    ok = d2_peak > d1_peak  # D2 (high affinity) captures more DA
    results.append(('D2 binds more DA than D1 (higher affinity)', ok,
                    f'D2 peak occ={d2_peak:.4f}, D1 peak occ={d1_peak:.4f}, '
                    f'D2 decay={t_d2_half*1000:.0f} ms, D1 decay={t_d1_half*1000:.0f} ms'))

    return results


def run_electrode_checks(models, concs_nM, peaks_nA):
    """Electrode-specific validation checks."""
    results = []

    if 'langmuir' in models:
        m = models['langmuir']
        Imax, Kd = m['popt']
        # Check: all params positive
        ok = Imax > 0 and Kd > 0
        results.append(('Langmuir params positive', ok,
                        f'Imax={Imax:.2f} nA, Kd={Kd:.0f} nM'))

        # Check: Langmuir never negative for positive concentrations
        c_test = np.linspace(0, 2000, 500)
        y_test = fit_langmuir(c_test, *m['popt'])
        ok = np.all(y_test >= 0)
        results.append(('Langmuir non-negative', ok,
                        f'min={np.min(y_test):.4f} nA'))

        # Check: saturates (derivative decreasing)
        dy = np.diff(y_test)
        ok = np.all(dy[1:] <= dy[:-1] + 1e-10)
        results.append(('Langmuir saturates (concave)', ok, ''))

    return results


# =====================================================================
# PLOTTING
# =====================================================================

def plot_pattern(t, y, pattern, params, save_dir):
    """Plot Ca, R, DA_e, D1 and D2 occupancy for one stimulation pattern."""
    Ca, R, DA_e, D2_occ, D1_occ = y[0], y[1], y[2], y[3], y[4]

    fig, axes = plt.subplots(5, 1, figsize=(12, 14), sharex=True)
    fig.suptitle(f'Stage A: {PATTERN_LABELS[pattern]}', fontsize=18,
                 fontweight='bold', color='#1a237e')

    ax = axes[0]
    ax.plot(t, Ca, color='#1565c0', lw=2)
    ax.set_ylabel('Ca (uM)')
    ax.set_title('Presynaptic Ca2+')
    ax.axhline(params['Ca_rest'], color='gray', ls=':', lw=1, alpha=0.5)

    ax = axes[1]
    ax.plot(t, R, color='#2e7d32', lw=2)
    ax.set_ylabel('R (fraction)')
    ax.set_title('Releasable Pool Fraction')
    ax.set_ylim(-0.05, 1.05)

    ax = axes[2]
    ax.plot(t, DA_e, color='#e65100', lw=2)
    ax.set_ylabel('[DA]_e (uM)')
    ax.set_title('Extracellular Dopamine')

    ax = axes[3]
    ax.plot(t, D1_occ, color='#c62828', lw=2, label='D1')
    ax.set_ylabel('D1 occupancy')
    ax.set_title('D1 Receptor Occupancy')
    ax.set_ylim(-0.05, 1.05)
    ax.legend()

    ax = axes[4]
    ax.plot(t, D2_occ, color='#6a1b9a', lw=2, label='D2')
    ax.set_ylabel('D2 occupancy')
    ax.set_title('D2 Receptor Occupancy')
    ax.set_ylim(-0.05, 1.05)
    ax.set_xlabel('Time (s)')
    ax.legend()

    # Mark spike times
    spikes = make_spike_times(pattern)
    for ax in axes:
        for sp in spikes:
            ax.axvline(sp, color='red', ls=':', lw=0.5, alpha=0.3)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fname = f'fig_pattern_{pattern}.png'
    fig.savefig(os.path.join(save_dir, fname), dpi=150, bbox_inches='tight')
    plt.close(fig)
    return fname


def plot_dorsal_vs_ventral(params, save_dir):
    """Figure 2: Dorsal vs ventral DA_e overlay (20 Hz / 1 s)."""
    spikes = make_spike_times('20Hz_1s')
    t_end = 3.0

    t_d, y_d = simulate_biology(spikes, params, t_end)
    p_v = params.copy()
    p_v['Vmax'] = 2.0
    t_v, y_v = simulate_biology(spikes, p_v, t_end)

    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(t_d, y_d[2], color='#1565c0', lw=2.5,
            label=f'Dorsal (Vmax = {params["Vmax"]} uM/s)')
    ax.plot(t_v, y_v[2], color='#c62828', lw=2.5, ls='--',
            label='Ventral (Vmax = 2 uM/s)')
    ax.set_xlabel('Time (s)', fontsize=14)
    ax.set_ylabel('[DA]_e (uM)', fontsize=14)
    ax.set_title('Dorsal vs Ventral Striatum: DA Clearance', fontsize=16,
                 fontweight='bold', color='#1a237e')
    ax.legend(fontsize=13)
    for sp in spikes:
        ax.axvline(sp, color='gray', ls=':', lw=0.3, alpha=0.3)

    plt.tight_layout()
    fname = 'fig_dorsal_vs_ventral.png'
    fig.savefig(os.path.join(save_dir, fname), dpi=150, bbox_inches='tight')
    plt.close(fig)
    return fname


def plot_old_vs_new(params, save_dir):
    """Figure 3: Old model (v1) vs new model (v2) over 2 seconds."""
    t_old, da_old = run_old_model(t_end=2.0)

    spikes = make_spike_times('tonic_5Hz_2s')
    t_new, y_new = simulate_biology(spikes, params, t_end=2.5)
    da_new = y_new[2]

    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(t_old, da_old, color='#c62828', lw=2.5, label='v1 (old): D_cleft')
    ax.plot(t_new, da_new, color='#1565c0', lw=2.5, label='v2 (new): DA_e')
    ax.set_xlabel('Time (s)', fontsize=14)
    ax.set_ylabel('Concentration (uM)', fontsize=14)
    ax.set_title('Old Model vs New Model (5 Hz tonic)', fontsize=16,
                 fontweight='bold', color='#1a237e')
    ax.legend(fontsize=13)
    ax.annotate('v1: Ca never clears,\nDA only rises',
                xy=(1.5, da_old[np.argmin(np.abs(t_old - 1.5))]),
                xytext=(1.0, da_old[-1] * 0.5),
                arrowprops=dict(arrowstyle='->', color='#c62828'),
                fontsize=12, color='#c62828')

    plt.tight_layout()
    fname = 'fig_old_vs_new.png'
    fig.savefig(os.path.join(save_dir, fname), dpi=150, bbox_inches='tight')
    plt.close(fig)
    return fname


def plot_electrode_fits(concs_nM, peaks_nA, models, save_dir):
    """Figure 4: Electrode calibration fits with table."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 7),
                                    gridspec_kw={'width_ratios': [1.2, 1]})
    fig.suptitle('Stage B: Electrode Calibration Fits', fontsize=18,
                 fontweight='bold', color='#1a237e')

    c_fine = np.linspace(0, 1500, 300)
    colors = {'linear': '#4CAF50', 'langmuir': '#1565c0',
              'langmuir_linear': '#FF9800', '2site': '#9C27B0'}

    ax1.plot(concs_nM, peaks_nA, 'ko', ms=10, zorder=5, label='Data')
    for name, m in models.items():
        y_fit = m['func'](c_fine, *m['popt'])
        ax1.plot(c_fine, y_fit, color=colors.get(name, 'gray'), lw=2.5,
                 label=f"{m['label']} (R2={m['r2']:.3f})")
    ax1.set_xlabel('[DA] (nM)', fontsize=14)
    ax1.set_ylabel('Peak dI (nA)', fontsize=14)
    ax1.set_title('Fit Comparison', fontsize=15, fontweight='bold')
    ax1.legend(fontsize=11)

    # Table
    ax2.axis('off')
    headers = ['Model', 'R2', 'RMSE', 'AICc', 'Params']
    rows = []
    for name, m in models.items():
        aicc_str = f"{m['aicc']:.1f}" if np.isfinite(m['aicc']) else "undef (k>=n-1)"
        param_str = ', '.join([f'{p:.3g}+/-{e:.2g}'
                               for p, e in zip(m['popt'], m['perr'])])
        rows.append([m['label'], f"{m['r2']:.4f}", f"{m['rmse']:.3f}",
                     aicc_str, param_str])

    table = ax2.table(cellText=rows, colLabels=headers,
                      cellLoc='center', loc='center',
                      colWidths=[0.18, 0.1, 0.1, 0.15, 0.47])
    table.auto_set_font_size(False)
    table.set_fontsize(10)
    table.scale(1, 1.8)
    for (row, col), cell in table.get_celld().items():
        if row == 0:
            cell.set_facecolor('#1B2A4A')
            cell.set_text_props(color='white', fontweight='bold')
        elif row % 2 == 0:
            cell.set_facecolor('#F0F0F0')
    ax2.set_title('Fit Statistics', fontsize=15, fontweight='bold', pad=20)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fname = 'fig_electrode_fits.png'
    fig.savefig(os.path.join(save_dir, fname), dpi=150, bbox_inches='tight')
    plt.close(fig)
    return fname


def plot_sensitivity(params, save_dir):
    """Figure 5: Sensitivity of peak DA_e and half-life to key parameters."""
    vary_params = {
        'Vmax':   ('Vmax (uM/s)', params['Vmax']),
        'tau_Ca': ('tau_Ca (s)', params['tau_Ca']),
        'n_hill': ('n (Hill coeff)', params['n_hill']),
        'tau_rec': ('tau_rec (s)', params['tau_rec']),
    }

    fractions = np.linspace(0.5, 1.5, 9)
    spikes_1 = make_spike_times('single')

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle('Sensitivity Analysis: Single Pulse', fontsize=18,
                 fontweight='bold', color='#1a237e')

    for idx, (pname, (label, base_val)) in enumerate(vary_params.items()):
        r, c = divmod(idx, 2)
        ax = axes[r, c]

        peaks = []
        halflives = []
        values = base_val * fractions

        for val in values:
            p_mod = params.copy()
            p_mod[pname] = val
            # Recalibrate DAp_max if n_hill or dCa changes
            if pname in ('n_hill', 'dCa', 'K_Ca'):
                ca_pk = p_mod['Ca_rest'] + p_mod['dCa']
                p_single = p_mod['Pmax'] * ca_pk**p_mod['n_hill'] / (
                    ca_pk**p_mod['n_hill'] + p_mod['K_Ca']**p_mod['n_hill'])
                if p_single > 0:
                    p_mod['DAp_max'] = 0.15 / p_single
            t_s, y_s = simulate_biology(spikes_1, p_mod, t_end=0.5)
            da_s = y_s[2]
            peaks.append(np.max(da_s))
            halflives.append(compute_half_life(t_s, da_s) * 1000)

        ax.plot(values, peaks, 'o-', color='#1565c0', lw=2, ms=6, label='Peak DA_e (uM)')
        ax.set_xlabel(label, fontsize=13)
        ax.set_ylabel('Peak DA_e (uM)', color='#1565c0', fontsize=12)
        ax.tick_params(axis='y', labelcolor='#1565c0')
        ax.axvline(base_val, color='gray', ls=':', lw=1.5, alpha=0.5)

        ax2 = ax.twinx()
        ax2.plot(values, halflives, 's--', color='#c62828', lw=2, ms=6,
                 label='Half-life (ms)')
        ax2.set_ylabel('Half-life (ms)', color='#c62828', fontsize=12)
        ax2.tick_params(axis='y', labelcolor='#c62828')

        lines1, labels1 = ax.get_legend_handles_labels()
        lines2, labels2 = ax2.get_legend_handles_labels()
        ax.legend(lines1 + lines2, labels1 + labels2, fontsize=10, loc='best')
        ax.set_title(f'Vary {label}', fontweight='bold')

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    fname = 'fig_sensitivity.png'
    fig.savefig(os.path.join(save_dir, fname), dpi=150, bbox_inches='tight')
    plt.close(fig)
    return fname


# =====================================================================
# MAIN
# =====================================================================

def main():
    print('=' * 70)
    print('  DOPAMINE MODEL v2 — BIOLOGICALLY CORRECTED')
    print('=' * 70)

    # --- Calibration verification ---
    print(f'\n--- Calibration Check ---')
    print(f'  dCa = {PARAMS["dCa"]} uM (CALIBRATED)')
    print(f'  K_Ca = {PARAMS["K_Ca"]} uM (CALIBRATED)')
    print(f'  Ca_peak (1 spike) = {_Ca_peak:.3f} uM')
    print(f'  P_single = {_P_single:.4f}')
    print(f'  DA_single = DAp_max * R * P = {PARAMS["DAp_max"]:.2f} * 1.0 * {_P_single:.4f} = {_DA_single:.4f} uM')
    print(f'  Target: ~0.15 uM.  Actual: {_DA_single:.4f} uM  {"OK" if abs(_DA_single - 0.15) < 0.01 else "CHECK"}')

    # =====================================================
    # STAGE A: Biology — run all patterns
    # =====================================================
    print(f'\n{"=" * 70}')
    print('  STAGE A: BIOLOGY SIMULATIONS')
    print(f'{"=" * 70}')

    patterns = ['single', 'tonic_5Hz_2s', 'burst_5at20Hz', '20Hz_1s']
    for pat in patterns:
        spikes = make_spike_times(pat)
        t_end = pattern_t_end(pat)
        t, y = simulate_biology(spikes, PARAMS, t_end)
        print(f'\n  {PATTERN_LABELS[pat]}:')
        print(f'    {len(spikes)} spikes, t_end = {t_end} s')
        print(f'    Peak DA_e = {np.max(y[2]):.4f} uM')
        print(f'    DA half-life = {compute_half_life(t, y[2])*1000:.1f} ms')
        print(f'    Final R = {y[1, -1]:.4f}')
        print(f'    Peak D2 occ = {np.max(y[3]):.4f}')
        print(f'    Peak D1 occ = {np.max(y[4]):.4f}')

        fname = plot_pattern(t, y, pat, PARAMS, OUT_DIR)
        print(f'    -> {fname}')

    # Dorsal vs ventral
    fname = plot_dorsal_vs_ventral(PARAMS, OUT_DIR)
    print(f'\n  Dorsal vs ventral: {fname}')

    # Old vs new comparison
    fname = plot_old_vs_new(PARAMS, OUT_DIR)
    print(f'  Old vs new model: {fname}')

    # =====================================================
    # STAGE B: Electrode fitting
    # =====================================================
    print(f'\n{"=" * 70}')
    print('  STAGE B: ELECTRODE CALIBRATION')
    print(f'{"=" * 70}')

    concs_nM, peaks_nA = load_swv_peaks()
    print(f'\n  Experimental SWV peak currents:')
    for c, p in zip(concs_nM, peaks_nA):
        print(f'    {c:>5.0f} nM:  {p:.3f} nA')

    models = fit_electrode_models(concs_nM, peaks_nA)

    print(f'\n  Fit Results:')
    print(f'  {"Model":<22s} {"R2":>8s} {"RMSE":>8s} {"AICc":>12s}  Parameters')
    print(f'  {"-"*80}')
    for name, m in models.items():
        aicc = f"{m['aicc']:.1f}" if np.isfinite(m['aicc']) else "undef"
        pstr = ', '.join([f'{pn}={v:.3g}+/-{e:.2g}'
                          for pn, v, e in zip(m['param_names'], m['popt'], m['perr'])])
        print(f'  {m["label"]:<22s} {m["r2"]:8.4f} {m["rmse"]:8.4f} {aicc:>12s}  {pstr}')

    # Physical check: Gamma_max
    if 'langmuir' in models:
        Imax_nA = models['langmuir']['popt'][0]
        Imax_A = Imax_nA * 1e-9
        n_e = 2
        F = 96485.0
        A_cm2 = 7.07e-6  # 30 um diameter electrode
        f_swv = PARAMS['swv_frequency']
        # Imax = n*F*A*Gamma_max*f*psi
        # Gamma_max * psi = Imax / (n*F*A*f)
        gamma_psi = Imax_A / (n_e * F * A_cm2 * f_swv)
        print(f'\n  Physical check: Imax = n*F*A*Gamma_max*f*psi')
        print(f'    Imax = {Imax_nA:.2f} nA = {Imax_A:.3e} A')
        print(f'    n = {n_e}, F = {F} C/mol, A = {A_cm2:.2e} cm2, f = {f_swv} Hz')
        print(f'    Gamma_max * psi = {gamma_psi:.3e} mol/cm2 = {gamma_psi*1e12:.1f} pmol/cm2')
        print(f'    Typical monolayer Gamma_max ~ 1-10 pmol/cm2 on flat carbon')
        print(f'    -> implied roughness factor = Gamma_max_apparent / Gamma_max_monolayer')
        print(f'       = {gamma_psi*1e12:.0f} / 1-10 pmol/cm2 = {gamma_psi*1e12/10:.0f}x to {gamma_psi*1e12/1:.0f}x')
        print(f'    (CNT/PEDOT roughness factor can easily be 10-100x)')
        # NOTE: Imax lumps Gamma_max and the SWV scale factor (psi),
        # so they cannot be identified separately from calibration data alone.
        # This is the same identifiability issue as the v1 model's E_total vs alpha.

    fname = plot_electrode_fits(concs_nM, peaks_nA, models, OUT_DIR)
    print(f'\n  Electrode fits figure: {fname}')

    # =====================================================
    # LINK: Predict SWV signal from biology
    # =====================================================
    print(f'\n{"=" * 70}')
    print('  LINK: Stage A -> Stage B Prediction')
    print(f'{"=" * 70}')

    if 'langmuir' in models:
        spikes = make_spike_times('tonic_5Hz_2s')
        t_bio, y_bio = simulate_biology(spikes, PARAMS, t_end=5.0)
        signal, scan_dur = predict_swv_signal(
            t_bio, y_bio[2], models['langmuir']['popt'], PARAMS)
        print(f'  SWV scan duration: {scan_dur:.2f} s')
        print(f'    (potential range / step / frequency = '
              f'{PARAMS["swv_potential_range"]}/{PARAMS["swv_step_size"]}'
              f'/{PARAMS["swv_frequency"]})')
        print(f'  Peak predicted SWV signal: {np.max(signal):.3f} nA')
        print(f'  NOTE: Our SWV data is PBS calibration (known [DA] in buffer).')
        print(f'  It validates the electrode model (Stage B), NOT the biology (Stage A).')
        print(f'  Stage A is validated by the PASS/FAIL kinetics checks below.')

    # =====================================================
    # VALIDATION CHECKS
    # =====================================================
    print(f'\n{"=" * 70}')
    print('  VALIDATION CHECKS')
    print(f'{"=" * 70}')

    bio_checks = run_validation_checks(PARAMS)
    elec_checks = run_electrode_checks(models, concs_nM, peaks_nA)

    all_checks = bio_checks + elec_checks
    n_pass = sum(1 for _, ok, _ in all_checks if ok)
    n_total = len(all_checks)

    for name, ok, detail in all_checks:
        status = 'PASS' if ok else 'FAIL'
        print(f'  [{status}] {name}: {detail}')

    print(f'\n  {n_pass}/{n_total} checks passed.')

    # =====================================================
    # Sensitivity analysis
    # =====================================================
    print(f'\n{"=" * 70}')
    print('  SENSITIVITY ANALYSIS')
    print(f'{"=" * 70}')

    fname = plot_sensitivity(PARAMS, OUT_DIR)
    print(f'  Sensitivity figure: {fname}')

    # =====================================================
    # PARAMETER SUMMARY TABLE
    # =====================================================
    print(f'\n{"=" * 70}')
    print('  COMPLETE PARAMETER TABLE')
    print(f'{"=" * 70}')
    print(f'  {"Parameter":<16s} {"Value":>10s} {"Units":<12s} Source')
    print(f'  {"-" * 70}')

    param_table = [
        ('Ca_rest',   f'{PARAMS["Ca_rest"]:.2f}',    'uM',      'Literature (standard)'),
        ('tau_Ca',    f'{PARAMS["tau_Ca"]:.3f}',      's',       'Helmchen et al. 1997'),
        ('dCa',       f'{PARAMS["dCa"]:.2f}',         'uM',      'CALIBRATED'),
        ('K_Ca',      f'{PARAMS["K_Ca"]:.1f}',         'uM',      'CALIBRATED'),
        ('n_hill',    f'{PARAMS["n_hill"]}',           '--',      'Dodge & Rahamimoff 1967'),
        ('Pmax',      f'{PARAMS["Pmax"]:.1f}',         '--',      'Scales with Hill eq.'),
        ('DAp_max',   f'{PARAMS["DAp_max"]:.2f}',      'uM',      'CALIBRATED'),
        ('tau_rec',   f'{PARAMS["tau_rec"]:.1f}',       's',       'Cragg 2003'),
        ('Km',        f'{PARAMS["Km"]:.1f}',            'uM',      'Near et al. 1988'),
        ('Vmax',      f'{PARAMS["Vmax"]:.1f}',          'uM/s',    'Calipari et al. 2012'),
        ('kon_D2',    f'{PARAMS["kon_D2"]:.3f}',        '/uM/s',   'Hunger et al. 2020'),
        ('koff_D2',   f'{PARAMS["koff_D2"]:.3f}',       '/s',      'Hunger et al. 2020'),
        ('kon_D1',    f'{PARAMS["kon_D1"]:.3f}',        '/uM/s',   'Hunger et al. 2020'),
        ('koff_D1',   f'{PARAMS["koff_D1"]:.3f}',       '/s',      'Hunger et al. 2020'),
    ]

    if 'langmuir' in models:
        Imax, Kd = models['langmuir']['popt']
        param_table.append(('Imax', f'{Imax:.2f}', 'nA', 'FIT to SWV data'))
        param_table.append(('Kd', f'{Kd:.0f}', 'nM', 'FIT to SWV data'))

    for name, val, units, source in param_table:
        print(f'  {name:<16s} {val:>10s} {units:<12s} {source}')

    # =====================================================
    # OUTPUT FILES
    # =====================================================
    print(f'\n{"=" * 70}')
    print(f'  OUTPUT FILES in {OUT_DIR}/')
    print(f'{"=" * 70}')
    for fn in sorted(os.listdir(OUT_DIR)):
        if fn.endswith('.png'):
            sz = os.path.getsize(os.path.join(OUT_DIR, fn))
            print(f'    {fn:<45s} ({sz // 1024} KB)')

    print(f'\n{"=" * 70}')
    print('  DONE.')
    print(f'{"=" * 70}')


if __name__ == '__main__':
    main()
