# Model v2: What Changed and Why

## Summary

`dopamine_model_v2.py` replaces the continuous-stimulus ODE model (v1) with a
biologically corrected, event-driven model in two stages.

## Changes from v1

### 1. Calcium dynamics — v1 never cleared Ca²⁺

**v1:** `dCa_pre/dt = K2 * Ca_out * CaT` (only accumulation, no removal).
Ca_pre rose monotonically, driving perpetual vesicle release.

**v2:** Ca²⁺ jumps by `dCa` at each action potential and decays back to rest:
`dCa/dt = -(Ca - Ca_rest) / tau_Ca`, with tau_Ca = 50 ms.

**Reference:** Helmchen et al. (1997). *In vivo dendritic calcium dynamics in
neocortical pyramidal neurons.* Nature 385, 161–165. Reports ~45 ms decay at
35 °C for single-spine Ca²⁺ transients.

### 2. Release cooperativity — v1 was linear in Ca²⁺

**v1:** `r3 = K3 * Ca_pre * V` — first-order in Ca²⁺.

**v2:** Hill equation with n = 4:
`P = Pmax * Ca^n / (Ca^n + K_Ca^n)`

**Reference:** Dodge & Rahamimoff (1967). *Co-operative action of calcium ions
in transmitter release at the neuromuscular junction.* J Physiol 193, 419–432.
Also: Chen et al. (2011) show high cooperativity (n ≈ 3–5) for axonal DA
release specifically.

### 3. DAT uptake — v1 was 500x too slow

**v1:** Mass-action `K5 * D_cleft * DAT = 0.0008 * D * 50 = 0.04 * D /s`.
At 0.15 µM, clearance rate = 0.006 µM/s. Half-life > 10 seconds.

**v2:** Michaelis–Menten: `Vmax * DA / (Km + DA)` with Vmax = 4 µM/s,
Km = 0.2 µM. At 0.15 µM, rate = 1.7 µM/s. Half-life ≈ 50 ms.

**References:**
- Near et al. (1988). Km ≈ 0.2 µM for DAT.
- Wu et al. (2001). Vmax ≈ 4 µM/s in dorsal striatum.
- Calipari et al. (2012). DS: Vmax 6–7 µM/s, VS: ~2 µM/s.
  We use 4 µM/s (dorsal) and 2 µM/s (ventral) as test conditions.

### 4. Receptor binding — v1 had no unbinding

**v1:** `r6 = K6 * D_cleft * D12R` — irreversible. D_post only accumulated.

**v2:** Reversible binding with explicit kon/koff for both D1 and D2:
`d(occ)/dt = kon * DA * (1 - occ) - koff * occ`

**Reference:** Hunger et al. (2020). *Glutamate and GABA modulate dopamine
release and reuptake in dorsal and ventral striatum.* PLoS Comput Biol.
D2: Kd = koff/kon = 0.008/0.33 ≈ 24 nM (high affinity).
D1: Kd = 0.008/0.005 = 1.6 µM (low affinity).

### 5. Electrode model — removed unphysical 2-site

**v1:** Two-site adsorption: ED = E_total·C/(C+Kd1), ED2 = ED·C/(C+Kd2).
This formula is not a correct equilibrium for a 2-site system, and multilayer
DA adsorption on carbon has no support in the electrochemistry literature.

**v2:** Standard 1-site Langmuir: `I = Imax * C / (C + Kd)`.
Also fit Langmuir+linear (for non-specific contribution) and report AICc
for model comparison. The 2-site fit is included only for comparison and
shows AICc = undefined (k ≥ n−1 with only 5 data points).

### 6. Units — made consistent

**v1:** Mixed units (count, uM, pmol/cm²) with unclear rate constant dimensions.

**v2:** All concentrations in µM, all times in seconds. Electrode calibration
in nA. Rate constants carry explicit units documented in the parameter dict.

### 7. Stimulus — event-driven instead of always-on

**v1:** Continuous calcium influx from t=0 (no stimulus structure).

**v2:** Explicit spike trains: single pulse, tonic 5 Hz, burst 20 Hz,
sustained 20 Hz. Discrete Ca²⁺ jumps at each spike with continuous decay
between spikes. Short-term depression via releasable pool variable R.

**Reference:** Cragg (2003). *Variable dopamine release probability and
short-term plasticity between functional domains of the primate striatum.*
J Neurosci 23, 4378–4385. Recovery tau ≈ 5 s.

## Calibrated Parameters

Three parameters (`dCa`, `K_Ca`, `DAp_max`) are calibrated (not from
literature) so that a single action potential from rest releases ≈ 0.15 µM
DA into the extracellular space, consistent with FSCV measurements in dorsal
striatum. The calibration is explicit and documented in the code.

## What the data validates

The experimental SWV data (PBS calibration at 50–1000 nM) validates the
electrode model (Stage B) only. It confirms Langmuir adsorption behavior
on our hybrid CNT/GC electrode. It does NOT validate the biological
parameters (Stage A), which are validated instead by comparison to published
DA transient kinetics (half-life, clearance time, depression).
