# Mechanistic Modeling of Dopamine Neurotransmission and Electrochemical Detection

**Steps 1-4 of the Six Easy Steps Framework**

Ashok Sigdel | Louisiana Tech University | Castagnola Lab

---

## Overview

A mechanistic ODE model of dopamine (DA) neurotransmission from vesicle release through electrochemical detection, validated against real Square Wave Voltammetry (SWV) experimental data.

**12 species - 11 rate constants - 9 reactions**

The model captures the full signal chain:

```
Ca2+ influx -> vesicle fusion -> DA release -> cleft dynamics -> electrode adsorption -> current
```

## Model Species

| # | Species | Description | Units |
|---|---------|-------------|-------|
| 0 | V | Readily releasable vesicle pool | count |
| 1 | V_open | Fused vesicles releasing DA | count |
| 2 | Ca_out | Extracellular calcium | uM |
| 3 | Ca_pre | Presynaptic intracellular calcium | uM |
| 4 | CaT | Voltage-gated Ca2+ channels (catalyst) | count |
| 5 | D_cleft | Free dopamine in synaptic cleft | uM |
| 6 | D_post | DA bound to postsynaptic receptors | uM |
| 7 | DAT | Dopamine transporter (catalyst) | count |
| 8 | D12R | D1/D2 dopamine receptors (catalyst) | count |
| 9 | E | Free electrode adsorption sites | pmol/cm2 |
| 10 | ED | Electrode with 1 DA adsorbed | pmol/cm2 |
| 11 | ED2 | Electrode with 2 DA adsorbed | pmol/cm2 |

## Reactions

| Rxn | Stoichiometry | Rate Law | Description |
|-----|---------------|----------|-------------|
| K1 | null -> V | K1 = 5.0 vesicles/s | Vesicle replenishment |
| K2 | Ca_out + CaT -> Ca_pre + CaT | K2*Ca_out*CaT | Ca2+ influx through VGCCs |
| K3 | Ca_pre + V -> Ca_pre + V_open | K3*Ca_pre*V | Ca2+-triggered vesicle fusion |
| K4 | V_open -> D_cleft | K4*V_open (100 /s) | Fast exocytosis |
| K5 | D_cleft + DAT -> V + DAT | K5*D_cleft*DAT | DAT reuptake |
| K6 | D_cleft + D12R -> D_post + D12R | K6*D_cleft*D12R | D1/D2 receptor binding |
| K7 | null -> Ca_out | K7 = 50 uM/s | Ca2+ homeostasis |
| Eq8 | E + D_cleft <-> ED | kf1/kr1 (Kd1 = 156 nM) | 1st DA adsorption |
| Eq9 | ED + D_cleft <-> ED2 | kf2/kr2 (Kd2 = 76 nM) | Cooperative adsorption |

**Current signal:** I(nA) = alpha * (ED + 2*ED2), where alpha = 3.74 nA/unit (fit to data)

## Validation Results

Experimental SWV data from hybrid CNT/glassy carbon MEA (MEA 2, Electrode 8) at 50-1000 nM dopamine:

| Fit Model | R2 |
|-----------|-----|
| Linear | 0.577 |
| 1-site Langmuir | 0.848 |
| **2-site model (Eqs 8-9)** | **0.872** |

The 2-site model matching our ODE electrode equations provides the best fit, with Kd1 = 156 nM and Kd2 = 76 nM obtained via scipy.optimize.curve_fit.

## Files

| File | Description |
|------|-------------|
| dopamine_model_rigorous.py | Complete model with proper units, fitting, and validation |
| dopamine_presentation_all.py | Generates all 6 main presentation figures |
| generate_extra_figures.py | Generates 4 additional figures (synapse, voltammetry, etc.) |
| dopamine_fscv_model.py | Original ODE model |
| dopamine_fscv_sweep.py | Parameter sensitivity sweep (9 params x 20 values) |
| dopamine_fscv_validation.py | Validation against experimental SWV data |
| build_presentation_20slides.py | Builds 20-slide PowerPoint presentation |
| presentation_figures/ | All generated PNG figures |
| Dopamine_FSCV_Presentation_FINAL.pptx | Final 20-slide presentation |

## How to Run

```bash
# Generate all figures
python dopamine_presentation_all.py
python generate_extra_figures.py

# Run rigorous model with fitting
python dopamine_model_rigorous.py

# Build PowerPoint
python build_presentation_20slides.py
```

**Requirements:** Python 3.8+, numpy, scipy, matplotlib, python-pptx

```bash
pip install numpy scipy matplotlib python-pptx
```

## Parameter Sources

- **K4, K5, K6:** Order-of-magnitude estimates from published DAT kinetics (Vmax = 4 uM/s, Km = 0.2 uM) and receptor dissociation constants (D2 Kd ~ 20 nM, D1 Kd ~ 1 uM)
- **K1, K2, K3, K7:** Physiologically reasonable estimates tuned to produce realistic dynamics
- **Kd1, Kd2, alpha:** Fit to experimental SWV data via curve_fit
- **Initial conditions:** From established neuroscience (resting Ca2+ ~ 50 nM, extracellular Ca2+ ~ 1.2 mM, RRP ~ 200 vesicles)

## References

- Venton & Cao (2020). Fundamentals of fast-scan cyclic voltammetry. Analyst, 145, 1158-1168
- Castagnola et al. Glassy carbon microelectrode arrays for neurotransmitter detection
- Keener & Sneyd, Mathematical Physiology (ODE modeling framework)
