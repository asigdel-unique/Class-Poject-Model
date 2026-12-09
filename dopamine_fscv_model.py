"""
Dopamine FSCV Model — ODE system from notebook equations
Reactions K1-K7 (biological) + electrode adsorption/desorption

Species:
  V       = Vesicles (closed)
  V_open  = Vesicles (open)
  Ca_out  = Extracellular calcium
  Ca_pre  = Presynaptic calcium
  CaT     = Calcium channels (catalyst, constant)
  D_cleft = Dopamine in synaptic cleft
  D_post  = Dopamine bound at postsynaptic receptors
  DAT     = Dopamine transporter (catalyst, constant)
  D12R    = D1/D2 receptors (catalyst, constant)
  E       = Free electrode sites
  ED      = Electrode with one dopamine adsorbed (E%D)
  ED2     = Electrode with two dopamines adsorbed (E%D2%D)
"""

import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# ---- Rate constants (placeholders — tune to experimental data) ----
K1  = 1.0    # Vesicle formation:         null -> V
K2  = 0.01   # Ca entry via CaT:          Ca_out + CaT -> Ca_pre + CaT
K3  = 0.05   # Vesicle opening:           Ca_pre + V -> Ca_pre + V_open
K4  = 2.0    # Dopamine release:          V_open -> D_cleft
K5  = 0.02   # DAT reuptake:              D_cleft + DAT -> V + DAT
K6  = 0.01   # D1/D2 receptor binding:    D_cleft + D12R -> D_post + D12R
K7  = 5.0    # Ca_out source:             null -> Ca_out
kf1 = 0.05   # Electrode adsorption:      E + D_cleft -> ED
kr1 = 0.1    # Electrode desorption:      ED -> E + D_cleft
kf2 = 0.02   # Second binding:            ED + D_cleft -> ED2
kr2 = 0.1    # Second desorption:         ED2 -> ED + D_cleft

# ---- Initial conditions ----
#  [V, V_open, Ca_out, Ca_pre, CaT, D_cleft, D_post, DAT, D12R, E, ED, ED2]
y0 = [100, 0, 1000, 0, 50, 0, 0, 50, 50, 100, 0, 0]
names = ['V', 'V_open', 'Ca_out', 'Ca_pre', 'CaT',
         'D_cleft', 'D_post', 'DAT', 'D12R', 'E', 'ED', 'ED2']


def odes(t, y):
    V, V_open, Ca_out, Ca_pre, CaT, D_cleft, D_post, DAT, D12R, E, ED, ED2 = y

    # Reaction rates
    r1 = K1                        # null -> V
    r2 = K2 * Ca_out * CaT         # Ca_out + CaT -> Ca_pre + CaT
    r3 = K3 * Ca_pre * V           # Ca_pre + V -> Ca_pre + V_open
    r4 = K4 * V_open               # V_open -> D_cleft
    r5 = K5 * D_cleft * DAT        # D_cleft + DAT -> V + DAT
    r6 = K6 * D_cleft * D12R       # D_cleft + D12R -> D_post + D12R
    r7 = K7                        # null -> Ca_out
    r8f = kf1 * E * D_cleft        # E + D_cleft -> ED
    r8r = kr1 * ED                 # ED -> E + D_cleft
    r9f = kf2 * ED * D_cleft       # ED + D_cleft -> ED2
    r9r = kr2 * ED2                # ED2 -> ED + D_cleft

    # ODEs (mass-action)
    dV       = r1 - r3 + r5                     # formed, consumed by opening, recycled by DAT
    dV_open  = r3 - r4                           # opened by Ca, consumed by release
    dCa_out  = r7 - r2                           # source, consumed by entry
    dCa_pre  = r2                                # produced by entry (catalyst in r3, not consumed)
    dCaT     = 0                                 # catalyst, unchanged
    dD_cleft = r4 - r5 - r6 - r8f + r8r - r9f + r9r  # released, reuptaken, bound, electrode
    dD_post  = r6                                # bound at receptor
    dDAT     = 0                                 # catalyst, unchanged
    dD12R    = 0                                 # catalyst, unchanged
    dE       = -r8f + r8r                        # free electrode sites
    dED      = r8f - r8r - r9f + r9r             # single-bound electrode
    dED2     = r9f - r9r                         # double-bound electrode

    return [dV, dV_open, dCa_out, dCa_pre, dCaT,
            dD_cleft, dD_post, dDAT, dD12R, dE, dED, dED2]


# ---- Solve ----
tspan = (0, 50)
t_eval = np.linspace(*tspan, 2000)
sol = solve_ivp(odes, tspan, y0, t_eval=t_eval, method='LSODA', rtol=1e-8, atol=1e-10)

# ---- Print final values ----
print("=" * 50)
print("Dopamine FSCV Model — Simulation Results")
print("=" * 50)
for i, name in enumerate(names):
    print(f"  {name:>10s} = {sol.y[i, -1]:12.4f}")

current = sol.y[10] + 2 * sol.y[11]  # Current ~ #D adsorbed on electrode
print(f"\n  Current (proportional to adsorbed D) = {current[-1]:.4f}")

# ---- Plot ----
fig, axes = plt.subplots(2, 2, figsize=(12, 9))
fig.suptitle('Dopamine FSCV Model', fontsize=14, fontweight='bold')

# Panel 1: Vesicles
ax = axes[0, 0]
ax.plot(sol.t, sol.y[0], label='V (closed)')
ax.plot(sol.t, sol.y[1], label='V_open')
ax.set_ylabel('Count')
ax.set_title('Vesicle Dynamics')
ax.legend()
ax.grid(True, alpha=0.3)

# Panel 2: Calcium
ax = axes[0, 1]
ax.plot(sol.t, sol.y[2], label='Ca_out')
ax.plot(sol.t, sol.y[3], label='Ca_pre')
ax.set_ylabel('Count')
ax.set_title('Calcium Dynamics')
ax.legend()
ax.grid(True, alpha=0.3)

# Panel 3: Dopamine
ax = axes[1, 0]
ax.plot(sol.t, sol.y[5], label='D_cleft')
ax.plot(sol.t, sol.y[6], label='D_post')
ax.set_xlabel('Time')
ax.set_ylabel('Count')
ax.set_title('Dopamine in Cleft & Post')
ax.legend()
ax.grid(True, alpha=0.3)

# Panel 4: Electrode / Current
ax = axes[1, 1]
ax.plot(sol.t, sol.y[9], label='E (free)')
ax.plot(sol.t, sol.y[10], label='ED (1 bound)')
ax.plot(sol.t, sol.y[11], label='ED2 (2 bound)')
ax.plot(sol.t, current, 'k--', label='Current ~ D_adsorbed')
ax.set_xlabel('Time')
ax.set_ylabel('Count')
ax.set_title('Electrode & Current')
ax.legend()
ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig('dopamine_fscv_results.png', dpi=150, bbox_inches='tight')
print(f"\nPlot saved to: dopamine_fscv_results.png")
print("(Plot window skipped — view dopamine_fscv_results.png)")
