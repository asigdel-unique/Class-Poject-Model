import sys
sys.stdout.reconfigure(encoding='utf-8')

import os
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Wedge, Rectangle
import matplotlib.patheffects as pe

OUT = r'C:\Users\sigde\presentation_figures'
os.makedirs(OUT, exist_ok=True)

# =====================================================================
# 1. Synapse diagram
# =====================================================================
print('[1] Synapse diagram ...')
fig, ax = plt.subplots(figsize=(16, 8))
ax.set_xlim(0, 16)
ax.set_ylim(0, 8)
ax.set_aspect('equal')
ax.axis('off')

# Presynaptic terminal
pre = FancyBboxPatch((1.5, 5.0), 8, 2.4, boxstyle="round,pad=0.15",
                      facecolor='#C8E6C9', edgecolor='#388E3C', linewidth=2.5)
ax.add_patch(pre)
ax.text(5.5, 7.05, 'Presynaptic Terminal', fontsize=20, fontweight='bold',
        ha='center', va='center', color='#1B5E20')

# Vesicles inside presynaptic
for cx, cy in [(2.8, 5.9), (4.0, 6.1), (5.2, 5.8), (3.4, 5.5)]:
    c = Circle((cx, cy), 0.3, facecolor='#A5D6A7', edgecolor='#2E7D32', linewidth=1.5)
    ax.add_patch(c)
    ax.text(cx, cy, 'V', fontsize=11, ha='center', va='center', fontweight='bold', color='#1B5E20')

# DA molecules label inside presynaptic
ax.text(7.0, 6.0, 'DA molecules\nstored in vesicles', fontsize=14, ha='center', va='center',
        style='italic', color='#333333')

# Synaptic cleft
ax.fill_between([1.5, 9.5], [4.6, 4.6], [5.0, 5.0], color='#FFF9C4', alpha=0.7)
ax.text(5.5, 4.8, 'Synaptic Cleft', fontsize=17, ha='center', va='center',
        fontweight='bold', color='#F57F17')

# DA molecules in cleft (small dots)
for cx, cy in [(3.0, 4.8), (4.5, 4.75), (6.0, 4.85), (7.5, 4.7), (5.3, 4.65)]:
    c = Circle((cx, cy), 0.12, facecolor='#FF7043', edgecolor='#D84315', linewidth=1)
    ax.add_patch(c)

# Release arrows from presynaptic to cleft
for x in [3.5, 5.0, 6.5]:
    ax.annotate('', xy=(x, 5.05), xytext=(x, 5.45),
                arrowprops=dict(arrowstyle='->', color='#E65100', lw=2))

ax.text(8.2, 5.25, 'Release\n(K4)', fontsize=13, ha='center', color='#E65100', fontweight='bold')

# Postsynaptic membrane
post = FancyBboxPatch((1.5, 1.5), 8, 2.2, boxstyle="round,pad=0.15",
                       facecolor='#BBDEFB', edgecolor='#1565C0', linewidth=2.5)
ax.add_patch(post)
ax.text(5.5, 2.0, 'Postsynaptic Membrane', fontsize=20, fontweight='bold',
        ha='center', va='center', color='#0D47A1')

# D1 and D2 receptors
for cx, label, col in [(3.5, 'D1', '#1E88E5'), (5.5, 'D1', '#1E88E5'),
                        (4.5, 'D2', '#7B1FA2'), (6.5, 'D2', '#7B1FA2')]:
    w = Wedge((cx, 3.7), 0.35, 0, 180, facecolor=col, edgecolor='white', linewidth=1.5)
    ax.add_patch(w)
    ax.text(cx, 3.35, label, fontsize=12, ha='center', va='center',
            fontweight='bold', color=col)

# Binding arrows from cleft to receptors
ax.annotate('', xy=(4.0, 3.7), xytext=(4.0, 4.55),
            arrowprops=dict(arrowstyle='->', color='#1565C0', lw=1.8))
ax.text(4.0, 4.2, 'K6', fontsize=12, ha='center', color='#1565C0', fontweight='bold')

# DAT reuptake arrow (left side, curving back up)
ax.annotate('', xy=(1.8, 5.5), xytext=(1.8, 4.6),
            arrowprops=dict(arrowstyle='->', color='#00695C',
                            connectionstyle='arc3,rad=-0.4', lw=2.5))
ax.text(0.5, 5.1, 'DAT\nReuptake\n(K5)', fontsize=14, ha='center', va='center',
        fontweight='bold', color='#00695C',
        bbox=dict(boxstyle='round,pad=0.3', facecolor='#E0F2F1', edgecolor='#00695C', alpha=0.9))

# Ca2+ entry (top)
ax.annotate('', xy=(2.5, 7.4), xytext=(1.0, 7.8),
            arrowprops=dict(arrowstyle='->', color='#D32F2F', lw=2.5))
ax.text(0.6, 7.95, 'Ca2+ influx\n(K2)', fontsize=13, ha='center', fontweight='bold', color='#D32F2F')

# Electrode (right side)
electrode = FancyBboxPatch((10.5, 3.5), 4.5, 3.5, boxstyle="round,pad=0.2",
                            facecolor='#F3E5F5', edgecolor='#6A1B9A', linewidth=2.5)
ax.add_patch(electrode)
ax.text(12.75, 6.6, 'Electrode', fontsize=20, fontweight='bold',
        ha='center', va='center', color='#4A148C')

# E, ED, ED2 inside electrode
ax.text(12.75, 5.6, 'E  (free sites)', fontsize=14, ha='center', color='#6A1B9A')
ax.text(12.75, 5.0, 'ED  (1 DA bound)', fontsize=14, ha='center', color='#E65100')
ax.text(12.75, 4.4, 'ED2 (2 DA bound)', fontsize=14, ha='center', color='#D32F2F')
ax.text(12.75, 3.7, 'Current ~ ED + 2*ED2', fontsize=13, ha='center',
        fontweight='bold', color='#333333',
        bbox=dict(boxstyle='round,pad=0.2', facecolor='#FFF9C4', edgecolor='#F57F17'))

# Arrow from cleft to electrode
ax.annotate('', xy=(10.5, 4.8), xytext=(9.5, 4.8),
            arrowprops=dict(arrowstyle='->', color='#6A1B9A', lw=2.5))
ax.text(9.9, 5.15, 'Adsorption\n(kf1, kf2)', fontsize=12, ha='center',
        fontweight='bold', color='#6A1B9A')

fig.suptitle('Dopamine Synapse and Electrode Detection', fontsize=24, fontweight='bold',
             y=0.98, color='#1a1a1a')
plt.tight_layout(rect=[0, 0, 1, 0.95])
plt.savefig(os.path.join(OUT, 'slide_synapse_diagram.png'), dpi=200, bbox_inches='tight',
            facecolor='white')
plt.close()
print('  [OK] slide_synapse_diagram.png')


# =====================================================================
# 2. Voltammetry explained
# =====================================================================
print('[2] Voltammetry explained ...')
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))
fig.suptitle('Square Wave Voltammetry (SWV) Explained', fontsize=22, fontweight='bold')

# Left: SWV waveform
n_steps = 12
E_start, E_end = -0.2, 0.4
dE_s = (E_end - E_start) / n_steps
dE_sw = 0.05
freq = 25
t_step = 1.0 / freq

t_all, E_all = [], []
t_fwd, E_fwd = [], []
t_bwd, E_bwd = [], []
t = 0
for i in range(n_steps):
    E_base = E_start + i * dE_s
    # forward pulse
    t_fwd.append(t)
    E_fwd.append(E_base + dE_sw)
    t_all.extend([t, t + t_step/2])
    E_all.extend([E_base + dE_sw, E_base + dE_sw])
    t += t_step / 2
    # backward pulse
    t_bwd.append(t)
    E_bwd.append(E_base - dE_sw)
    t_all.extend([t, t + t_step/2])
    E_all.extend([E_base - dE_sw, E_base - dE_sw])
    t += t_step / 2

# staircase base
t_stair = np.linspace(0, t, 200)
E_stair = E_start + (E_end - E_start) * t_stair / t

ax1.plot(t_stair, E_stair, 'k--', linewidth=1.5, alpha=0.4, label='Staircase base')
ax1.plot(t_all, E_all, 'k-', linewidth=2, label='Applied potential')

# mark forward and backward
ax1.scatter(t_fwd, E_fwd, c='#1565C0', s=50, zorder=5, label='Forward pulse')
ax1.scatter(t_bwd, E_bwd, c='#D32F2F', s=50, zorder=5, label='Backward pulse')

# annotations
ax1.annotate('Forward\npulse (+dE_sw)', xy=(t_fwd[3], E_fwd[3]),
             xytext=(t_fwd[3]+0.08, E_fwd[3]+0.12),
             fontsize=13, fontweight='bold', color='#1565C0',
             arrowprops=dict(arrowstyle='->', color='#1565C0', lw=2))
ax1.annotate('Backward\npulse (-dE_sw)', xy=(t_bwd[7], E_bwd[7]),
             xytext=(t_bwd[7]+0.06, E_bwd[7]-0.12),
             fontsize=13, fontweight='bold', color='#D32F2F',
             arrowprops=dict(arrowstyle='->', color='#D32F2F', lw=2))

ax1.set_xlabel('Time (s)', fontsize=16)
ax1.set_ylabel('Potential (V)', fontsize=16)
ax1.set_title('SWV Waveform', fontsize=18, fontweight='bold')
ax1.legend(fontsize=12, loc='upper left')
ax1.tick_params(labelsize=13)
ax1.grid(True, alpha=0.3)

# Right: SWV signal (difference current peak)
E_plot = np.linspace(-0.2, 0.4, 200)
E_peak = 0.15
sigma = 0.08
di_peak = 8.0 * np.exp(-0.5 * ((E_plot - E_peak) / sigma)**2)
# add slight background slope
di_bg = 1.0 + 0.5 * (E_plot - E_plot[0])
di_total = di_peak + di_bg

ax2.fill_between(E_plot, di_total, di_bg, color='#BBDEFB', alpha=0.5)
ax2.plot(E_plot, di_total, 'k-', linewidth=2.5, label='dI = I_fwd - I_bwd')
ax2.plot(E_plot, di_bg, 'k--', linewidth=1.5, alpha=0.5, label='Background')

# annotation for peak
peak_idx = np.argmax(di_total)
ax2.annotate('DA oxidation\npeak', xy=(E_plot[peak_idx], di_total[peak_idx]),
             xytext=(E_plot[peak_idx]+0.1, di_total[peak_idx]+1.0),
             fontsize=14, fontweight='bold', color='#D32F2F',
             arrowprops=dict(arrowstyle='->', color='#D32F2F', lw=2.5))

# mark peak height
ax2.annotate('', xy=(E_peak, di_bg[peak_idx]), xytext=(E_peak, di_total[peak_idx]),
             arrowprops=dict(arrowstyle='<->', color='#1565C0', lw=2))
ax2.text(E_peak - 0.07, (di_total[peak_idx] + di_bg[peak_idx])/2,
         'Peak\nheight', fontsize=13, fontweight='bold', color='#1565C0', ha='center')

ax2.set_xlabel('Potential (V vs Ag/AgCl)', fontsize=16)
ax2.set_ylabel('dI (nA)', fontsize=16)
ax2.set_title('SWV Difference Current', fontsize=18, fontweight='bold')
ax2.legend(fontsize=12)
ax2.tick_params(labelsize=13)
ax2.grid(True, alpha=0.3)

plt.tight_layout(rect=[0, 0, 1, 0.92])
plt.savefig(os.path.join(OUT, 'slide_voltammetry_explained.png'), dpi=200, bbox_inches='tight',
            facecolor='white')
plt.close()
print('  [OK] slide_voltammetry_explained.png')


# =====================================================================
# 3. Key parameters deep dive
# =====================================================================
print('[3] Key parameters deep dive ...')

def odes(t, y, K1, K2, K3, K4, K5, K6, K7, kf1, kr1, kf2, kr2):
    V, V_open, Ca_out, Ca_pre, CaT, D_cleft, D_post, DAT, D12R, E, ED, ED2 = y
    r1 = K1; r2 = K2*Ca_out*CaT; r3 = K3*Ca_pre*V; r4 = K4*V_open
    r5 = K5*D_cleft*DAT; r6 = K6*D_cleft*D12R; r7 = K7
    r8f = kf1*E*D_cleft; r8r = kr1*ED; r9f = kf2*ED*D_cleft; r9r = kr2*ED2
    return [r1-r3+r5, r3-r4, r7-r2, r2, 0,
            r4-r5-r6-r8f+r8r-r9f+r9r, r6, 0, 0,
            -r8f+r8r, r8f-r8r-r9f+r9r, r9f-r9r]

base = dict(K1=1.0, K2=0.01, K3=0.05, K4=2.0, K5=0.02, K6=0.01, K7=5.0,
            kf1=0.05, kr1=0.1, kf2=0.02, kr2=0.1)
y0 = [100, 0, 1000, 0, 50, 0, 0, 50, 50, 100, 0, 0]
t_eval = np.linspace(0, 50, 2000)

def run(overrides):
    p = {**base, **overrides}
    sol = solve_ivp(lambda t, y: odes(t, y, **p), (0, 50), y0,
                    t_eval=t_eval, method='LSODA', rtol=1e-8, atol=1e-10)
    return sol

fig, axes = plt.subplots(1, 3, figsize=(16, 5))
fig.suptitle('Key Parameter Effects on Dopamine Signal', fontsize=20, fontweight='bold')

colors_3 = ['#1565C0', '#333333', '#D32F2F']
labels_3 = ['Low', 'Baseline', 'High']

# K4 sweep
ax = axes[0]
for val, col, lab in zip([0.5, 2.0, 8.0], colors_3, labels_3):
    sol = run({'K4': val})
    ax.plot(sol.t, sol.y[5], color=col, linewidth=2.5, label=f'{lab} (K4={val})')
ax.set_title('K4 - DA Release Rate', fontsize=16, fontweight='bold')
ax.set_xlabel('Time', fontsize=14)
ax.set_ylabel('[DA] in Cleft', fontsize=14)
ax.legend(fontsize=11)
ax.tick_params(labelsize=12)
ax.grid(True, alpha=0.3)

# K5 sweep
ax = axes[1]
for val, col, lab in zip([0.005, 0.02, 0.08], colors_3, labels_3):
    sol = run({'K5': val})
    ax.plot(sol.t, sol.y[5], color=col, linewidth=2.5, label=f'{lab} (K5={val})')
ax.set_title('K5 - DAT Reuptake', fontsize=16, fontweight='bold')
ax.set_xlabel('Time', fontsize=14)
ax.set_ylabel('[DA] in Cleft', fontsize=14)
ax.legend(fontsize=11)
ax.tick_params(labelsize=12)
ax.grid(True, alpha=0.3)

# kf1 sweep
ax = axes[2]
for val, col, lab in zip([0.01, 0.05, 0.2], colors_3, labels_3):
    sol = run({'kf1': val})
    current = sol.y[10] + 2 * sol.y[11]
    ax.plot(sol.t, current, color=col, linewidth=2.5, label=f'{lab} (kf1={val})')
ax.set_title('kf1 - Electrode Adsorption', fontsize=16, fontweight='bold')
ax.set_xlabel('Time', fontsize=14)
ax.set_ylabel('Current (ED + 2*ED2)', fontsize=14)
ax.legend(fontsize=11)
ax.tick_params(labelsize=12)
ax.grid(True, alpha=0.3)

plt.tight_layout(rect=[0, 0, 1, 0.92])
plt.savefig(os.path.join(OUT, 'slide_key_params.png'), dpi=200, bbox_inches='tight',
            facecolor='white')
plt.close()
print('  [OK] slide_key_params.png')


# =====================================================================
# 4. Six Easy Steps framework
# =====================================================================
print('[4] Six Easy Steps framework ...')
fig, ax = plt.subplots(figsize=(14, 5))
ax.set_xlim(-0.5, 14.5)
ax.set_ylim(-1, 4)
ax.set_aspect('equal')
ax.axis('off')

steps = [
    '1. List\nwhat\'s known',
    '2. Draw\ndiagram',
    '3. Formalize\nmath',
    '4. Investigate\nbehavior',
    '5. Fit to\ndata',
    '6. Predict',
]

box_w, box_h = 1.9, 1.6
gap = 0.45
x_start = 0.2

for i, label in enumerate(steps):
    x = x_start + i * (box_w + gap)
    # steps 1-4 highlighted, 5-6 gray
    if i < 4:
        fc = '#BBDEFB'
        ec = '#1565C0'
        tc = '#0D47A1'
    else:
        fc = '#E0E0E0'
        ec = '#9E9E9E'
        tc = '#757575'

    box = FancyBboxPatch((x, 1.0), box_w, box_h,
                          boxstyle='round,pad=0.15',
                          facecolor=fc, edgecolor=ec, linewidth=2.5)
    ax.add_patch(box)
    ax.text(x + box_w/2, 1.0 + box_h/2, label, fontsize=15,
            ha='center', va='center', fontweight='bold', color=tc)

    # arrow to next
    if i < len(steps) - 1:
        ax.annotate('', xy=(x + box_w + 0.05, 1.0 + box_h/2),
                     xytext=(x + box_w + gap - 0.05, 1.0 + box_h/2),
                     arrowprops=dict(arrowstyle='<-', color='#333333', lw=2.5))

# bracket under steps 1-4
x1 = x_start + 0.2
x4 = x_start + 3 * (box_w + gap) + box_w - 0.2
y_br = 0.6
ax.plot([x1, x1, x4, x4], [0.85, y_br, y_br, 0.85], 'k-', lw=2)
ax.text((x1 + x4) / 2, 0.1, 'This Presentation', fontsize=16,
        ha='center', va='center', fontweight='bold', color='#1565C0',
        bbox=dict(boxstyle='round,pad=0.3', facecolor='#E3F2FD', edgecolor='#1565C0'))

fig.suptitle('Six Easy Steps to Building a Mechanistic Model',
             fontsize=22, fontweight='bold', y=0.95)

plt.tight_layout(rect=[0, 0, 1, 0.9])
plt.savefig(os.path.join(OUT, 'slide_six_steps.png'), dpi=200, bbox_inches='tight',
            facecolor='white')
plt.close()
print('  [OK] slide_six_steps.png')

print('\nAll 4 extra figures generated.')
