import sys, os
sys.stdout.reconfigure(encoding='utf-8')

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import warnings
warnings.filterwarnings('ignore')

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'presentation_figures')
os.makedirs(OUT_DIR, exist_ok=True)
DPI = 200

plt.rcParams.update({
    'font.size': 14, 'axes.titlesize': 20, 'axes.labelsize': 16,
    'xtick.labelsize': 13, 'ytick.labelsize': 13, 'legend.fontsize': 13,
    'lines.linewidth': 2.5, 'lines.markersize': 10,
    'figure.facecolor': 'white', 'axes.facecolor': 'white',
    'axes.grid': True, 'grid.alpha': 0.3, 'font.family': 'sans-serif',
})

print('=' * 65)
print('  DOPAMINE FSCV MODEL -- GENERATING PRESENTATION FIGURES')
print('=' * 65)
print(f'  Output: {OUT_DIR}\n')

# =====================================================================
# SLIDE 1 -- KNOWN FACTS
# =====================================================================
print('[Step 1] Known biological facts ...')

fig, ax = plt.subplots(figsize=(14, 7))
ax.set_xlim(0, 10); ax.set_ylim(0, 7); ax.axis('off')

ax.text(5, 6.6, 'Step 1: Everything We Know', fontsize=26, fontweight='bold',
        ha='center', va='top', color='#1a237e')

left_box = FancyBboxPatch((0.3, 0.3), 4.4, 5.8, boxstyle="round,pad=0.15",
                           facecolor='#e3f2fd', edgecolor='#1565c0', linewidth=2)
ax.add_patch(left_box)
ax.text(2.5, 5.7, 'BIOLOGY', fontsize=22, fontweight='bold', ha='center',
        va='top', color='#1565c0')

bio = ['Vesicles store dopamine\n(~3000 molecules each)',
       'Action potential triggers\nCa2+ influx via VGCCs',
       'Ca2+ triggers vesicle fusion\nand DA release into cleft',
       'DAT reuptake recycles\ndopamine back to vesicles',
       'D1/D2 receptors bind DA\nat postsynaptic membrane']
for i, txt in enumerate(bio):
    y = 5.0 - i * 1.0
    ax.plot(0.7, y+0.05, 'o', color='#1565c0', markersize=8)
    ax.text(1.1, y, txt, fontsize=14, va='center', color='#212121')

right_box = FancyBboxPatch((5.3, 0.3), 4.4, 5.8, boxstyle="round,pad=0.15",
                            facecolor='#f3e5f5', edgecolor='#7b1fa2', linewidth=2)
ax.add_patch(right_box)
ax.text(7.5, 5.7, 'ELECTRODE DETECTION', fontsize=22, fontweight='bold',
        ha='center', va='top', color='#7b1fa2')

elec = ['Carbon-fiber / glassy carbon\nmicroelectrode arrays (MEAs)',
        'SWV: forward + backward\nvoltage pulses applied',
        'DA adsorbs to electrode\nsurface (Langmuir kinetics)',
        'Current proportional to\nadsorbed DA (ED + 2*ED2)',
        'Background subtraction\nisolates dopamine signal']
for i, txt in enumerate(elec):
    y = 5.0 - i * 1.0
    ax.plot(5.7, y+0.05, 'o', color='#7b1fa2', markersize=8)
    ax.text(6.1, y, txt, fontsize=14, va='center', color='#212121')

plt.tight_layout()
fig.savefig(os.path.join(OUT_DIR, 'slide1_known_facts.png'), dpi=DPI, bbox_inches='tight')
plt.close(fig)
print('  [OK] slide1_known_facts.png')


# =====================================================================
# SLIDE 2 -- PATHWAY DIAGRAM
# =====================================================================
print('[Step 2] Reaction pathway diagram ...')

fig, ax = plt.subplots(figsize=(16, 8))
ax.set_xlim(-0.5, 15.5); ax.set_ylim(-1.5, 7); ax.axis('off')
ax.text(7.5, 6.6, 'Step 2: Reaction Pathway (9 Reactions)',
        fontsize=26, fontweight='bold', ha='center', va='top', color='#1a237e')

def dbox(ax, x, y, w, h, text, color, tc='white', fs=14):
    box = FancyBboxPatch((x-w/2, y-h/2), w, h, boxstyle="round,pad=0.12",
                          facecolor=color, edgecolor='#333', linewidth=2)
    ax.add_patch(box)
    ax.text(x, y, text, fontsize=fs, fontweight='bold', ha='center', va='center', color=tc)

def darrow(ax, x1, y1, x2, y2, label='', color='#333'):
    ax.annotate('', xy=(x2,y2), xytext=(x1,y1),
                arrowprops=dict(arrowstyle='->', color=color, lw=2.5))
    if label:
        mx, my = (x1+x2)/2, (y1+y2)/2+0.25
        ax.text(mx, my, label, fontsize=12, ha='center', va='bottom',
                color=color, fontweight='bold',
                bbox=dict(facecolor='white', edgecolor='none', alpha=0.8, pad=1))

dbox(ax, 1.5, 4, 2.4, 1.0, 'Ca2+ out', '#1565c0')
dbox(ax, 5.0, 4, 2.4, 1.0, 'Ca2+ pre', '#1976d2')
dbox(ax, 8.5, 4, 2.4, 1.0, 'Vesicle\n(closed)', '#388e3c')
dbox(ax, 12.0, 4, 2.4, 1.0, 'Vesicle\n(open)', '#66bb6a')
darrow(ax, 2.7, 4, 3.8, 4, 'K2', '#1565c0')
darrow(ax, 6.2, 4, 7.3, 4, 'K3', '#2e7d32')
darrow(ax, 9.7, 4, 10.8, 4, '', '#2e7d32')

ax.text(1.5, 5.5, 'Source', fontsize=13, ha='center', color='#1565c0', fontstyle='italic')
darrow(ax, 1.5, 5.2, 1.5, 4.5, 'K7', '#1565c0')
ax.text(8.5, 5.5, 'Formation', fontsize=13, ha='center', color='#2e7d32', fontstyle='italic')
darrow(ax, 8.5, 5.2, 8.5, 4.5, 'K1', '#2e7d32')

dbox(ax, 12.0, 1.8, 2.8, 1.0, 'DA in cleft', '#e65100')
darrow(ax, 12.0, 3.5, 12.0, 2.3, 'K4', '#e65100')

ax.annotate('', xy=(9.0, 3.5), xytext=(10.6, 1.8),
            arrowprops=dict(arrowstyle='->', color='#2e7d32', lw=2.5, connectionstyle='arc3,rad=-0.3'))
ax.text(9.3, 2.3, 'K5\n(DAT)', fontsize=12, ha='center', color='#2e7d32', fontweight='bold')

dbox(ax, 8.5, 0, 2.6, 0.9, 'D1/D2\nReceptors', '#c62828', fs=13)
darrow(ax, 10.6, 1.5, 9.8, 0.5, 'K6', '#c62828')

dbox(ax, 12.0, -0.5, 1.6, 0.8, 'E\n(free)', '#6a1b9a', fs=12)
dbox(ax, 14.0, 0.5, 1.4, 0.8, 'ED', '#8e24aa', fs=13)
dbox(ax, 14.0, -0.5, 1.4, 0.8, 'ED2', '#ab47bc', fs=13)
darrow(ax, 12.8, -0.2, 13.3, 0.3, 'kf1', '#6a1b9a')
darrow(ax, 14.0, 0.1, 14.0, -0.1, 'kf2', '#6a1b9a')

ax.annotate('', xy=(12.9,-0.3), xytext=(13.2,0.1),
            arrowprops=dict(arrowstyle='->', color='#ce93d8', lw=1.5))
ax.text(12.5, -0.1, 'kr1', fontsize=10, color='#ce93d8')
ax.annotate('', xy=(14.3,0.0), xytext=(14.3,-0.2),
            arrowprops=dict(arrowstyle='->', color='#ce93d8', lw=1.5))
ax.text(14.5, -0.1, 'kr2', fontsize=10, color='#ce93d8')

ax.text(14.8, -1.0, 'Current ~ ED + 2*ED2', fontsize=14, fontweight='bold',
        ha='center', color='#4a148c',
        bbox=dict(facecolor='#f3e5f5', edgecolor='#4a148c', boxstyle='round,pad=0.3'))

for cx,cy,clr,lab in [(1,-1,'#1565c0','Calcium'),(3.5,-1,'#388e3c','Vesicles'),
                       (6,-1,'#e65100','Dopamine'),(8.5,-1,'#6a1b9a','Electrode')]:
    ax.add_patch(plt.Rectangle((cx-0.3,cy-0.2),0.6,0.4,facecolor=clr,edgecolor='none'))
    ax.text(cx+0.5, cy, lab, fontsize=13, va='center', color='#333')

plt.tight_layout()
fig.savefig(os.path.join(OUT_DIR, 'slide2_pathway_diagram.png'), dpi=DPI, bbox_inches='tight')
plt.close(fig)
print('  [OK] slide2_pathway_diagram.png')


# =====================================================================
# SLIDE 3 -- ODE SIMULATION
# =====================================================================
print('[Step 3] ODE simulation (rigorous model with proper units) ...')

K1,K2,K3,K4 = 5.0, 0.0002, 0.001, 100.0
K5,K6,K7 = 0.0008, 0.0004, 50.0
kf1,kr1,kf2,kr2 = 0.5, 0.0778, 0.1, 0.0076

def odes(t, y):
    V,Vo,Co,Cp,CaT,Dc,Dp,DAT,D12R,E,ED,ED2 = y
    r1=K1; r2=K2*Co*CaT; r3=K3*Cp*V; r4=K4*Vo; r5=K5*Dc*DAT; r6=K6*Dc*D12R
    r7=K7; r8f=kf1*E*Dc; r8r=kr1*ED; r9f=kf2*ED*Dc; r9r=kr2*ED2
    return [r1-r3+r5, r3-r4, r7-r2, r2, 0,
            r4-r5-r6-r8f+r8r-r9f+r9r, r6, 0, 0,
            -r8f+r8r, r8f-r8r-r9f+r9r, r9f-r9r]

y0 = [200, 0, 1200, 0.05, 50, 0, 0, 50, 50, 0.713, 0, 0]
sol = solve_ivp(odes, (0,2.0), y0, t_eval=np.linspace(0,2.0,2000), method='LSODA', rtol=1e-8, atol=1e-10)

alpha_nA = 3.7396
fig, axes = plt.subplots(2, 2, figsize=(14, 10))
fig.suptitle('Step 3: ODE Model Simulation (12 Species, Proper Units)', fontsize=24, fontweight='bold', color='#1a237e', y=0.98)

ax=axes[0,0]; ax.plot(sol.t,sol.y[0],color='#388e3c',label='V (closed)'); ax.plot(sol.t,sol.y[1],color='#66bb6a',label='V_open',ls='--')
ax.set_ylabel('Vesicle Count'); ax.set_title('Vesicle Dynamics',fontweight='bold'); ax.legend(fontsize=12)

ax=axes[0,1]; ax.plot(sol.t,sol.y[2],color='#1565c0',label='Ca_out (uM)'); ax.plot(sol.t,sol.y[3],color='#42a5f5',label='Ca_pre (uM)',ls='--')
ax.set_ylabel('Concentration (uM)'); ax.set_title('Calcium Dynamics',fontweight='bold'); ax.legend(fontsize=12)

ax=axes[1,0]; ax.plot(sol.t,sol.y[5],color='#e65100',label='D_cleft (uM)'); ax.plot(sol.t,sol.y[6],color='#ff9800',label='D_post (uM)',ls='--')
ax.set_xlabel('Time (seconds)'); ax.set_ylabel('Concentration (uM)'); ax.set_title('Dopamine in Cleft & Post',fontweight='bold'); ax.legend(fontsize=12)

ax=axes[1,1]; current_nA=(sol.y[10]+2*sol.y[11])*alpha_nA
ax.plot(sol.t,sol.y[9],color='#9e9e9e',label='E (free, pmol/cm2)'); ax.plot(sol.t,sol.y[10],color='#8e24aa',label='ED (pmol/cm2)')
ax.plot(sol.t,sol.y[11],color='#ce93d8',label='ED2 (pmol/cm2)',ls='--')
ax2_twin = ax.twinx()
ax2_twin.plot(sol.t,current_nA,color='#d32f2f',lw=3,label='Current (nA)')
ax2_twin.set_ylabel('Current (nA)', color='#d32f2f', fontsize=14)
ax2_twin.tick_params(axis='y', labelcolor='#d32f2f')
ax.set_xlabel('Time (seconds)'); ax.set_ylabel('Surface Coverage (pmol/cm2)'); ax.set_title('Electrode & Current Signal',fontweight='bold')
lines1, labels1 = ax.get_legend_handles_labels()
lines2, labels2 = ax2_twin.get_legend_handles_labels()
ax.legend(lines1+lines2, labels1+labels2, fontsize=10, loc='center right')

plt.subplots_adjust(hspace=0.38, wspace=0.3)
fig.savefig(os.path.join(OUT_DIR, 'slide3_ode_simulation.png'), dpi=DPI, bbox_inches='tight')
plt.close(fig)
print('  [OK] slide3_ode_simulation.png')


# =====================================================================
# SLIDE 4A -- PARAMETER SWEEP
# =====================================================================
print('[Step 4a] Parameter sensitivity sweep ...')

bp = {'K1':5.0,'K2':0.0002,'K3':0.001,'K4':100.0,'K5':0.0008,'K6':0.0004,'K7':50.0,'kf1':0.5,'kr1':0.0778}

def run_p(p):
    def f(t,y):
        V,Vo,Co,Cp,CaT,Dc,Dp,DAT,D12R,E,ED,ED2 = y
        return [p['K1']-p['K3']*Cp*V+p['K5']*Dc*DAT, p['K3']*Cp*V-p['K4']*Vo,
                p['K7']-p['K2']*Co*CaT, p['K2']*Co*CaT, 0,
                p['K4']*Vo-p['K5']*Dc*DAT-p['K6']*Dc*D12R-p.get('kf1',0.5)*E*Dc+p.get('kr1',0.0778)*ED-kf2*ED*Dc+kr2*ED2,
                p['K6']*Dc*D12R, 0, 0,
                -p.get('kf1',0.5)*E*Dc+p.get('kr1',0.0778)*ED,
                p.get('kf1',0.5)*E*Dc-p.get('kr1',0.0778)*ED-kf2*ED*Dc+kr2*ED2,
                kf2*ED*Dc-kr2*ED2]
    s = solve_ivp(f,(0,2.0),y0,t_eval=np.linspace(0,2.0,500),method='LSODA',rtol=1e-8,atol=1e-10)
    return np.max(s.y[5]), np.max(s.y[10]+2*s.y[11])

sr = {'K1':(1.0,20.0),'K2':(0.00005,0.001),'K3':(0.0002,0.005),'K4':(20.0,500.0),
      'K5':(0.0002,0.004),'K6':(0.0001,0.002),'K7':(10.0,200.0),'kf1':(0.1,2.0),'kr1':(0.01,0.3)}

fig, axes = plt.subplots(3, 3, figsize=(18, 14))
fig.suptitle('Step 4A: Parameter Sensitivity (9 Rate Constants)', fontsize=24, fontweight='bold', color='#1a237e', y=0.98)

for idx, pn in enumerate(sr.keys()):
    r,c = divmod(idx,3); ax=axes[r,c]
    lo,hi = sr[pn]; vals = np.linspace(lo,hi,20)
    pd_arr, pc_arr = [], []
    for v in vals:
        p=bp.copy(); p[pn]=v; pd,pc=run_p(p); pd_arr.append(pd); pc_arr.append(pc)
    ax.plot(vals,pd_arr,'o-',color='#1565c0',ms=5,lw=2,label='Peak [DA]')
    ax.set_xlabel(pn,fontsize=15,fontweight='bold'); ax.set_ylabel('Peak D_cleft',color='#1565c0',fontsize=13)
    ax.tick_params(axis='y',labelcolor='#1565c0')
    ax2=ax.twinx(); ax2.plot(vals,pc_arr,'s-',color='#c62828',ms=5,lw=2,label='Peak Current')
    ax2.set_ylabel('Peak Current',color='#c62828',fontsize=13); ax2.tick_params(axis='y',labelcolor='#c62828')
    ax.axvline(bp[pn],color='gray',ls=':',lw=1.5,alpha=0.7)
    if idx==0:
        l1,lb1=ax.get_legend_handles_labels(); l2,lb2=ax2.get_legend_handles_labels()
        ax.legend(l1+l2,lb1+lb2,fontsize=10,loc='upper left')

plt.subplots_adjust(hspace=0.45, wspace=0.55)
fig.savefig(os.path.join(OUT_DIR, 'slide4a_parameter_sweep.png'), dpi=DPI, bbox_inches='tight')
plt.close(fig)
print('  [OK] slide4a_parameter_sweep.png')


# =====================================================================
# SLIDE 4B -- EXPERIMENTAL SWV DATA
# =====================================================================
print('[Step 4b] Loading experimental SWV data ...')

DDIR = r"C:\Users\sigde\Documents\Research\LAB\Ashmita project\Dopamine data\Dopamine data\JULY 8 SENSING HYBRID (6-25)"
fmap = {0:"MEA 2 EL 8 PBS.txt",50:"MEA 2 EL 8  50 NM.txt",100:"MEA 2 EL 8  100 NM.txt",
        250:"MEA 2 EL 8  250 NM.txt",500:"MEA 2 EL 8  500 NM.txt",1000:"MEA 2 EL 8  1000 NM.txt"}

def load_swv(fp):
    pot,di,fi,bi = [],[],[],[]
    with open(fp,'r') as f:
        hdr=True
        for line in f:
            line=line.strip()
            if not line: continue
            if 'Potential' in line:
                if hdr: hdr=False; continue
                else: break
            parts=line.split('\t')
            if len(parts)>=5:
                pot.append(float(parts[0])); di.append(float(parts[1]))
                fi.append(float(parts[3])); bi.append(float(parts[4]))
    return {'potential':np.array(pot),'delta_current':np.array(di),
            'forward_current':np.array(fi),'backward_current':np.array(bi)}

swv = {}
for conc,fn in fmap.items():
    swv[conc] = load_swv(os.path.join(DDIR, fn))
pbs = swv[0]['delta_current']

CC = {0:'#757575',50:'#2196F3',100:'#4CAF50',250:'#FF9800',500:'#F44336',1000:'#9C27B0'}

fig,(ax1,ax2) = plt.subplots(1,2,figsize=(16,6))
fig.suptitle('Step 4B: Experimental SWV Data (MEA 2, EL 8, Hybrid Electrode)',
             fontsize=22, fontweight='bold', color='#1a237e', y=1.0)

for conc in sorted(swv.keys()):
    d=swv[conc]; lab='PBS' if conc==0 else f'{conc} nM'
    ax1.plot(d['potential'],d['delta_current']*1e9,color=CC[conc],label=lab,lw=2.5)
ax1.set_xlabel('Potential (V vs Ag/AgCl)'); ax1.set_ylabel('dI (nA)')
ax1.set_title('Raw SWV Signal',fontweight='bold'); ax1.legend(fontsize=12)

for conc in sorted(swv.keys()):
    if conc==0: continue
    d=swv[conc]; sub=d['delta_current']-pbs
    ax2.plot(d['potential'],sub*1e9,color=CC[conc],label=f'{conc} nM',lw=2.5)
ax2.axhline(0,color='gray',ls=':',lw=1)
ax2.set_xlabel('Potential (V vs Ag/AgCl)'); ax2.set_ylabel('dI - PBS (nA)')
ax2.set_title('Background-Subtracted (PBS Removed)',fontweight='bold'); ax2.legend(fontsize=12)

plt.subplots_adjust(wspace=0.3)
fig.savefig(os.path.join(OUT_DIR, 'slide4b_swv_data.png'), dpi=DPI, bbox_inches='tight')
plt.close(fig)
print('  [OK] slide4b_swv_data.png')


# =====================================================================
# SLIDE 4C -- CALIBRATION + MODEL VALIDATION
# =====================================================================
print('[Step 4c] Calibration + model validation ...')

concs_arr, peaks_arr = [], []
for conc in sorted(swv.keys()):
    if conc==0: continue
    d=swv[conc]; sub=d['delta_current']-pbs
    concs_arr.append(conc); peaks_arr.append(np.max(sub))
concs_arr = np.array(concs_arr, dtype=float)
peaks_nA = np.array(peaks_arr) * 1e9

slope,intercept = np.polyfit(concs_arr, peaks_nA, 1)
y_lin = slope*concs_arr+intercept
ss_res = np.sum((peaks_nA-y_lin)**2)
ss_tot = np.sum((peaks_nA-np.mean(peaks_nA))**2)
r2_lin = 1 - ss_res/ss_tot

def langmuir(c,Imax,Kd): return Imax*c/(c+Kd)
popt,_ = curve_fit(langmuir, concs_arr, peaks_nA, p0=[8.0,100.0])
Imax_fit,Kd_fit = popt
y_lang = langmuir(concs_arr,*popt)
r2_lang = 1 - np.sum((peaks_nA-y_lang)**2)/ss_tot

# Full 2-site model (matches ODE electrode Eqs 8-9)
def model_2site(C_nM, E_total, Kd1_nM, Kd2_nM, alpha_nA):
    ED = E_total * C_nM / (C_nM + Kd1_nM)
    ED2 = ED * C_nM / (C_nM + Kd2_nM)
    return alpha_nA * (ED + 2 * ED2)

popt2, _ = curve_fit(model_2site, concs_arr, peaks_nA,
                     p0=[1.0, 150.0, 500.0, 5.0],
                     bounds=([0.01, 1, 10, 0.01], [100, 5000, 50000, 100]))
E_fit, Kd1_fit2, Kd2_fit2, alpha_fit2 = popt2
y_2site = model_2site(concs_arr, *popt2)
r2_2site = 1 - np.sum((peaks_nA - y_2site)**2) / ss_tot

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
fig.suptitle('Step 4C: Model Validation Against Experimental Data',
             fontsize=22, fontweight='bold', color='#1a237e', y=1.0)

fx = np.linspace(0, 1500, 200)
ax1.plot(concs_arr, peaks_nA, 'ko', ms=12, zorder=5, label='Experimental')
ax1.plot(fx, slope*fx+intercept, '--', color='#4CAF50', lw=2, label=f'Linear (R2 = {r2_lin:.3f})')
ax1.plot(fx, langmuir(fx, *popt), '-', color='#42a5f5', lw=2.5, label=f'1-site Langmuir (R2 = {r2_lang:.3f})')
ax1.plot(fx, model_2site(fx, *popt2), '-', color='#d32f2f', lw=3, label=f'2-site Model (R2 = {r2_2site:.3f})')
ax1.set_xlabel('[Dopamine] (nM)', fontsize=14); ax1.set_ylabel('Peak dI - PBS (nA)', fontsize=14)
ax1.set_title('Calibration: Three Fit Models Compared', fontweight='bold', fontsize=15); ax1.legend(fontsize=12)
ax1.tick_params(labelsize=12)

# Panel 2: Residuals + fit parameters
ax2.bar(concs_arr - 30, peaks_nA - y_lin, 30, color='#4CAF50', alpha=0.6, label='Linear')
ax2.bar(concs_arr, peaks_nA - langmuir(concs_arr, *popt), 30, color='#42a5f5', alpha=0.6, label='1-site Langmuir')
ax2.bar(concs_arr + 30, peaks_nA - y_2site, 30, color='#d32f2f', alpha=0.6, label='2-site Model')
ax2.axhline(0, color='k', lw=0.5)
ax2.set_xlabel('[Dopamine] (nM)', fontsize=14); ax2.set_ylabel('Residual (nA)', fontsize=14)
ax2.set_title('Fit Residuals', fontweight='bold', fontsize=15); ax2.legend(fontsize=12)
ax2.tick_params(labelsize=12)
ax2.text(0.02, 0.98, f'2-site Model (Eqs 8-9):\n  Kd1 = {Kd1_fit2:.0f} nM\n  Kd2 = {Kd2_fit2:.0f} nM\n  R2 = {r2_2site:.3f}\n  = BEST FIT',
         transform=ax2.transAxes, fontsize=13, va='top', fontweight='bold',
         bbox=dict(facecolor='#ffebee', edgecolor='#d32f2f', boxstyle='round,pad=0.4', alpha=0.9))

plt.subplots_adjust(wspace=0.3)
fig.savefig(os.path.join(OUT_DIR, 'slide4c_calibration_validation.png'), dpi=DPI, bbox_inches='tight')
plt.close(fig)
print('  [OK] slide4c_calibration_validation.png')

# Summary
print(f'\n  Calibration results:')
print(f'    Linear  R2 = {r2_lin:.4f},  Sensitivity = {slope*1000:.2f} nA/uM')
print(f'    Langmuir R2 = {r2_lang:.4f},  Imax = {Imax_fit:.2f} nA, Kd = {Kd_fit:.0f} nM')
for c,pk in zip(concs_arr,peaks_nA):
    print(f'    {int(c):>5d} nM:  peak = {pk:.3f} nA')

print(f'\n{"="*65}')
print('  ALL FIGURES GENERATED SUCCESSFULLY')
print(f'{"="*65}')
print(f'  Files in {OUT_DIR}:')
for fn in sorted(os.listdir(OUT_DIR)):
    if fn.endswith('.png'):
        sz = os.path.getsize(os.path.join(OUT_DIR, fn))
        print(f'    {fn:<45s} ({sz//1024} KB)')
