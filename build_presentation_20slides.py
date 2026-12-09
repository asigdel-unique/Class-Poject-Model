"""
Build 20-slide professional presentation for dopamine FSCV model.
Clean white/navy academic style matching University of Arkansas reference.
"""
import sys
sys.stdout.reconfigure(encoding='utf-8')

from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE
import os

prs = Presentation()
prs.slide_width = Inches(13.333)
prs.slide_height = Inches(7.5)

NAVY = RGBColor(0x1B, 0x2A, 0x4A)
DARK = RGBColor(0x2D, 0x2D, 0x2D)
GRAY = RGBColor(0x55, 0x55, 0x55)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
GOLD = RGBColor(0xC8, 0x96, 0x2E)
LIGHT_BG = RGBColor(0xF5, 0xF5, 0xF0)
ACCENT_BLUE = RGBColor(0x2A, 0x78, 0xD6)

FIG_DIR = r'C:\Users\sigde\presentation_figures'


def set_white_bg(slide):
    bg = slide.background
    fill = bg.fill
    fill.solid()
    fill.fore_color.rgb = WHITE


def add_accent_bar(slide):
    bar = slide.shapes.add_shape(
        MSO_SHAPE.RECTANGLE,
        Inches(0), Inches(7.1),
        Inches(13.333), Inches(0.4))
    bar.fill.solid()
    bar.fill.fore_color.rgb = NAVY
    bar.line.fill.background()


def add_top_line(slide):
    line = slide.shapes.add_shape(
        MSO_SHAPE.RECTANGLE,
        Inches(0.5), Inches(1.15),
        Inches(12.3), Inches(0.03))
    line.fill.solid()
    line.fill.fore_color.rgb = GOLD
    line.line.fill.background()


def add_slide_number(slide, num):
    txBox = slide.shapes.add_textbox(
        Inches(12.5), Inches(7.15), Inches(0.7), Inches(0.3))
    tf = txBox.text_frame
    p = tf.paragraphs[0]
    p.alignment = PP_ALIGN.RIGHT
    run = p.add_run()
    run.text = str(num)
    run.font.size = Pt(11)
    run.font.color.rgb = WHITE
    run.font.name = 'Times New Roman'


def add_title(slide, text, size=32):
    txBox = slide.shapes.add_textbox(
        Inches(0.6), Inches(0.3), Inches(12.1), Inches(0.9))
    tf = txBox.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    run = p.add_run()
    run.text = text
    run.font.size = Pt(size)
    run.font.bold = True
    run.font.color.rgb = NAVY
    run.font.name = 'Times New Roman'


def add_body_text(slide, text, left=0.7, top=1.4, width=5.5, height=5.5, size=17):
    txBox = slide.shapes.add_textbox(
        Inches(left), Inches(top), Inches(width), Inches(height))
    tf = txBox.text_frame
    tf.word_wrap = True

    lines = text.strip().split('\n')
    for i, line in enumerate(lines):
        if i == 0:
            p = tf.paragraphs[0]
        else:
            p = tf.add_paragraph()

        line = line.strip()
        if not line:
            p.space_after = Pt(6)
            continue

        is_bullet = line.startswith('- ') or line.startswith('* ')
        is_header = line.startswith('## ')

        if is_bullet:
            line = line[2:]
            p.level = 0
            p.space_before = Pt(4)
            p.space_after = Pt(4)
            run = p.add_run()
            run.text = '  \u2022  ' + line
            run.font.size = Pt(size)
            run.font.color.rgb = DARK
            run.font.name = 'Times New Roman'
        elif is_header:
            line = line[3:]
            run = p.add_run()
            run.text = line
            run.font.size = Pt(size + 3)
            run.font.bold = True
            run.font.color.rgb = NAVY
            run.font.name = 'Times New Roman'
            p.space_before = Pt(12)
            p.space_after = Pt(4)
        else:
            run = p.add_run()
            run.text = line
            run.font.size = Pt(size)
            run.font.color.rgb = DARK
            run.font.name = 'Times New Roman'
            p.space_before = Pt(2)
            p.space_after = Pt(2)


def add_image(slide, filename, left=0.5, top=1.5, width=12.3, height=5.5):
    path = os.path.join(FIG_DIR, filename)
    if os.path.exists(path):
        slide.shapes.add_picture(path, Inches(left), Inches(top),
                                 Inches(width), Inches(height))
        return True
    else:
        print(f'    WARNING: {filename} not found')
        return False


def make_slide(num):
    slide = prs.slides.add_slide(prs.slide_layouts[6])  # blank
    set_white_bg(slide)
    add_accent_bar(slide)
    add_slide_number(slide, num)
    return slide


# =====================================================================
# SLIDE 1 - Title
# =====================================================================
s = make_slide('')
txBox = s.shapes.add_textbox(Inches(1), Inches(1.5), Inches(11.3), Inches(1.5))
tf = txBox.text_frame; tf.word_wrap = True
p = tf.paragraphs[0]; p.alignment = PP_ALIGN.CENTER
run = p.add_run()
run.text = 'Mechanistic Modeling of Dopamine\nNeurotransmission and Electrochemical Detection'
run.font.size = Pt(38); run.font.bold = True
run.font.color.rgb = NAVY; run.font.name = 'Times New Roman'

txBox2 = s.shapes.add_textbox(Inches(1), Inches(3.5), Inches(11.3), Inches(1))
tf2 = txBox2.text_frame; tf2.word_wrap = True
p2 = tf2.paragraphs[0]; p2.alignment = PP_ALIGN.CENTER
run2 = p2.add_run()
run2.text = 'Steps 1\u20134 of the Six Easy Steps Framework'
run2.font.size = Pt(22); run2.font.color.rgb = GRAY
run2.font.name = 'Times New Roman'

txBox3 = s.shapes.add_textbox(Inches(1), Inches(5.0), Inches(11.3), Inches(1.5))
tf3 = txBox3.text_frame; tf3.word_wrap = True
p3 = tf3.paragraphs[0]; p3.alignment = PP_ALIGN.CENTER
run3 = p3.add_run()
run3.text = 'Ashok Sigdel\nLouisiana Tech University'
run3.font.size = Pt(20); run3.font.color.rgb = DARK
run3.font.name = 'Times New Roman'

line = s.shapes.add_shape(MSO_SHAPE.RECTANGLE,
    Inches(4), Inches(4.7), Inches(5.3), Inches(0.03))
line.fill.solid(); line.fill.fore_color.rgb = GOLD
line.line.fill.background()

print('  Slide 1: Title')

# =====================================================================
# SLIDE 2 - Outline
# =====================================================================
s = make_slide(2)
add_title(s, 'Presentation Outline')
add_top_line(s)
add_body_text(s, """
## Background (Slides 3-8)
- Why model dopamine? Clinical motivation
- Dopamine neurotransmission biology
- Electrochemical detection methods (SWV)
- Our electrode technology

## Modeling Framework (Slide 9)
- The Six Easy Steps approach

## Step 1: What We Know (Slide 10)

## Step 2: Systems Diagram (Slides 11-12)
- Pathway diagram and 9 reactions

## Step 3: Mathematical Formalization (Slides 13-14)
- ODE system and simulation

## Step 4: Investigate Behavior (Slides 15-18)
- Parameter sensitivity, experimental data, model validation

## Conclusions (Slides 19-20)
""", left=1.5, top=1.4, width=10, height=5.5, size=17)
print('  Slide 2: Outline')

# =====================================================================
# SLIDE 3 - Why Model Dopamine?
# =====================================================================
s = make_slide(3)
add_title(s, 'Why Model Dopamine?')
add_top_line(s)
add_body_text(s, """
- Dopamine is critical for movement, reward, motivation, and cognition

- Parkinson's disease: progressive loss of dopamine neurons in the substantia nigra affects 10 million people worldwide

- Understanding dopamine dynamics requires quantitative models that connect biology to what electrodes actually measure

- Clinical need: predict how drugs (L-DOPA, DAT inhibitors) affect dopamine signaling

- Our goal: build a mechanistic model from first principles (notebook equations) and validate it with real experimental electrode data
""", left=0.7, top=1.4, width=11.5, height=5.5, size=19)
print('  Slide 3: Why Model Dopamine')

# =====================================================================
# SLIDE 4 - Dopamine in the Brain
# =====================================================================
s = make_slide(4)
add_title(s, 'Dopamine in the Brain')
add_top_line(s)
add_body_text(s, """
- Dopamine (DA) is a catecholamine neurotransmitter

- Produced in the ventral tegmental area (VTA) and substantia nigra (SNc)

- Four major dopamine pathways:
- Nigrostriatal: motor control (Parkinson's)
- Mesolimbic: reward and motivation
- Mesocortical: cognition and working memory
- Tuberoinfundibular: hormone regulation

- DA acts through G-protein coupled receptors:
- D1-like (D1, D5): excitatory, activate adenylyl cyclase
- D2-like (D2, D3, D4): inhibitory, reduce cAMP

- Dysfunction linked to Parkinson's, schizophrenia, addiction, ADHD
""", left=0.7, top=1.4, width=11.5, height=5.5, size=17)
print('  Slide 4: Dopamine in the Brain')

# =====================================================================
# SLIDE 5 - The Synapse
# =====================================================================
s = make_slide(5)
add_title(s, 'The Dopamine Synapse')
add_top_line(s)
add_body_text(s, """
How neurons communicate:

- Vesicles store ~3,000 DA molecules each

- Action potential opens voltage-gated
  Ca2+ channels

- Ca2+ influx triggers vesicle fusion
  (exocytosis)

- DA released into the synaptic cleft
  (~20 nm gap)

- DA binds D1/D2 receptors on
  postsynaptic neuron

- DAT (dopamine transporter) recycles
  DA back to presynaptic terminal
""", left=0.7, top=1.4, width=5.5, height=5.0, size=17)
add_image(s, 'slide_synapse_diagram.png', left=6.5, top=1.3, width=6.3, height=5.5)
print('  Slide 5: The Synapse')

# =====================================================================
# SLIDE 6 - DAT Reuptake & Receptors
# =====================================================================
s = make_slide(6)
add_title(s, 'DAT Reuptake and D1/D2 Receptors')
add_top_line(s)
add_body_text(s, """
## DAT (Dopamine Transporter)
- Membrane protein that pumps DA from cleft back to presynaptic terminal
- Primary mechanism for terminating DA signaling
- Target of cocaine, amphetamine, methylphenidate (Ritalin)
- Michaelis-Menten kinetics: Vmax ~ 4 uM/s, Km ~ 0.2 uM

## D1 and D2 Receptors
- D1: activates direct pathway (promotes movement)
- D2: activates indirect pathway (inhibits movement)
- Balance between D1 and D2 signaling is critical
- D2 autoreceptors on presynaptic terminal provide negative feedback

## In our model:
- K5 controls DAT reuptake rate
- K6 controls D1/D2 receptor binding
- Both are catalytic (DAT and D12R are not consumed)
""", left=0.7, top=1.4, width=11.5, height=5.5, size=16)
print('  Slide 6: DAT & Receptors')

# =====================================================================
# SLIDE 7 - Measuring DA: Voltammetry
# =====================================================================
s = make_slide(7)
add_title(s, 'Measuring Dopamine: Square Wave Voltammetry')
add_top_line(s)
add_body_text(s, """
- SWV applies staircase voltage with
  forward/backward pulses

- DA oxidizes at characteristic potential:
  DA --> DAQ + 2H+ + 2e-

- Difference current (dI = I_fwd - I_bwd)
  produces a peak at the redox potential

- Advantages over FSCV:
  - Better sensitivity at low [DA]
  - Reduced background charging current
  - Works well with glassy carbon MEAs
""", left=0.5, top=1.4, width=5.8, height=5.0, size=16)
add_image(s, 'slide_voltammetry_explained.png', left=6.5, top=1.5, width=6.5, height=5.0)
print('  Slide 7: Voltammetry Explained')

# =====================================================================
# SLIDE 8 - Our Electrode
# =====================================================================
s = make_slide(8)
add_title(s, 'Our Electrode: Hybrid CNT/GC Microelectrode Array')
add_top_line(s)
add_body_text(s, """
## Castagnola Lab - Louisiana Tech University

- Glassy carbon (GC) microelectrode arrays (MEAs) on silicon wafer
- Carbon nanotube (CNT) reinforcement for mechanical stability
- PEDOT:PSS hybrid coating enhances electrochemical sensitivity

## Key Properties:
- 8-electrode array for simultaneous multi-site recording
- Electrode diameter: ~30 um (comparable to single neurons)
- SWV detection: 50 nM to 1000 nM dopamine range
- Background subtraction isolates DA-specific signal

## Experimental Data Used in This Work:
- MEA 2, Electrode 8 (hybrid coating)
- SWV at PBS, 50, 100, 250, 500, 1000 nM dopamine
- DA oxidation peak observed at ~-0.19 V vs Ag/AgCl
""", left=0.7, top=1.4, width=11.5, height=5.5, size=16)
print('  Slide 8: Our Electrode')

# =====================================================================
# SLIDE 9 - Six Easy Steps
# =====================================================================
s = make_slide(9)
add_title(s, 'The Six Easy Steps Framework')
add_top_line(s)
add_image(s, 'slide_six_steps.png', left=0.5, top=1.5, width=12.3, height=4.5)
add_body_text(s, """
We cover Steps 1-4 in this presentation: from listing biological facts to validating the model with real experimental SWV data.
""", left=1, top=6.2, width=11, height=0.8, size=16)
print('  Slide 9: Six Steps Framework')

# =====================================================================
# SLIDE 10 - Step 1: What We Know
# =====================================================================
s = make_slide(10)
add_title(s, 'Step 1: What We Know About the System')
add_top_line(s)
add_image(s, 'slide1_known_facts.png', left=0.3, top=1.4, width=12.7, height=5.5)
print('  Slide 10: Step 1 Known Facts')

# =====================================================================
# SLIDE 11 - Step 2: Systems Diagram
# =====================================================================
s = make_slide(11)
add_title(s, 'Step 2: Mapping the Reaction Pathway')
add_top_line(s)
add_image(s, 'slide2_pathway_diagram.png', left=0.3, top=1.4, width=12.7, height=5.5)
print('  Slide 11: Step 2 Pathway')

# =====================================================================
# SLIDE 12 - Step 2: The 9 Reactions listed
# =====================================================================
s = make_slide(12)
add_title(s, 'Step 2: The 9 Reactions and 12 Species')
add_top_line(s)
add_body_text(s, """
## Biological Reactions (K1 - K7):
- K1: null --> V  (5.0 vesicles/s)
- K2: Ca_out + CaT --> Ca_pre + CaT  (0.0002)
- K3: Ca_pre + V --> Ca_pre + V_open  (0.001)
- K4: V_open --> D_cleft  (100 /s, fast exocytosis)
- K5: D_cleft + DAT --> V + DAT  (0.0008)
- K6: D_cleft + D12R --> D_post + D12R  (0.0004)
- K7: null --> Ca_out  (50 uM/s)
""", left=0.5, top=1.3, width=6.0, height=5.0, size=15)

add_body_text(s, """
## Electrode Reactions (Eqs 8-9):
- Eq 8: E + D_cleft <--> ED
  kf1=0.5, kr1=0.078  (Kd1=156 nM)
- Eq 9: ED + D_cleft <--> ED2
  kf2=0.1, kr2=0.008  (Kd2=76 nM)

## 12 Species (with units):
- V, V_open (count), Ca_out, Ca_pre (uM)
- D_cleft, D_post (uM), CaT, DAT, D12R
- E, ED, ED2 (pmol/cm2)

CaT, DAT, D12R are catalysts
Time unit: seconds

11 rate constants, all with proper units
""", left=6.5, top=1.3, width=6.0, height=5.0, size=15)
print('  Slide 12: 9 Reactions Listed')

# =====================================================================
# SLIDE 13 - Step 3: ODE System
# =====================================================================
s = make_slide(13)
add_title(s, 'Step 3: Mathematical Formalization (ODEs)')
add_top_line(s)
add_body_text(s, """
## Mass-Action Kinetics ODEs:

dV/dt = K1 - K3*Ca_pre*V + K5*D_cleft*DAT

dV_open/dt = K3*Ca_pre*V - K4*V_open

dCa_out/dt = K7 - K2*Ca_out*CaT

dD_cleft/dt = K4*V_open - K5*D*DAT
  - K6*D*D12R - kf1*E*D + kr1*ED
  - kf2*ED*D + kr2*ED2

dE/dt = -kf1*E*D_cleft + kr1*ED

dED/dt = kf1*E*D - kr1*ED
  - kf2*ED*D + kr2*ED2

dED2/dt = kf2*ED*D - kr2*ED2
""", left=0.5, top=1.3, width=6.0, height=5.0, size=16)

add_body_text(s, """
## Measured Signal (calibrated):

I(nA) = alpha * (ED + 2*ED2)

alpha = 3.74 nA per coverage unit
(from n*F*A*Gamma, fit to data)


## Solution Method:

- scipy.integrate.solve_ivp
- LSODA adaptive solver
- rtol = 1e-8, atol = 1e-10
- Time span: 0 to 2.0 seconds

Concentrations in uM, electrode
coverage in pmol/cm2
""", left=6.5, top=1.3, width=6.0, height=5.0, size=16)
print('  Slide 13: ODEs')

# =====================================================================
# SLIDE 14 - Step 3: Simulation Results
# =====================================================================
s = make_slide(14)
add_title(s, 'Step 3: Simulation Results')
add_top_line(s)
add_image(s, 'slide3_ode_simulation.png', left=0.3, top=1.4, width=12.7, height=5.5)
print('  Slide 14: Simulation Results')

# =====================================================================
# SLIDE 15 - Step 4: Parameter Sensitivity
# =====================================================================
s = make_slide(15)
add_title(s, 'Step 4: Parameter Sensitivity Analysis')
add_top_line(s)
add_image(s, 'slide4a_parameter_sweep.png', left=0.3, top=1.4, width=12.7, height=5.5)
print('  Slide 15: Parameter Sweep')

# =====================================================================
# SLIDE 16 - Step 4: Key Parameters Deep Dive
# =====================================================================
s = make_slide(16)
add_title(s, 'Key Parameters: Release, Reuptake, and Electrode')
add_top_line(s)
add_body_text(s, """
- K4 (release rate): controls how much DA enters the cleft
- K5 (DAT reuptake): controls how fast DA is cleared
- kf1 (electrode adsorption): controls the measured current signal
""", left=0.5, top=1.3, width=12, height=1.0, size=16)
add_image(s, 'slide_key_params.png', left=0.3, top=2.5, width=12.7, height=4.5)
print('  Slide 16: Key Params Deep Dive')

# =====================================================================
# SLIDE 17 - Step 4: Experimental SWV Data
# =====================================================================
s = make_slide(17)
add_title(s, 'Experimental SWV Data - MEA 2, Electrode 8')
add_top_line(s)
add_image(s, 'slide4b_swv_data.png', left=0.3, top=1.4, width=12.7, height=5.5)
print('  Slide 17: SWV Data')

# =====================================================================
# SLIDE 18 - Step 4: Calibration & Validation
# =====================================================================
s = make_slide(18)
add_title(s, 'Model Validation: 2-Site Model Fits the Data (R2 = 0.87)')
add_top_line(s)
add_image(s, 'slide4c_calibration_validation.png', left=0.3, top=1.4, width=12.7, height=5.5)
print('  Slide 18: Calibration & Validation')

# =====================================================================
# SLIDE 19 - Conclusions
# =====================================================================
s = make_slide(19)
add_title(s, 'Conclusions')
add_top_line(s)
add_body_text(s, """
## Model Development:
- Built a rigorous ODE model with proper units (uM, seconds, pmol/cm2)
- 12 species, 11 rate constants, 9 reactions from Ca2+ entry to electrode detection
- Calibration factor alpha = 3.74 nA converts surface coverage to current (nA)

## Parameter Sensitivity:
- K4 (release rate) and K5 (DAT reuptake) dominate cleft DA dynamics
- kf1 (electrode adsorption) directly controls the measured current signal

## Experimental Validation:
- SWV data from hybrid CNT/GC MEA at 50-1000 nM dopamine
- 2-site model (Eqs 8-9): R2 = 0.872 (best fit)
- Fitted Kd1 = 156 nM, Kd2 = 76 nM from curve_fit
- Linear fit R2 = 0.577 (data is nonlinear -- Langmuir saturation)

## Future Directions:
- Fit model rate constants to in-vivo FSCV data
- Extend to serotonin (5-HT) and norepinephrine (NE)
- Couple with ML classification for real-time neurotransmitter ID
""", left=0.7, top=1.4, width=11.5, height=5.5, size=16)
print('  Slide 19: Conclusions')

# =====================================================================
# SLIDE 20 - Acknowledgments
# =====================================================================
s = make_slide(20)
add_title(s, 'Acknowledgments & References')
add_top_line(s)
add_body_text(s, """
## Castagnola Lab
- Louisiana Tech University, Biomedical Engineering
- MEA fabrication and SWV data collection

## Computational Tools
- Python: scipy (solve_ivp), numpy, matplotlib
- Mass-action kinetics ODE framework
- Langmuir adsorption isotherm for model validation

## Modeling Framework
- "Six Easy Steps to Building a Mechanistic Model"
- Steps 1-4 demonstrated in this presentation

## References
- Venton & Cao (2020). Fundamentals of FSCV. Analyst, 145, 1158-1168
- Castagnola et al. Glassy carbon microelectrode arrays for neurotransmitter detection
- Keener & Sneyd, Mathematical Physiology (ODE modeling framework)


Thank you!
""", left=0.7, top=1.4, width=11.5, height=5.5, size=17)
print('  Slide 20: Acknowledgments')

# =====================================================================
# SAVE
# =====================================================================
out_path = r'C:\Users\sigde\Dopamine_FSCV_Presentation_FINAL.pptx'
try:
    prs.save(out_path)
    print(f'\nSaved: {out_path}')
except PermissionError:
    out_path = r'C:\Users\sigde\Dopamine_FSCV_Presentation_v3.pptx'
    prs.save(out_path)
    print(f'\nSaved (alt name): {out_path}')

print(f'Total slides: {len(prs.slides)}')
print('Done!')
