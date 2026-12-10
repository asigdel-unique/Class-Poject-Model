"""
Build 20-slide PowerPoint for BMEG 5700V final presentation.
Dopamine Model v2 — Biologically Corrected.

Uses python-pptx to generate slides with figures from figures_v2/.
"""
import sys
sys.stdout.reconfigure(encoding='utf-8')

from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE
import os

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(SCRIPT_DIR, 'figures_v2')
OUT_FILE = os.path.join(SCRIPT_DIR, 'Dopamine_Model_v2_Presentation.pptx')

# Colors
NAVY = RGBColor(0x1A, 0x23, 0x7E)
DARK_BLUE = RGBColor(0x1B, 0x2A, 0x4A)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
LIGHT_GRAY = RGBColor(0xF0, 0xF0, 0xF0)
ORANGE = RGBColor(0xE6, 0x51, 0x00)
GREEN = RGBColor(0x2E, 0x7D, 0x32)
RED = RGBColor(0xC6, 0x28, 0x28)
BLACK = RGBColor(0x00, 0x00, 0x00)
ACCENT_BLUE = RGBColor(0x15, 0x65, 0xC0)
BG_GRADIENT_TOP = RGBColor(0xF5, 0xF7, 0xFA)


def add_background(slide, color=LIGHT_GRAY):
    bg = slide.background
    fill = bg.fill
    fill.solid()
    fill.fore_color.rgb = color


def add_title_bar(slide, title_text, subtitle_text=None):
    left, top, width, height = Inches(0), Inches(0), Inches(13.333), Inches(1.1)
    shape = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, left, top, width, height)
    shape.fill.solid()
    shape.fill.fore_color.rgb = DARK_BLUE
    shape.line.fill.background()

    tf = shape.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = title_text
    p.font.size = Pt(28)
    p.font.bold = True
    p.font.color.rgb = WHITE
    p.alignment = PP_ALIGN.LEFT
    tf.margin_left = Inches(0.5)
    tf.margin_top = Inches(0.15)

    if subtitle_text:
        p2 = tf.add_paragraph()
        p2.text = subtitle_text
        p2.font.size = Pt(14)
        p2.font.color.rgb = RGBColor(0xBB, 0xDE, 0xFB)
        p2.alignment = PP_ALIGN.LEFT


def add_text_box(slide, left, top, width, height, text, font_size=16,
                 bold=False, color=BLACK, alignment=PP_ALIGN.LEFT, line_spacing=1.3):
    txBox = slide.shapes.add_textbox(left, top, width, height)
    tf = txBox.text_frame
    tf.word_wrap = True
    for i, line in enumerate(text.split('\n')):
        if i == 0:
            p = tf.paragraphs[0]
        else:
            p = tf.add_paragraph()
        p.text = line
        p.font.size = Pt(font_size)
        p.font.bold = bold
        p.font.color.rgb = color
        p.alignment = alignment
        p.space_after = Pt(font_size * (line_spacing - 1))
    return txBox


def add_bullet_list(slide, left, top, width, height, items, font_size=16,
                    color=BLACK, bullet_color=ACCENT_BLUE):
    txBox = slide.shapes.add_textbox(left, top, width, height)
    tf = txBox.text_frame
    tf.word_wrap = True
    for i, item in enumerate(items):
        if i == 0:
            p = tf.paragraphs[0]
        else:
            p = tf.add_paragraph()
        p.text = item
        p.font.size = Pt(font_size)
        p.font.color.rgb = color
        p.level = 0
        p.space_after = Pt(6)
        pPr = p._pPr
        if pPr is None:
            from pptx.oxml.ns import qn
            pPr = p._p.get_or_add_pPr()
        from pptx.oxml.ns import qn
        buNone = pPr.find(qn('a:buNone'))
        if buNone is not None:
            pPr.remove(buNone)
        buChar = pPr.makeelement(qn('a:buChar'), {'char': '\u2022'})
        pPr.append(buChar)
        buClr = pPr.makeelement(qn('a:buClr'), {})
        srgb = buClr.makeelement(qn('a:srgbClr'), {'val': f'{bullet_color}'[1:] if str(bullet_color).startswith('#') else '1565C0'})
        buClr.append(srgb)
        pPr.append(buClr)
    return txBox


def add_figure(slide, fig_name, left, top, width, height=None):
    path = os.path.join(FIG_DIR, fig_name)
    if not os.path.exists(path):
        print(f"  WARNING: {fig_name} not found, skipping")
        return None
    if height:
        return slide.shapes.add_picture(path, left, top, width, height)
    else:
        return slide.shapes.add_picture(path, left, top, width=width)


def add_step_badge(slide, step_num, step_text):
    left, top = Inches(10.5), Inches(0.15)
    width, height = Inches(2.5), Inches(0.7)
    shape = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, top, width, height)
    shape.fill.solid()
    shape.fill.fore_color.rgb = ORANGE
    shape.line.fill.background()
    tf = shape.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = f"Step {step_num}: {step_text}"
    p.font.size = Pt(13)
    p.font.bold = True
    p.font.color.rgb = WHITE
    p.alignment = PP_ALIGN.CENTER
    tf.margin_top = Inches(0.1)


def add_equation_box(slide, left, top, width, height, equation_text, font_size=18):
    shape = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, top, width, height)
    shape.fill.solid()
    shape.fill.fore_color.rgb = RGBColor(0xE8, 0xEA, 0xF6)
    shape.line.color.rgb = ACCENT_BLUE
    shape.line.width = Pt(1.5)
    tf = shape.text_frame
    tf.word_wrap = True
    tf.margin_left = Inches(0.2)
    tf.margin_right = Inches(0.2)
    for i, line in enumerate(equation_text.split('\n')):
        if i == 0:
            p = tf.paragraphs[0]
        else:
            p = tf.add_paragraph()
        p.text = line
        p.font.size = Pt(font_size)
        p.font.name = 'Consolas'
        p.font.color.rgb = DARK_BLUE
        p.alignment = PP_ALIGN.CENTER
    return shape


def add_table(slide, left, top, width, height, headers, rows, col_widths=None):
    n_rows = len(rows) + 1
    n_cols = len(headers)
    table_shape = slide.shapes.add_table(n_rows, n_cols, left, top, width, height)
    table = table_shape.table

    if col_widths:
        for i, w in enumerate(col_widths):
            table.columns[i].width = w

    for j, h in enumerate(headers):
        cell = table.cell(0, j)
        cell.text = h
        cell.fill.solid()
        cell.fill.fore_color.rgb = DARK_BLUE
        for p in cell.text_frame.paragraphs:
            p.font.size = Pt(12)
            p.font.bold = True
            p.font.color.rgb = WHITE
            p.alignment = PP_ALIGN.CENTER

    for i, row in enumerate(rows):
        for j, val in enumerate(row):
            cell = table.cell(i + 1, j)
            cell.text = str(val)
            if (i + 1) % 2 == 0:
                cell.fill.solid()
                cell.fill.fore_color.rgb = LIGHT_GRAY
            for p in cell.text_frame.paragraphs:
                p.font.size = Pt(11)
                p.alignment = PP_ALIGN.CENTER

    return table_shape


def build_presentation():
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    blank_layout = prs.slide_layouts[6]

    # =====================================================
    # SLIDE 1: Title
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, DARK_BLUE)

    add_text_box(slide, Inches(1), Inches(1.5), Inches(11), Inches(1.5),
                 'Mechanistic Model of Dopamine\nNeurotransmission & Electrochemical Detection',
                 font_size=36, bold=True, color=WHITE, alignment=PP_ALIGN.CENTER)

    add_text_box(slide, Inches(1), Inches(3.5), Inches(11), Inches(0.6),
                 'Two-Stage Model: Biology (Event-Driven ODEs) + Electrode (Langmuir Adsorption)',
                 font_size=18, color=RGBColor(0xBB, 0xDE, 0xFB), alignment=PP_ALIGN.CENTER)

    add_text_box(slide, Inches(1), Inches(4.8), Inches(11), Inches(1.5),
                 'Ashok Sigdel\nBMEG 5700V: Intro to Computational & Systems Biology\nLouisiana Tech University  |  Castagnola Lab\nDecember 2026',
                 font_size=16, color=RGBColor(0x90, 0xCA, 0xF9), alignment=PP_ALIGN.CENTER)

    print('  Slide 1: Title')

    # =====================================================
    # SLIDE 2: Why Model Dopamine?
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Why Model Dopamine?')

    items = [
        'Dopamine dysfunction underlies Parkinson\'s disease, addiction, ADHD, and schizophrenia',
        'Our lab develops microelectrode arrays (MEAs) for real-time DA sensing via SWV',
        'Electrode signal is NOT a linear readout of concentration \u2014 it saturates (adsorption-based)',
        'A mechanistic model connecting biology \u2192 electrode lets us interpret what the sensor measures',
        'Goal: predict the full chain from neural firing \u2192 DA transient \u2192 electrode current',
    ]
    add_bullet_list(slide, Inches(0.8), Inches(1.5), Inches(7.5), Inches(5), items, font_size=18)

    shape = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE,
                                   Inches(8.8), Inches(1.8), Inches(4), Inches(2.5))
    shape.fill.solid()
    shape.fill.fore_color.rgb = RGBColor(0xE8, 0xEA, 0xF6)
    shape.line.color.rgb = ACCENT_BLUE
    tf = shape.text_frame
    tf.word_wrap = True
    tf.margin_left = Inches(0.2)
    p = tf.paragraphs[0]
    p.text = 'Two-Stage Architecture'
    p.font.size = Pt(16)
    p.font.bold = True
    p.font.color.rgb = NAVY
    p.alignment = PP_ALIGN.CENTER
    for line in ['', 'Stage A: Biology',
                 '  Spikes \u2192 Ca\u00b2\u207a \u2192 Release \u2192 DA_e',
                 '  DAT uptake, D1/D2 binding', '',
                 'Stage B: Electrode',
                 '  DA_e \u2192 Langmuir \u2192 Current (nA)']:
        p2 = tf.add_paragraph()
        p2.text = line
        p2.font.size = Pt(13)
        p2.font.color.rgb = DARK_BLUE
        p2.alignment = PP_ALIGN.LEFT

    print('  Slide 2: Why Model Dopamine?')

    # =====================================================
    # SLIDE 3: Step 1 — Define the Question
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Step 1: Define the Question')
    add_step_badge(slide, 1, 'Question')

    add_equation_box(slide, Inches(1), Inches(1.5), Inches(11), Inches(1.2),
                     '"Given a pattern of neural firing, what dopamine transient appears\n'
                     'in the extracellular space, and what current would our SWV electrode measure?"',
                     font_size=18)

    items = [
        'Scope: single release site in dorsal striatum, no spatial diffusion',
        'Input: spike train (single pulse, tonic 5 Hz, burst 20 Hz, sustained 20 Hz)',
        'Output: [DA]_e time course (\u00b5M) and predicted SWV current (nA)',
        'Two-stage split: Stage A (biology) validated by published kinetics,\n'
        '  Stage B (electrode) validated by our lab\'s SWV calibration data',
    ]
    add_bullet_list(slide, Inches(0.8), Inches(3.2), Inches(7), Inches(3.5), items, font_size=17)

    # Arrow diagram
    for i, (txt, clr) in enumerate([('Spike Train', ACCENT_BLUE), ('\u2192', BLACK),
                                     ('Stage A:\nBiology', GREEN), ('\u2192', BLACK),
                                     ('[DA]_e', ORANGE), ('\u2192', BLACK),
                                     ('Stage B:\nElectrode', RED), ('\u2192', BLACK),
                                     ('I (nA)', NAVY)]):
        x = Inches(8.5) + Inches(i * 0.52)
        if txt == '\u2192':
            add_text_box(slide, x, Inches(4.5), Inches(0.4), Inches(0.5),
                         txt, font_size=20, bold=True, color=clr, alignment=PP_ALIGN.CENTER)
        else:
            add_text_box(slide, x - Inches(0.1), Inches(4.2), Inches(0.65), Inches(1),
                         txt, font_size=11, bold=True, color=clr, alignment=PP_ALIGN.CENTER)

    print('  Slide 3: Step 1 - Define the Question')

    # =====================================================
    # SLIDE 4: Step 2 — Biological Diagram
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Step 2: The Biological Network')
    add_step_badge(slide, 2, 'Diagram')

    # Build a text-based diagram since we don't have an image
    diagram_items = [
        ('Action Potential', Inches(0.8), Inches(1.8), ACCENT_BLUE),
        ('\u2193', Inches(1.5), Inches(2.5), BLACK),
        ('Ca\u00b2\u207a influx + decay', Inches(0.5), Inches(2.8), ACCENT_BLUE),
        ('\u2193  Hill eq. (n=4)', Inches(1.5), Inches(3.5), BLACK),
        ('Vesicle Release', Inches(0.6), Inches(3.8), GREEN),
        ('(Pool R depletes)', Inches(0.7), Inches(4.3), GREEN),
        ('\u2193', Inches(1.5), Inches(4.7), BLACK),
        ('[DA]_e in cleft', Inches(0.5), Inches(5.0), ORANGE),
    ]
    for txt, x, y, clr in diagram_items:
        add_text_box(slide, x, y, Inches(3), Inches(0.4), txt,
                     font_size=16, bold=True, color=clr, alignment=PP_ALIGN.LEFT)

    # Three arrows from DA_e
    branch_items = [
        ('DAT Reuptake\n(Michaelis-Menten)\nVmax=4 \u00b5M/s, Km=0.2 \u00b5M', Inches(4), Inches(2.0), RED),
        ('D1 Receptor Binding\n(Reversible, Kd = 1600 nM)\nkon=0.005, koff=0.008 /s', Inches(4), Inches(3.8), RGBColor(0xC6, 0x28, 0x28)),
        ('D2 Receptor Binding\n(Reversible, Kd = 24 nM)\nkon=0.33, koff=0.008 /s', Inches(4), Inches(5.2), RGBColor(0x6A, 0x1B, 0x9A)),
    ]
    for txt, x, y, clr in branch_items:
        shape = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, x, y, Inches(3.8), Inches(1.0))
        shape.fill.solid()
        shape.fill.fore_color.rgb = RGBColor(0xFC, 0xF8, 0xE8) if clr != RGBColor(0x6A, 0x1B, 0x9A) else RGBColor(0xF3, 0xE5, 0xF5)
        shape.line.color.rgb = clr
        shape.line.width = Pt(2)
        tf = shape.text_frame
        tf.word_wrap = True
        tf.margin_left = Inches(0.15)
        for i, line in enumerate(txt.split('\n')):
            if i == 0:
                p = tf.paragraphs[0]
            else:
                p = tf.add_paragraph()
            p.text = line
            p.font.size = Pt(13) if i == 0 else Pt(11)
            p.font.bold = i == 0
            p.font.color.rgb = clr if i == 0 else BLACK

    # Vesicle recovery arrow
    shape = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE,
                                   Inches(8.5), Inches(2.0), Inches(4.3), Inches(4.5))
    shape.fill.solid()
    shape.fill.fore_color.rgb = RGBColor(0xE8, 0xF5, 0xE9)
    shape.line.color.rgb = GREEN
    shape.line.width = Pt(2)
    tf = shape.text_frame
    tf.word_wrap = True
    tf.margin_left = Inches(0.2)
    tf.margin_top = Inches(0.15)
    p = tf.paragraphs[0]
    p.text = 'Key Design Choices'
    p.font.size = Pt(16)
    p.font.bold = True
    p.font.color.rgb = NAVY
    for line in ['',
                 '\u2022 Event-driven: discrete Ca\u00b2\u207a jumps at each spike',
                 '\u2022 Ca\u00b2\u207a decays exponentially (\u03c4 = 50 ms)',
                 '\u2022 Release cooperativity n=4 (Hill equation)',
                 '\u2022 DAT is Michaelis-Menten, not mass-action',
                 '\u2022 Both D1/D2 binding is reversible (kon/koff)',
                 '\u2022 Vesicle pool R depletes & recovers (\u03c4 = 5 s)',
                 '\u2022 All units: \u00b5M and seconds',
                 '',
                 'Improvements over v1:',
                 '\u2022 v1 Ca\u00b2\u207a never cleared \u2192 v2 decays',
                 '\u2022 v1 DAT 500x too slow \u2192 v2 M-M kinetics',
                 '\u2022 v1 receptors irreversible \u2192 v2 reversible',
                 '\u2022 v1 mixed units \u2192 v2 consistent \u00b5M/s']:
        p2 = tf.add_paragraph()
        p2.text = line
        p2.font.size = Pt(12)
        p2.font.color.rgb = DARK_BLUE

    print('  Slide 4: Step 2 - Biological Diagram')

    # =====================================================
    # SLIDE 5: Step 2 — Formal Reaction Network
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Step 2: Reaction Network (Formal)')
    add_step_badge(slide, 2, 'Diagram')

    reactions = [
        ('1', 'Ca\u00b2\u207a influx & decay',
         'At spike: Ca \u2192 Ca + \u0394Ca\nBetween spikes: dCa/dt = \u2212(Ca \u2212 Ca_rest)/\u03c4_Ca',
         'Helmchen et al. 1997'),
        ('2', 'Vesicle release (Hill)',
         'P = Pmax \u00b7 Ca\u207f / (Ca\u207f + K_Ca\u207f)\nDA_released = DAp_max \u00b7 R \u00b7 P',
         'Dodge & Rahamimoff 1967'),
        ('3', 'DAT reuptake (M-M)',
         'dDA/dt = \u2212Vmax \u00b7 DA / (Km + DA)',
         'Near 1988; Calipari 2012'),
        ('4', 'D1 receptor binding',
         'd(D1_occ)/dt = kon \u00b7 DA \u00b7 (1\u2212occ) \u2212 koff \u00b7 occ',
         'Hunger et al. 2020'),
        ('5', 'D2 receptor binding',
         'd(D2_occ)/dt = kon \u00b7 DA \u00b7 (1\u2212occ) \u2212 koff \u00b7 occ',
         'Hunger et al. 2020'),
    ]

    headers = ['#', 'Process', 'Equation', 'Reference']
    rows = [(r[0], r[1], r[2], r[3]) for r in reactions]
    add_table(slide, Inches(0.5), Inches(1.5), Inches(12.3), Inches(4),
              headers, rows,
              col_widths=[Inches(0.5), Inches(2.5), Inches(6.5), Inches(2.8)])

    # State vector
    add_text_box(slide, Inches(0.5), Inches(5.8), Inches(12), Inches(0.5),
                 'State vector: y = [Ca, R, DA_e, D2_occ, D1_occ, D2_delayed]  \u2014  6 variables, all in \u00b5M and seconds',
                 font_size=16, bold=True, color=NAVY)

    print('  Slide 5: Formal Reaction Network')

    # =====================================================
    # SLIDE 6: Step 3 — ODE: Calcium
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Step 3: ODE \u2014 Calcium Dynamics')
    add_step_badge(slide, 3, 'Equations')

    add_equation_box(slide, Inches(0.8), Inches(1.5), Inches(5.5), Inches(1.4),
                     'dCa/dt = \u2212(Ca \u2212 Ca_rest) / \u03c4_Ca\n\n'
                     'At each spike:  Ca \u2192 Ca + \u0394Ca', font_size=20)

    items = [
        'Ca_rest = 0.05 \u00b5M (50 nM resting calcium)',
        '\u03c4_Ca = 50 ms (Helmchen et al. 1997, in vivo at 35\u00b0C)',
        '\u0394Ca = 0.45 \u00b5M (CALIBRATED: tuned for ~0.15 \u00b5M DA per pulse)',
        'Key fix: v1 never cleared Ca\u00b2\u207a \u2014 it only accumulated',
    ]
    add_bullet_list(slide, Inches(0.8), Inches(3.3), Inches(5.5), Inches(3.5), items, font_size=16)

    add_figure(slide, 'fig_pattern_single_3panel.png',
               Inches(7), Inches(1.3), Inches(6), Inches(5.5))

    print('  Slide 6: ODE - Calcium')

    # =====================================================
    # SLIDE 7: Step 3 — ODE: Release (Hill + Depression)
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Step 3: ODE \u2014 Release (Hill Cooperativity)')
    add_step_badge(slide, 3, 'Equations')

    add_equation_box(slide, Inches(0.8), Inches(1.5), Inches(6), Inches(1.8),
                     'P = Pmax \u00b7 Ca\u207f / (Ca\u207f + K_Ca\u207f)    n = 4\n\n'
                     'DA_released = DAp_max \u00b7 R \u00b7 P\n\n'
                     'dR/dt = (1 \u2212 R) / \u03c4_rec    \u03c4_rec = 5 s', font_size=18)

    items = [
        'Hill coefficient n = 4: steep Ca\u00b2\u207a dependence',
        '  (Dodge & Rahamimoff 1967; Chen et al. 2011)',
        'R = releasable pool fraction, depletes each release',
        'Recovery \u03c4 = 5 s (Cragg 2003; Yorgason 2011)',
        'P_single \u2248 0.059 \u2192 DA \u2248 0.15 \u00b5M per pulse',
    ]
    add_bullet_list(slide, Inches(0.8), Inches(3.8), Inches(6), Inches(3), items, font_size=16)

    add_figure(slide, 'fig_ca_dependence.png',
               Inches(7.2), Inches(1.3), Inches(5.8), Inches(5.5))

    print('  Slide 7: ODE - Release')

    # =====================================================
    # SLIDE 8: Step 3 — ODE: DAT Uptake
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Step 3: ODE \u2014 DAT Uptake (Michaelis-Menten)')
    add_step_badge(slide, 3, 'Equations')

    add_equation_box(slide, Inches(0.8), Inches(1.5), Inches(5.5), Inches(1.0),
                     'dDA/dt = \u2212Vmax \u00b7 DA / (Km + DA)', font_size=22)

    items = [
        'Vmax = 4 \u00b5M/s (dorsal striatum) \u2014 Calipari 2012',
        'Km = 0.2 \u00b5M \u2014 Near et al. 1988',
        'At [DA] = 0.15 \u00b5M: rate = 1.7 \u00b5M/s \u2192 half-life ~50 ms',
        'Key fix: v1 used mass-action (rate = 0.006 \u00b5M/s, 500\u00d7 too slow)',
        'Regional difference: ventral Vmax \u2248 2 \u00b5M/s \u2192 slower clearance',
    ]
    add_bullet_list(slide, Inches(0.8), Inches(2.9), Inches(5.5), Inches(3.5), items, font_size=16)

    add_figure(slide, 'fig_dorsal_vs_ventral.png',
               Inches(7), Inches(1.3), Inches(6), Inches(5.5))

    print('  Slide 8: ODE - DAT')

    # =====================================================
    # SLIDE 9: Step 3 — ODE: Receptor Binding
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Step 3: ODE \u2014 Receptor Binding (D1 & D2)')
    add_step_badge(slide, 3, 'Equations')

    add_equation_box(slide, Inches(0.8), Inches(1.5), Inches(6), Inches(1.0),
                     'd(occ)/dt = kon \u00b7 DA \u00b7 (1 \u2212 occ) \u2212 koff \u00b7 occ',
                     font_size=20)

    headers = ['Receptor', 'kon (/\u00b5M/s)', 'koff (/s)', 'Kd', 'Bmax (nM)', 'Role']
    rows = [
        ('D2', '0.33', '0.008', '24 nM', '80', 'Autoreceptor (high affinity)'),
        ('D1', '0.005', '0.008', '1600 nM', '1600', 'Postsynaptic (low affinity)'),
    ]
    add_table(slide, Inches(0.8), Inches(2.9), Inches(6), Inches(1.2),
              headers, rows)

    items = [
        'D2 affinity 60\u00d7 higher than D1 \u2192 responds to tonic DA levels',
        'Bound receptor plotted in nM: occupancy \u00d7 Bmax',
        'Reference: Hunger et al. 2020, PLoS Comput Biol',
        'Key fix: v1 binding was irreversible (only accumulated)',
    ]
    add_bullet_list(slide, Inches(0.8), Inches(4.5), Inches(5.5), Inches(2.5), items, font_size=15)

    add_figure(slide, 'fig_pattern_20Hz_1s.png',
               Inches(7.2), Inches(1.3), Inches(5.8), Inches(5.8))

    print('  Slide 9: ODE - Receptors')

    # =====================================================
    # SLIDE 10: Step 3 — Full State Vector Summary
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Step 3: Complete ODE System')
    add_step_badge(slide, 3, 'Equations')

    headers = ['State', 'Description', 'Units', 'Equation (continuous part)']
    rows = [
        ('Ca', 'Presynaptic calcium', '\u00b5M', 'dCa/dt = \u2212(Ca \u2212 0.05) / 0.05'),
        ('R', 'Releasable pool', 'fraction', 'dR/dt = (1 \u2212 R) / 5.0'),
        ('DA_e', 'Extracellular DA', '\u00b5M', 'dDA/dt = \u22124 \u00b7 DA/(0.2+DA)'),
        ('D2_occ', 'D2 occupancy', 'fraction', 'd(occ)/dt = 0.33\u00b7DA\u00b7(1\u2212occ) \u2212 0.008\u00b7occ'),
        ('D1_occ', 'D1 occupancy', 'fraction', 'd(occ)/dt = 0.005\u00b7DA\u00b7(1\u2212occ) \u2212 0.008\u00b7occ'),
        ('D2_del', 'Delayed D2 signal', 'fraction', 'd(D2d)/dt = (D2_occ \u2212 D2d) / 0.5'),
    ]
    add_table(slide, Inches(0.5), Inches(1.5), Inches(12.3), Inches(3.0),
              headers, rows,
              col_widths=[Inches(1.2), Inches(2.3), Inches(1.2), Inches(7.6)])

    items = [
        'At each spike: Ca += \u0394Ca,  DA += DAp_max \u00b7 R \u00b7 P(Ca),  R *= (1 \u2212 P)',
        'Solved with scipy.integrate.solve_ivp (RK45, rtol=10\u207b\u2079)',
        'Event-driven: ODE solver runs between spikes, discrete jumps at spike times',
        'Total: 6 ODEs + 1 algebraic (Hill) + discrete events',
    ]
    add_bullet_list(slide, Inches(0.5), Inches(4.8), Inches(12), Inches(2.5), items, font_size=16)

    print('  Slide 10: Full State Vector')

    # =====================================================
    # SLIDE 11: Step 4 — Parameter Table
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Step 4: Parameter Values')
    add_step_badge(slide, 4, 'Parameters')

    headers = ['Parameter', 'Value', 'Units', 'Source']
    rows = [
        ('Ca_rest', '0.05', '\u00b5M', 'Literature (standard)'),
        ('\u03c4_Ca', '0.050', 's', 'Helmchen et al. 1997'),
        ('\u0394Ca', '0.45', '\u00b5M', 'CALIBRATED'),
        ('K_Ca', '1.0', '\u00b5M', 'CALIBRATED'),
        ('n (Hill)', '4', '\u2014', 'Dodge & Rahamimoff 1967'),
        ('DAp_max', '2.55', '\u00b5M', 'CALIBRATED'),
        ('\u03c4_rec', '5.0', 's', 'Cragg 2003'),
        ('Km', '0.2', '\u00b5M', 'Near et al. 1988'),
        ('Vmax', '4.0', '\u00b5M/s', 'Calipari et al. 2012'),
        ('kon_D2', '0.33', '/\u00b5M/s', 'Hunger et al. 2020'),
        ('koff_D2', '0.008', '/s', 'Hunger et al. 2020'),
        ('kon_D1', '0.005', '/\u00b5M/s', 'Hunger et al. 2020'),
        ('koff_D1', '0.008', '/s', 'Hunger et al. 2020'),
    ]
    add_table(slide, Inches(0.5), Inches(1.4), Inches(8), Inches(5.5),
              headers, rows,
              col_widths=[Inches(1.5), Inches(1.2), Inches(1.3), Inches(4)])

    # Color legend
    shape = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE,
                                   Inches(9), Inches(1.5), Inches(3.8), Inches(3))
    shape.fill.solid()
    shape.fill.fore_color.rgb = RGBColor(0xE8, 0xEA, 0xF6)
    shape.line.color.rgb = NAVY
    tf = shape.text_frame
    tf.word_wrap = True
    tf.margin_left = Inches(0.2)
    tf.margin_top = Inches(0.15)
    p = tf.paragraphs[0]
    p.text = 'Parameter Sources'
    p.font.size = Pt(16)
    p.font.bold = True
    p.font.color.rgb = NAVY
    for line, clr in [
        ('\nLiterature (8 params):', ACCENT_BLUE),
        ('From published experiments', BLACK),
        ('\nCalibrated (3 params):', ORANGE),
        ('Tuned so single pulse \u2192 0.15 \u00b5M', BLACK),
        ('Target from FSCV consensus', BLACK),
        ('\nFitted (2 params):', GREEN),
        ('Fit to our SWV data (Imax, Kd)', BLACK),
    ]:
        p2 = tf.add_paragraph()
        p2.text = line
        p2.font.size = Pt(13)
        p2.font.bold = ':' in line
        p2.font.color.rgb = clr

    print('  Slide 11: Parameter Table')

    # =====================================================
    # SLIDE 12: Step 4 — Calibration Logic
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Step 4: Calibration \u2014 How We Set 3 Free Parameters')
    add_step_badge(slide, 4, 'Parameters')

    add_equation_box(slide, Inches(0.8), Inches(1.5), Inches(7), Inches(2.2),
                     'Target: single AP releases ~0.15 \u00b5M DA\n'
                     '(FSCV consensus, dorsal striatum)\n\n'
                     'P_single = Pmax \u00b7 (0.5)\u2074 / ((0.5)\u2074 + (1.0)\u2074) = 0.0588\n'
                     'DA = DAp_max \u00b7 R \u00b7 P = 2.55 \u00d7 1.0 \u00d7 0.0588 = 0.150 \u00b5M  \u2713',
                     font_size=16)

    items = [
        '\u0394Ca = 0.45 \u00b5M: Ca peak after 1 spike = 0.05 + 0.45 = 0.50 \u00b5M',
        'K_Ca = 1.0 \u00b5M: half-activation of the Hill function',
        'DAp_max = 2.55 \u00b5M: max DA if R=1 and P=1',
        'These 3 values are NOT arbitrary \u2014 they are constrained by the 0.15 \u00b5M target',
        'All other parameters come directly from literature',
    ]
    add_bullet_list(slide, Inches(0.8), Inches(4.2), Inches(7), Inches(3), items, font_size=16)

    add_figure(slide, 'fig_pattern_single_3panel.png',
               Inches(8.3), Inches(1.5), Inches(4.5), Inches(4.5))

    print('  Slide 12: Calibration Logic')

    # =====================================================
    # SLIDE 13: Stage B — Electrode Model
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Stage B: Electrode Calibration (SWV)')

    add_equation_box(slide, Inches(0.5), Inches(1.4), Inches(5), Inches(0.8),
                     'I(nA) = Imax \u00b7 [DA] / ([DA] + Kd)', font_size=20)

    items = [
        'SWV on hybrid CNT/GC microelectrode (30 \u00b5m diameter)',
        'PBS calibration: 50, 100, 250, 500, 1000 nM dopamine',
        'Background-subtracted peak current \u2192 calibration curve',
        'Best fit: 1-site Langmuir (AICc = 9.3)',
        '  Imax = 8.31 nA, Kd = 259 nM',
        '2-site model: AICc undefined (n\u2212k\u22121 = 0)',
        'Langmuir+linear: b converges to ~0 (no linear component needed)',
    ]
    add_bullet_list(slide, Inches(0.5), Inches(2.5), Inches(5.5), Inches(4.5), items, font_size=15)

    add_figure(slide, 'fig_electrode_fits.png',
               Inches(6.3), Inches(1.3), Inches(6.8), Inches(5.8))

    print('  Slide 13: Electrode Model')

    # =====================================================
    # SLIDE 14: Validation — Single Pulse
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Validation: Single Pulse')

    add_figure(slide, 'fig_pattern_single.png',
               Inches(0.3), Inches(1.3), Inches(7), Inches(6))

    items = [
        'Peak DA_e = 0.149 \u00b5M (target: ~0.15 \u00b5M)  \u2713',
        'Half-life = 53.5 ms (literature: 20\u201360 ms)  \u2713',
        'Ca returns to baseline within 200 ms  \u2713',
        'D2 bound: ~0.27 nM peak (out of 80 nM Bmax)',
        'D1 bound: ~0.16 nM peak (out of 1600 nM Bmax)',
        'Single pulse: too small for D1 to respond',
    ]
    add_bullet_list(slide, Inches(7.5), Inches(1.8), Inches(5.5), Inches(5), items, font_size=15)

    print('  Slide 14: Validation - Single Pulse')

    # =====================================================
    # SLIDE 15: Validation — 20 Hz Train + Depression
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Validation: 20 Hz / 1 s Train + Depression')

    add_figure(slide, 'fig_pattern_20Hz_1s_3panel.png',
               Inches(0.3), Inches(1.3), Inches(7), Inches(5.5))

    items = [
        'Peak DA_e = 1.21 \u00b5M (20 pulses)',
        'R drops: 1.0 \u2192 0.04 (severe depression)  \u2713',
        'DA clears within 500 ms after stimulus  \u2713',
        'DA < 5% of peak at stim_end + 0.5 s  \u2713',
        '',
        'Depression mechanism:',
        '  Early pulses: R \u2248 1, full release',
        '  Late pulses: R \u2248 0.04, almost no release',
        '  Recovery: \u03c4_rec = 5 s (Cragg 2003)',
    ]
    add_bullet_list(slide, Inches(7.5), Inches(1.5), Inches(5.5), Inches(5.5), items, font_size=15)

    print('  Slide 15: Validation - 20Hz Train')

    # =====================================================
    # SLIDE 16: Validation — 9/9 Checks
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Validation Summary: 9/9 Checks Pass')

    checks = [
        ('\u2705', 'DA half-life (single pulse)', '53.5 ms', '20\u201360 ms'),
        ('\u2705', 'Ca\u00b2\u207a returns to baseline at +0.3 s', '2.2% deviation', '< 10%'),
        ('\u2705', 'DA < 5% of peak at stim+0.5 s', '0.0%', '< 5%'),
        ('\u2705', 'R depression during 20 Hz', '1.0 \u2192 0.04', 'R decreases'),
        ('\u2705', 'Ventral slower than dorsal', '782 vs 343 ms', 'Ventral > dorsal'),
        ('\u2705', 'D2 binds more than D1', 'D2: 0.19, D1: 0.003', 'D2 > D1'),
        ('\u2705', 'Langmuir params positive', 'Imax=8.3, Kd=259', '> 0'),
        ('\u2705', 'Langmuir non-negative', 'min = 0.000 nA', '\u2265 0'),
        ('\u2705', 'Langmuir saturates (concave)', 'concavity verified', 'dy decreasing'),
    ]
    headers = ['', 'Check', 'Result', 'Expected']
    add_table(slide, Inches(0.5), Inches(1.5), Inches(12.3), Inches(4.5),
              headers, checks,
              col_widths=[Inches(0.6), Inches(5), Inches(3.5), Inches(3.2)])

    add_text_box(slide, Inches(0.5), Inches(6.3), Inches(12), Inches(0.6),
                 'No parameters were tuned to pass these checks \u2014 '
                 'literature values produce correct behavior on their own.',
                 font_size=16, bold=True, color=NAVY, alignment=PP_ALIGN.CENTER)

    print('  Slide 16: 9/9 Checks')

    # =====================================================
    # SLIDE 17: Predictions — Cocaine & Frequency Response
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Predictions: Cocaine Effect & Frequency Response')

    add_figure(slide, 'fig_cocaine.png',
               Inches(0.2), Inches(1.3), Inches(6.4), Inches(5.8))

    add_figure(slide, 'fig_frequency_response.png',
               Inches(6.8), Inches(1.3), Inches(6.3), Inches(5.8))

    print('  Slide 17: Cocaine & Frequency')

    # =====================================================
    # SLIDE 18: Sensitivity Analysis
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Sensitivity Analysis: 20 Hz / 1 s Train')

    add_figure(slide, 'fig_sensitivity.png',
               Inches(0.3), Inches(1.2), Inches(8), Inches(6))

    items = [
        'Each parameter varied \u00b150% from baseline',
        '3 metrics: peak DA_e, time to 5%, AUC',
        'Y-axis: % change from baseline',
        '',
        'Key findings:',
        '  Vmax dominates all metrics',
        '  \u03c4_rec affects peak & AUC',
        '  \u03c4_Ca modest effect at 20 Hz',
        '  Hill n affects peak amplitude',
    ]
    add_bullet_list(slide, Inches(8.5), Inches(1.5), Inches(4.5), Inches(5.5), items, font_size=15)

    print('  Slide 18: Sensitivity')

    # =====================================================
    # SLIDE 19: SWV Prediction & Ca Dependence
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'SWV Signal Prediction & Calcium Dependence')

    add_figure(slide, 'fig_swv_prediction.png',
               Inches(0.2), Inches(1.3), Inches(6.4), Inches(5.8))

    add_figure(slide, 'fig_ca_dependence.png',
               Inches(6.8), Inches(1.3), Inches(6.3), Inches(5.8))

    print('  Slide 19: SWV Prediction & Ca Dependence')

    # =====================================================
    # SLIDE 20: Conclusions & Future Work
    # =====================================================
    slide = prs.slides.add_slide(blank_layout)
    add_background(slide, BG_GRADIENT_TOP)
    add_title_bar(slide, 'Conclusions & Future Work')

    # Conclusions box
    shape = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE,
                                   Inches(0.5), Inches(1.4), Inches(6), Inches(3.5))
    shape.fill.solid()
    shape.fill.fore_color.rgb = RGBColor(0xE8, 0xF5, 0xE9)
    shape.line.color.rgb = GREEN
    shape.line.width = Pt(2)
    tf = shape.text_frame
    tf.word_wrap = True
    tf.margin_left = Inches(0.2)
    tf.margin_top = Inches(0.1)
    p = tf.paragraphs[0]
    p.text = 'What We Built'
    p.font.size = Pt(18)
    p.font.bold = True
    p.font.color.rgb = GREEN
    for line in [
        '',
        '\u2022 Two-stage mechanistic model: Biology \u2192 Electrode',
        '\u2022 Event-driven ODEs with 4 spike patterns',
        '\u2022 Every parameter sourced: literature / calibrated / fitted',
        '\u2022 9/9 validation checks pass (no tuning to pass)',
        '\u2022 Reproduces: half-life, depression, regional differences',
        '\u2022 Predicts: cocaine effect, frequency response, Ca\u00b2\u207a dependence',
        '\u2022 Electrode: 1-site Langmuir best by AICc',
    ]:
        p2 = tf.add_paragraph()
        p2.text = line
        p2.font.size = Pt(14)
        p2.font.color.rgb = DARK_BLUE

    # Future work box
    shape = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE,
                                   Inches(0.5), Inches(5.2), Inches(6), Inches(2.0))
    shape.fill.solid()
    shape.fill.fore_color.rgb = RGBColor(0xE3, 0xF2, 0xFD)
    shape.line.color.rgb = ACCENT_BLUE
    shape.line.width = Pt(2)
    tf = shape.text_frame
    tf.word_wrap = True
    tf.margin_left = Inches(0.2)
    tf.margin_top = Inches(0.1)
    p = tf.paragraphs[0]
    p.text = 'Future Work'
    p.font.size = Pt(18)
    p.font.bold = True
    p.font.color.rgb = ACCENT_BLUE
    for line in [
        '',
        '\u2022 Add spatial diffusion (convert to PDE model)',
        '\u2022 Fit to in-vivo FSCV recordings',
        '\u2022 Enable D2 autoreceptor feedback (already coded, currently off)',
        '\u2022 Multi-electrode array: model multiple release sites',
    ]:
        p2 = tf.add_paragraph()
        p2.text = line
        p2.font.size = Pt(14)
        p2.font.color.rgb = DARK_BLUE

    # Old vs new comparison
    add_figure(slide, 'fig_old_vs_new.png',
               Inches(7), Inches(1.4), Inches(6), Inches(5.5))

    print('  Slide 20: Conclusions')

    # =====================================================
    # SAVE
    # =====================================================
    prs.save(OUT_FILE)
    print(f'\n  SAVED: {OUT_FILE}')
    print(f'  {len(prs.slides)} slides')


if __name__ == '__main__':
    build_presentation()
