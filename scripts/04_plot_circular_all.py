#!/usr/bin/env python3
# scripts/04_plot_circular_all.py

import csv, math
from pathlib import Path
from pycirclize import Circos
from pycirclize.parser import Gff
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

SAMPLES  = ['Mbovis-AN5-1','Mbovis-AN5-2','Mbovis-AN5-3',
            'Mbovis-AN5-4','Mbovis-AN5-5','Mbovis-AN5-6']
GFF_FILE = Path("bakta_out/Mbovis-AN5-1/Mbovis-AN5-1.gff3")
IS_DIR   = Path("results")
OUT_DIR  = Path("plots"); OUT_DIR.mkdir(exist_ok=True)

GENOME = 4342200
CONTIG = 'contig_1'

FLANKING = [
    {'start':3069321,'end':3070133,'label':'ORC1/DEAH\nATPase','col':'#2980B9'},
    {'start':3071623,'end':3072977,'label':'IS987\nIS6110 ★',  'col':'#C0392B'},
    {'start':3074883,'end':3075224,'label':'Cas2',              'col':'#16A085'},
]

FAM_COL = {
    'IS256':'#534AB7','IS110':'#185FA5','IS21':'#3B6D11',
    'ISNCY':'#993C1D','ISL3':'#0F6E56','IS200/IS605':'#BA7517',
    'IS3':'#A32D2D','IS5':'#854F0B','IS481':'#888780',
}
IS6110_COL = '#C0392B'

def load_is(sample):
    rows = []
    with open(IS_DIR / f"{sample}_IS_hits_aliased.tsv") as f:
        for row in csv.DictReader(f, delimiter='\t'):
            rows.append({'fam':row['IS_familie'],'alias':row['IS_alias'],
                         'start':int(row['isBegin']),'end':int(row['isEnd']),
                         'strand':row['strand'],'type':row['type']})
    return rows

def pos_to_deg(pos):
    return (pos / GENOME) * 360

# pycirclize deg → matplotlib figure fraction
def deg_r_to_fig(deg, r):
    rad   = math.radians(90 - deg)
    scale = r / 100 * 0.42
    return 0.5 + scale*math.cos(rad), 0.5 + scale*math.sin(rad)

# -----------------------------------------------------------------------
# Circos opzetten
# -----------------------------------------------------------------------
circos = Circos({CONTIG: GENOME}, space=0)
sector = circos.get_sector(CONTIG)
gff    = Gff(GFF_FILE)

# TRACK 1+2: CDS context smal + transparant
t_cds_p = sector.add_track((95, 99))
t_cds_p.axis(fc='#F5F3EE', ec='#D0CCC4', lw=0.3)
t_cds_p.genomic_features(gff.extract_features("CDS", target_strand=1),
                          fc='#A8C8E8', lw=0, alpha=0.35)

t_cds_m = sector.add_track((91, 95))
t_cds_m.axis(fc='#F5F3EE', ec='#D0CCC4', lw=0.3)
t_cds_m.genomic_features(gff.extract_features("CDS", target_strand=-1),
                          fc='#F0C898', lw=0, alpha=0.35)

# TRACKS 3-8: 6 IS ringen (AN5-6 buiten → AN5-1 binnen)
ring_outer = 90
ring_width = 7
ring_gap   = 1
sample_tracks = []
for si, sample in enumerate(reversed(SAMPLES)):
    r_out = ring_outer - si*(ring_width+ring_gap)
    r_in  = r_out - ring_width
    t = sector.add_track((r_in, r_out))
    t.axis(fc='#FDFAF5', ec='#C8C0B0', lw=0.4)
    sample_tracks.append((sample, t, r_out, r_in))

# IS elementen plotten
for sample, t, r_out, r_in in sample_tracks:
    for d in load_is(sample):
        is6110 = d['alias'] == 'IS987'
        col    = IS6110_COL if is6110 else FAM_COL.get(d['fam'], '#888780')
        alpha  = 1.0 if d['type'] == 'c' else 0.35
        ec     = '#7B241C' if is6110 else 'none'
        lw     = 1.5 if is6110 else 0
        t.rect(d['start'], d['end'], fc=col, ec=ec, lw=lw, alpha=alpha)

# TRACK 9: flanking genen — binnenste ring
r_flank_out = ring_outer - 6*(ring_width+ring_gap)
r_flank_in  = r_flank_out - 9
t_flank = sector.add_track((r_flank_in, r_flank_out))
t_flank.axis(fc='#F0FBF8', ec='#A8D4C0', lw=0.6)
for g in FLANKING:
    t_flank.rect(g['start'], g['end'],
                 fc=g['col'], ec='white', lw=1.0, alpha=0.95)

# Sample labels
for si, (sample, t, r_out, r_in) in enumerate(sample_tracks):
    num = sample.split('-')[-1]
    r_mid = (r_out + r_in) / 2
    circos.text(f"AN5-{num}", r=r_mid, deg=357 - si*2.2,
                size=5.5, color='#555552')

# Positie ticks
for mb in range(0, int(GENOME/1e6)+1):
    pos = mb * 1e6
    if pos <= GENOME:
        deg = pos_to_deg(pos)
        circos.line(r=(90, 99), deg_lim=(deg, deg),
                    arc=False, color='#B0ACA4', lw=0.5)
        circos.text(f"{mb}M", r=102, deg=deg,
                    adjust_rotation=True, size=6.5, color='#888780')

# Centretekst
circos.text("M. bovis AN5", r=5, deg=0,   size=10, fontweight='bold', color='#2c2c2a')
circos.text("4.34 Mb",      r=5, deg=180, size=8,  color='#888780')
circos.text("6 replicates", r=5, deg=90,  size=8,  color='#888780')

# -----------------------------------------------------------------------
# Plot
# -----------------------------------------------------------------------
fig = circos.plotfig(figsize=(13, 13))
ax = fig.axes[0]

# Flanking labels als matplotlib pijlen buiten de cirkel
# Ankerpunt = buitenkant CDS ring (r=99), label = r=118
# Flanking labels via aparte overlay ax met cartesische coordinaten
# Haal de figuurgrootte op
fig_w, fig_h = fig.get_size_inches()

# Voeg een transparante ax toe over de hele figuur
ax_overlay = fig.add_axes([0, 0, 1, 1], facecolor='none')
ax_overlay.set_xlim(0, 1)
ax_overlay.set_ylim(0, 1)
ax_overlay.axis('off')

# pycirclize plot in een vierkant figuur
# centrum = (0.5, 0.5) in figure fraction
# r=100 = rand van plot ≈ 0.44 van centrum (empirisch voor figsize=13)
PLOT_SCALE = 0.42  # aanpassen indien labels te ver/dichtbij

def polar_to_fig(deg, r):
    """pycirclize graden (0=top, CW) + r (0-100) → figure fraction (x,y)"""
    rad = math.radians(90 - deg)
    scale = (r / 100) * PLOT_SCALE
    return 0.5 + scale * math.cos(rad), 0.5 + scale * math.sin(rad)

# Label posities: ver buiten de cirkel op r=122
label_configs = [
    {'g': FLANKING[0], 'anchor_r': (r_flank_out+r_flank_in)/2,
     'label_deg_offset': -16, 'label_r': 124},
    {'g': FLANKING[1], 'anchor_r': (r_flank_out+r_flank_in)/2,
     'label_deg_offset':  -5, 'label_r': 124},
    {'g': FLANKING[2], 'anchor_r': (r_flank_out+r_flank_in)/2,
     'label_deg_offset':   6, 'label_r': 124},
]

for cfg in label_configs:
    g         = cfg['g']
    mid_deg   = pos_to_deg((g['start'] + g['end']) / 2)
    label_deg = mid_deg + cfg['label_deg_offset']

    # Ankerpunt op de flanking track buitenkant
    ax_x, ax_y   = polar_to_fig(mid_deg,   cfg['anchor_r'])
    lbl_x, lbl_y = polar_to_fig(label_deg, cfg['label_r'])

    # Lijn
    ax_overlay.annotate(
        g['label'],
        xy=(ax_x, ax_y), xytext=(lbl_x, lbl_y),
        xycoords='axes fraction', textcoords='axes fraction',
        fontsize=8.5, color=g['col'], fontweight='bold',
        ha='center', va='center',
        arrowprops=dict(
            arrowstyle='->', color=g['col'],
            lw=1.1, connectionstyle='arc3,rad=0.0'
        )
    )

# Legenda
handles = []
for fam, col in FAM_COL.items():
    n = sum(1 for d in load_is('Mbovis-AN5-1') if d['fam']==fam)
    if n > 0:
        handles.append(mpatches.Patch(fc=col, ec='none',
                                      label=f"{fam}  (n={n}/sample)"))
handles += [
    mpatches.Patch(fc=IS6110_COL, ec='#7B241C', lw=1,
                   label="IS987 / IS6110  ★"),
    mpatches.Patch(fc='#A8C8E8', ec='none', alpha=0.5, label='CDS + strand'),
    mpatches.Patch(fc='#F0C898', ec='none', alpha=0.5, label='CDS − strand'),
    mpatches.Patch(fc='#2980B9', ec='none', label='ORC1/DEAH ATPase (flanking)'),
    mpatches.Patch(fc='#16A085', ec='none', label='Cas2 (flanking)'),
    mpatches.Patch(fc='grey',    ec='none', alpha=0.35, label='partial IS'),
]
fig.legend(handles=handles, loc='lower center', ncol=4,
           fontsize=7.5, frameon=False, bbox_to_anchor=(0.5, -0.01))

# Opslaan
out_png = OUT_DIR / "Mbovis-AN5-all6_IS_circular.png"
out_svg = OUT_DIR / "Mbovis-AN5-all6_IS_circular.svg"
fig.savefig(out_png, dpi=300, bbox_inches='tight')
fig.savefig(out_svg, dpi=300, bbox_inches='tight')
plt.close()
print(f"[plot] Opgeslagen: {out_png}")
