#!/usr/bin/env python3
# scripts/03_plot_circular.py — Clean circulaire plot, focus IS987/IS6110

import sys
import csv
import math
from pathlib import Path
from pycirclize import Circos
from pycirclize.parser import Gff
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

sample   = sys.argv[1]
GFF_FILE = Path(f"bakta_out/{sample}/{sample}.gff3")
IS_FILE  = Path(f"results/{sample}_IS_hits_aliased.tsv")
OUT_DIR  = Path("plots")
OUT_DIR.mkdir(exist_ok=True)

# Genoomlengte
genome_size = None
contig = None
with open(GFF_FILE) as f:
    for line in f:
        if line.startswith("##sequence-region"):
            parts = line.strip().split()
            contig = parts[1]
            genome_size = int(parts[3])
            break

print(f"[plot] {sample} | {genome_size:,} bp | {contig}")

# IS elementen
IS_DATA = []
with open(IS_FILE) as f:
    reader = csv.DictReader(f, delimiter='\t')
    for row in reader:
        IS_DATA.append({
            'fam':   row['IS_familie'],
            'alias': row['IS_alias'],
            'start': int(row['isBegin']),
            'end':   int(row['isEnd']),
            'strand':row['strand'],
            'type':  row['type'],
        })

print(f"[plot] IS elementen: {len(IS_DATA)}")

# Flanking genen IS6110 — uit GFF3 lookup
# ORC1/DEAH ATPase: 3069321-3070133 (+)
# IS987/IS6110:     3071623-3072977 (-)
# Cas2:             3074883-3075224 (-)
FLANKING = {
    'orc1':  {'start': 3069321, 'end': 3070133, 'strand': '+',
               'label': 'ORC1/DEAH\nATPase', 'col': '#2980B9'},
    'is6110':{'start': 3071623, 'end': 3072977, 'strand': '-',
               'label': 'IS987\nIS6110', 'col': '#C0392B'},
    'cas2':  {'start': 3074883, 'end': 3075224, 'strand': '-',
               'label': 'Cas2', 'col': '#16A085'},
}

FAM_COL = {
    'IS256':'#534AB7','IS110':'#185FA5','IS21':'#3B6D11',
    'ISNCY':'#993C1D','ISL3':'#0F6E56','IS200/IS605':'#BA7517',
    'IS3':'#A32D2D','IS5':'#854F0B','IS481':'#888780',
}
IS6110_COL = '#C0392B'

def pos_to_deg(pos):
    return (pos / genome_size) * 360

# Circos
circos = Circos({contig: genome_size}, space=0)
sector = circos.get_sector(contig)
gff = Gff(GFF_FILE)

# -----------------------------------------------------------------------
# TRACK 1: CDS — smal en transparant, alleen als context
# -----------------------------------------------------------------------
t_cds_plus = sector.add_track((93, 98))
t_cds_plus.axis(fc='#F5F3EE', ec='#D8D4CC', lw=0.3)
t_cds_plus.genomic_features(
    gff.extract_features("CDS", target_strand=1),
    fc='#A8C8E8', lw=0, alpha=0.4
)

t_cds_min = sector.add_track((88, 93))
t_cds_min.axis(fc='#F5F3EE', ec='#D8D4CC', lw=0.3)
t_cds_min.genomic_features(
    gff.extract_features("CDS", target_strand=-1),
    fc='#F0C898', lw=0, alpha=0.4
)

# -----------------------------------------------------------------------
# TRACK 2: IS elementen — breed en duidelijk
# -----------------------------------------------------------------------
t_is_plus = sector.add_track((76, 86))
t_is_plus.axis(fc='#FDFAF5', ec='#C8C0B0', lw=0.5)

t_is_min = sector.add_track((66, 76))
t_is_min.axis(fc='#FDFAF5', ec='#C8C0B0', lw=0.5)

# Track labels
t_is_plus.text("+ strand", fontsize=6, color='#888780')
t_is_min.text("− strand", fontsize=6, color='#888780')

for d in IS_DATA:
    is6110 = d['alias'] == 'IS987'
    col    = IS6110_COL if is6110 else FAM_COL.get(d['fam'], '#888780')
    alpha  = 1.0 if d['type'] == 'c' else 0.35
    ec     = '#7B241C' if is6110 else 'none'
    lw     = 1.5 if is6110 else 0

    isplus = d['strand'] in ('+', '?')
    track  = t_is_plus if isplus else t_is_min
    track.rect(d['start'], d['end'], fc=col, ec=ec, lw=lw, alpha=alpha)

# -----------------------------------------------------------------------
# TRACK 3: Flanking genen IS6110 — aparte prominente track
# -----------------------------------------------------------------------
t_flank = sector.add_track((56, 65))
t_flank.axis(fc='#F8FBF8', ec='#B8D4BC', lw=0.5)
t_flank.text("flanking", fontsize=6, color='#888780')

for key, g in FLANKING.items():
    t_flank.rect(
        g['start'], g['end'],
        fc=g['col'], ec='white', lw=1.0, alpha=0.95
    )
    mid = (g['start'] + g['end']) / 2
    mid_deg = pos_to_deg(mid)
    circos.text(
        g['label'],
        r=53, deg=mid_deg,
        adjust_rotation=True,
        orientation='vertical',
        size=7, color=g['col'], fontweight='bold'
    )

# -----------------------------------------------------------------------
# IS6110 label met pijl op buitenring
# -----------------------------------------------------------------------
is6110_mid = (FLANKING['is6110']['start'] + FLANKING['is6110']['end']) / 2
is6110_deg = pos_to_deg(is6110_mid)
circos.text(
    "IS987 / IS6110 ★",
    r=101, deg=is6110_deg,
    adjust_rotation=True,
    orientation='vertical',
    size=8, color=IS6110_COL, fontweight='bold'
)

# -----------------------------------------------------------------------
# Positie ticks
# -----------------------------------------------------------------------
for mb in range(0, int(genome_size/1e6)+1):
    pos = mb * 1e6
    if pos <= genome_size:
        deg = pos_to_deg(pos)
        circos.line(r=(86, 98), deg_lim=(deg, deg), arc=False,
                    color='#B0ACA4', lw=0.5)
        circos.text(
            f"{mb}M", r=103, deg=deg,
            adjust_rotation=True, size=6.5, color='#888780'
        )

# Centretekst
circos.text(sample, r=0, deg=0, size=9, fontweight='bold', color='#2c2c2a')
circos.text(f"{genome_size/1e6:.2f} Mb", r=0, deg=180,
            size=7.5, color='#888780')

# -----------------------------------------------------------------------
# Plot + legenda
# -----------------------------------------------------------------------
fig = circos.plotfig(figsize=(11, 11))

handles = []
for fam, col in FAM_COL.items():
    n = sum(1 for d in IS_DATA if d['fam'] == fam)
    if n > 0:
        handles.append(mpatches.Patch(fc=col, ec='none',
                                      label=f"{fam}  (n={n})"))
handles.append(mpatches.Patch(fc=IS6110_COL, ec='#7B241C', lw=1,
                               label="IS987 / IS6110  ★"))
handles += [
    mpatches.Patch(fc='#A8C8E8', ec='none', alpha=0.6, label='CDS + strand'),
    mpatches.Patch(fc='#F0C898', ec='none', alpha=0.6, label='CDS − strand'),
    mpatches.Patch(fc='#2980B9', ec='none', label='ORC1/DEAH ATPase (flanking)'),
    mpatches.Patch(fc='#16A085', ec='none', label='Cas2 (flanking)'),
    mpatches.Patch(fc='grey',    ec='none', alpha=0.35, label='partial IS element'),
]
fig.legend(handles=handles, loc='lower center', ncol=4,
           fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.01))

# Opslaan
out_png = OUT_DIR / f"{sample}_IS_circular.png"
out_svg = OUT_DIR / f"{sample}_IS_circular.svg"
fig.savefig(out_png, dpi=300, bbox_inches='tight')
fig.savefig(out_svg, dpi=300, bbox_inches='tight')
plt.close()
print(f"[plot] Opgeslagen: {out_png}")
print(f"[plot] Opgeslagen: {out_svg}")
