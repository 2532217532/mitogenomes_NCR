#!/usr/bin/env python3
"""L4 plots — adapted from ncr_plot_family.py for L4 path"""
import os, sys
sys.path.insert(0, os.path.dirname(__file__))

import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from ncr_annotate_family import get_ncr_info

BASE = '/home/zengjl/WorkSpace/NCR_research/annotations/L4'
COLORS = {
    'CSB-1': '#E74C3C', 'CSB-2': '#2980B9', 'CSB-3': '#27AE60',
    'TAS1': '#F39C12', 'TAS2': '#8E44AD', 'TAS3': '#1ABC9C',
}

_ncr_start_cache = {}
def get_ncr_start(acc):
    if acc in _ncr_start_cache: return _ncr_start_cache[acc]
    info = get_ncr_info(acc)
    _ncr_start_cache[acc] = info['ncr_start'] if info else None
    return _ncr_start_cache[acc]

def plot_fam(order, fam):
    csv = os.path.join(BASE, order, fam, f'{fam}_elements.csv')
    if not os.path.exists(csv): return
    df = pd.read_csv(csv)
    if len(df) == 0: return

    species_ncr = {}
    for acc in df['accession'].unique():
        info = get_ncr_info(acc)
        if info: species_ncr[acc] = info['ncr_end'] - info['ncr_start'] + 1
    if len(species_ncr) < 2: return

    species_order = sorted(species_ncr.keys(), key=lambda x: species_ncr[x])
    n = len(species_order)
    fig, ax = plt.subplots(figsize=(14, max(4, n*0.3)))

    for i, acc in enumerate(species_order):
        ncr_len = species_ncr[acc]
        ncr_s = get_ncr_start(acc)
        y = n - 1 - i
        ax.plot([0, ncr_len], [y, y], color='lightgray', lw=1, zorder=1)
        sub = df[df['accession'] == acc]
        for _, row in sub.iterrows():
            if ncr_s is None: continue
            s = (row.get("start") or row.get("genome_start")) - ncr_s + 1
            e = (row.get("end") or row.get("genome_end")) - ncr_s + 1
            if s < 1 or e > ncr_len: continue
            c = COLORS.get(row['element_type'], '#95A5A6')
            rect = mpatches.FancyBboxPatch((s, y-0.3), e-s+1, 0.6, boxstyle="round,pad=0.05",
                                           facecolor=c, edgecolor='black', lw=0.3, alpha=0.7, zorder=2)
            ax.add_patch(rect)
        sp = df[df['accession']==acc]['species_name'].iloc[0][:35]
        ax.text(-ncr_len*0.02, y, sp, ha='right', va='center', fontsize=6, fontstyle='italic')

    ax.set_xlim(-max(species_ncr.values())*0.15, max(species_ncr.values())*1.05)
    ax.set_ylim(-1, n)
    ax.set_title(f'{fam} (L4 gold ref) — {n} sp, {len(df)} elem', fontsize=11, fontweight='bold')
    ax.set_yticks([])
    [ax.spines[s].set_visible(False) for s in ['top','right','left']]
    used = set(df['element_type'].unique())
    handles = [mpatches.Patch(color=COLORS[t], label=t) for t in sorted(used) if t in COLORS]
    if handles: ax.legend(handles=handles, loc='upper right', fontsize=7, framealpha=0.9)
    plt.tight_layout()
    out = os.path.join(BASE, order, fam, f'{fam}_plot.png')
    plt.savefig(out, dpi=120, bbox_inches='tight')
    plt.close()
    print(f'  ✓ {order}/{fam}: {n} sp, {len(df)} elem')

if __name__ == '__main__':
    for order in sorted(os.listdir(BASE)):
        od = os.path.join(BASE, order)
        if not os.path.isdir(od): continue
        for fam in sorted(os.listdir(od)):
            plot_fam(order, fam)
    print('Done')
