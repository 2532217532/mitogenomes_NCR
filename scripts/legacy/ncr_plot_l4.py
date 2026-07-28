#!/usr/bin/env python3
"""L4 可视化 — 每个辐鳍鱼科一张 plot"""
import os, sys, re
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

sys.path.insert(0, '/home/zengjl/WorkSpace/NCR_research/scripts')
from ncr_annotate_family import get_ncr_info

ANNOTATIONS_BASE = '/home/zengjl/WorkSpace/NCR_research/annotations/L4'
ELEMENT_COLORS = {
    'TAS': '#F39C12', 'CSB-D': '#1ABC9C', 'CSB-1': '#E74C3C',
    'CSB-2': '#2980B9', 'CSB-3': '#27AE60',
    'teleost_GCGGG': '#8E44AD', 'T-homopolymer': '#95A5A6',
}

def plot_family(family, order):
    csv_path = os.path.join(ANNOTATIONS_BASE, order, family, f'{family}_elements.csv')
    if not os.path.exists(csv_path): return
    df = pd.read_csv(csv_path)
    if len(df) == 0: return

    species_ncr = {}
    for acc in df['accession'].unique():
        info = get_ncr_info(acc)
        if info:
            species_ncr[acc] = info['ncr_end'] - info['ncr_start'] + 1
    if len(species_ncr) < 2: return

    species_order = sorted(species_ncr.keys(), key=lambda x: species_ncr[x])
    n = len(species_order)
    fig, ax = plt.subplots(figsize=(14, max(4, n*0.3)))
    used_types = set()

    for i, acc in enumerate(species_order):
        ncr_len = species_ncr[acc]
        ncr_start = get_ncr_info(acc)['ncr_start']
        y = n - 1 - i
        ax.plot([0, ncr_len], [y, y], color='lightgray', lw=1, zorder=1)

        sub = df[df['accession'] == acc]
        for _, row in sub.iterrows():
            s = row['genome_start'] - ncr_start + 1
            e = row['genome_end'] - ncr_start + 1
            if s < 1 or e > ncr_len: continue
            c = ELEMENT_COLORS.get(row['element_type'], '#95A5A6')
            used_types.add(row['element_type'])
            rect = mpatches.FancyBboxPatch((s, y-0.3), e-s+1, 0.6, boxstyle="round,pad=0.05",
                                           facecolor=c, edgecolor='black', lw=0.3, alpha=0.7, zorder=2)
            ax.add_patch(rect)

        sp = df[df['accession']==acc]['species_name'].iloc[0][:35]
        ax.text(-ncr_len*0.02, y, sp, ha='right', va='center', fontsize=6, fontstyle='italic')

    ax.set_xlim(-max(species_ncr.values())*0.15, max(species_ncr.values())*1.05)
    ax.set_ylim(-1, n)
    ax.set_xlabel("NCR position (bp, 5'→3')", fontsize=9)
    ax.set_title(f'{family} (L4) — {n} sp, {len(df)} elements', fontsize=11, fontweight='bold')
    ax.set_yticks([])
    for sp in ['top','right','left']: ax.spines[sp].set_visible(False)
    handles = [mpatches.Patch(color=ELEMENT_COLORS[t], label=t) for t in sorted(used_types)]
    if handles:
        ax.legend(handles=handles, loc='upper right', fontsize=7, framealpha=0.9)
    plt.tight_layout()
    out = os.path.join(ANNOTATIONS_BASE, order, family, f'{family}_plot.png')
    plt.savefig(out, dpi=120, bbox_inches='tight')
    plt.close()

if __name__ == '__main__':
    for order in sorted(os.listdir(ANNOTATIONS_BASE)):
        od = os.path.join(ANNOTATIONS_BASE, order)
        if not os.path.isdir(od): continue
        for family in sorted(os.listdir(od)):
            plot_family(family, order)
            print(f'  {order}/{family}')
    print('Done')
