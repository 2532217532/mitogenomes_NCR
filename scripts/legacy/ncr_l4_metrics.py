#!/usr/bin/env python3
"""
L4 进化约束指标 + 可视化

Valdar Score: 系统发育加权保守性
Mutual Information: 列对共变检测 (TAS茎环)
4-panel 可视化: 元件分布 + Valdar + MI + 树

用法:
  mamba run -n ncr_meme python ncr_l4_metrics.py Muridae
  mamba run -n ncr_meme python ncr_l4_metrics.py --all-l4
"""

import os, re, sys
import numpy as np
import pandas as pd
from collections import Counter, defaultdict
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
HAS_ETE3 = False  # disable ete3 (Qt issues on headless server)

sys.path.insert(0, os.path.dirname(__file__))
from ncr_annotate_family import get_ncr_info

L1_BASE     = "/home/zengjl/WorkSpace/NCR_research/annotations/L1"
TREE_BASE   = "/home/zengjl/WorkSpace/NCR_research/tree"
DETAIL_CSV  = "/home/zengjl/WorkSpace/NCR_research/doc/statistics/ncr_species_detail.csv"

ELEMENT_COLORS = {
    'CSB-1': '#E74C3C', 'CSB-2': '#2980B9', 'CSB-3': '#27AE60',
    'TAS1': '#F39C12', 'TAS2': '#8E44AD', 'TAS3': '#1ABC9C',
    'conserved': '#95A5A6',
}

# ===================== Valdar Score =====================

def compute_valdar(aln_path, tree_path=None):
    """系统发育加权保守性"""
    # Read MSA
    seqs = {}
    with open(aln_path) as f:
        cur = None; cs = []
        for line in f:
            if line.startswith('>'):
                if cur: seqs[cur] = ''.join(cs)
                cur = line[1:].strip().split()[0]; cs = []
            else: cs.append(line.strip())
        if cur: seqs[cur] = ''.join(cs)

    accessions = list(seqs.keys())
    aln_len = max(len(s) for s in seqs.values())

    # Weights: simplified from tree or p-distance
    weights = _compute_weights(seqs, tree_path, accessions)

    # Valdar per column
    valdar = np.zeros(aln_len)
    for col in range(aln_len):
        chars = []
        w_list = []
        for acc in accessions:
            if col < len(seqs[acc]) and seqs[acc][col] != '-':
                chars.append(seqs[acc][col].upper())
                w_list.append(weights.get(acc, 1.0))
        if not chars: continue

        coverage = len(chars) / len(accessions)
        if coverage < 0.3:  # skip gap-dominated columns
            valdar[col] = np.nan
            continue
        consensus = Counter(chars).most_common(1)[0][0]
        score = sum(w * (1.0 if c == consensus else 0.0) for c, w in zip(chars, w_list))
        valdar[col] = score / sum(w_list)

    return valdar


def _compute_weights(seqs, tree_path, accessions):
    """物种权重: p-distance 均值反比"""
    weights = {}
    if tree_path and os.path.exists(tree_path):
        try:
            with open(tree_path) as f: tree_str = f.read().strip()
            # Simplified: use branch lengths if available
            # For now, fall through to p-distance
        except: pass

    # p-distance based weights
    ref_acc = accessions[0]
    ref_seq = seqs[ref_acc]
    dists = {}
    for acc in accessions:
        if acc == ref_acc: continue
        s = seqs[acc]
        diffs = sum(1 for i in range(min(len(ref_seq), len(s)))
                    if ref_seq[i] != '-' and s[i] != '-' and ref_seq[i] != s[i])
        total = sum(1 for i in range(min(len(ref_seq), len(s)))
                    if ref_seq[i] != '-' and s[i] != '-')
        dists[acc] = diffs / max(total, 1)

    # Weight = 1 / mean distance to top-k neighbors
    for acc in accessions:
        if acc == ref_acc:
            weights[acc] = 1.0
        else:
            d = dists.get(acc, 0.05)
            weights[acc] = 1.0 / max(0.01, d)

    # Normalize
    max_w = max(weights.values())
    weights = {k: v/max_w for k, v in weights.items()}
    return weights


# ===================== Mutual Information =====================

def compute_mi(aln_path, max_dist=40):
    """列对互信息 (间距 3-max_dist bp)"""
    seqs = {}
    with open(aln_path) as f:
        cur = None; cs = []
        for line in f:
            if line.startswith('>'):
                if cur: seqs[cur] = ''.join(cs)
                cur = line[1:].strip().split()[0]; cs = []
            else: cs.append(line.strip())
        if cur: seqs[cur] = ''.join(cs)

    accessions = list(seqs.keys())
    aln_len = max(len(s) for s in seqs.values())

    # Single-column entropy
    def col_entropy(col):
        chars = [seqs[acc][col].upper() for acc in accessions
                 if col < len(seqs[acc]) and seqs[acc][col] != '-']
        if len(chars) < 5: return 0, {}
        counts = Counter(chars)
        total = sum(counts.values())
        probs = {c: n/total for c, n in counts.items()}
        h = -sum(p * np.log2(p) for p in probs.values())
        return h, probs

    # Joint entropy
    def joint_entropy(i, j):
        pairs = []
        for acc in accessions:
            if i < len(seqs[acc]) and j < len(seqs[acc]):
                ci, cj = seqs[acc][i], seqs[acc][j]
                if ci != '-' and cj != '-':
                    pairs.append((ci.upper(), cj.upper()))
        if len(pairs) < 5: return 0
        counts = Counter(pairs)
        total = sum(counts.values())
        probs = [n/total for n in counts.values()]
        return -sum(p * np.log2(p) for p in probs)

    # Compute MI for all pairs within max_dist
    mi_pairs = []
    for i in range(aln_len):
        hi, _ = col_entropy(i)
        if hi == 0: continue
        gap_i = sum(1 for acc in accessions if i < len(seqs[acc]) and seqs[acc][i] == '-')
        if gap_i > len(accessions) * 0.5: continue

        for j in range(i+3, min(aln_len, i+max_dist+1)):
            hj, _ = col_entropy(j)
            if hj == 0: continue
            gap_j = sum(1 for acc in accessions if j < len(seqs[acc]) and seqs[acc][j] == '-')
            if gap_j > len(accessions) * 0.5: continue

            hij = joint_entropy(i, j)
            mi = hi + hj - hij
            if mi > 0.1:
                mi_pairs.append((i, j, mi))

    # Filter significant
    if len(mi_pairs) < 10: return []
    mi_vals = [x[2] for x in mi_pairs]
    mean_mi = np.mean(mi_vals)
    std_mi = np.std(mi_vals)
    threshold = mean_mi + 3 * std_mi

    significant = [(i, j, mi) for i, j, mi in mi_pairs if mi > threshold]
    return significant


# ===================== 4-Panel Visualization =====================

def plot_l4_metrics(family, order_dir=None):
    """生成 4-panel 图"""
    # Locate files
    if order_dir is None:
        for root, dirs, files in os.walk(L1_BASE):
            if os.path.basename(root) == family:
                order_dir = os.path.dirname(root).replace(L1_BASE+'/', '')
                l1_dir = root
                break
        else:
            print(f"  ⚠️ {family}: not found in L1"); return
    else:
        l1_dir = os.path.join(L1_BASE, order_dir, family)

    csv_path = os.path.join(l1_dir, f'{family}_elements.csv')
    aln_path = os.path.join(l1_dir, f'{family}_ncr_aln.fa')
    tree_path = os.path.join(TREE_BASE, order_dir, family, f'{family}.treefile')
    out_path = os.path.join(l1_dir, f'{family}_metrics.png')

    if not os.path.exists(csv_path): print(f"  ⚠️ no CSV"); return
    if not os.path.exists(aln_path): print(f"  ⚠️ no MSA"); return

    # Load data
    ann = pd.read_csv(csv_path)
    valdar = compute_valdar(aln_path, tree_path)
    mi_pairs = compute_mi(aln_path)

    # Compute NCR-species mapping
    species_ncr = {}
    cache = {}
    for acc in ann['accession'].unique():
        if acc not in cache:
            info = get_ncr_info(acc)
            cache[acc] = info['ncr_end']-info['ncr_start']+1 if info else 0
        if cache[acc] > 0: species_ncr[acc] = cache[acc]

    so = sorted(species_ncr.keys(), key=lambda x: species_ncr[x])
    n_sp = len(so)

    # Reference species
    # Reference species: those from curated reference CSV
    ref_csv = '/home/zengjl/WorkSpace/NCR_research/doc/references/reference_elements_curated.csv'
    ref_accs = set()
    if os.path.exists(ref_csv):
        ref_all = pd.read_csv(ref_csv)
        ref_accs = set(ref_all[ref_all['family']==family]['accession'].unique())
    if not ref_accs:
        ref_accs = set(ann['accession'].unique()[:2])  # fallback

    # Element type → MSA column mapping (approximate)
    elem_col_ranges = {}
    for et in ann['element_type'].unique():
        sub = ann[ann['element_type']==et]
        if 'msa_col_range' in sub.columns:
            ranges = sub['msa_col_range'].dropna().unique()
            if len(ranges) > 0:
                r = ranges[0]
                parts = r.split('-')
                if len(parts)==2:
                    try: elem_col_ranges[et] = (int(parts[0]), int(parts[1]))
                    except: pass

    aln_len = len(valdar)

    # ---- Plot (3 panels) ----
    fig = plt.figure(figsize=(18, 15))
    gs = GridSpec(3, 1, figure=fig, height_ratios=[3, 1.5, 2])

    # Panel 1: Element distribution
    ax1 = fig.add_subplot(gs[0])
    for i, acc in enumerate(so):
        ncr_len = species_ncr[acc]
        info = get_ncr_info(acc); ncr_s = info['ncr_start'] if info else 0
        y = n_sp - 1 - i
        is_ref = acc in ref_accs
        ax1.plot([0, ncr_len], [y, y], color='lightgray', lw=1.5 if is_ref else 0.8, zorder=1)
        sub = ann[ann['accession']==acc]
        for _, r in sub.iterrows():
            s = r['start']-ncr_s+1; e = r['end']-ncr_s+1
            if s<1 or e>ncr_len: continue
            c = ELEMENT_COLORS.get(r['element_type'], '#95A5A6')
            ax1.add_patch(mpatches.FancyBboxPatch((s, y-0.3), e-s+1, 0.6, boxstyle="round,pad=0.02",
                          facecolor=c, edgecolor='black', lw=0.2, alpha=0.7, zorder=2))
        sp = ann[ann['accession']==acc]['species_name'].iloc[0][:30]
        clr = 'red' if is_ref else 'black'
        ax1.text(-ncr_len*0.02, y, sp, ha='right', va='center', fontsize=5, fontstyle='italic', color=clr)
    ax1.set_xlim(-max(species_ncr.values())*0.12, max(species_ncr.values())*1.05)
    ax1.set_ylim(-1, n_sp)
    ax1.set_title(f'{family} ({order_dir}) — {n_sp} sp, {len(ann)} elements', fontsize=11, fontweight='bold')
    ax1.set_yticks([]); [ax1.spines[s].set_visible(False) for s in ['top','right','left']]

    # Legend
    used_types = set(ann['element_type'].unique())
    handles = [mpatches.Patch(color=ELEMENT_COLORS[t], label=t) for t in sorted(used_types) if t in ELEMENT_COLORS]
    if handles: ax1.legend(handles=handles, fontsize=6, loc='upper right', ncol=len(handles))

    # Panel 2: Valdar Score
    ax2 = fig.add_subplot(gs[1])
    x = np.arange(len(valdar))
    mask = ~np.isnan(valdar)
    # Smoothed line (only on valid regions)
    w = 20
    smooth = np.full_like(valdar, np.nan)
    valid = valdar[mask]
    if len(valid) > w:
        s = np.convolve(valid, np.ones(w)/w, mode='same')
        smooth[mask] = s
    ax2.plot(x, smooth, color='steelblue', linewidth=1.2)
    mean_val = np.nanmean(valdar)
    ax2.axhline(y=mean_val, color='gray', linestyle='--', alpha=0.5, linewidth=0.8)
    for et, (cs, ce) in elem_col_ranges.items():
        ax2.axvspan(cs, ce, alpha=0.12, color=ELEMENT_COLORS.get(et, 'gray'))
    ax2.set_xlim(0, aln_len)
    ax2.set_ylabel('Valdar', fontsize=9)
    ax2.set_title(f'Valdar Score (mean={mean_val:.2f})', fontsize=9)
    ax2.spines['top'].set_visible(False); ax2.spines['right'].set_visible(False)

    # Panel 3: MI scatter
    ax3 = fig.add_subplot(gs[2])
    if mi_pairs:
        mi_i, mi_j, mi_v = zip(*mi_pairs)
        sizes = [max(v*80, 15) for v in mi_v]
        ax3.scatter(mi_i, mi_j, c=mi_v, cmap='Reds', s=sizes, alpha=0.85,
                    edgecolors='darkred', linewidth=0.5)
    ax3.set_xlim(0, aln_len); ax3.set_ylim(0, aln_len)
    ax3.set_aspect('equal')
    ax3.set_xlabel('MSA column i', fontsize=9)
    ax3.set_ylabel('MSA column j', fontsize=9)
    ax3.set_title(f'Mutual Information ({len(mi_pairs)} pairs, |i-j|≤40bp)', fontsize=9)
    ax3.spines['top'].set_visible(False); ax3.spines['right'].set_visible(False)

    # Save standalone tree (separate file, not in combined plot)
    tree_out = os.path.join(TREE_BASE, order_dir, family, f'{family}_tree.png')
    if tree_path and os.path.exists(tree_path) and not os.path.exists(tree_out):
        _save_standalone_tree(tree_path, tree_out, ref_accs, so)

    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  ✓ {family}: {out_path}")


def _parse_newick(nwk_str):
    """Parse Newick string, return root node"""
    nwk_str = nwk_str.replace('\n', '').strip().rstrip(';')
    def parse(s, pos):
        if s[pos] == '(':
            children = []; pos += 1
            while s[pos] != ')':
                child, pos = parse(s, pos)
                children.append(child)
                if s[pos] == ',': pos += 1
            pos += 1
            name, pos = _read_name_len(s, pos)
            return {'name': name, 'children': children, 'length': 0}, pos
        else:
            name, pos = _read_name_len(s, pos)
            return {'name': name, 'children': [], 'length': 0}, pos
    def _read_name_len(s, pos):
        end = pos
        while end < len(s) and s[end] not in (',', ')', ';', ':'):
            end += 1
        name = s[pos:end]; pos = end
        if pos < len(s) and s[pos] == ':':
            pos += 1; end = pos
            while end < len(s) and s[end] not in (',', ')', ';'):
                end += 1
            pos = end
        return name, pos
    root, _ = parse(nwk_str, 0)
    return root


def _get_leaf_names(node):
    """Get all leaf names from tree"""
    if not node['children']:
        return [node['name']]
    names = []
    for c in node['children']:
        names.extend(_get_leaf_names(c))
    return names


def _draw_cladogram_aligned(ax, tree_path, ref_accs, species_order, panel_accessions=None):
    """Draw cladogram, pruned to panel_accessions, aligned to species_order"""
    with open(tree_path) as f:
        nwk = f.read().strip()
    root = _parse_newick(nwk)
    all_leaves = _get_leaf_names(root)

    # Filter to species in element panel
    if panel_accessions:
        keep = set()
        for leaf in all_leaves:
            for pa in panel_accessions:
                if leaf in pa or pa in leaf:
                    keep.add(leaf); break
        all_leaves = [l for l in all_leaves if l in keep]

    if len(all_leaves) < 2:
        ax.text(0.5, 0.5, 'Too few matching species', ha='center', va='center', fontsize=8)
        return []

    # Map leaf names to species_order indices
    so_map = {}
    for i, acc in enumerate(species_order):
        if not isinstance(acc, str): continue
        for leaf in all_leaves:
            if leaf in acc or acc in leaf:
                so_map[leaf] = i; break
    for leaf in all_leaves:
        if leaf not in so_map:
            so_map[leaf] = len(species_order) + all_leaves.index(leaf)

    # Assign y positions based on species_order (only for filtered leaves)
    leaf_set = set(all_leaves)
    sorted_leaves = sorted(all_leaves, key=lambda l: so_map.get(l, 9999))

    leaves = []
    def layout(node):
        if not node['children']:
            if node['name'] in leaf_set:
                node['y'] = sorted_leaves.index(node['name'])
                leaves.append(node)
                return node['y']
            return None
        ys = [y for c in node['children'] if (y := layout(c)) is not None]
        if ys:
            node['y'] = sum(ys) / len(ys)
            return node['y']
        return None
    layout(root)

    # Draw cladogram
    max_depth = 8
    def draw(node, depth=0, py=None, px=None):
        x = depth
        y = getattr(node, 'y', None)
        if y is None:
            for c in node['children']:
                draw(c, depth, py, px)
            return
        if px is not None and py is not None:
            ax.plot([px, x], [py, y], 'k-', lw=0.6, alpha=0.6)
        for c in node['children']:
            draw(c, depth+1, y, x)
    draw(root)

    for leaf in leaves:
        color = 'red' if leaf['name'] in ref_accs else 'black'
        weight = 'bold' if leaf['name'] in ref_accs else 'normal'
        ax.text(max_depth + 0.3, leaf['y'], leaf['name'][:25], fontsize=4,
                color=color, fontweight=weight, va='center')

    n_shown = len(leaves)
    ax.set_ylim(-1, n_shown if n_shown > 0 else len(species_order))
    ax.set_xlim(-0.5, max_depth + 5)
    ax.set_xticks([]); ax.set_yticks([])
    [ax.spines[s].set_visible(False) for s in ['top','right','left','bottom']]
    return leaves


def _save_standalone_tree(tree_path, out_path, ref_accs, species_order):
    """Save standalone phylogram in tree/ directory"""
    import matplotlib.pyplot as plt2
    fig2, ax2 = plt2.subplots(figsize=(8, max(4, len(species_order)*0.2)))
    with open(tree_path) as f: nwk = f.read().strip()
    root = _parse_newick(nwk)
    all_leaves = _get_leaf_names(root)

    so_map = {}
    for i, acc in enumerate(species_order):
        if not isinstance(acc, str): continue
        for leaf in all_leaves:
            if leaf in acc or acc in leaf:
                so_map[leaf] = i; break
    for leaf in all_leaves:
        if leaf not in so_map:
            so_map[leaf] = len(species_order) + all_leaves.index(leaf)
    sorted_leaves = sorted(all_leaves, key=lambda l: so_map.get(l, 9999))

    leaves = []
    def layout2(node, y0=0):
        if not node['children']:
            node['y'] = sorted_leaves.index(node['name']) if node['name'] in sorted_leaves else len(leaves)
            node['x'] = 0
            leaves.append(node)
            return node['y']
        ys = [layout2(c) for c in node['children']]
        node['y'] = sum(ys)/len(ys); node['x'] = 0
        return node['y']
    layout2(root)

    max_depth = 10
    def draw2(node, depth=0, py=None, px=None):
        x, y = depth, node['y']
        if px is not None: ax2.plot([px,x], [py,y], 'k-', lw=0.6, alpha=0.6)
        for c in node['children']: draw2(c, depth+1, y, x)
    draw2(root)

    for leaf in leaves:
        c = 'red' if leaf['name'] in ref_accs else 'black'
        ax2.text(max_depth+0.3, leaf['y'], leaf['name'][:30], fontsize=5, color=c,
                 fontweight='bold' if leaf['name'] in ref_accs else 'normal', va='center')
    ax2.set_ylim(-1, len(species_order)); ax2.set_xlim(-0.5, max_depth+6)
    ax2.set_xticks([]); ax2.set_yticks([])
    ax2.set_title(os.path.basename(out_path).replace('.png',''), fontsize=9)
    [ax2.spines[s].set_visible(False) for s in ['top','right','left','bottom']]
    plt2.tight_layout(); plt2.savefig(out_path, dpi=150); plt2.close()
    print(f"  ✓ Tree: {out_path}")


if __name__ == '__main__':
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument('family', nargs='?')
    p.add_argument('--all-l4', action='store_true')
    args = p.parse_args()

    detail = pd.read_csv(DETAIL_CSV)

    if args.family:
        order = str(detail[detail['family']==args.family]['order'].iloc[0]).replace(' ','_')
        plot_l4_metrics(args.family, order)
    elif args.all_l4:
        l1_fams = detail[detail['ncr_status']=='detailed']['family'].unique()
        for fam in sorted(l1_fams):
            n = len(detail[detail['family']==fam])
            if n >= 10:
                try:
                    order = str(detail[detail['family']==fam]['order'].iloc[0]).replace(' ','_')
                    plot_l4_metrics(fam, order)
                except Exception as e:
                    print(f"  ❌ {fam}: {e}")
