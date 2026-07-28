#!/usr/bin/env python3
"""
NCR 元件可视化 — 每个 family 一张 plot

- 横线 = NCR 全长（按物种 5'→3'）
- 彩色矩形 = 已注释元件（CSB-1/2/3, TAS1/2 等）
- y 轴 = 物种名
- 位置和长度与实际 NCR 坐标对应

输出: doc/annotations/{order}/{family}/{family}_plot.png
"""

import os, re, sys, argparse
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

# 元件配色
ELEMENT_COLORS = {
    'CSB-1': '#E74C3C',   # 红
    'CSB-2': '#2980B9',   # 蓝
    'CSB-3': '#27AE60',   # 绿
    'TAS1':  '#F39C12',   # 橙
    'TAS2':  '#8E44AD',   # 紫
    'TAS3':  '#1ABC9C',   # 青
    'ETAS':  '#D35400',   # 深橙
}
DEFAULT_COLOR = '#95A5A6'  # 灰

ANNOTATIONS_BASE = '/home/zengjl/WorkSpace/NCR_research/annotations/L1'
FASTA_DIR = '/home/zengjl/data/mitogenomes/fasta_no_annot'
GFF3_DIR = '/home/zengjl/data/mitogenomes/gff3_no_annot'


def get_ncr_length(acc):
    """获取 NCR 长度"""
    # 先尝试从 NCR fasta 文件
    ncr_file = os.path.join('/home/zengjl/data/mitogenomes/ncrfasta', f'{acc}.fasta')
    if os.path.exists(ncr_file):
        with open(ncr_file) as f:
            f.readline()
            return len(''.join(l.strip() for l in f))

    # 回退：从 GFF3 D_loop 或基因间区
    from ncr_annotate_family import get_ncr_info
    info = get_ncr_info(acc)
    if info:
        return info['ncr_end'] - info['ncr_start'] + 1

    # 回退：从全基因组和 GFF3
    gff = os.path.join(GFF3_DIR, f'{acc}.gff')
    if os.path.exists(gff):
        with open(gff) as f:
            for line in f:
                if line.startswith('#'): continue
                p = line.strip().split('\t')
                if len(p) >= 5 and p[2] == 'D_loop':
                    return int(p[4]) - int(p[3]) + 1

    return None


def plot_family(family, order=None, ref_accs=None):
    """为单个科生成可视化图"""
    # 查找 CSV
    if order:
        csv_dir = os.path.join(ANNOTATIONS_BASE, order.replace(' ', '_'), family)
    else:
        # 搜索
        csv_dir = None
        for root, dirs, files in os.walk(ANNOTATIONS_BASE):
            if os.path.basename(root) == family:
                csv_dir = root
                break
        if csv_dir is None:
            print(f"  ⚠️ {family}: 未找到目录")
            return

    csv_path = os.path.join(csv_dir, f'{family}_elements.csv')
    if not os.path.exists(csv_path):
        print(f"  ⚠️ {family}: 无 elements.csv")
        return

    df = pd.read_csv(csv_path)
    if len(df) == 0:
        print(f"  ⚠️ {family}: 空 CSV")
        return

    # 获取每个物种的 NCR 长度
    species_ncr = {}
    for acc in df['accession'].unique():
        ncr_len = get_ncr_length(acc)
        if ncr_len:
            species_ncr[acc] = ncr_len

    if not species_ncr:
        print(f"  ⚠️ {family}: 无法获取 NCR 长度")
        return

    # 识别参考物种
    if ref_accs is None:
        ref_accs = set()

    # 排序：参考物种在顶部，然后按 NCR 长度
    ref_species = [a for a in species_ncr if a in ref_accs]
    nonref_species = [a for a in species_ncr if a not in ref_accs]
    ref_species.sort(key=lambda x: species_ncr[x])
    nonref_species.sort(key=lambda x: species_ncr[x])
    species_order = ref_species + nonref_species
    n_species = len(species_order)

    # 创建图形
    fig_height = max(4, n_species * 0.35)
    fig, ax = plt.subplots(figsize=(14, fig_height))

    # 元件类型 legend
    used_types = set()

    for i, acc in enumerate(species_order):
        is_ref = acc in ref_accs
        ncr_len = species_ncr[acc]
        y = n_species - 1 - i  # 从上到下

        # NCR 横线（参考物种加粗）
        lw = 2.0 if is_ref else 1.0
        ax.plot([0, ncr_len], [y, y], color='lightgray', linewidth=lw, zorder=1)

        # 元件矩形
        sub = df[df['accession'] == acc]
        for _, row in sub.iterrows():
            etype = row['element_type']

            ncr_start = get_ncr_start_for_acc(acc)
            if ncr_start is None:
                continue

            start_ncr = row['start'] - ncr_start + 1
            end_ncr = row['end'] - ncr_start + 1

            if start_ncr < 1 or end_ncr > ncr_len:
                continue

            width = end_ncr - start_ncr + 1
            color = ELEMENT_COLORS.get(etype, DEFAULT_COLOR)
            used_types.add(etype)

            alpha = 0.8 if row.get('confidence') == 'high' else 0.5
            rect = mpatches.FancyBboxPatch(
                (start_ncr, y - 0.3), width, 0.6,
                boxstyle="round,pad=0.05", facecolor=color, edgecolor='black',
                linewidth=0.5, alpha=alpha, zorder=2
            )
            ax.add_patch(rect)

        # 物种名（参考物种红色加粗）
        sp_name = df[df['accession'] == acc]['species_name'].iloc[0]
        sp_name = sp_name[:35]
        label_color = 'red' if is_ref else 'black'
        label_weight = 'bold' if is_ref else 'normal'
        ax.text(-ncr_len * 0.02, y, sp_name, ha='right', va='center', fontsize=7,
                fontstyle='italic', color=label_color, fontweight=label_weight)

    # 标注
    ax.set_xlim(-max(species_ncr.values()) * 0.15, max(species_ncr.values()) * 1.05)
    ax.set_ylim(-1, n_species)
    ax.set_xlabel('NCR position (bp, 5\' → 3\')', fontsize=10)
    ax.set_title(f'{family} — NCR Element Annotation\n{len(species_order)} species, {len(df)} elements',
                 fontsize=12, fontweight='bold')
    ax.set_yticks([])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)

    # Legend
    legend_patches = [mpatches.Patch(color=ELEMENT_COLORS[t], label=t) for t in sorted(used_types)]
    ax.legend(handles=legend_patches, loc='upper right', fontsize=8, framealpha=0.9)

    plt.tight_layout()
    out_path = os.path.join(csv_dir, f'{family}_plot.png')
    plt.savefig(out_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  ✓ {family}: {n_species} sp, {len(df)} elements → {out_path}")


# Cache for NCR start positions
_ncr_start_cache = {}

def get_ncr_start_for_acc(acc):
    """获取 NCR 在基因组中的起始位置"""
    if acc in _ncr_start_cache:
        return _ncr_start_cache[acc]

    from ncr_annotate_family import get_ncr_info
    info = get_ncr_info(acc)
    if info:
        _ncr_start_cache[acc] = info['ncr_start']
        return info['ncr_start']

    _ncr_start_cache[acc] = None
    return None


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('family', nargs='?', help='科名，省略则处理所有已完成的科')
    args = parser.parse_args()

    # 需要 matplotlib 在 ncr_meme 环境
    import importlib
    try:
        importlib.import_module('matplotlib')
    except ImportError:
        print("需要 matplotlib，安装中...")
        import subprocess
        subprocess.run(['mamba', 'install', '-n', 'ncr_meme', '-c', 'conda-forge', 'matplotlib', '-y'])

    # 预加载参考物种列表
    sys.path.insert(0, '/home/zengjl/WorkSpace/NCR_research/scripts')
    from ncr_annotate_family import load_reference_annotations
    detail = pd.read_csv('/home/zengjl/WorkSpace/NCR_research/doc/statistics/ncr_species_detail.csv')
    fam_ref_map = {}
    for fam in detail[detail['ncr_status'] == 'detailed']['family'].unique():
        anns = load_reference_annotations(fam, detail)
        fam_ref_map[fam] = set(a['accession'] for a in anns)

    if args.family:
        plot_family(args.family, ref_accs=fam_ref_map.get(args.family, set()))
    else:
        for order in sorted(os.listdir(ANNOTATIONS_BASE)):
            order_dir = os.path.join(ANNOTATIONS_BASE, order)
            if not os.path.isdir(order_dir): continue
            for family in sorted(os.listdir(order_dir)):
                family_dir = os.path.join(order_dir, family)
                if not os.path.isdir(family_dir): continue
                plot_family(family, order, ref_accs=fam_ref_map.get(family, set()))
