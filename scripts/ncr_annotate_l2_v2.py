#!/usr/bin/env python3
"""
L2 v2: MEME de novo + 目级参考锚定
对每个 L2 目标科独立运行 MEME，用同目参考物种做 motif→元件映射

与 L1 的关键区别:
- 参考来源: 同目所有科的 detailed 物种 (而非同科)
- MEME: 仅目标科 NCR (de novo 发现目标科特异的 motif)
- FIMO: 目标科 + 目级参考物种 NCR (用于 motif 锚定)
- 无参考物种时仍可运行 (motif 标记为 conserved)

用法:
  mamba run -n ncr_meme python ncr_annotate_l2_v2.py --family Cyprinidae
  mamba run -n ncr_meme python ncr_annotate_l2_v2.py --order Cypriniformes
"""
import os, sys, json, argparse, shutil
import subprocess
import pandas as pd
import numpy as np
from collections import defaultdict
from pathlib import Path
from datetime import datetime

sys.path.insert(0, os.path.dirname(__file__))

# 复用 L1 流水线模块
from ncr_annotate_family import (
    get_ncr_info, extract_ncr_sequence, prepare_family_ncr,
    run_meme, _run_fimo_with_meme, parse_fimo_output,
    match_motifs_to_elements, generate_annotations,
    load_reference_annotations, normalize_tas_names,
    _create_3prime_fasta, _merge_meme_outputs, run_cmd
)
from ncr_msa_refine import (
    run_mafft, build_alignment_map, get_ref_msa_columns,
    learn_offset_from_reference, apply_offset_refinement,
    extract_elements_from_msa
)
from ncr_structure_validate import validate_all_hits

# ===================== 配置 =====================
FASTA_DIR       = "/home/zengjl/data/mitogenomes/fasta_no_annot"
GFF3_DIR        = "/home/zengjl/data/mitogenomes/gff3_no_annot"
DETAIL_CSV      = "/home/zengjl/WorkSpace/NCR_research/doc/statistics/ncr_species_detail.csv"
CURATED_CSV     = "/home/zengjl/WorkSpace/NCR_research/doc/references/reference_elements_curated.csv"
OUTPUT_BASE     = "/home/zengjl/WorkSpace/NCR_research/annotations/L2_v2"
TMP_DIR         = "/mnt/SSD_R0/tmp_zengjl/l2_v2"
CONDA_ENV       = "ncr_meme"
RNAFOLD_BIN     = "/home/zengjl/miniforge3/envs/NCR_research/bin/RNAfold"


# ===================== 目级参考加载 =====================

def load_order_references(order, curated_csv=CURATED_CSV):
    """加载同目所有科的参考注释 (跨科聚合)"""
    if not os.path.exists(curated_csv):
        return []
    curated = pd.read_csv(curated_csv)
    order_curated = curated[
        (curated['order'] == order) &
        (curated['qc_status'].isin(['PASS', 'FLAG']))
    ]
    annotations = []
    for _, row in order_curated.iterrows():
        ncr_info = get_ncr_info(row['accession'])
        if ncr_info is None:
            continue
        annotations.append({
            'accession': row['accession'],
            'element_type': row['element_type'],
            'ncr_pos_start': int(row['ncr_pos_start']),
            'ncr_pos_end': int(row['ncr_pos_end']),
            'genome_start': int(row['genome_start']),
            'genome_end': int(row['genome_end']),
            'note': row.get('note', ''),
            'source_family': row.get('family', ''),
        })
    return annotations


def prepare_family_ncr_with_refs(family, detail_df, order_refs, out_dir, max_seqs=50):
    """提取目标科 NCR + 目级参考物种 NCR (合并 FASTA)"""
    # 目标科 NCR
    ncr_records, fasta_path = prepare_family_ncr(family, detail_df, out_dir, max_seqs)

    # 添加目级参考物种 (不同科的 reference accessions)
    ref_accessions = set(r['accession'] for r in order_refs)
    family_accessions = set(detail_df[detail_df['family'] == family]['accession'])

    extra_refs = ref_accessions - family_accessions
    if not extra_refs:
        return ncr_records, fasta_path

    # 为每个额外参考物种提取 NCR 并追加到 FASTA
    appended = 0
    with open(fasta_path, 'a') as f:
        for acc in extra_refs:
            ncr = get_ncr_info(acc)
            if ncr is None:
                continue
            seq = extract_ncr_sequence(acc, ncr)
            if seq is None:
                continue
            sp_name = "unknown"
            sp_rows = detail_df[detail_df['accession'] == acc]
            if len(sp_rows) > 0:
                sp_name = str(sp_rows.iloc[0]['species_name'])
            f.write(f">{acc} {sp_name}\n{seq}\n")
            ncr_records[acc] = {
                'accession': acc, 'species_name': sp_name,
                'ncr_start': ncr['ncr_start'], 'ncr_end': ncr['ncr_end'],
                'family': str(sp_rows.iloc[0]['family']) if len(sp_rows) > 0 else '',
                'order': str(sp_rows.iloc[0]['order']) if len(sp_rows) > 0 else '',
                'class': str(sp_rows.iloc[0]['class']) if len(sp_rows) > 0 else '',
                'phylum': str(sp_rows.iloc[0]['phylum']) if len(sp_rows) > 0 else '',
                'genus': str(sp_rows.iloc[0]['genus']) if len(sp_rows) > 0 else '',
                'seq': seq,
            }
            appended += 1

    print(f"    追加了 {appended} 个目级参考物种到 FIMO FASTA")
    return ncr_records, fasta_path


# ===================== L2 单科处理 =====================

def process_l2_family(family, args):
    """L2 v2 处理单个科"""
    print(f"\n{'='*60}")
    print(f"L2 v2: {family}")
    print(f"{'='*60}")

    detail_df = pd.read_csv(DETAIL_CSV)
    family_sp = detail_df[detail_df['family'] == family]
    n_total = len(family_sp)
    n_with_ncr = sum(1 for a in family_sp['accession'] if get_ncr_info(a))
    order = str(detail_df[detail_df['family'] == family]['order'].iloc[0])
    order_dir = order.replace(' ', '_')

    print(f"  目: {order}, 总物种: {n_total}, 有NCR: {n_with_ncr}")

    if n_with_ncr < 3:
        print(f"  NCR<3, 跳过")
        return None

    # 加载目级参考
    order_refs = load_order_references(order)
    order_refs_norm = normalize_tas_names(order_refs)
    n_order_ref = len(set(r['accession'] for r in order_refs_norm))
    elem_types = sorted(set(r['element_type'] for r in order_refs_norm))
    print(f"  目级参考: {n_order_ref} 物种, {len(order_refs_norm)} 条注释")
    print(f"  元件类型: {elem_types}")

    # 输出目录
    out_dir = os.path.join(OUTPUT_BASE, order_dir, family.replace(' ', '_'))
    os.makedirs(out_dir, exist_ok=True)

    run_id = f"L2v2_{family}_{datetime.now().strftime('%Y%m%d_%H%M%S')}"
    meme_params = {'nmotifs': args.nmotifs, 'minw': args.minw, 'maxw': args.maxw,
                   'mod': 'zoops', 'dna': True}

    # Step 1: 提取 NCR + 合并目级参考
    print(f"  Step 1: 提取 NCR (max {args.max_seqs} 条) + 目级参考...")
    ncr_records, fasta_path = prepare_family_ncr_with_refs(
        family, detail_df, order_refs_norm, out_dir, args.max_seqs)
    print(f"    共 {len(ncr_records)} 条 NCR (含目级参考)")

    # Step 2: MEME (仅目标科, 不含参考物种)
    # 创建仅目标科的 FASTA
    family_only_fa = os.path.join(out_dir, f"{family}_ncr_family_only.fa")
    family_accs = set(detail_df[detail_df['family'] == family]['accession'])
    with open(family_only_fa, 'w') as fout:
        with open(fasta_path) as fin:
            write = False
            for line in fin:
                if line.startswith('>'):
                    acc = line[1:].split()[0]
                    write = acc in family_accs
                if write:
                    fout.write(line)

    family_ncr_count = sum(1 for a in family_accs if a in ncr_records)
    print(f"  Step 2: MEME de novo ({family_ncr_count} 目标科物种)...")
    motifs, meme_out = run_meme(family_only_fa, out_dir, args.nmotifs,
                                 args.minw, args.maxw, args.timeout)
    if motifs is None:
        print(f"  MEME 失败")
        return None
    print(f"    发现 {len(motifs)} 个 motif")

    # Step 2b: CSB 域 MEME
    csb_fasta = os.path.join(out_dir, f"{family}_ncr_3prime.fa")
    _create_3prime_fasta(family_only_fa, csb_fasta, args.csb_3prime_frac)
    print(f"  Step 2b: CSB域 MEME (nmotifs={args.csb_nmotifs})...")
    csb_motifs, csb_meme_out = run_meme(csb_fasta, out_dir,
                                         args.csb_nmotifs, args.minw, args.maxw, args.timeout)
    if csb_motifs:
        for m in csb_motifs:
            m['id'] = 'CSB-' + m['id']
        print(f"    发现 {len(csb_motifs)} 个 CSB 域 motif")
        all_motifs = motifs + csb_motifs
        merged_meme_txt = os.path.join(out_dir, f"{family}_ncr_merged_meme.txt")
        _merge_meme_outputs(meme_out, csb_meme_out, merged_meme_txt)
        fimo_meme_src = merged_meme_txt
    else:
        all_motifs = motifs
        fimo_meme_src = meme_out

    # Step 3: FIMO (全 FASTA = 目标科 + 目级参考)
    print(f"  Step 3: FIMO (含目级参考物种)...")
    fimo_out, fimo_hits = _run_fimo_with_meme(fimo_meme_src, fasta_path, out_dir, family)
    if fimo_hits is None:
        return None
    total_hits = sum(len(v) for v in fimo_hits.values())
    print(f"    FIMO: {total_hits} hits")

    # Step 4: motif→元件 映射 (用目级参考)
    if order_refs_norm:
        print(f"  Step 4: 目级参考锚定...")
        motif_to_element, match_details = match_motifs_to_elements(
            all_motifs, fimo_hits, order_refs_norm, ncr_records)
        print(f"    映射: {len(motif_to_element)} 个 motif→元件")
        for mid, etype in sorted(motif_to_element.items()):
            print(f"      {mid} → {etype}")
    else:
        print(f"  Step 4: 无目级参考, 所有 motif 标记为 conserved")
        motif_to_element = {}
        match_details = []

    # 未匹配的 motif → conserved
    for m in all_motifs:
        if m['id'] not in motif_to_element:
            motif_to_element[m['id']] = 'conserved'

    # Step 5: MSA 边界修正
    print(f"  Step 5: MSA 边界修正...")
    try:
        aln_path = run_mafft(fasta_path, out_dir)
        if aln_path:
            aln_map, aln_len = build_alignment_map(aln_path)
            ref_msa_cols = get_ref_msa_columns(aln_map, order_refs_norm) if order_refs_norm else {}

            # Offset refinement (用目级参考)
            if order_refs_norm:
                offset_map, offset_details = learn_offset_from_reference(
                    fimo_hits, motif_to_element, order_refs_norm)
                if offset_map:
                    fimo_hits = apply_offset_refinement(
                        fimo_hits, motif_to_element, offset_map, ncr_records)
                    print(f"    偏移修正: {len(offset_map)} 种元件类型")

            # MSA 直接提取 (补充 MEME 漏掉的元件)
            known_types = set(r['element_type'] for r in order_refs_norm)
            found_types = set(motif_to_element.values())
            missing_types = known_types - found_types - {'conserved'}
            if missing_types:
                print(f"    MEME 未捕获: {missing_types}, 尝试 MSA 直接提取...")
                msa_hits = extract_elements_from_msa(
                    aln_map, ref_msa_cols, missing_types, ncr_records, order_refs_norm)
                if msa_hits:
                    for acc, hits in msa_hits.items():
                        if acc not in fimo_hits:
                            fimo_hits[acc] = []
                        fimo_hits[acc].extend(hits)
                        for h in hits:
                            motif_to_element[h['motif_id']] = h['motif_id'].replace('MSA-DIRECT-', '')
                    print(f"    MSA 直接提取: {sum(len(v) for v in msa_hits.values())} hits")
    except Exception as e:
        print(f"    MSA 步骤出错 (非致命): {e}")

    # Step 6: RNAfold 验证
    print(f"  Step 6: RNAfold 结构验证...")
    try:
        fimo_hits = validate_all_hits(fimo_hits, ncr_records, motif_to_element,
                                       rnafold_bin=RNAFOLD_BIN)
    except Exception as e:
        print(f"    RNAfold 出错 (非致命): {e}")

    # Step 7: 生成注释
    print(f"  Step 7: 生成注释...")
    rows = generate_annotations(fimo_hits, motif_to_element, ncr_records, family,
                                 all_motifs, meme_params, match_details, run_id)
    if rows is None or len(rows) == 0:
        print(f"  无注释产出")
        return None

    df = pd.DataFrame(rows)

    # 位置约束过滤
    df['ncr_pos_frac'] = df.apply(
        lambda row: (row['start'] - ncr_records.get(row['accession'], {}).get('ncr_start', row['start']))
                     / max(1, len(ncr_records.get(row['accession'], {}).get('seq', ''))), axis=1)
    df['ncr_len'] = df['accession'].map(
        lambda a: len(ncr_records.get(a, {}).get('seq', '')))
    df['elem_width'] = df['end'] - df['start'] + 1

    before = len(df)
    # CSB 必须在 NCR 3' 半段; TAS 必须在 NCR 5' 段
    csb_mask = df['element_type'].str.startswith('CSB') & (df['ncr_pos_frac'] < 0.40)
    tas_mask = df['element_type'].str.startswith('TAS') & (df['ncr_pos_frac'] > 0.35)
    # conserved: 宽度合理 + 不在极端位置
    cons_ok = (df['element_type'] == 'conserved') & \
              (df['elem_width'].between(8, 200)) & \
              (df['ncr_pos_frac'].between(0.25, 1.0))
    keep = ~(csb_mask | tas_mask)
    keep[df['element_type'] == 'conserved'] = cons_ok[df['element_type'] == 'conserved']
    df = df[keep].copy()
    print(f"    位置约束过滤: {before} → {len(df)}")

    # 去重: 同 accession+element_type 保留最优 (MSA-refined > struct_valid > qvalue)
    df = df.sort_values(['msa_refined', 'struct_valid', 'fimo_qvalue'],
                         ascending=[False, False, True])
    df = df.groupby(['accession', 'element_type'], as_index=False).first()
    print(f"    去重后: {len(df)}")

    # 移除 conserved 但已经在同 accession 有其他已知元件的冗余
    known_acc = set(df[df['element_type'] != 'conserved']['accession'])
    cons_to_drop = df[(df['element_type'] == 'conserved') &
                       (df['accession'].isin(known_acc))]
    if len(cons_to_drop) > 0:
        df = df.drop(cons_to_drop.index)
        print(f"    移除已知元件物种的 conserved: -{len(cons_to_drop)}")

    df['annotation_layer'] = 'L2'
    df['annotation_method'] = 'l2_meme_de_novo_order_ref'
    # 清理临时列
    df = df.drop(columns=['ncr_pos_frac', 'ncr_len', 'elem_width'], errors='ignore')
    csv_out = os.path.join(out_dir, f'{family}_elements.csv')
    df.to_csv(csv_out, index=False)
    print(f"\n  {family}: {len(df)} 个元件, {df['accession'].nunique()} 物种")
    for et in sorted(df['element_type'].unique()):
        n = len(df[df['element_type'] == et])
        print(f"    {et}: {n}")

    # 保存 run_info
    info = {
        'run_id': run_id, 'family': family, 'order': order,
        'timestamp': datetime.now().isoformat(),
        'ref_mode': 'order',
        'n_order_ref_species': n_order_ref,
        'n_order_ref_annotations': len(order_refs_norm),
        'meme_params': meme_params,
        'n_species_total': n_total,
        'n_species_with_ncr': n_with_ncr,
        'n_annotated_species': df['accession'].nunique(),
        'n_annotated_elements': len(df),
        'motif_to_element': motif_to_element,
        'element_counts': {et: len(df[df['element_type']==et])
                          for et in sorted(df['element_type'].unique())},
    }
    with open(os.path.join(out_dir, f'{family}_run_info.json'), 'w') as f:
        json.dump(info, f, indent=2, default=str)

    return df


# ===================== Order级可视化 =====================

ELEMENT_COLORS = {
    'CSB-1': '#E74C3C', 'CSB-2': '#2980B9', 'CSB-3': '#27AE60',
    'TAS1': '#F39C12', 'TAS2': '#8E44AD', 'TAS3': '#1ABC9C',
    'ETAS': '#D35400', 'conserved': '#BDC3C7',
}
FAMILY_COLORS = [
    '#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd',
    '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf',
    '#aec7e8', '#ffbb78', '#98df8a', '#ff9896', '#c5b0d5',
]


def plot_order(order, base_dir=OUTPUT_BASE):
    """为一个目生成汇总 plot，物种按 family 聚类，参考物种标红"""
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        import matplotlib.patches as mpatches
    except ImportError:
        print("  matplotlib 不可用，跳过 plot")
        return

    order_dir = os.path.join(base_dir, order.replace(' ', '_'))
    if not os.path.isdir(order_dir):
        return

    # 收集所有科的 CSV
    all_data = []
    families = []
    for fam in sorted(os.listdir(order_dir)):
        csv_path = os.path.join(order_dir, fam, f'{fam}_elements.csv')
        if os.path.exists(csv_path):
            df = pd.read_csv(csv_path)
            if len(df) > 0:
                all_data.append(df)
                families.append(fam)

    if not all_data:
        print(f"  {order}: 无数据，跳过 plot")
        return

    df_all = pd.concat(all_data, ignore_index=True)

    # 获取每个 accession 的 NCR 信息和 family
    species_info = {}  # acc → {ncr_len, ncr_start, family, species_name, is_ref}
    detail_df = pd.read_csv(DETAIL_CSV)
    ref_accs = set(detail_df[detail_df['ncr_status'] == 'detailed']['accession'])

    for acc in df_all['accession'].unique():
        # NCR info
        ncr_len = None
        ncr_start = None
        info = get_ncr_info(acc)
        if info:
            ncr_len = info['ncr_end'] - info['ncr_start'] + 1
            ncr_start = info['ncr_start']

        # family and name
        fam_rows = df_all[df_all['accession'] == acc]
        fam = str(fam_rows['family'].iloc[0]) if 'family' in fam_rows.columns else ''
        sp = str(fam_rows['species_name'].iloc[0]) if 'species_name' in fam_rows.columns else acc

        if ncr_len and ncr_len > 0:
            species_info[acc] = {
                'ncr_len': ncr_len, 'ncr_start': ncr_start,
                'family': fam, 'species_name': sp,
                'is_ref': acc in ref_accs,
            }

    if not species_info:
        print(f"  {order}: 无法获取 NCR 信息，跳过 plot")
        return

    # 排序：按 family 聚合，family 内按 NCR 长度排序
    # 计算每个 family 的平均 NCR 长度用于 family 排序
    fam_avg_ncr = {}
    for fam in families:
        fam_accs = [a for a, si in species_info.items() if si['family'] == fam]
        if fam_accs:
            fam_avg_ncr[fam] = sum(species_info[a]['ncr_len'] for a in fam_accs) / len(fam_accs)

    # family 按平均 NCR 长度排序（相似 NCR 结构的科相邻）
    families_sorted = sorted(families, key=lambda f: fam_avg_ncr.get(f, 0))

    # 构建物种排序列表
    species_order = []
    for fam in families_sorted:
        fam_sp = [(acc, species_info[acc]) for acc in species_info
                   if species_info[acc]['family'] == fam]
        fam_sp.sort(key=lambda x: x[1]['ncr_len'])
        species_order.extend(fam_sp)

    n_species = len(species_order)

    # 创建图形
    fig_height = max(6, n_species * 0.32)
    fig, ax = plt.subplots(figsize=(16, fig_height))

    # Family 颜色映射
    fam_color_map = {}
    for i, fam in enumerate(families_sorted):
        fam_color_map[fam] = FAMILY_COLORS[i % len(FAMILY_COLORS)]

    used_types = set()
    prev_fam = None

    for i, (acc, sinfo) in enumerate(species_order):
        y = n_species - 1 - i

        # Family 分隔线
        if sinfo['family'] != prev_fam:
            if prev_fam is not None:
                ax.axhline(y=y + 0.5, color='#cccccc', linewidth=0.8, linestyle='--', zorder=0)
            prev_fam = sinfo['family']

        # NCR 横线
        lw = 2.5 if sinfo['is_ref'] else 1.0
        line_color = '#ffcccc' if sinfo['is_ref'] else '#e8e8e8'  # ref 浅红背景
        ax.plot([0, sinfo['ncr_len']], [y, y], color=line_color, linewidth=lw, zorder=1)

        # 元件矩形
        sub = df_all[df_all['accession'] == acc]
        for _, row in sub.iterrows():
            etype = row['element_type']
            ns = sinfo['ncr_start']
            if ns is None:
                continue
            start_ncr = row['start'] - ns + 1
            end_ncr = row['end'] - ns + 1
            if start_ncr < 1 or end_ncr > sinfo['ncr_len']:
                continue
            width = end_ncr - start_ncr + 1
            color = ELEMENT_COLORS.get(etype, '#95A5A6')
            used_types.add(etype)
            alpha = 0.85 if row.get('confidence') == 'high' else 0.5
            rect = mpatches.FancyBboxPatch(
                (start_ncr, y - 0.3), width, 0.6,
                boxstyle="round,pad=0.05", facecolor=color, edgecolor='black',
                linewidth=0.3, alpha=alpha, zorder=2)
            ax.add_patch(rect)

        # 物种名（参考物种红色加粗）
        sp_name = sinfo['species_name'][:40]
        label_color = '#cc0000' if sinfo['is_ref'] else 'black'
        label_weight = 'bold' if sinfo['is_ref'] else 'normal'
        ax.text(-max(si['ncr_len'] for _, si in species_order) * 0.02, y,
                sp_name, ha='right', va='center', fontsize=6.5,
                fontstyle='italic', color=label_color, fontweight=label_weight)

    # Family 标签（左侧）
    fam_positions = {}
    for acc, sinfo in species_order:
        fam = sinfo['family']
        if fam not in fam_positions:
            fam_positions[fam] = []
        fam_positions[fam].append(species_order.index((acc, sinfo)))

    # 在右侧标注 family 名
    max_ncr = max(si['ncr_len'] for _, si in species_order)
    for fam, positions in fam_positions.items():
        mid_y = n_species - 1 - (positions[0] + positions[-1]) / 2
        ax.text(max_ncr * 1.02, mid_y, fam,
                ha='left', va='center', fontsize=7, fontweight='bold',
                color=fam_color_map.get(fam, '#333333'))

    ax.set_xlim(-max_ncr * 0.12, max_ncr * 1.15)
    ax.set_ylim(-1, n_species)
    ax.set_xlabel("NCR position (bp, 5' → 3')", fontsize=10)
    ax.set_title(f'{order} — L2 NCR Element Annotation\n'
                 f'{len(families_sorted)} families, {n_species} species, {len(df_all)} elements',
                 fontsize=13, fontweight='bold')
    ax.set_yticks([])
    for s in ['top', 'right', 'left']:
        ax.spines[s].set_visible(False)

    # Legend
    legend_patches = [mpatches.Patch(color=ELEMENT_COLORS[t], label=t)
                      for t in sorted(used_types)]
    ax.legend(handles=legend_patches, loc='upper right', fontsize=8, framealpha=0.9)

    plt.tight_layout()
    out_path = os.path.join(order_dir, f'{order}_L2_plot.png')
    plt.savefig(out_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"\n  📊 Plot: {out_path}")
    print(f"     {n_species} species, {len(families_sorted)} families, {len(df_all)} elements")


# ===================== 批量运行 =====================

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='L2 v2: MEME de novo + 目级参考锚定')
    parser.add_argument('--family', help='单个科名')
    parser.add_argument('--order', help='目名 (处理该目所有 L2 科)')
    parser.add_argument('--all', action='store_true', help='处理所有 L2 科')
    parser.add_argument('--nmotifs', type=int, default=15, help='MEME motif 数量')
    parser.add_argument('--minw', type=int, default=6, help='MEME 最小 motif 宽度')
    parser.add_argument('--maxw', type=int, default=30, help='MEME 最大 motif 宽度')
    parser.add_argument('--csb-nmotifs', type=int, default=8,
                        help='CSB 域 MEME motif 数量')
    parser.add_argument('--csb-3prime-frac', type=float, default=0.4,
                        help='NCR 3\'段比例')
    parser.add_argument('--max-seqs', type=int, default=50,
                        help='每科最多取样物种数')
    parser.add_argument('--timeout', type=int, default=1800,
                        help='MEME 超时 (秒)')
    parser.add_argument('--plot-only', action='store_true',
                        help='仅生成 plot (不重新跑 MEME)')
    args = parser.parse_args()

    os.makedirs(TMP_DIR, exist_ok=True)
    os.makedirs(OUTPUT_BASE, exist_ok=True)
    detail = pd.read_csv(DETAIL_CSV)

    # 确定 L2 目标科: 同目内有 L1 科的目中的非 L1 科
    l1_fams = set(detail[detail['ncr_status'] == 'detailed']['family'])
    all_l1_orders = set()
    for fam in l1_fams:
        rows = detail[detail['family'] == fam]
        if len(rows) > 0:
            all_l1_orders.add(str(rows.iloc[0]['order']))

    l2_fams = set()
    for order in all_l1_orders:
        order_fams = set(detail[detail['order'] == order]['family'].dropna())
        l2_fams.update(order_fams - l1_fams)

    # 组织 L2 科按 order 分组
    l2_by_order = defaultdict(list)
    for fam in sorted(l2_fams):
        rows = detail[detail['family'] == fam]
        if len(rows) > 0:
            l2_by_order[str(rows.iloc[0]['order'])].append(fam)

    print(f"L1 科: {len(l1_fams)}, L2 目标科: {len(l2_fams)}")

    if args.plot_only:
        # 仅生成 plot
        if args.order:
            plot_order(args.order)
        elif args.all:
            for order in sorted(l2_by_order.keys()):
                try:
                    plot_order(order)
                except Exception as e:
                    print(f"  {order} plot: {e}")
        else:
            print("--plot-only 需要配合 --order 或 --all")
        sys.exit(0)

    if args.family:
        process_l2_family(args.family, args)
    elif args.order:
        order_l2 = set(detail[(detail['order'] == args.order)]['family'].dropna()) - l1_fams
        for fam in sorted(order_l2):
            try:
                process_l2_family(fam, args)
            except Exception as e:
                print(f"  {fam}: {e}")
        # Order 完成后生成汇总 plot
        try:
            plot_order(args.order)
        except Exception as e:
            print(f"  plot_order 出错: {e}")
    elif args.all:
        for order, fams in sorted(l2_by_order.items()):
            print(f"\n{'='*60}")
            print(f"Order: {order} ({len(fams)} families)")
            print(f"{'='*60}")
            for fam in fams:
                try:
                    process_l2_family(fam, args)
                except Exception as e:
                    print(f"  {fam}: {e}")
            # Order 完成后生成汇总 plot
            try:
                plot_order(order)
            except Exception as e:
                print(f"  plot_order 出错: {e}")
    else:
        print("用法: --family Cyprinidae | --order Cypriniformes | --all")
        print(f"\n{len(l2_fams)} 个 L2 目标科: {sorted(l2_fams)[:10]}...")
