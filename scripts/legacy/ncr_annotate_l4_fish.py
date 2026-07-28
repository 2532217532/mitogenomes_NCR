#!/usr/bin/env python3
"""
L4: 辐鳍鱼纲 (Actinopterygii) NCR 元件 motif 扫描注释

文献依据: Satoh/Iwasaki et al. (MitoFish/MitoAnnotator), 鱼类 CR 结构研究

Motif 模式:
  TAS:        ATGN{8,9}CAT/TAT  → NCR 5' 端 (前30%)
  CSB-D:      TTC(11)T / TTA(11)CTC  → 中央域 (20-60%)
  CSB-1(CSB-I):  ATA(15)ATA  → CSB 域, CSB-2 上游 80-150bp
  CSB-2(CSB-II): AAACCCC NNNN CCCCC  → CSB 域 (后50%)
  CSB-3(CSB-III): AAACCCCC  → CSB 域, CSB-2 下游 30-80bp
  Teleost:    GCGGG  → 3' 端 (后10%)
  T-homopolymer: T{6,}  → 全NCR

输出: annotations/L4/{order}/{family}/{family}_elements.csv
"""

import os, re, sys, json
import pandas as pd
import numpy as np
from collections import defaultdict
from datetime import datetime
from concurrent.futures import ProcessPoolExecutor, as_completed
from tqdm import tqdm

# ===================== 配置 =====================
FASTA_DIR       = "/home/zengjl/data/mitogenomes/fasta_no_annot"
GFF3_DIR        = "/home/zengjl/data/mitogenomes/gff3_no_annot"
DETAIL_CSV      = "/home/zengjl/WorkSpace/NCR_research/doc/statistics/ncr_species_detail.csv"
OUTPUT_BASE     = "/home/zengjl/WorkSpace/NCR_research/annotations/L4"
MAX_WORKERS     = 128  # 充分利用 CPU
CONDA_ENV       = "NCR_research"
RNAFOLD_BIN     = "/home/zengjl/miniforge3/envs/NCR_research/bin/RNAfold"

# ===================== Motif 定义 =====================
# 文献共识 motif → regex (DNA 字母表, case-insensitive)

MOTIFS = {
    'TAS': {
        'patterns': [r'ATG[A-Z]{8,9}CAT', r'ATG[A-Z]{8,9}TAT'],
        'position': '5prime',      # NCR 前 30%
        'position_frac': 0.3,
        'max_per_species': 4,
        'description': 'Termination Associated Sequence',
    },
    'CSB-D': {
        'patterns': [r'TTC[A-Z]{11}T', r'TTA[A-Z]{11}CTC'],
        'position': 'central',     # NCR 20-60%
        'position_frac': (0.2, 0.6),
        'max_per_species': 2,
        'description': 'Central domain conserved block D',
    },
    'CSB-1': {
        'patterns': [r'ATA[A-Z]{15}ATA'],
        'position': '3prime',      # NCR 后 50%
        'position_frac': 0.5,
        'max_per_species': 2,
        'description': 'Conserved Sequence Block 1 (CSB-I)',
    },
    'CSB-2': {
        'patterns': [r'AAACCCC[A-Z]{4}CCCCC'],
        'position': '3prime',      # NCR 后 50%
        'position_frac': 0.5,
        'max_per_species': 2,
        'description': 'Conserved Sequence Block 2 (CSB-II, C-rich)',
    },
    'CSB-3': {
        'patterns': [r'AAACCCCC'],
        'position': '3prime',      # NCR 后 50%
        'position_frac': 0.5,
        'max_per_species': 2,
        'description': 'Conserved Sequence Block 3 (CSB-III, A-rich)',
    },
    'teleost_GCGGG': {
        'patterns': [r'GCGGG'],
        'position': '3prime_tail',  # NCR 最后 10%
        'position_frac': 0.1,
        'max_per_species': 3,
        'description': 'Conserved teleost motif at 3\' terminus',
    },
    'T-homopolymer': {
        'patterns': [r'T{6,}'],
        'position': 'any',
        'position_frac': None,
        'max_per_species': 5,
        'description': 'T-homopolymer stretch',
    },
}

# ===================== NCR 提取 =====================

def get_ncr_info(acc):
    """从 GFF3 获取 NCR 位置 (多级回退)"""
    gff = os.path.join(GFF3_DIR, f"{acc}.gff")
    if not os.path.exists(gff):
        return None
    try:
        dloop = None
        misc_ncr = None
        gene_features = []
        genome_size = None
        with open(gff) as f:
            for line in f:
                if line.startswith('#'):
                    m = re.match(r'##sequence-region\s+\S+\s+\d+\s+(\d+)', line)
                    if m: genome_size = int(m.group(1))
                    continue
                p = line.strip().split('\t')
                if len(p) < 9: continue
                feat, start, end = p[2], int(p[3]), int(p[4])
                if feat == 'D_loop':
                    dloop = {'ncr_start': start, 'ncr_end': end}
                    break
                if feat in ('misc_feature','sequence_feature','repeat_region') and misc_ncr is None:
                    if re.search(r'non.coding|NCR|control.region|D.loop.region|major\s+non|origin.*replicat', p[8], re.I):
                        misc_ncr = {'ncr_start': start, 'ncr_end': end}
                if feat in ('gene','CDS','tRNA','rRNA'):
                    gene_features.append((start, end))
                if feat == 'region':
                    genome_size = genome_size or end
            if dloop or misc_ncr:
                return dloop or misc_ncr
            if gene_features and genome_size:
                merged = sorted(set(gene_features))
                m2 = []
                for s, e in merged:
                    if m2 and s <= m2[-1][1] + 1:
                        m2[-1] = (m2[-1][0], max(m2[-1][1], e))
                    else:
                        m2.append((s, e))
                if len(m2) >= 2:
                    gaps = []
                    for i in range(len(m2)-1):
                        g = m2[i+1][0] - m2[i][1] - 1
                        if g >= 50: gaps.append((g, m2[i][1]+1, m2[i+1][0]-1))
                    cg = m2[0][0] - 1 + (genome_size - m2[-1][1])
                    if cg >= 50: gaps.append((cg, m2[-1][1]+1, m2[0][0]-1))
                    if gaps:
                        gaps.sort(reverse=True)
                        return {'ncr_start': gaps[0][1], 'ncr_end': gaps[0][2]}
    except Exception:
        pass
    return None


def get_ncr_sequence(acc, ncr_info):
    """提取 NCR 序列"""
    fasta = os.path.join(FASTA_DIR, f"{acc}.fasta")
    if not os.path.exists(fasta): return None
    try:
        with open(fasta) as f:
            f.readline()
            seq = ''.join(l.strip() for l in f)
        return seq[ncr_info['ncr_start']-1:ncr_info['ncr_end']]
    except Exception:
        return None


# ===================== Motif 扫描 =====================

def scan_motifs_in_ncr(acc, ncr_seq, ncr_start, species_name, family, order, cls, phylum, genus):
    """在单个物种 NCR 中扫描所有 motif, 返回注释记录列表"""
    ncr_len = len(ncr_seq)
    annotations = []

    for elem_name, motif_def in MOTIFS.items():
        hits = []

        for pattern in motif_def['patterns']:
            for m in re.finditer(pattern, ncr_seq, re.IGNORECASE):
                start = m.start() + 1  # 1-based NCR
                end = m.end()

                # 位置约束
                pos_frac = start / ncr_len
                pos_type = motif_def['position']

                if pos_type == '5prime' and pos_frac > motif_def['position_frac']:
                    continue  # TAS 必须在 NCR 前段
                if pos_type == '3prime' and pos_frac < 0.5:
                    continue  # CSB 必须在 NCR 后段
                if pos_type == 'central':
                    lo, hi = motif_def['position_frac']
                    if pos_frac < lo or pos_frac > hi:
                        continue
                if pos_type == '3prime_tail':
                    if pos_frac < (1.0 - motif_def['position_frac']):
                        continue  # 必须在最后 10%

                hits.append({
                    'start': start, 'end': end,
                    'sequence': ncr_seq[start-1:end],
                    'pattern': pattern[:30],
                })

        # 去重: 同一起始位置只保留最长的
        hits.sort(key=lambda x: (x['start'], -len(x['sequence'])))
        unique = []
        seen_starts = set()
        for h in hits:
            if h['start'] not in seen_starts:
                unique.append(h)
                seen_starts.add(h['start'])

        # 限制每物种每类型数量
        unique = unique[:motif_def['max_per_species']]

        for h in unique:
            annotations.append({
                'accession': acc,
                'species_name': species_name,
                'family': family,
                'order': order,
                'class': cls,
                'phylum': phylum,
                'genus': genus,
                'element_type': elem_name,
                'genome_start': ncr_start + h['start'] - 1,
                'genome_end': ncr_start + h['end'] - 1,
                'strand': '+',
                'motif_sequence': h['sequence'],
                'ncr_pos_start': h['start'],
                'ncr_pos_end': h['end'],
                'ncr_length': ncr_len,
                'annotation_method': 'l4_motif_scan',
                'annotation_layer': 'L4',
                'confidence': 'medium',
                'motif_pattern': h['pattern'],
                'motif_description': motif_def['description'],
            })

    return annotations


# ===================== 主流程 =====================

def process_species(acc):
    """处理单个物种, 返回注释记录列表"""
    ncr_info = get_ncr_info(acc)
    if ncr_info is None:
        return []

    ncr_seq = get_ncr_sequence(acc, ncr_info)
    if ncr_seq is None or len(ncr_seq) < 50:
        return []

    return scan_motifs_in_ncr(
        acc, ncr_seq, ncr_info['ncr_start'],
        species_meta[acc]['species_name'],
        species_meta[acc]['family'],
        species_meta[acc]['order'],
        species_meta[acc]['class'],
        species_meta[acc]['phylum'],
        species_meta[acc]['genus'],
    )


# Global for multiprocessing
species_meta = {}


def main():
    global species_meta

    print("=" * 60)
    print("L4: 辐鳍鱼纲 NCR 元件 motif 扫描注释")
    print("=" * 60)

    # 加载数据
    detail = pd.read_csv(DETAIL_CSV)
    fish_classes = ['Actinopteri', 'Actinopterygii']
    fish = detail[detail['class'].isin(fish_classes)]

    # 排除 L1 已处理的 fish order (用 L1 MEME 结果更精确)
    l1_orders = set(detail[detail['ncr_status'] == 'detailed']['order'])
    l4_fish = fish[~fish['order'].isin(l1_orders)]
    # But include L1 orders if we want to supplement - for now, skip L1 orders
    print(f"L1 fish orders (skip): {sorted(l1_orders & set(fish['order']))}")
    print(f"L4 target: {len(l4_fish)} species, {l4_fish['family'].nunique()} families")

    # 构建元数据
    for _, row in l4_fish.iterrows():
        species_meta[row['accession']] = {
            'species_name': row['species_name'],
            'family': row['family'],
            'order': row['order'],
            'class': row['class'],
            'phylum': row['phylum'],
            'genus': row['genus'],
        }

    accessions = sorted(species_meta.keys())
    print(f"Processing {len(accessions)} accessions with {MAX_WORKERS} workers...")

    # 并行处理
    all_annotations = []
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as executor:
        futures = {executor.submit(process_species, acc): acc for acc in accessions}
        pbar = tqdm(total=len(futures), desc="L4 scan", position=0, file=sys.stdout)
        for future in as_completed(futures):
            result = future.result()
            all_annotations.extend(result)
            pbar.update(1)
        pbar.close()

    print(f"Total annotations: {len(all_annotations)}")

    if not all_annotations:
        print("No annotations found!")
        return

    df = pd.DataFrame(all_annotations)

    # 写入每个科的 CSV
    os.makedirs(OUTPUT_BASE, exist_ok=True)
    fam_order = {}
    for _, row in detail.iterrows():
        fam_order[row['family']] = str(row['order']).replace(' ', '_')

    families_written = 0
    for fam, group in df.groupby('family'):
        order_dir = fam_order.get(fam, 'Unknown')
        out_dir = os.path.join(OUTPUT_BASE, order_dir, fam)
        os.makedirs(out_dir, exist_ok=True)
        csv_path = os.path.join(out_dir, f'{fam}_elements.csv')
        group.to_csv(csv_path, index=False)
        families_written += 1

    print(f"Written to {families_written} families in {OUTPUT_BASE}")

    # 摘要
    print(f"\n{'='*60}")
    print("L4 摘要")
    print(f"{'='*60}")
    print(f"物种数: {df['accession'].nunique()}")
    print(f"科数:   {df['family'].nunique()}")
    print(f"元件数: {len(df)}")
    print(f"\n元件类型分布:")
    for etype in sorted(df['element_type'].value_counts().index):
        cnt = df[df['element_type'] == etype].shape[0]
        nsp = df[df['element_type'] == etype]['accession'].nunique()
        print(f"  {etype}: {cnt} hits, {nsp} species")

    # Top orders
    print(f"\n注释最多的目:")
    for order, cnt in df.groupby('order').size().sort_values(ascending=False).head(10).items():
        nsp = df[df['order'] == order]['accession'].nunique()
        print(f"  {order}: {cnt} elements, {nsp} species")


if __name__ == '__main__':
    main()
