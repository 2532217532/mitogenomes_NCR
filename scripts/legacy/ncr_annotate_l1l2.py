#!/usr/bin/env python3
"""
NCR 元件注释 — Layer 1 & Layer 2
- Layer 1: 科内有参考物种 → 同科 motif 迁移
- Layer 2: 目内有参考、科内无 → 跨科保守 motif 搜索
- 输出按 family 物种数降序排列

策略：
1. 从85个已知 CSB/TAS 的参考物种提取元件序列
2. Layer1: 同科内用参考物种的 CSB/TAS 序列做模糊匹配 + 位置约束
3. Layer2: 同目内用保守 CSB2(poly-C)/CSB3(A-rich)/TAS(TACAT) motif 搜索
"""

import os, re, sys
import pandas as pd
from collections import defaultdict

# ===================== 配置 =====================
FASTA_DIR       = "/home/zengjl/data/mitogenomes/fasta_no_annot"
GFF3_DIR        = "/home/zengjl/data/mitogenomes/gff3_no_annot"
DETAIL_CSV      = "/home/zengjl/WorkSpace/NCR_research/doc/statistics/ncr_species_detail.csv"
FAMILY_CSV      = "/home/zengjl/WorkSpace/NCR_research/doc/statistics/ncr_family_summary.csv"
OUTPUT_CSV      = "/home/zengjl/WorkSpace/NCR_research/doc/annotations/ncr_elements_l1l2.csv"
CONDA_ENV       = "NCR_research"

# CSB 元件名称归一化映射
CSB_NORMALIZE = {
    'CSB1': 'CSB-1', 'CSB-1': 'CSB-1',
    'CSB-I': 'CSB-1', 'CSBI': 'CSB-1',
    'CSB2': 'CSB-2', 'CSB-2': 'CSB-2',
    'CSB-II': 'CSB-2', 'CSBII': 'CSB-2',
    'CSB3': 'CSB-3', 'CSB-3': 'CSB-3',
    'CSB-III': 'CSB-3', 'CSBIII': 'CSB-3',
}

# CSB/TAS 保守核心 motifs（用于 Layer2 跨科搜索）
# 来自文献调研结果
CORE_MOTIFS = {
    "CSB-1": {
        "pattern": r"GACATA",  # CSB1 最保守核心
        "context_len": 30,
        "expect_near_trna_phe": True,
        "max_per_species": 2,
    },
    "CSB-2": {
        "pattern": r"C{6,}",   # poly-C >=6
        "context_len": 20,
        "expect_near_trna_phe": True,
        "max_per_species": 3,
    },
    "CSB-3": {
        "pattern": r"AAAA[ACGT]{0,3}AAA",  # A-rich block
        "context_len": 20,
        "expect_near_trna_phe": True,
        "max_per_species": 3,
    },
    "TAS": {
        "pattern": r"TACAT.{3,20}ATGTA",  # TAS palindrome
        "context_len": 15,
        "expect_near_trna_phe": False,  # TAS is at 5' end of NCR
        "max_per_species": 3,
    },
}

# ===================== Step 1: 提取参考物种元件序列 =====================

def load_reference_elements():
    """从 GFF3 提取 85 个参考物种的 CSB/TAS 元件精确位置和序列"""
    df = pd.read_csv(DETAIL_CSV)
    detailed = df[df['ncr_status'] == 'detailed']

    ref_elements = []
    for _, row in detailed.iterrows():
        acc = row['accession']
        gff_file = os.path.join(GFF3_DIR, f"{acc}.gff")
        if not os.path.exists(gff_file):
            continue

        # 从 GFF3 提取 sequence_feature 中的 CSB/TAS
        try:
            with open(gff_file) as f:
                for line in f:
                    if line.startswith('#'):
                        continue
                    parts = line.strip().split('\t')
                    if len(parts) < 9:
                        continue
                    feat_type, start, end, attrs = parts[2], parts[3], parts[4], parts[8]

                    if feat_type != 'sequence_feature':
                        continue

                    note = ""
                    m = re.search(r'Note=([^;]+)', attrs)
                    if m:
                        note = m.group(1)

                    # 分类元件类型
                    elem_type = None
                    if re.search(r'CSB\s*-?\s*[IVX\d]+', note, re.IGNORECASE):
                        m2 = re.search(r'(CSB\s*-?\s*[IVX\d]+)', note, re.IGNORECASE)
                        raw = m2.group(1).strip().upper().replace(' ', '-').replace('--', '-')
                        # 归一化 CSB 名称: CSB1/CSB-I/CSBI → CSB-1
                        elem_type = CSB_NORMALIZE.get(raw, raw)
                    elif re.search(r'\bTAS\b|termination\s*associated\s*sequence', note, re.IGNORECASE):
                        elem_type = "TAS"
                    elif re.search(r'ETAS', note, re.IGNORECASE):
                        elem_type = "ETAS"
                    else:
                        continue

                    ref_elements.append({
                        'accession': acc,
                        'family': row['family'],
                        'order': row['order'],
                        'class': row['class'],
                        'element_type': elem_type,
                        'start': int(start),
                        'end': int(end),
                        'note': note,
                    })
        except Exception:
            pass

    return ref_elements


def load_genome_sequence(acc):
    """加载物种全基因组序列"""
    fasta_file = os.path.join(FASTA_DIR, f"{acc}.fasta")
    if not os.path.exists(fasta_file):
        return None
    try:
        with open(fasta_file) as f:
            f.readline()
            return ''.join(line.strip() for line in f)
    except Exception:
        return None


def extract_element_sequence(seq, start, end, context=0):
    """从全基因组提取元件序列（1-based坐标）"""
    if seq is None:
        return None
    s = max(0, start - 1 - context)
    e = min(len(seq), end + context)
    return seq[s:e]


# ===================== Step 2: Layer1 同科搜索 =====================

def search_layer1(ref_elements, detail_df):
    """
    Layer 1: 同科 motif 迁移
    对每个有参考的科，用参考物种的 CSB/TAS 序列搜索科内所有物种
    """
    # 按科组织参考数据
    ref_by_family = defaultdict(list)
    for elem in ref_elements:
        ref_by_family[elem['family']].append(elem)

    # 有参考的科列表
    ref_families = set(ref_by_family.keys())

    annotations = []

    for family in ref_families:
        refs = ref_by_family[family]
        # 科内所有物种
        family_species = detail_df[detail_df['family'] == family]['accession'].tolist()

        for acc in family_species:
            seq = load_genome_sequence(acc)
            if seq is None:
                continue

            # 获取该物种的 NCR 位置
            gff_info = get_ncr_location(acc)
            ncr_start = gff_info.get('ncr_start')
            ncr_end = gff_info.get('ncr_end')

            # 对每个参考元件类型进行搜索
            for ref in refs:
                # 获取参考物种的元件序列
                ref_seq = load_genome_sequence(ref['accession'])
                if ref_seq is None:
                    continue
                ref_elem_seq = extract_element_sequence(ref_seq, ref['start'], ref['end'])
                if ref_elem_seq is None:
                    continue

                # 在同科目标物种中搜索
                results = search_motif_in_species(
                    seq, ref_elem_seq, ref['element_type'],
                    ncr_start, ncr_end, method='layer1_family_transfer',
                    ref_acc=ref['accession']
                )

                for r in results:
                    r['accession'] = acc
                    r['annotation_layer'] = 'L1'
                    r['family'] = family
                    r['order'] = ref['order']
                    r['class'] = ref['class']
                    r['reference_accession'] = ref['accession']
                    r['reference_sequence'] = ref_elem_seq
                    annotations.append(r)

    return annotations


def search_layer2(ref_elements, detail_df):
    """
    Layer 2: 同目跨科搜索
    用保守核心 motif (CSB2 poly-C, CSB3 A-rich, CSB1 GACATA, TAS palindrome)
    在目内有参考但科内无参考的物种中搜索
    """
    ref_orders = set(e['order'] for e in ref_elements)
    ref_families = set(e['family'] for e in ref_elements)

    annotations = []

    for order in ref_orders:
        # 目中所有物种（排除已有参考的科）
        order_species_df = detail_df[(detail_df['order'] == order) &
                                      (~detail_df['family'].isin(ref_families))]

        for _, row in order_species_df.iterrows():
            acc = row['accession']
            seq = load_genome_sequence(acc)
            if seq is None:
                continue

            gff_info = get_ncr_location(acc)
            ncr_start = gff_info.get('ncr_start')
            ncr_end = gff_info.get('ncr_end')

            # 用保守核心 motif 搜索
            for elem_name, motif_info in CORE_MOTIFS.items():
                pattern = motif_info['pattern']
                results = search_motif_pattern_in_species(
                    seq, pattern, elem_name, ncr_start, ncr_end,
                    method='layer2_cross_family',
                    context_len=motif_info['context_len'],
                    max_hits=motif_info.get('max_per_species', 3)
                )

                for r in results:
                    r['accession'] = acc
                    r['family'] = row['family']
                    r['order'] = row['order']
                    r['class'] = row['class']
                    r['annotation_layer'] = 'L2'
                    annotations.append(r)

    return annotations


# ===================== 辅助函数 =====================

def get_ncr_location(acc):
    """从 GFF3 获取 NCR 位置"""
    gff_file = os.path.join(GFF3_DIR, f"{acc}.gff")
    if not os.path.exists(gff_file):
        return {}
    try:
        with open(gff_file) as f:
            for line in f:
                if line.startswith('#'):
                    continue
                parts = line.strip().split('\t')
                if len(parts) < 9:
                    continue
                if parts[2] == 'D_loop':
                    return {
                        'ncr_start': int(parts[3]),
                        'ncr_end': int(parts[4]),
                    }
    except Exception:
        pass
    return {}


def search_motif_in_species(seq, motif_seq, elem_type, ncr_start, ncr_end,
                             method, ref_acc):
    """
    Layer 1: 在目标物种 NCR 内搜索与参考 motif 相似的区域
    使用滑动窗口 + 模糊匹配，高阈值，最多1个匹配
    """
    results = []
    motif_len = len(motif_seq)

    # 搜索范围：限制在 NCR 内
    if ncr_start and ncr_end:
        s, e = ncr_start - 1, ncr_end
    else:
        return []  # L1 必须有 NCR 位置

    region = seq[s:e]
    ncr_len = e - s

    for i in range(0, len(region) - motif_len + 1):
        window = region[i:i + motif_len]
        identity = sum(1 for a, b in zip(window.upper(), motif_seq.upper()) if a == b)
        sim = identity / motif_len

        # L1: 高阈值 (CSB ≥85%, TAS ≥80%)
        if elem_type.startswith('CSB'):
            threshold = 0.85
        elif elem_type == 'TAS':
            threshold = 0.80
        else:
            threshold = 0.80

        if sim >= threshold:
            abs_start = s + i + 1  # 1-based
            abs_end = s + i + motif_len

            # CSB 应在 NCR 3' 端 (后50%)
            if elem_type.startswith('CSB'):
                pos_in_ncr = i / ncr_len
                if pos_in_ncr < 0.5:
                    continue

            # TAS 应在 NCR 5' 端 (前30%)
            if elem_type == 'TAS':
                pos_in_ncr = i / ncr_len
                if pos_in_ncr > 0.3:
                    continue

            results.append({
                'element_type': elem_type,
                'start': abs_start,
                'end': abs_end,
                'motif_sequence': window,
                'similarity': round(sim, 3),
                'annotation_method': method,
                'reference_accession': ref_acc,
                'confidence': 'high' if sim >= 0.90 else 'medium',
                'strand': '+',
            })

    # 去重：同类型只保留相似度最高的1个
    if results:
        results.sort(key=lambda x: -x['similarity'])
        return [results[0]]
    return []


def search_motif_pattern_in_species(seq, pattern, elem_name, ncr_start, ncr_end,
                                     method, context_len=20, max_hits=3):
    """
    Layer 2: 用正则模式在 NCR 内搜索保守 motif
    位置约束 + 每物种每类型上限
    """
    results = []

    if ncr_start and ncr_end:
        region = seq[ncr_start - 1:ncr_end]
        offset = ncr_start - 1
        ncr_len = ncr_end - ncr_start + 1
    else:
        return []  # L2 也必须有 NCR 位置

    for m in re.finditer(pattern, region, re.IGNORECASE):
        match_start = m.start()
        match_end = m.end()

        # 位置约束
        if elem_name.startswith('CSB'):
            # CSB 应在 NCR 3' 端 (后50%)
            pos = match_start / ncr_len if ncr_len > 0 else 0
            if pos < 0.5:
                continue

        if elem_name == 'TAS' or elem_name == 'ETAS':
            # TAS/ETAS 应在 NCR 5' 端 (前30%)
            pos = match_start / ncr_len if ncr_len > 0 else 0
            if pos > 0.3:
                continue

        results.append({
            'element_type': elem_name,
            'start': offset + match_start + 1,
            'end': offset + match_end,
            'motif_sequence': region[match_start:match_end],
            'similarity': 1.0,  # exact regex match
            'annotation_method': method,
            'reference_accession': '',
            'confidence': 'medium',
            'strand': '+',
        })

    # 限制每物种每类型最多 max_hits 个，优先最长匹配
    results.sort(key=lambda x: -len(x['motif_sequence']))
    return results[:max_hits]


# ===================== 主流程 =====================

def main():
    print("=" * 60)
    print("NCR 元件注释 — Layer 1 & Layer 2")
    print("=" * 60)

    # 加载数据
    print("\n📂 加载物种明细和家族汇总...")
    detail_df = pd.read_csv(DETAIL_CSV)
    family_df = pd.read_csv(FAMILY_CSV)

    # Step 1: 提取参考元件
    print("🔍 Step 1: 提取参考物种 CSB/TAS 元件序列...")
    ref_elements = load_reference_elements()

    # 按类型和科统计
    ref_types = defaultdict(lambda: defaultdict(int))
    for e in ref_elements:
        ref_types[e['element_type']][e['family']] += 1

    print(f"   参考物种数: {len(set(e['accession'] for e in ref_elements))}")
    print(f"   参考元件数: {len(ref_elements)}")
    print(f"   覆盖科数:   {len(set(e['family'] for e in ref_elements))}")
    print(f"   覆盖目数:   {len(set(e['order'] for e in ref_elements))}")

    # Step 2: Layer 1 同科注释
    print(f"\n🔬 Step 2: Layer 1 同科 motif 迁移...")
    l1_annotations = search_layer1(ref_elements, detail_df)
    l1_species = len(set(a['accession'] for a in l1_annotations))
    print(f"   注释物种数: {l1_species}")
    print(f"   注释元件数: {len(l1_annotations)}")

    # Step 3: Layer 2 同目跨科注释
    print(f"\n🔬 Step 3: Layer 2 同目跨科保守 motif 搜索...")
    l2_annotations = search_layer2(ref_elements, detail_df)
    l2_species = len(set(a['accession'] for a in l2_annotations))
    print(f"   注释物种数: {l2_species}")
    print(f"   注释元件数: {len(l2_annotations)}")

    # Merge
    all_annotations = l1_annotations + l2_annotations

    # Step 4: 补充元数据并排序
    print(f"\n📊 Step 4: 整理输出...")

    # 建立 accession → taxonomy 映射
    tax_map = {}
    for _, row in detail_df.iterrows():
        tax_map[row['accession']] = {
            'species_name': row['species_name'],
            'family': row['family'],
            'order': row['order'],
            'class': row['class'],
            'phylum': row['phylum'],
            'genus': row['genus'],
            'ncr_status': row['ncr_status'],
        }

    rows = []
    for ann in all_annotations:
        acc = ann.get('accession', '')
        if not acc:
            continue
        tax = tax_map.get(acc, {})
        rows.append({
            'accession': acc,
            'species_name': tax.get('species_name', ''),
            'phylum': tax.get('phylum', ''),
            'class': tax.get('class', ''),
            'order': tax.get('order', ''),
            'family': tax.get('family', ''),
            'genus': tax.get('genus', ''),
            'element_type': ann.get('element_type', ''),
            'start': ann.get('start', ''),
            'end': ann.get('end', ''),
            'strand': ann.get('strand', '+'),
            'motif_sequence': ann.get('motif_sequence', ''),
            'similarity': ann.get('similarity', ''),
            'annotation_method': ann.get('annotation_method', ''),
            'annotation_layer': ann.get('annotation_layer', 'L1'),
            'reference_accession': ann.get('reference_accession', ''),
            'reference_sequence': ann.get('reference_sequence', ''),
            'confidence': ann.get('confidence', ''),
        })

    df_out = pd.DataFrame(rows)

    # 按 family 物种数降序排序
    # 先算每个 family 的物种数
    family_species_count = detail_df.groupby('family').size().to_dict()
    df_out['family_species_count'] = df_out['family'].map(family_species_count)
    df_out = df_out.sort_values(
        ['family_species_count', 'family', 'accession', 'element_type'],
        ascending=[False, True, True, True]
    ).reset_index(drop=True)
    df_out.drop(columns=['family_species_count'], inplace=True)

    os.makedirs(os.path.dirname(OUTPUT_CSV), exist_ok=True)
    df_out.to_csv(OUTPUT_CSV, index=False, encoding='utf-8')

    # Summary
    print(f"\n{'='*60}")
    print(f"📋 输出汇总")
    print(f"{'='*60}")
    print(f"输出文件: {OUTPUT_CSV}")
    print(f"总记录数: {len(df_out)}")
    print(f"注释物种数: {df_out['accession'].nunique()}")
    print(f"覆盖科数: {df_out['family'].nunique()}")

    print(f"\n按 Layer 分布:")
    for layer in ['L1', 'L2']:
        subset = df_out[df_out['annotation_layer'] == layer]
        print(f"  {layer}: {len(subset)} 条记录, {subset['accession'].nunique()} 物种")

    print(f"\n按置信度分布:")
    for conf in ['high', 'medium', 'low']:
        cnt = len(df_out[df_out['confidence'] == conf])
        print(f"  {conf}: {cnt}")

    print(f"\n按元件类型分布:")
    for etype in sorted(df_out['element_type'].unique()):
        cnt = len(df_out[df_out['element_type'] == etype])
        print(f"  {etype}: {cnt}")

    print(f"\n✅ 完成!")


if __name__ == '__main__':
    main()
