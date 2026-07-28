#!/usr/bin/env python3
"""
NCR 元件半自动注释脚本 (v3: MSA + MEME + FIMO + 参考锚定)
用法:
    mamba run -n ncr_meme python ncr_annotate_family.py Ranidae
    mamba run -n ncr_meme python ncr_annotate_family.py Muridae --nmotifs 20 --minw 6 --maxw 30

每个科独立处理，产出:
    doc/annotations/{family}/
    ├── {family}_elements.csv       ← 注释结果 (带完整追溯链)
    ├── {family}_ncr.fa             ← 输入序列
    ├── {family}_meme/              ← MEME 输出
    ├── {family}_fimo/              ← FIMO 输出
    └── {family}_run_info.json      ← 运行参数和 motif→元件映射
"""

import os, sys, re, json, argparse, shutil
import subprocess
import pandas as pd
import numpy as np
from collections import defaultdict
from pathlib import Path
from datetime import datetime

# ===================== 配置 =====================
FASTA_DIR       = "/home/zengjl/data/mitogenomes/fasta_no_annot"
GFF3_DIR        = "/home/zengjl/data/mitogenomes/gff3_no_annot"
DETAIL_CSV      = "/home/zengjl/WorkSpace/NCR_research/doc/statistics/ncr_species_detail.csv"
OUTPUT_BASE     = "/home/zengjl/WorkSpace/NCR_research/annotations/L1"
TMP_DIR         = "/mnt/SSD_R0/tmp_zengjl/ncr_annotate"
CONDA_ENV       = "ncr_meme"  # 含 meme, mafft, fimo

# CSB 名称归一化
CSB_NORMALIZE = {
    'CSB1': 'CSB-1', 'CSB-1': 'CSB-1', 'CSB-I': 'CSB-1', 'CSBI': 'CSB-1',
    'CSB2': 'CSB-2', 'CSB-2': 'CSB-2', 'CSB-II': 'CSB-2', 'CSBII': 'CSB-2',
    'CSB3': 'CSB-3', 'CSB-3': 'CSB-3', 'CSB-III': 'CSB-3', 'CSBIII': 'CSB-3',
}


def run_cmd(cmd, timeout=600):
    """运行命令。如果已在 ncr_meme 环境中则直接运行，否则用 mamba run"""
    # 检查当前是否在 ncr_meme 环境中
    if os.environ.get('CONDA_DEFAULT_ENV') == CONDA_ENV:
        full_cmd = cmd
    else:
        full_cmd = f"mamba run -n {CONDA_ENV} {cmd}"
    result = subprocess.run(full_cmd, shell=True,
                            capture_output=True, text=True, timeout=timeout)
    return result


# ===================== Step 1: 提取 NCR 序列 =====================

def get_ncr_info(acc):
    """从 GFF3 获取 NCR 位置 (多级回退: D_loop > 特征标注 > 基因间区)"""
    gff_file = os.path.join(GFF3_DIR, f"{acc}.gff")
    if not os.path.exists(gff_file):
        return None
    try:
        dloop = None
        misc_ncr = None
        gene_features = []  # for intergenic gap fallback
        genome_size = None

        with open(gff_file) as f:
            for line in f:
                if line.startswith('#'):
                    # Parse genome size from ##sequence-region
                    m = re.match(r'##sequence-region\s+\S+\s+\d+\s+(\d+)', line)
                    if m:
                        genome_size = int(m.group(1))
                    continue
                p = line.strip().split('\t')
                if len(p) < 9: continue

                feat = p[2]
                start, end = int(p[3]), int(p[4])

                if feat == 'D_loop':
                    dloop = {'ncr_start': start, 'ncr_end': end}
                    break
                if feat in ('misc_feature', 'sequence_feature', 'repeat_region') and misc_ncr is None:
                    if re.search(r'non.coding|NCR|control.region|D.loop.region|major\s+non|origin.*replicat',
                                 p[8], re.IGNORECASE):
                        misc_ncr = {'ncr_start': start, 'ncr_end': end}
                # Collect gene features for intergenic gap analysis
                if feat in ('gene', 'CDS', 'tRNA', 'rRNA'):
                    gene_features.append((start, end))
                if feat == 'region':
                    genome_size = genome_size or end

            if dloop or misc_ncr:
                return dloop or misc_ncr

            # Fallback: find NCR from largest intergenic gap
            if gene_features and genome_size:
                gap_ncr = find_ncr_from_gaps(gene_features, genome_size)
                if gap_ncr:
                    return gap_ncr

    except Exception:
        pass
    return None


def find_ncr_from_gaps(gene_features, genome_size):
    """从基因间区找到最大的非编码区作为 NCR（支持环状基因组）"""
    # 去重并排序
    unique = sorted(set(gene_features))

    # Merge overlapping features
    merged = []
    for start, end in unique:
        if merged and start <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))

    if len(merged) < 2:
        return None

    # Find gaps (including circular wrap-around)
    gaps = []
    for i in range(len(merged) - 1):
        gap = merged[i+1][0] - merged[i][1] - 1
        if gap >= 50:  # Minimum 50bp for a meaningful NCR
            gaps.append((gap, merged[i][1] + 1, merged[i+1][0] - 1))

    # Circular gap: last feature → genome end → genome start → first feature
    circular_gap = merged[0][0] - 1 + (genome_size - merged[-1][1])
    if circular_gap >= 50:
        gaps.append((circular_gap, merged[-1][1] + 1, merged[0][0] - 1))

    if not gaps:
        return None

    # Return largest gap
    gaps.sort(reverse=True)
    return {'ncr_start': gaps[0][1], 'ncr_end': gaps[0][2]}


def extract_ncr_sequence(acc, ncr_info):
    """提取 NCR 序列"""
    fasta_file = os.path.join(FASTA_DIR, f"{acc}.fasta")
    if not os.path.exists(fasta_file):
        return None
    try:
        with open(fasta_file) as f:
            f.readline()
            seq = ''.join(line.strip() for line in f)
        return seq[ncr_info['ncr_start'] - 1:ncr_info['ncr_end']]
    except Exception:
        return None


def prepare_family_ncr(family, detail_df, out_dir, max_seqs=25):
    """提取科内有 NCR 位置的物种的 NCR 序列，最多 max_seqs 条"""
    # 筛选有 NCR 位置的物种（通过 GFF3 实际检查，不依赖 CSV 中的 ncr_type）
    all_sp = detail_df[detail_df['family'] == family]
    ncr_accs = []
    for acc in all_sp['accession']:
        if get_ncr_info(acc):
            ncr_accs.append(acc)
    family_sp = all_sp[all_sp['accession'].isin(ncr_accs)]

    ncr_records = {}  # acc -> {seq, ncr_start, ncr_end}
    fasta_path = os.path.join(out_dir, f"{family}_ncr.fa")

    # 优先保留参考物种
    ref_accs = set(detail_df[(detail_df['family'] == family) & (detail_df['ncr_status'] == 'detailed')]['accession'])
    non_ref = family_sp[~family_sp['accession'].isin(ref_accs)]

    # 参考物种 + 随机采样非参考物种
    selected = family_sp[family_sp['accession'].isin(ref_accs)]
    remaining = max_seqs - len(selected)
    if remaining > 0 and len(non_ref) > 0:
        sampled = non_ref.sample(min(remaining, len(non_ref)), random_state=42)
        selected = pd.concat([selected, sampled])

    with open(fasta_path, 'w') as fo:
        for _, row in selected.iterrows():
            acc = row['accession']
            ncr_info = get_ncr_info(acc)
            if ncr_info is None:
                continue
            seq = extract_ncr_sequence(acc, ncr_info)
            if seq is None or len(seq) < 50:
                continue
            fo.write(f">{acc}\n{seq}\n")
            ncr_records[acc] = {
                'seq': seq,
                'ncr_start': ncr_info['ncr_start'],
                'ncr_end': ncr_info['ncr_end'],
                'species_name': row['species_name'],
                'order': row['order'],
                'class': row['class'],
                'phylum': row['phylum'],
                'genus': row['genus'],
            }

    return ncr_records, fasta_path


# ===================== Step 2: 提取参考注释 =====================

def load_reference_annotations(family, detail_df, curated_csv=None):
    """提取该科内参考物种的已知 CSB/TAS 注释。
    优先使用质控后的参考文件，回退解析 GFF3。
    """
    # 优先用质控文件
    if curated_csv and os.path.exists(curated_csv):
        try:
            curated = pd.read_csv(curated_csv)
            fam_curated = curated[(curated['family'] == family) & (curated['qc_status'].isin(['PASS', 'FLAG']))]
            if len(fam_curated) > 0:
                annotations = []
                for _, row in fam_curated.iterrows():
                    ncr_info = get_ncr_info(row['accession'])
                    if ncr_info is None: continue
                    annotations.append({
                        'accession': row['accession'],
                        'element_type': row['element_type'],
                        'ncr_pos_start': int(row['ncr_pos_start']),
                        'ncr_pos_end': int(row['ncr_pos_end']),
                        'genome_start': int(row['genome_start']),
                        'genome_end': int(row['genome_end']),
                        'note': row.get('note', ''),
                    })
                return annotations
        except Exception:
            pass  # fall through to GFF3 parsing

    # GFF3 解析 (原有逻辑, 回退)
    ref_sp = detail_df[(detail_df['family'] == family) & (detail_df['ncr_status'] == 'detailed')]

    annotations = []
    for _, row in ref_sp.iterrows():
        acc = row['accession']
        gff_file = os.path.join(GFF3_DIR, f"{acc}.gff")
        if not os.path.exists(gff_file):
            continue

        ncr_info = get_ncr_info(acc)
        if ncr_info is None:
            continue

        try:
            with open(gff_file) as f:
                for line in f:
                    if line.startswith('#'): continue
                    p = line.strip().split('\t')
                    if len(p) < 9 or p[2] != 'sequence_feature':
                        continue
                    note_raw = ""
                    m = re.search(r'Note=([^;]+)', p[8])
                    if m: note_raw = m.group(1)

                    # URL decode: %3B → ;  %7E → ~
                    note_decoded = note_raw.replace('%3B', ';').replace('%7E', '~')

                    feat_start = int(p[3])
                    feat_end = int(p[4])
                    feat_width = feat_end - feat_start + 1

                    # --- 尝试从 Note 中提取精确坐标 ---
                    # Format: "CSBI (14022..14045)" or "CSB-3: 15317..15336"
                    inline_csb = re.findall(
                        r'(CSB\s*-?\s*[IVX\d]+)\s*[(:]\s*(\d+)\.\.(\d+)',
                        note_decoded, re.IGNORECASE)
                    # Also match comma-separated: "CSB-3: 15317..15336, CSB-2: 15400..15420"
                    inline_csb2 = re.findall(
                        r'(CSB\s*-?\s*[IVX\d]+).*?(\d{4,6})\.\.(\d{4,6})',
                        note_decoded, re.IGNORECASE)

                    # ETAS: "ETAS1 (xxx..yyy)"
                    inline_tas = re.findall(
                        r'(ETAS\d*|TAS)\s*[(:]\s*(\d+)\.\.(\d+)',
                        note_decoded, re.IGNORECASE)

                    if inline_csb:
                        # 有精确坐标 → 使用 Note 内坐标
                        for raw_name, cs, ce in inline_csb:
                            cs, ce = int(cs), int(ce)
                            if ce - cs > 500:  # 不合理的长片段，跳过
                                continue
                            elem_type = CSB_NORMALIZE.get(
                                raw_name.strip().upper().replace(' ', '-').replace('--', '-'),
                                raw_name)
                            annotations.append(_make_annotation(acc, elem_type, cs, ce, ncr_info, note_raw))
                    elif inline_csb2:
                        for raw_name, cs, ce in inline_csb2:
                            cs, ce = int(cs), int(ce)
                            if ce - cs > 500:
                                continue
                            elem_type = CSB_NORMALIZE.get(
                                raw_name.strip().upper().replace(' ', '-').replace('--', '-'),
                                raw_name)
                            annotations.append(_make_annotation(acc, elem_type, cs, ce, ncr_info, note_raw))
                    elif inline_tas:
                        for raw_name, cs, ce in inline_tas:
                            cs, ce = int(cs), int(ce)
                            if ce - cs > 200:
                                continue
                            elem_type = raw_name.strip().upper()
                            annotations.append(_make_annotation(acc, elem_type, cs, ce, ncr_info, note_raw))
                    else:
                        # 无精确坐标 → 回退使用 sequence_feature start/end
                        # 但如果是大片段 (>200bp) 且不是整个 NCR → 跳过
                        if feat_width > 200:
                            # 可能是整个 NCR 的 misc_feature，用 note 内容判断
                            if re.search(r'control.region|non.coding|NCR|D.loop', note_decoded, re.IGNORECASE):
                                continue  # 这是整个 NCR 标注，不取坐标

                        elem_type = None
                        if re.search(r'CSB\s*-?\s*[IVX\d]+', note_decoded, re.IGNORECASE):
                            m2 = re.search(r'(CSB\s*-?\s*[IVX\d]+)', note_decoded, re.IGNORECASE)
                            raw = m2.group(1).strip().upper().replace(' ', '-').replace('--', '-')
                            elem_type = CSB_NORMALIZE.get(raw, raw)
                        elif re.search(r'\bTAS\b|termination\s*associated', note_decoded, re.IGNORECASE):
                            elem_type = "TAS"
                        elif re.search(r'ETAS', note_decoded, re.IGNORECASE):
                            elem_type = "ETAS"

                        if elem_type:
                            annotations.append(_make_annotation(acc, elem_type, feat_start, feat_end, ncr_info, note_raw))

        except Exception:
            pass

    # 过滤: ncr_pos 不能超过 NCR 长度，不能在 NCR 外
    valid = []
    for a in annotations:
        acc_ncr = get_ncr_info(a['accession'])
        if acc_ncr:
            ncr_len = acc_ncr['ncr_end'] - acc_ncr['ncr_start'] + 1
            if 1 <= a['ncr_pos_start'] <= ncr_len and 1 <= a['ncr_pos_end'] <= ncr_len:
                valid.append(a)
    return valid


def _make_annotation(acc, elem_type, genome_start, genome_end, ncr_info, note):
    """创建标准化的注释记录"""
    return {
        'accession': acc,
        'element_type': elem_type,
        'ncr_pos_start': genome_start - ncr_info['ncr_start'] + 1,
        'ncr_pos_end': genome_end - ncr_info['ncr_start'] + 1,
        'genome_start': genome_start,
        'genome_end': genome_end,
        'note': note,
    }


# ===================== Step 3: 运行 MEME =====================

def run_meme(fasta_path, out_dir, nmotifs=15, minw=6, maxw=30, timeout=1800):
    """运行 MEME de novo motif discovery"""
    meme_out = os.path.join(out_dir, f"{os.path.basename(fasta_path).replace('.fa', '')}_meme")
    os.makedirs(meme_out, exist_ok=True)

    cmd = (f"meme {fasta_path} -dna -mod zoops "
           f"-nmotifs {nmotifs} -minw {minw} -maxw {maxw} "
           f"-oc {meme_out}")
    result = run_cmd(cmd, timeout=timeout)

    if result.returncode != 0 or not os.path.exists(os.path.join(meme_out, 'meme.txt')):
        print(f"  ⚠️ MEME 失败")
        return None, None

    # 解析 motif
    motifs = parse_meme_motifs(os.path.join(meme_out, 'meme.txt'))
    return motifs, meme_out


def _create_3prime_fasta(full_fasta, out_path, frac=0.4):
    """从全NCR fasta提取3'段 (用于CSB域MEME)"""
    records = []
    with open(full_fasta) as f:
        current_acc = None
        current_seq = []
        for line in f:
            if line.startswith('>'):
                if current_acc:
                    seq = ''.join(current_seq)
                    cut = int(len(seq) * (1 - frac))
                    records.append((current_acc, seq[cut:]))
                current_acc = line[1:].strip()
                current_seq = []
            else:
                current_seq.append(line.strip())
        if current_acc:
            seq = ''.join(current_seq)
            cut = int(len(seq) * (1 - frac))
            records.append((current_acc, seq[cut:]))
    with open(out_path, 'w') as f:
        for acc, seq in records:
            if len(seq) >= 20:
                f.write(f">{acc}\n{seq}\n")


def _merge_meme_outputs(meme_dir1, meme_dir2, out_path):
    """合并两个MEME输出的motif PWM"""
    txt1 = os.path.join(meme_dir1, 'meme.txt') if isinstance(meme_dir1, str) else os.path.join(meme_dir1, 'meme.txt')
    txt2 = os.path.join(meme_dir2, 'meme.txt')
    with open(txt1) as f:
        content1 = f.read()
    with open(txt2) as f:
        content2 = f.read()

    # 提取 header (ALPHABET, strands, Background) 和所有 MOTIF 块
    header_end = content1.find('MOTIF')
    header = content1[:header_end]

    motif_blocks = []
    for content in [content1, content2]:
        blocks = content.split('MOTIF')
        for block in blocks[1:]:  # skip header
            motif_blocks.append('MOTIF' + block)

    with open(out_path, 'w') as f:
        f.write(header)
        for block in motif_blocks:
            f.write(block)


def _run_fimo_with_meme(meme_src, fasta_path, out_dir, family):
    """用合并的motif文件运行FIMO，兼容文件路径和目录路径"""
    if os.path.isfile(meme_src):
        meme_txt = meme_src
    else:
        meme_txt = os.path.join(meme_src, 'meme.txt')
    fimo_out = os.path.join(out_dir, f"{family}_ncr_fimo")
    os.makedirs(fimo_out, exist_ok=True)
    cmd = f"fimo --thresh 1e-3 --oc {fimo_out} {meme_txt} {fasta_path}"
    result = run_cmd(cmd, timeout=300)
    if result.returncode != 0:
        return None, {}
    return fimo_out, parse_fimo_output(fimo_out)


def normalize_tas_names(ref_annotations):
    """将参考注释中的 TAS/ETAS 按 NCR 位置 (5'→3') 统一重命名为 TAS1, TAS2, TAS3..."""
    tas_entries = [a for a in ref_annotations
                   if a['element_type'].upper() in ('TAS', 'ETAS', 'ETAS1', 'ETAS2')]

    if not tas_entries:
        return ref_annotations

    # 按参考物种分组，每个物种内部按位置排序
    by_acc = defaultdict(list)
    for a in tas_entries:
        by_acc[a['accession']].append(a)

    # 取第一个参考物种的排序作为模板
    ref_acc = list(by_acc.keys())[0]
    template = sorted(by_acc[ref_acc], key=lambda x: x['ncr_pos_start'])
    pos_to_name = {}
    for i, a in enumerate(template):
        pos_to_name[(a['accession'], a['ncr_pos_start'])] = f'TAS{i+1}'

    # 对其他参考物种，按位置匹配最近的模板位置
    for acc, entries in by_acc.items():
        if acc == ref_acc:
            continue
        sorted_entries = sorted(entries, key=lambda x: x['ncr_pos_start'])
        template_sorted = sorted(template, key=lambda x: x['ncr_pos_start'])
        for i, entry in enumerate(sorted_entries):
            if i < len(template_sorted):
                pos_to_name[(acc, entry['ncr_pos_start'])] = f'TAS{i+1}'
            else:
                pos_to_name[(acc, entry['ncr_pos_start'])] = f'TAS{i+1}'

    # 应用重命名
    for a in ref_annotations:
        if a['element_type'].upper() in ('TAS', 'ETAS', 'ETAS1', 'ETAS2'):
            new_name = pos_to_name.get((a['accession'], a['ncr_pos_start']))
            if new_name:
                a['element_type'] = new_name

    return ref_annotations


def parse_meme_motifs(meme_txt):
    """解析 MEME 输出，提取每个 motif 的共识序列和 E-value"""
    motifs = []
    with open(meme_txt) as f:
        content = f.read()

    for block in content.split('MOTIF ')[1:]:
        lines = block.split('\n')
        header = lines[0]
        m = re.match(r'(\S+)\s+(MEME-\d+)\s+width\s*=\s*(\d+)\s+sites\s*=\s*(\d+)\s+llr\s*=\s*(\S+)\s+E-value\s*=\s*(\S+)', header)
        if not m:
            continue

        consensus = m.group(1)
        motif_id = m.group(2)
        width = int(m.group(3))
        sites = int(m.group(4))
        e_value = float(m.group(6))

        motifs.append({
            'id': motif_id,
            'consensus': consensus,
            'width': width,
            'sites': sites,
            'e_value': e_value,
        })

    return motifs


# ===================== Step 4: FIMO 扫描 =====================

def run_fimo(fasta_path, meme_out, out_dir):
    """用 FIMO 扫描所有物种 NCR，定位 motif"""
    meme_txt = os.path.join(meme_out, 'meme.txt')
    fimo_out = os.path.join(out_dir, f"{os.path.basename(fasta_path).replace('.fa', '')}_fimo")
    os.makedirs(fimo_out, exist_ok=True)

    cmd = f"fimo --thresh 1e-3 --oc {fimo_out} {meme_txt} {fasta_path}"
    result = run_cmd(cmd, timeout=300)

    if result.returncode != 0:
        print(f"  ⚠️ FIMO 失败")
        return None, {}

    return fimo_out, parse_fimo_output(fimo_out)


def parse_fimo_output(fimo_dir):
    """解析 FIMO TSV，返回 {accession: [hits]}"""
    tsv = os.path.join(fimo_dir, 'fimo.tsv')
    if not os.path.exists(tsv):
        return {}

    hits = defaultdict(list)
    with open(tsv) as f:
        f.readline()
        for line in f:
            if line.startswith('#'): continue
            parts = line.strip().split('\t')
            if len(parts) < 10: continue
            hits[parts[2]].append({
                'motif_id': parts[1],
                'ncr_start': int(parts[3]),
                'ncr_end': int(parts[4]),
                'strand': parts[5],
                'score': float(parts[6]),
                'pvalue': float(parts[7]),
                'qvalue': float(parts[8]),
                'sequence': parts[9],
            })
    return dict(hits)


# ===================== Step 5: 参考锚定 =====================

def match_motifs_to_elements(motifs, fimo_hits, ref_annotations, ncr_records):
    """
    核心步骤: 用参考物种已知注释确定 MEME motif ↔ CSB/TAS 的对应关系

    对每个参考物种的每个已知元件:
      找 FIMO 中与该位置重叠的 MEME motif 命中
      投票: 每个参考物种一票

    返回:
      motif_to_element: {MEME-X: 'CSB-1'} 映射
      match_details: [{...}] 匹配详情 (用于追溯)
    """
    votes = defaultdict(lambda: defaultdict(int))  # motif_id -> element_type -> count
    match_details = []

    for ref_ann in ref_annotations:
        ref_acc = ref_ann['accession']
        if ref_acc not in fimo_hits:
            continue

        for hit in fimo_hits[ref_acc]:
            overlap = max(0, min(hit['ncr_end'], ref_ann['ncr_pos_end']) -
                             max(hit['ncr_start'], ref_ann['ncr_pos_start']))
            if overlap >= 5:  # 至少 5bp 重叠
                votes[hit['motif_id']][ref_ann['element_type']] += 1
                match_details.append({
                    'reference_accession': ref_acc,
                    'reference_element': ref_ann['element_type'],
                    'reference_ncr_pos': f"{ref_ann['ncr_pos_start']}-{ref_ann['ncr_pos_end']}",
                    'meme_motif': hit['motif_id'],
                    'fimo_ncr_pos': f"{hit['ncr_start']}-{hit['ncr_end']}",
                    'overlap_bp': overlap,
                    'fimo_pvalue': hit['pvalue'],
                })

    # 决议投票结果
    motif_to_element = {}
    for motif_id, elem_votes in votes.items():
        # 取票数最高的元件类型
        best_elem = max(elem_votes, key=elem_votes.get)
        motif_to_element[motif_id] = best_elem

    return motif_to_element, match_details


# ===================== Step 6: 生成注释 =====================

def generate_annotations(fimo_hits, motif_to_element, ncr_records, family,
                          motifs, meme_params, match_details, run_id):
    """根据 motif→元件映射，从 FIMO 结果生成最终注释 CSV"""
    rows = []

    for acc, hits in fimo_hits.items():
        if acc not in ncr_records:
            continue
        rec = ncr_records[acc]

        for hit in hits:
            motif_id = hit['motif_id']
            if motif_id not in motif_to_element:
                continue

            elem_type = motif_to_element[motif_id]

            # 计算基因组位置 (TAS 优先使用结构修正边界)
            ncr_s = hit.get('ncr_start_struct', hit['ncr_start'])
            ncr_e = hit.get('ncr_end_struct', hit['ncr_end'])
            genome_start = rec['ncr_start'] + ncr_s - 1
            genome_end = rec['ncr_start'] + ncr_e - 1

            # 查找对应的 MEME motif 信息
            meme_info = next((m for m in motifs if m['id'] == motif_id), None)

            # 置信度判定
            confidence = compute_confidence(hit, motif_id, motif_to_element, match_details)

            # 是否需要人工复核
            needs_review = (confidence == 'low') or (hit['qvalue'] > 0.05)

            rows.append({
                # 标识
                'accession': acc,
                'species_name': rec['species_name'],
                'family': family,
                'order': rec['order'],
                'class': rec['class'],
                'phylum': rec['phylum'],
                'genus': rec['genus'],
                # 注释结果
                'element_type': elem_type,
                'start': genome_start,
                'end': genome_end,
                'strand': hit['strand'],
                'motif_sequence': hit['sequence'],
                # MSA 边界修正
                'msa_refined': hit.get('msa_refined', False),
                'msa_col_range': hit.get('msa_col_range', ''),
                'ncr_start_before_msa': hit.get('ncr_start_before_msa', ''),
                'ncr_end_before_msa': hit.get('ncr_end_before_msa', ''),
                # FIMO 证据
                'meme_motif_id': motif_id,
                'meme_motif_consensus': meme_info['consensus'] if meme_info else '',
                'meme_motif_evalue': meme_info['e_value'] if meme_info else None,
                'fimo_score': round(hit['score'], 3),
                'fimo_pvalue': hit['pvalue'],
                'fimo_qvalue': hit['qvalue'],
                # MEME 运行
                'meme_run_id': run_id,
                'meme_params': json.dumps(meme_params),
                # 偏移修正
                'offset_refined': hit.get('offset_refined', False),
                'offset_delta': hit.get('offset_delta', ''),
                # 结构验证
                'struct_valid': hit.get('struct_valid', True),
                'struct_score': hit.get('struct_score', 1.0),
                'struct_dG': hit.get('struct_dG', None),
                'struct_boundary_refined': hit.get('struct_boundary_refined', False),
                'struct_note': hit.get('struct_note', ''),
                # 质量控制
                'confidence': confidence,
                'validation_method': 'meme_reference_overlap',
                'needs_review': needs_review,
                'review_reason': 'low_confidence_or_weak_signal' if needs_review else '',
                'notes': '',
            })

    return rows


def compute_confidence(hit, motif_id, motif_to_element, match_details):
    """根据 FIMO 统计量和参考一致性计算置信度"""
    q = hit['qvalue']

    # 查找该 motif 的参考匹配数
    ref_matches = [d for d in match_details if d['meme_motif'] == motif_id]
    n_ref_species = len(set(d['reference_accession'] for d in ref_matches))
    max_overlap = max((d['overlap_bp'] for d in ref_matches), default=0)

    if q < 1e-4 and max_overlap >= 10 and n_ref_species >= 2:
        return 'high'
    elif q < 0.01 and max_overlap >= 5 and n_ref_species >= 1:
        return 'medium'
    else:
        return 'low'


# ===================== 主流程 =====================

def process_family(family, args):
    """处理单个科"""
    print(f"\n{'='*60}")
    print(f"处理科: {family}")
    print(f"{'='*60}")

    # 加载数据
    detail_df = pd.read_csv(DETAIL_CSV)

    family_sp = detail_df[detail_df['family'] == family]
    n_total = len(family_sp)
    n_with_ncr = sum(1 for acc in family_sp['accession'] if get_ncr_info(acc))
    n_ref = len(family_sp[family_sp['ncr_status'] == 'detailed'])
    print(f"  总物种: {n_total}, 有NCR: {n_with_ncr}, 有参考: {n_ref}")

    if n_with_ncr < 3:
        print(f"  ⚠️ 有 NCR 的物种不足 3 个，跳过")
        return None

    if n_ref == 0:
        print(f"  ⚠️ 无参考物种，跳过 (Layer 1 需要科内参考)")
        return None

    # 创建输出目录 (L1/{order}/{family}/)
    order = detail_df[detail_df['family'] == family]['order'].iloc[0]
    order_dir = str(order).replace(' ', '_')
    out_dir = os.path.join(OUTPUT_BASE, order_dir, family.replace(' ', '_'))
    os.makedirs(out_dir, exist_ok=True)

    run_id = f"{family}_{datetime.now().strftime('%Y%m%d_%H%M%S')}"
    meme_params = {'nmotifs': args.nmotifs, 'minw': args.minw, 'maxw': args.maxw,
                   'mod': 'zoops', 'dna': True}

    # Step 1: 提取 NCR 序列
    print(f"  Step 1: 提取 NCR 序列 (最多 {args.max_seqs} 条)...")
    ncr_records, fasta_path = prepare_family_ncr(family, detail_df, out_dir, args.max_seqs)
    print(f"    提取了 {len(ncr_records)} 条 NCR 序列")

    # Step 2: 加载参考注释
    print(f"  Step 2: 加载参考注释...")
    curated_csv = '/home/zengjl/WorkSpace/NCR_research/doc/references/reference_elements_curated.csv'
    ref_annotations = load_reference_annotations(family, detail_df, curated_csv)
    ref_annotations = normalize_tas_names(ref_annotations)
    print(f"    加载了 {len(ref_annotations)} 条参考注释")
    tas_names = set(a['element_type'] for a in ref_annotations if a['element_type'].startswith('TAS'))
    if tas_names:
        print(f"    TAS元件: {sorted(tas_names)}")

    # Step 3: 运行 MEME (全NCR)
    print(f"  Step 3: 运行 MEME 全NCR (nmotifs={args.nmotifs})...")
    motifs, meme_out = run_meme(fasta_path, out_dir, args.nmotifs, args.minw, args.maxw, args.timeout)
    if motifs is None:
        return None
    print(f"    发现 {len(motifs)} 个 motif")

    # Step 3b: CSB 域 MEME — 仅用 NCR 3' 段，聚焦 CSB-1/2/3
    csb_fasta = os.path.join(out_dir, f"{family}_ncr_3prime.fa")
    _create_3prime_fasta(fasta_path, csb_fasta, args.csb_3prime_frac)
    print(f"  Step 3b: 运行 MEME NCR 3'段 (nmotifs={args.csb_nmotifs})...")
    csb_motifs, csb_meme_out = run_meme(csb_fasta, out_dir,
                                         args.csb_nmotifs, args.minw, args.maxw, args.timeout)
    if csb_motifs:
        # 重命名 CSB motif ID 避免冲突: MEME-1 → CSB-MEME-1
        for m in csb_motifs:
            m['id'] = 'CSB-' + m['id']
        print(f"    发现 {len(csb_motifs)} 个 CSB 域 motif")
        all_motifs = motifs + csb_motifs
        # 合并 MEME 输出 (FIMO 需要单个 meme.txt)
        merged_meme_txt = os.path.join(out_dir, f"{family}_ncr_merged_meme.txt")
        _merge_meme_outputs(meme_out, csb_meme_out, merged_meme_txt)
        fimo_meme_src = merged_meme_txt
    else:
        all_motifs = motifs
        fimo_meme_src = meme_out

    # Step 4: 运行 FIMO
    print(f"  Step 4: 运行 FIMO...")
    fimo_out, fimo_hits = _run_fimo_with_meme(fimo_meme_src, fasta_path, out_dir, family)
    if fimo_hits is None:
        return None
    print(f"    FIMO 命中 {sum(len(v) for v in fimo_hits.values())} 个位点 (q<0.001)")

    # 用合并后的 motifs 替换
    motifs = all_motifs

    # Step 5: 参考锚定
    print(f"  Step 5: 参考锚定...")
    motif_to_element, match_details = match_motifs_to_elements(
        motifs, fimo_hits, ref_annotations, ncr_records)
    print(f"    建立了 {len(motif_to_element)} 个 motif→元件映射:")
    for mid, etype in sorted(motif_to_element.items()):
        m_info = next((m for m in motifs if m['id'] == mid), None)
        ev = f"E={m_info['e_value']:.1e}" if m_info else ""
        print(f"      {mid} → {etype} ({ev})")

    # 检查哪些参考元件类型没有被 MEME 捕获
    ref_elem_types = set(a['element_type'] for a in ref_annotations)
    mapped_types = set(motif_to_element.values())
    missing_types = ref_elem_types - mapped_types
    if missing_types:
        print(f"    ⚠️ MEME 未捕获的元件类型: {missing_types} (将尝试从 MSA 直接提取)")

    # Step 5b: MSA 边界修正
    print(f"  Step 5b: MSA 边界修正...")
    from ncr_msa_refine import (run_mafft, build_alignment_map,
                                  get_ref_msa_columns, refine_boundaries,
                                  extract_elements_from_msa,
                                  msa_refinement_report)

    aln_path = run_mafft(fasta_path, out_dir)
    if aln_path:
        aln_map, aln_len = build_alignment_map(aln_path)
        print(f"    MSA: {len(aln_map)} seqs, {aln_len} columns")
        ref_msa_cols = get_ref_msa_columns(aln_map, ref_annotations)

        if ref_msa_cols:
            fimo_hits = refine_boundaries(
                fimo_hits, motif_to_element, ncr_records, aln_map, ref_msa_cols)
            report = msa_refinement_report(fimo_hits)
            print(f"    MSA 修正: {report['refined']}/{report['total_hits']} hits ({report['refined_pct']}%)")

            # MSA 直接提取: MEME 未捕获的元件类型，从 MSA 列直接提取
            if missing_types:
                direct_hits = extract_elements_from_msa(
                    aln_map, ref_msa_cols, missing_types, ncr_records, ref_annotations)
                for acc, hits in direct_hits.items():
                    for h in hits:
                        fimo_hits[acc].append(h)
                # 添加到 motif_to_element (使用虚拟 motif ID)
                for etype in missing_types:
                    if etype in ref_msa_cols:
                        motif_to_element[f'MSA-DIRECT-{etype}'] = etype
                print(f"    MSA 直接提取: {sum(len(v) for v in direct_hits.values())} hits "
                      f"for {missing_types}")
        else:
            print(f"    ⚠️ 无 MSA 参考列（参考物种可能在 MSA 中无对应）")
            for h_dict in fimo_hits.values():
                for h in h_dict:
                    h['msa_refined'] = False
    else:
        print(f"    ⚠️ MAFFT 失败，跳过 MSA 修正")
        for h_dict in fimo_hits.values():
            for h in h_dict:
                h['msa_refined'] = False

    # Step 5b2: 参考偏移修正 (替代 MSA union 的 TAS 边界膨胀)
    from ncr_msa_refine import learn_offset_from_reference, apply_offset_refinement
    offset_map, offset_details = learn_offset_from_reference(
        fimo_hits, motif_to_element, ref_annotations)
    if offset_map:
        fimo_hits = apply_offset_refinement(
            fimo_hits, motif_to_element, offset_map, ncr_records)
        n_refined = sum(1 for hits in fimo_hits.values()
                        for h in hits if h.get('offset_refined'))
        print(f"    参考偏移修正: {n_refined} hits ({len(offset_map)} 元件类型)")
        for etype, (ds, de) in sorted(offset_map.items()):
            refs = [r[2] for r in offset_details.get(etype, [])]
            print(f"      {etype}: Δ=({ds:+.0f},{de:+.0f}) from {len(set(refs))} ref")

    # Step 5c: RNAfold 结构验证
    print(f"  Step 5c: RNAfold 结构验证...")
    from ncr_structure_validate import validate_all_hits
    rnafold_bin = '/home/zengjl/miniforge3/envs/NCR_research/bin/RNAfold'
    fimo_hits = validate_all_hits(fimo_hits, ncr_records, motif_to_element, rnafold_bin=rnafold_bin)
    struct_ok = sum(1 for hits in fimo_hits.values() for h in hits if h.get('struct_valid', True))
    struct_total = sum(1 for hits in fimo_hits.values() for h in hits)
    print(f"    结构验证: {struct_ok}/{struct_total} 通过")

    # Step 6: 生成注释
    print(f"  Step 6: 生成注释 CSV...")
    annotation_rows = generate_annotations(
        fimo_hits, motif_to_element, ncr_records, family,
        motifs, meme_params, match_details, run_id)

    if not annotation_rows:
        print(f"  ⚠️ 没有生成任何注释")
        return None

    df = pd.DataFrame(annotation_rows)

    # 去重: 同一物种同一元件类型只保留最佳命中
    # 优先 MSA 修正过的，其次按 q-value
    df['_msa_priority'] = df['msa_refined'].apply(lambda x: 0 if x else 1)
    df = df.sort_values(['_msa_priority', 'fimo_qvalue']).groupby(
        ['accession', 'element_type'], as_index=False).first()
    df.drop(columns=['_msa_priority'], inplace=True, errors='ignore')

    # 输出
    csv_path = os.path.join(out_dir, f"{family}_elements.csv")
    df.to_csv(csv_path, index=False, encoding='utf-8')
    print(f"    输出: {csv_path}")

    # 运行信息 JSON
    run_info = {
        'run_id': run_id,
        'family': family,
        'timestamp': datetime.now().isoformat(),
        'meme_params': meme_params,
        'n_species_total': n_total,
        'n_species_with_ncr': n_with_ncr,
        'n_ref_species': n_ref,
        'n_annotated_species': df['accession'].nunique(),
        'n_annotated_elements': len(df),
        'motif_to_element': {k: v for k, v in motif_to_element.items()},
        'match_details': match_details,
        'element_counts': df['element_type'].value_counts().to_dict(),
        'confidence_distribution': df['confidence'].value_counts().to_dict(),
        'needs_review_count': int(df['needs_review'].sum()),
    }
    run_info_path = os.path.join(out_dir, f"{family}_run_info.json")
    with open(run_info_path, 'w') as f:
        json.dump(run_info, f, indent=2, ensure_ascii=False)
    print(f"    运行信息: {run_info_path}")

    # 打印摘要
    print(f"\n  📊 摘要:")
    print(f"    注释物种数: {df['accession'].nunique()}")
    print(f"    注释元件数: {len(df)}")
    for etype in sorted(df['element_type'].unique()):
        cnt = len(df[df['element_type'] == etype])
        n_sp = df[df['element_type'] == etype]['accession'].nunique()
        print(f"      {etype}: {cnt} hits, {n_sp} species")
    print(f"    置信度: high={len(df[df['confidence']=='high'])}, "
          f"medium={len(df[df['confidence']=='medium'])}, low={len(df[df['confidence']=='low'])}")
    print(f"    需人工复核: {int(df['needs_review'].sum())}")

    return df


def merge_all_families():
    """合并所有科的注释 CSV"""
    all_rows = []
    base = Path(OUTPUT_BASE)
    for csv_file in base.glob('*/*_elements.csv'):
        df = pd.read_csv(csv_file)
        all_rows.append(df)

    if not all_rows:
        return

    df_all = pd.concat(all_rows, ignore_index=True)

    # 排序: family 总物种数降序
    detail_df = pd.read_csv(DETAIL_CSV)
    family_sp_count = detail_df.groupby('family').size().to_dict()
    df_all['_family_total'] = df_all['family'].map(family_sp_count)
    df_all = df_all.sort_values(
        ['_family_total', 'family', 'accession', 'element_type'],
        ascending=[False, True, True, True]
    ).reset_index(drop=True)
    df_all.drop(columns=['_family_total'], inplace=True)

    merge_path = os.path.join(os.path.dirname(OUTPUT_BASE), 'ncr_elements_all.csv')
    df_all.to_csv(merge_path, index=False, encoding='utf-8')
    print(f"\n✅ 合并输出: {merge_path} ({len(df_all)} 条记录)")


# ===================== CLI =====================

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='NCR 元件半自动注释 — 单科处理')
    parser.add_argument('family', nargs='?', help='科名 (如 Ranidae)；省略则处理所有有参考的科')
    parser.add_argument('--nmotifs', type=int, default=15, help='MEME nmotifs (default: 15)')
    parser.add_argument('--minw', type=int, default=6, help='MEME minw (default: 6)')
    parser.add_argument('--maxw', type=int, default=30, help='MEME maxw (default: 30)')
    parser.add_argument('--max-seqs', type=int, default=25, help='最多使用多少条序列 (default: 25)')
    parser.add_argument('--timeout', type=int, default=1800, help='MEME 超时秒数 (default: 1800)')
    parser.add_argument('--csb-3prime-frac', type=float, default=0.4,
                        help='CSB 域 MEME: 取 NCR 3 端比例 (default: 0.4, 即后40%%)')
    parser.add_argument('--csb-nmotifs', type=int, default=8,
                        help='CSB 域 MEME nmotifs (default: 8)')
    parser.add_argument('--merge', action='store_true', help='仅合并已有的科级 CSV')
    parser.add_argument('--skip-existing', action='store_true', default=True,
                        help='跳过已有 _elements.csv 的科 (default: True)')
    args = parser.parse_args()

    os.makedirs(TMP_DIR, exist_ok=True)
    os.makedirs(OUTPUT_BASE, exist_ok=True)

    if args.merge:
        merge_all_families()
        sys.exit(0)

    # 加载科列表
    detail_df = pd.read_csv(DETAIL_CSV)

    if args.family:
        families = [args.family]
    else:
        # 所有有参考的科
        ref_fams = detail_df[detail_df['ncr_status'] == 'detailed']['family'].unique()
        # 按总物种数降序
        fam_counts = detail_df.groupby('family').size()
        families = sorted(ref_fams, key=lambda f: fam_counts.get(f, 0), reverse=True)

    print(f"将处理 {len(families)} 个科")

    for i, family in enumerate(families):
        print(f"\n{'#'*60}")
        print(f"# [{i+1}/{len(families)}]")

        # 跳过已完成的科
        csv_path = os.path.join(OUTPUT_BASE, family.replace(' ', '_'), f"{family}_elements.csv")
        if args.skip_existing and os.path.exists(csv_path):
            df_existing = pd.read_csv(csv_path)
            print(f"  ⏭️  跳过 (已存在: {len(df_existing)} 条记录, {df_existing['accession'].nunique()} 物种)")
            continue

        try:
            process_family(family, args)
        except Exception as e:
            print(f"  ❌ 处理 {family} 时出错: {e}")
            import traceback
            traceback.print_exc()

    # 全部处理后合并
    if len(families) > 1:
        merge_all_families()
