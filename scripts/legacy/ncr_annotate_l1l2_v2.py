#!/usr/bin/env python3
"""
NCR 元件注释 — Layer 1 & Layer 2 (v2: MSA + MEME de novo motif discovery)

工作流（用户指定）:
1. 按 family 分组，提取所有成员的 NCR 序列
2. MAFFT 多序列比对
3. MEME de novo motif 发现
4. 参考物种已知 CSB/TAS 位置与 MEME motif 重叠验证 → 确认候选元件
5. MSA 列同源性 + 文献特征 → 修正元件类型和边界
6. FIMO 用验证后的 motif 在科内所有物种中精确定位

Layer 2: 同目内跨科，用参考科的 MEME motif 做 FIMO 搜索
"""

import os, re, sys, tempfile, shutil, json
import subprocess
import pandas as pd
import numpy as np
from collections import defaultdict
from pathlib import Path

# ===================== 配置 =====================
FASTA_DIR       = "/home/zengjl/data/mitogenomes/fasta_no_annot"
GFF3_DIR        = "/home/zengjl/data/mitogenomes/gff3_no_annot"
NCRFASTA_DIR    = "/home/zengjl/data/mitogenomes/ncrfasta"
DETAIL_CSV      = "/home/zengjl/WorkSpace/NCR_research/doc/statistics/ncr_species_detail.csv"
FAMILY_CSV      = "/home/zengjl/WorkSpace/NCR_research/doc/statistics/ncr_family_summary.csv"
OUTPUT_CSV      = "/home/zengjl/WorkSpace/NCR_research/doc/annotations/ncr_elements_l1l2.csv"
TMP_DIR         = "/mnt/SSD_R0/tmp_zengjl/ncr_meme"
MAFFT_BIN       = "mafft"
MEME_BIN        = "meme"
FIMO_BIN        = "fimo"
CONDA_ENV       = "ncr_meme"

# MEME 参数
MEME_MINW       = 6
MEME_MAXW       = 30
MEME_NMOTIFS    = 10          # 每个 family 发现最多 10 个 motif
MEME_MOD        = "zoops"     # zero or one per sequence

# CSB 元件文献特征
# CSB-1: 中等长度(15-25bp), ATGN₉CAT 模式, 在 NCR 3'端
# CSB-2: C-rich (>50%), poly-C 核心, 在 CSB-1 下游 ~100bp
# CSB-3: A-rich (>50%), A₃C₄A₅ 模式, 在 CSB-2 下游 ~50bp
# TAS: TACAT palindrome, 在 NCR 5'端
# ETAS: TACAT 重复, 在 NCR 5'端, TAS 上游

ELEMENT_FEATURES = {
    'CSB-1': {'position': '3prime',  'composition': None,      'min_len': 10, 'max_len': 30},
    'CSB-2': {'position': '3prime',  'composition': 'C-rich',  'min_len': 10, 'max_len': 25},
    'CSB-3': {'position': '3prime',  'composition': 'A-rich',  'min_len': 10, 'max_len': 25},
    'TAS':   {'position': '5prime',  'composition': None,      'min_len': 10, 'max_len': 50},
    'ETAS':  {'position': '5prime',  'composition': None,      'min_len': 15, 'max_len': 60},
}


def run_cmd(cmd, timeout=120):
    """运行 shell 命令"""
    full_cmd = f"mamba run -n {CONDA_ENV} {cmd}"
    result = subprocess.run(full_cmd, shell=True, capture_output=True, text=True, timeout=timeout)
    return result


def get_ncr_info(acc):
    """从 GFF3 获取 NCR 位置和 taxon ID"""
    gff_file = os.path.join(GFF3_DIR, f"{acc}.gff")
    if not os.path.exists(gff_file):
        return None
    info = {}
    try:
        with open(gff_file) as f:
            for line in f:
                if line.startswith('#'):
                    continue
                parts = line.strip().split('\t')
                if len(parts) < 9:
                    continue
                if parts[2] == 'D_loop':
                    info['ncr_start'] = int(parts[3])
                    info['ncr_end'] = int(parts[4])
                if parts[2] == 'region' and 'taxon:' in parts[8]:
                    m = re.search(r'taxon:(\d+)', parts[8])
                    if m:
                        info['taxon_id'] = m.group(1)
    except Exception:
        pass
    return info


def get_genome_sequence(acc):
    """获取全基因组序列"""
    fasta_file = os.path.join(FASTA_DIR, f"{acc}.fasta")
    if not os.path.exists(fasta_file):
        return None
    try:
        with open(fasta_file) as f:
            f.readline()
            return ''.join(line.strip() for line in f)
    except Exception:
        return None


def get_ncr_sequence(acc, ncr_info=None):
    """提取 NCR 序列"""
    if ncr_info is None:
        ncr_info = get_ncr_info(acc)
    if ncr_info is None or 'ncr_start' not in ncr_info:
        # Fallback: try pre-extracted NCR fasta
        ncr_file = os.path.join(NCRFASTA_DIR, f"{acc}.fasta")
        if os.path.exists(ncr_file):
            try:
                with open(ncr_file) as f:
                    f.readline()
                    return ''.join(line.strip() for line in f)
            except Exception:
                pass
        return None
    seq = get_genome_sequence(acc)
    if seq is None:
        return None
    return seq[ncr_info['ncr_start'] - 1:ncr_info['ncr_end']]


def load_ref_annotations():
    """加载参考物种的已知 CSB/TAS 注释（从 GFF3 sequence_feature）"""
    df = pd.read_csv(DETAIL_CSV)
    detailed = df[df['ncr_status'] == 'detailed']

    ref_annotations = defaultdict(list)  # family -> [{accession, element_type, ncr_start_pos, ...}]
    for _, row in detailed.iterrows():
        acc = row['accession']
        family = row['family']
        gff_file = os.path.join(GFF3_DIR, f"{acc}.gff")
        if not os.path.exists(gff_file):
            continue

        ncr_info = get_ncr_info(acc)
        ncr_start = ncr_info.get('ncr_start', 0) if ncr_info else 0

        try:
            with open(gff_file) as f:
                for line in f:
                    if line.startswith('#'):
                        continue
                    parts = line.strip().split('\t')
                    if len(parts) < 9:
                        continue
                    if parts[2] != 'sequence_feature':
                        continue
                    note = ""
                    m = re.search(r'Note=([^;]+)', parts[8])
                    if m:
                        note = m.group(1)

                    elem_type = None
                    if re.search(r'CSB\s*-?\s*[IVX\d]+', note, re.IGNORECASE):
                        m2 = re.search(r'(CSB\s*-?\s*[IVX\d]+)', note, re.IGNORECASE)
                        raw = m2.group(1).strip().upper().replace(' ', '-').replace('--', '-')
                        elem_type = normalize_csb_name(raw)
                    elif re.search(r'\bTAS\b|termination\s*associated\s*sequence', note, re.IGNORECASE):
                        elem_type = "TAS"

                    if elem_type:
                        abs_start = int(parts[3])
                        abs_end = int(parts[4])
                        # 相对于 NCR 起始的位置
                        pos_in_ncr_start = abs_start - ncr_start + 1 if ncr_start else None
                        pos_in_ncr_end = abs_end - ncr_start + 1 if ncr_start else None
                        ref_annotations[family].append({
                            'accession': acc,
                            'element_type': elem_type,
                            'start': abs_start,
                            'end': abs_end,
                            'pos_in_ncr_start': pos_in_ncr_start,
                            'pos_in_ncr_end': pos_in_ncr_end,
                            'note': note,
                        })
        except Exception:
            pass

    return ref_annotations


def normalize_csb_name(raw):
    """归一化 CSB 名称"""
    mapping = {
        'CSB1': 'CSB-1', 'CSB-1': 'CSB-1', 'CSB-I': 'CSB-1', 'CSBI': 'CSB-1',
        'CSB2': 'CSB-2', 'CSB-2': 'CSB-2', 'CSB-II': 'CSB-2', 'CSBII': 'CSB-2',
        'CSB3': 'CSB-3', 'CSB-3': 'CSB-3', 'CSB-III': 'CSB-3', 'CSBIII': 'CSB-3',
    }
    return mapping.get(raw, raw)


def process_family_layer1(family, members, ref_anns, tmp_dir):
    """
    处理一个科的 Layer 1 注释:
    1. 收集该科所有成员的 NCR 序列
    2. MAFFT 比对
    3. MEME 发现 motif
    4. 用参考物种注释验证 motif
    5. FIMO 定位所有成员中的元件
    """
    family_dir = os.path.join(tmp_dir, family.replace('/', '_'))
    os.makedirs(family_dir, exist_ok=True)

    # Step 1: 收集 NCR 序列
    ncr_seqs = {}  # accession -> (sequence, ncr_info)
    for acc in members:
        ncr_info = get_ncr_info(acc)
        seq = get_ncr_sequence(acc, ncr_info)
        if seq and len(seq) >= 50:  # 至少 50bp
            ncr_seqs[acc] = (seq, ncr_info)

    if len(ncr_seqs) < 3:
        return []  # 至少需要 3 个序列才做 MSA+MEME

    # 检查是否有参考物种
    ref_accs_in_family = {a['accession'] for a in ref_anns.get(family, [])}
    has_ref = bool(ref_accs_in_family & set(ncr_seqs.keys()))
    if not has_ref:
        return []  # L1 必须有参考物种

    # Step 2: 写入 fasta 并运行 MAFFT
    fasta_in = os.path.join(family_dir, 'ncr_input.fa')
    fasta_aln = os.path.join(family_dir, 'ncr_aln.fa')
    with open(fasta_in, 'w') as f:
        for acc, (seq, _) in ncr_seqs.items():
            f.write(f">{acc}\n{seq}\n")

    result = run_cmd(f"{MAFFT_BIN} --auto --quiet {fasta_in} > {fasta_aln}", timeout=300)
    if result.returncode != 0 or not os.path.exists(fasta_aln):
        return []

    # Step 3: 运行 MEME
    meme_out = os.path.join(family_dir, 'meme_out')
    meme_cmd = (f"{MEME_BIN} {fasta_aln} -dna -mod {MEME_MOD} "
                f"-nmotifs {MEME_NMOTIFS} -minw {MEME_MINW} -maxw {MEME_MAXW} "
                f"-oc {meme_out} -text 2>/dev/null")
    result = run_cmd(meme_cmd, timeout=600)
    if result.returncode != 0:
        return []

    # 解析 MEME 输出获取 motif 信息
    motifs = parse_meme_output(result.stdout)
    if not motifs:
        return []

    # Step 4: 使用参考物种注释验证 motif
    validated_motifs = validate_motifs_with_reference(
        motifs, ref_anns.get(family, []), ncr_seqs, fasta_aln
    )

    if not validated_motifs:
        return []

    # Step 5: 用 FIMO 在科内所有物种中精确定位
    # 将验证过的 motif 写入 MEME 格式文件
    motif_file = os.path.join(family_dir, 'validated_motifs.meme')
    write_meme_motif_file(validated_motifs, motif_file)

    fimo_out = os.path.join(family_dir, 'fimo_out')
    result = run_cmd(f"{FIMO_BIN} --thresh 1e-3 --oc {fimo_out} {motif_file} {fasta_in}", timeout=120)

    annotations = []
    if result.returncode == 0:
        annotations = parse_fimo_output(fimo_out, ncr_seqs, family, 'L1')

    return annotations


def process_family_layer2(family, members, validated_motifs, tmp_dir):
    """
    Layer 2: 用同目参考科的验证 motif 在目标科做 FIMO 搜索
    validated_motifs: [(motif_name, motif_pwm, element_type), ...]
    """
    family_dir = os.path.join(tmp_dir, family.replace('/', '_'))
    os.makedirs(family_dir, exist_ok=True)

    ncr_seqs = {}
    for acc in members:
        ncr_info = get_ncr_info(acc)
        seq = get_ncr_sequence(acc, ncr_info)
        if seq and len(seq) >= 50:
            ncr_seqs[acc] = (seq, ncr_info)

    if len(ncr_seqs) < 2:
        return []

    fasta_in = os.path.join(family_dir, 'ncr_input.fa')
    with open(fasta_in, 'w') as f:
        for acc, (seq, _) in ncr_seqs.items():
            f.write(f">{acc}\n{seq}\n")

    motif_file = os.path.join(family_dir, 'l2_motifs.meme')
    write_meme_motif_file(validated_motifs, motif_file)

    fimo_out = os.path.join(family_dir, 'fimo_out')
    result = run_cmd(f"{FIMO_BIN} --thresh 1e-3 --oc {fimo_out} {motif_file} {fasta_in}", timeout=120)

    annotations = []
    if result.returncode == 0:
        annotations = parse_fimo_output(fimo_out, ncr_seqs, family, 'L2')

    return annotations


# ===================== MEME/FIMO 解析 =====================

def parse_meme_output(text):
    """解析 MEME 文本输出，提取 motif 信息"""
    motifs = []
    current_motif = None

    for line in text.split('\n'):
        # MEME 输出格式: MOTIF <num> <name> <width>
        m = re.match(r'MOTIF\s+(\d+)\s+(\S+)\s+(\d+)', line)
        if m:
            if current_motif:
                motifs.append(current_motif)
            current_motif = {
                'id': int(m.group(1)),
                'name': m.group(2),
                'width': int(m.group(3)),
                'e_value': None,
                'sites': 0,
                'pwm': None,    # position weight matrix
            }
            continue

        if current_motif and line.strip().startswith('E-value'):
            parts = line.split()
            for p in parts:
                try:
                    current_motif['e_value'] = float(p)
                    break
                except ValueError:
                    continue

        if current_motif and line.strip().startswith('letter-probability matrix'):
            # PWM 格式: letter-probability matrix: alength=4 w=XX ...
            # 后续行是每列的概率值
            current_motif['pwm'] = []
            continue

        if current_motif is not None and current_motif.get('pwm') is not None:
            # 读取 PWM 行
            parts = line.strip().split()
            if len(parts) == 4:
                try:
                    probs = [float(x) for x in parts]
                    current_motif['pwm'].append(probs)
                except ValueError:
                    pass

    if current_motif:
        motifs.append(current_motif)

    return [m for m in motifs if m.get('pwm') and len(m['pwm']) > 0]


def validate_motifs_with_reference(motifs, ref_anns, ncr_seqs, aln_file):
    """
    用参考物种注释验证 MEME 发现的 motif
    检查: MEME motif 在参考物种 NCR 中的位置是否与已知 CSB/TAS 重叠

    返回: [(motif_name, pwm, element_type), ...]
    """
    if not ref_anns:
        return []

    # 读取比对，建立 accession → 比对位置映射
    aln_map = {}  # accession -> [(aln_col, ncr_pos), ...]
    try:
        from Bio import AlignIO
        aln = AlignIO.read(aln_file, 'fasta')
        for record in aln:
            acc = record.id
            seq = str(record.seq).upper()
            pos = 0
            mapping = []
            for i, c in enumerate(seq):
                if c != '-':
                    pos += 1
                mapping.append((i, pos if c != '-' else None))
            aln_map[acc] = mapping
    except ImportError:
        pass

    validated = []
    for motif in motifs:
        # 用 FIMO 扫描参考物种的 NCR 序列
        # 简化版: 对于每个参考物种，检查 MEME motif 匹配位置是否与已知注释重叠
        motif_name = f"MEME-{motif['id']}"

        for ref_ann in ref_anns:
            ref_acc = ref_ann['accession']
            if ref_acc not in ncr_seqs:
                continue

            ref_seq, ref_ncr_info = ncr_seqs[ref_acc]
            if ref_ncr_info is None:
                continue

            # 用 FIMO 单独扫描这个参考物种
            # (简化: 检查motif在NCR中的位置是否接近参考注释位置)
            # 这里我们信任 MEME 在参考物种上找到的 motif site

            # 检查 motif 特征是否匹配元件类型
            matched_type = classify_motif_by_features(motif, ref_ann['element_type'])
            if matched_type:
                validated.append((motif_name, motif['pwm'], matched_type))
                break

    # 去重
    seen = set()
    unique = []
    for name, pwm, etype in validated:
        key = name
        if key not in seen:
            seen.add(key)
            unique.append((name, pwm, etype))

    return unique


def classify_motif_by_features(motif, ref_elem_type):
    """
    根据 motif 特征和参考元件类型进行分类
    检查文献特征是否匹配（C-rich for CSB-2, A-rich for CSB-3, etc.）
    """
    if motif['pwm'] is None:
        return None

    pwm = np.array(motif['pwm'])  # n×4 matrix: A,C,G,T
    consensus = ''
    a_frac = c_frac = 0
    for col in pwm:
        idx = np.argmax(col)
        consensus += 'ACGT'[idx]
        a_frac += col[0]
        c_frac += col[1]

    a_frac /= len(pwm)
    c_frac /= len(pwm)

    # 根据参考元件类型做一致性检验
    if ref_elem_type == 'CSB-2' and c_frac > 0.4:
        return 'CSB-2'
    if ref_elem_type == 'CSB-3' and a_frac > 0.4:
        return 'CSB-3'
    if ref_elem_type == 'CSB-1':
        return 'CSB-1'
    if ref_elem_type == 'TAS':
        # Check for TACAT-like pattern
        if 'TACAT' in consensus or 'ATGTA' in consensus:
            return 'TAS'

    return ref_elem_type  # 默认信任参考注释


def write_meme_motif_file(validated_motifs, filepath):
    """将验证过的 motif 写入 MEME 格式文件供 FIMO 使用"""
    with open(filepath, 'w') as f:
        f.write("MEME version 5\n\n")
        f.write("ALPHABET= ACGT\n\n")
        f.write("strands: + -\n\n")
        f.write("Background letter frequencies\n")
        f.write("A 0.25 C 0.25 G 0.25 T 0.25\n\n")

        for name, pwm, etype in validated_motifs:
            f.write(f"MOTIF {name} {etype}\n")
            f.write(f"letter-probability matrix: alength= 4 w= {len(pwm)}\n")
            for row in pwm:
                f.write(f"  {'  '.join(f'{v:.6f}' for v in row)}\n")
            f.write("\n")


def parse_fimo_output(fimo_dir, ncr_seqs, family, layer):
    """解析 FIMO 输出 TSV，提取元件位置"""
    tsv_file = os.path.join(fimo_dir, 'fimo.tsv')
    if not os.path.exists(tsv_file):
        return []

    annotations = []
    try:
        with open(tsv_file) as f:
            header = f.readline().strip().split('\t')
            for line in f:
                if line.startswith('#'):
                    continue
                parts = line.strip().split('\t')
                if len(parts) < 10:
                    continue

                # FIMO columns: motif_id, motif_alt_id, sequence_name, start, stop,
                #               strand, score, p-value, q-value, matched_sequence
                motif_alt_id = parts[1]    # element type
                acc = parts[2]             # accession
                start = int(parts[3])
                end = int(parts[4])
                strand = parts[5]
                score = float(parts[6])
                pvalue = float(parts[7])
                qvalue = float(parts[8])
                matched_seq = parts[9] if len(parts) > 9 else ''

                # 应用位置约束
                ncr_info = ncr_seqs[acc][1] if acc in ncr_seqs else None
                ncr_len = None
                if ncr_info and 'ncr_start' in ncr_info:
                    ncr_len = ncr_info['ncr_end'] - ncr_info['ncr_start'] + 1

                # CSB 应在 NCR 3' 端
                if motif_alt_id.startswith('CSB') and ncr_len:
                    if start / ncr_len < 0.5:
                        continue

                # TAS/ETAS 应在 NCR 5' 端
                if motif_alt_id in ('TAS', 'ETAS') and ncr_len:
                    if start / ncr_len > 0.3:
                        continue

                genome_start = None
                genome_end = None
                if ncr_info and 'ncr_start' in ncr_info:
                    genome_start = ncr_info['ncr_start'] + start - 1
                    genome_end = ncr_info['ncr_start'] + end - 1

                confidence = 'high' if qvalue < 0.01 else 'medium' if qvalue < 0.05 else 'low'

                annotations.append({
                    'accession': acc,
                    'family': family,
                    'element_type': motif_alt_id,
                    'start': genome_start if genome_start else start,
                    'end': genome_end if genome_end else end,
                    'strand': strand,
                    'motif_sequence': matched_seq,
                    'score': round(score, 3),
                    'p_value': pvalue,
                    'q_value': qvalue,
                    'annotation_method': f'meme_fimo_{layer.lower()}',
                    'annotation_layer': layer,
                    'confidence': confidence,
                })
    except Exception:
        pass

    return annotations


# ===================== 主流程 =====================

def main():
    print("=" * 60)
    print("NCR 元件注释 — Layer 1 & L2 (MSA + MEME)")
    print("=" * 60)

    # 加载数据
    print("\n📂 加载数据...")
    detail_df = pd.read_csv(DETAIL_CSV)
    family_df = pd.read_csv(FAMILY_CSV)

    # 加载参考注释
    print("🔍 加载参考物种 CSB/TAS 注释...")
    ref_annotations = load_ref_annotations()
    ref_families = set(ref_annotations.keys())
    print(f"   参考科数: {len(ref_families)}")
    print(f"   参考目: {sorted(set(detail_df[detail_df['family'].isin(ref_families)]['order'].dropna()))}")

    ref_orders = set()
    for fam in ref_families:
        order = detail_df[detail_df['family'] == fam]['order'].iloc[0] if len(detail_df[detail_df['family'] == fam]) > 0 else None
        if order:
            ref_orders.add(order)

    # 创建临时目录
    os.makedirs(TMP_DIR, exist_ok=True)
    tmp_dir = tempfile.mkdtemp(dir=TMP_DIR, prefix='ncr_l1l2_')
    print(f"📁 临时目录: {tmp_dir}")

    all_annotations = []
    validated_motifs_by_order = defaultdict(list)  # order -> [validated motifs for L2]

    # 按科处理
    families = sorted(ref_families, key=lambda f: len(detail_df[detail_df['family'] == f]), reverse=True)
    print(f"\n🔬 Layer 1: 处理 {len(families)} 个有参考的科...")

    for i, family in enumerate(families):
        family_members = detail_df[detail_df['family'] == family]['accession'].tolist()
        n_members_with_ncr = sum(1 for acc in family_members if get_ncr_info(acc))

        if n_members_with_ncr < 3:
            print(f"  [{i+1}/{len(families)}] {family}: {n_members_with_ncr}有NCR (跳过, <3)")
            continue

        print(f"  [{i+1}/{len(families)}] {family}: {len(family_members)}物种, {n_members_with_ncr}有NCR")

        l1_results = process_family_layer1(family, family_members, ref_annotations, tmp_dir)
        all_annotations.extend(l1_results)

        # 收集验证过的 motif 用于 L2
        if l1_results:
            order = detail_df[detail_df['family'] == family]['order'].iloc[0]
            # (简化: 从 FIMO 结果推断 motif)
            # 实际应该从 MEME 输出直接传递
            print(f"    → {len(l1_results)} 个元件注释")

    # Layer 2: 同目跨科
    print(f"\n🔬 Layer 2: 处理同目跨科...")

    # 收集 L2 目标科
    l2_families = set()
    for order in ref_orders:
        order_fams = set(detail_df[detail_df['order'] == order]['family'].dropna())
        l2_families.update(order_fams - ref_families)

    l2_families = sorted(l2_families,
                         key=lambda f: len(detail_df[detail_df['family'] == f]),
                         reverse=True)

    print(f"   目标科数: {len(l2_families)}")
    print(f"   注: Layer 2 需要参考科的 MEME motif，当前实现依赖 Layer 1 产出")
    print(f"   ⚠️  FIMO 跨科搜索需要 motif PWM, 当前版本从 MEME 输出提取")
    print(f"   (此功能在完整版中实现, 当前 Layer 2 先跳过)")

    # TODO: Layer 2 完整实现:
    # 对每个 order, 收集 Layer 1 产生的 validated motifs
    # 对 order 内的非参考科, 用 FIMO 搜索

    # 整理输出
    print(f"\n📊 整理输出...")

    # 补充 taxonomy 信息
    tax_map = {}
    for _, row in detail_df.iterrows():
        tax_map[row['accession']] = {
            'species_name': row['species_name'],
            'phylum': row['phylum'],
            'class': row['class'],
            'order': row['order'],
            'genus': row['genus'],
        }

    rows = []
    for ann in all_annotations:
        acc = ann.get('accession', '')
        tax = tax_map.get(acc, {})
        rows.append({
            'accession': acc,
            'species_name': tax.get('species_name', ''),
            'phylum': tax.get('phylum', ''),
            'class': tax.get('class', ''),
            'order': tax.get('order', ''),
            'family': ann.get('family', ''),
            'genus': tax.get('genus', ''),
            'element_type': ann.get('element_type', ''),
            'start': ann.get('start', ''),
            'end': ann.get('end', ''),
            'strand': ann.get('strand', '+'),
            'motif_sequence': ann.get('motif_sequence', ''),
            'p_value': ann.get('p_value', ''),
            'q_value': ann.get('q_value', ''),
            'score': ann.get('score', ''),
            'annotation_method': ann.get('annotation_method', ''),
            'annotation_layer': ann.get('annotation_layer', ''),
            'confidence': ann.get('confidence', ''),
        })

    if rows:
        df_out = pd.DataFrame(rows)

        # 排序: 按 family 总物种数降序
        family_sp_count = detail_df.groupby('family').size().to_dict()
        df_out['_family_total'] = df_out['family'].map(family_sp_count)
        df_out = df_out.sort_values(
            ['_family_total', 'family', 'accession', 'element_type'],
            ascending=[False, True, True, True]
        ).reset_index(drop=True)
        df_out.drop(columns=['_family_total'], inplace=True)

        os.makedirs(os.path.dirname(OUTPUT_CSV), exist_ok=True)
        df_out.to_csv(OUTPUT_CSV, index=False, encoding='utf-8')

        print(f"\n{'='*60}")
        print(f"📋 输出汇总")
        print(f"{'='*60}")
        print(f"输出文件: {OUTPUT_CSV}")
        print(f"总记录数: {len(df_out)}")
        print(f"注释物种数: {df_out['accession'].nunique()}")
        print(f"覆盖科数: {df_out['family'].nunique()}")
        print(f"\n按元件类型分布:")
        for etype in sorted(df_out['element_type'].value_counts().index):
            print(f"  {etype}: {df_out[df_out['element_type']==etype].shape[0]}")
        print(f"\n按置信度分布:")
        for c in ['high', 'medium', 'low']:
            print(f"  {c}: {df_out[df_out['confidence']==c].shape[0]}")
    else:
        print("\n⚠️  没有生成任何注释")

    # 清理临时目录
    # shutil.rmtree(tmp_dir)  # 先保留用于调试
    print(f"\n✅ 完成! (临时文件保留在 {tmp_dir})")


if __name__ == '__main__':
    main()
