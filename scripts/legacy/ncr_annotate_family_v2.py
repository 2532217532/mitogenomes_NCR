#!/usr/bin/env python3
"""
L1 NCR 元件注释 — GLAM2 迭代版

用 GLAM2 (Gapped Local Alignment of Motifs) 替代 MEME:
  - 可变宽度: 每个物种的元件边界来自 alignment, 不强制统一宽度
  - 迭代发现: glam2mask 屏蔽已发现 motif, 逐轮发现新元件
  - 不需要 FIMO 扫描和 MSA 边界修正

用法:
  mamba run -n ncr_meme python ncr_annotate_family_v2.py Muridae
  mamba run -n ncr_meme python ncr_annotate_family_v2.py Ranidae --n-iter 8
"""

import os, re, sys, json, shutil, argparse
import subprocess
import pandas as pd
from collections import defaultdict
from datetime import datetime

# ===================== 配置 =====================
FASTA_DIR       = "/home/zengjl/data/mitogenomes/fasta_no_annot"
GFF3_DIR        = "/home/zengjl/data/mitogenomes/gff3_no_annot"
DETAIL_CSV      = "/home/zengjl/WorkSpace/NCR_research/doc/statistics/ncr_species_detail.csv"
OUTPUT_BASE     = "/home/zengjl/WorkSpace/NCR_research/doc/annotations/L1"
TMP_DIR         = "/mnt/SSD_R0/tmp_zengjl/glam2_work"
CONDA_ENV       = "ncr_meme"
RNAFOLD_BIN     = "/home/zengjl/miniforge3/envs/NCR_research/bin/RNAfold"

# CSB 名称归一化
CSB_NORMALIZE = {
    'CSB1': 'CSB-1', 'CSB-1': 'CSB-1', 'CSB-I': 'CSB-1', 'CSBI': 'CSB-1',
    'CSB2': 'CSB-2', 'CSB-2': 'CSB-2', 'CSB-II': 'CSB-2', 'CSBII': 'CSB-2',
    'CSB3': 'CSB-3', 'CSB-3': 'CSB-3', 'CSB-III': 'CSB-3', 'CSBIII': 'CSB-3',
}


def run_cmd(cmd, timeout=600):
    """运行 shell 命令"""
    full = f"mamba run -n {CONDA_ENV} {cmd}"
    return subprocess.run(full, shell=True, capture_output=True, text=True, timeout=timeout)


# ===================== NCR 提取 (复用) =====================

def get_ncr_info(acc):
    """多级回退 NCR 检测"""
    gff = os.path.join(GFF3_DIR, f"{acc}.gff")
    if not os.path.exists(gff): return None
    try:
        dloop, misc_ncr = None, None
        gene_feats, genome_size = [], None
        with open(gff) as f:
            for line in f:
                if line.startswith('#'):
                    m = re.match(r'##sequence-region\s+\S+\s+\d+\s+(\d+)', line)
                    if m: genome_size = int(m.group(1))
                    continue
                p = line.strip().split('\t')
                if len(p) < 9: continue
                feat, s, e = p[2], int(p[3]), int(p[4])
                if feat == 'D_loop':
                    dloop = {'ncr_start': s, 'ncr_end': e}; break
                if feat in ('misc_feature','sequence_feature','repeat_region') and misc_ncr is None:
                    if re.search(r'non.coding|NCR|control.region|D.loop|major\s+non|origin.*replicat', p[8], re.I):
                        misc_ncr = {'ncr_start': s, 'ncr_end': e}
                if feat in ('gene','CDS','tRNA','rRNA'): gene_feats.append((s, e))
                if feat == 'region': genome_size = genome_size or e
            if dloop or misc_ncr: return dloop or misc_ncr
        if gene_feats and genome_size:
            merged = sorted(set(gene_feats))
            m2 = []
            for s, e in merged:
                if m2 and s <= m2[-1][1]+1: m2[-1] = (m2[-1][0], max(m2[-1][1], e))
                else: m2.append((s, e))
            if len(m2) >= 2:
                gaps = []
                for i in range(len(m2)-1):
                    g = m2[i+1][0] - m2[i][1] - 1
                    if g >= 50: gaps.append((g, m2[i][1]+1, m2[i+1][0]-1))
                cg = m2[0][0]-1 + (genome_size - m2[-1][1])
                if cg >= 50: gaps.append((cg, m2[-1][1]+1, m2[0][0]-1))
                if gaps: gaps.sort(reverse=True); return {'ncr_start': gaps[0][1], 'ncr_end': gaps[0][2]}
    except: pass
    return None


def get_ncr_seq(acc, ncr_info):
    fasta = os.path.join(FASTA_DIR, f"{acc}.fasta")
    if not os.path.exists(fasta): return None
    try:
        with open(fasta) as f:
            f.readline()
            seq = ''.join(l.strip() for l in f)
        return seq[ncr_info['ncr_start']-1:ncr_info['ncr_end']]
    except: return None


def prepare_family(family, detail_df, out_dir, max_seqs=25):
    """提取科内 NCR 序列, 返回 {acc: {seq, ncr_start, ncr_end, ...}}"""
    all_sp = detail_df[detail_df['family'] == family]
    ncr_accs = []
    for acc in all_sp['accession']:
        if get_ncr_info(acc): ncr_accs.append(acc)
    family_sp = all_sp[all_sp['accession'].isin(ncr_accs)]

    ref_accs = set(detail_df[(detail_df['family'] == family) & (detail_df['ncr_status'] == 'detailed')]['accession'])
    non_ref = family_sp[~family_sp['accession'].isin(ref_accs)]
    selected = family_sp[family_sp['accession'].isin(ref_accs)]
    rem = max_seqs - len(selected)
    if rem > 0 and len(non_ref) > 0:
        selected = pd.concat([selected, non_ref.sample(min(rem, len(non_ref)), random_state=42)])

    fasta_path = os.path.join(out_dir, f'{family}_ncr.fa')
    records = {}
    with open(fasta_path, 'w') as fo:
        for _, row in selected.iterrows():
            acc = row['accession']
            info = get_ncr_info(acc)
            if info is None: continue
            seq = get_ncr_seq(acc, info)
            if seq is None or len(seq) < 50: continue
            fo.write(f">{acc}\n{seq}\n")
            records[acc] = {'seq': seq, 'ncr_start': info['ncr_start'], 'ncr_end': info['ncr_end'],
                           'species_name': row['species_name'], 'order': row['order'],
                           'class': row['class'], 'phylum': row['phylum'], 'genus': row['genus']}
    return records, fasta_path


# ===================== 参考注释加载 (复用) =====================

def load_ref_annotations(family, detail_df):
    """提取参考物种 CSB/TAS 注释 (优先 Note 内精确坐标)"""
    ref_sp = detail_df[(detail_df['family'] == family) & (detail_df['ncr_status'] == 'detailed')]
    annotations = []
    for _, row in ref_sp.iterrows():
        acc = row['accession']
        gff = os.path.join(GFF3_DIR, f"{acc}.gff")
        if not os.path.exists(gff): continue
        ncr_info = get_ncr_info(acc)
        if ncr_info is None: continue
        try:
            with open(gff) as f:
                for line in f:
                    if line.startswith('#'): continue
                    p = line.strip().split('\t')
                    if len(p) < 9 or p[2] != 'sequence_feature': continue
                    note_raw = ""; m = re.search(r'Note=([^;]+)', p[8])
                    if m: note_raw = m.group(1)
                    note = note_raw.replace('%3B',';').replace('%7E','~')
                    fs, fe = int(p[3]), int(p[4])
                    # 优先 Note 内精确坐标
                    inline = re.findall(r'(CSB\s*-?\s*[IVX\d]+)\s*[(:]\s*(\d+)\.\.(\d+)', note, re.I)
                    inline2 = re.findall(r'(CSB\s*-?\s*[IVX\d]+).*?(\d{4,6})\.\.(\d{4,6})', note, re.I)
                    inline_tas = re.findall(r'(ETAS\d*|TAS)\s*[(:]\s*(\d+)\.\.(\d+)', note, re.I)
                    if inline:
                        for raw_n, cs, ce in inline:
                            cs, ce = int(cs), int(ce)
                            if ce - cs <= 500:
                                etype = CSB_NORMALIZE.get(raw_n.strip().upper().replace(' ','-').replace('--','-'), raw_n)
                                annotations.append(_mk_ann(acc, etype, cs, ce, ncr_info, note_raw))
                    elif inline2:
                        for raw_n, cs, ce in inline2:
                            cs, ce = int(cs), int(ce)
                            if ce - cs <= 500:
                                etype = CSB_NORMALIZE.get(raw_n.strip().upper().replace(' ','-').replace('--','-'), raw_n)
                                annotations.append(_mk_ann(acc, etype, cs, ce, ncr_info, note_raw))
                    elif inline_tas:
                        for raw_n, cs, ce in inline_tas:
                            cs, ce = int(cs), int(ce)
                            if ce - cs <= 200:
                                annotations.append(_mk_ann(acc, raw_n.strip().upper(), cs, ce, ncr_info, note_raw))
                    elif fe - fs <= 200:
                        etype = None
                        if re.search(r'CSB\s*-?\s*[IVX\d]+', note, re.I):
                            m2 = re.search(r'(CSB\s*-?\s*[IVX\d]+)', note, re.I)
                            etype = CSB_NORMALIZE.get(m2.group(1).strip().upper().replace(' ','-').replace('--','-'), m2.group(1))
                        elif re.search(r'\bTAS\b|termination\s*associated', note, re.I): etype = "TAS"
                        elif re.search(r'ETAS', note, re.I): etype = "ETAS"
                        if etype: annotations.append(_mk_ann(acc, etype, fs, fe, ncr_info, note_raw))
        except: pass
    valid = []
    for a in annotations:
        info = get_ncr_info(a['accession'])
        if info:
            ncr_len = info['ncr_end'] - info['ncr_start'] + 1
            if 1 <= a['ncr_pos_start'] <= ncr_len and 1 <= a['ncr_pos_end'] <= ncr_len:
                valid.append(a)
    return valid


def _mk_ann(acc, etype, gs, ge, ncr_info, note):
    return {'accession': acc, 'element_type': etype,
            'genome_start': gs, 'genome_end': ge,
            'ncr_pos_start': gs - ncr_info['ncr_start'] + 1,
            'ncr_pos_end': ge - ncr_info['ncr_start'] + 1, 'note': note}


def normalize_tas_names(ref_annotations):
    """TAS 按 5'→3' 位置重编号 TAS1, TAS2..."""
    tas_entries = [a for a in ref_annotations if a['element_type'].upper() in ('TAS','ETAS','ETAS1','ETAS2')]
    if not tas_entries: return ref_annotations
    by_acc = defaultdict(list)
    for a in tas_entries: by_acc[a['accession']].append(a)
    ref_acc = list(by_acc.keys())[0]
    template = sorted(by_acc[ref_acc], key=lambda x: x['ncr_pos_start'])
    pos_map = {}
    for i, a in enumerate(template): pos_map[(a['accession'], a['ncr_pos_start'])] = f'TAS{i+1}'
    for a in ref_annotations:
        if a['element_type'].upper() in ('TAS','ETAS','ETAS1','ETAS2'):
            new = pos_map.get((a['accession'], a['ncr_pos_start']))
            if new: a['element_type'] = new
    return ref_annotations


# ===================== GLAM2 迭代发现 =====================

def run_glam2_iterative(fasta_path, out_dir, family, n_iterations=8, glam2_n=5000, glam2_b=50, glam2_w=25):
    """
    迭代 GLAM2 + glam2mask:
    1. GLAM2 发现最显著 motif
    2. glam2mask 屏蔽已发现位点
    3. 重复 n_iterations 次

    返回: [(motif_idx, glam2_output_path, masked_fasta_path), ...]
    """
    results = []
    current_fasta = fasta_path
    glam2_dir = os.path.join(out_dir, f'{family}_glam2')
    os.makedirs(glam2_dir, exist_ok=True)

    for idx in range(1, n_iterations + 1):
        # GLAM2
        glam2_out = os.path.join(glam2_dir, f'glam2_{idx}')
        cmd = f"glam2 -n {glam2_n} -b {glam2_b} -w {glam2_w} -2 n {current_fasta} -o {glam2_out}"
        result = run_cmd(cmd, timeout=600)

        # Check if motif found (score > 0 and has alignment)
        parsed = parse_glam2_output(os.path.join(glam2_out, 'glam2.txt'))
        if parsed is None or parsed['n_sequences'] < max(3, len(parsed.get('hits',[])) // 2):
            break  # 无显著 motif

        results.append((idx, os.path.join(glam2_out, 'glam2.txt'), parsed))

        # Mask for next iteration
        masked_fasta = os.path.join(glam2_dir, f'ncr_masked_{idx}.fa')
        run_cmd(f"glam2mask {glam2_out}/glam2.txt {current_fasta} -o {masked_fasta}", timeout=60)
        current_fasta = masked_fasta

    return results


def parse_glam2_output(txt_path):
    """解析 GLAM2 输出, 提取 alignment 和每个物种的边界"""
    if not os.path.exists(txt_path): return None
    with open(txt_path) as f:
        content = f.read()

    # 提取 alignment 行
    # 格式: accession  start_pos  sequence  end_pos  strand  score
    hits = []
    for line in content.split('\n'):
        m = re.match(r'(\S+)\s+(\d+)\s+([A-Za-z.-]+)\s+(\d+)\s+([+-])\s+([\d.]+)', line)
        if m:
            hits.append({
                'accession': m.group(1),
                'ncr_start': int(m.group(2)),
                'ncr_end': int(m.group(4)),
                'strand': m.group(5),
                'score': float(m.group(6)),
                'aligned_seq': m.group(3),
            })

    if not hits: return None

    # 提取 score 和 columns
    score_m = re.search(r'Score:\s+([\d.]+)\s+Columns:\s+(\d+)', content)
    score = float(score_m.group(1)) if score_m else 0
    columns = int(score_m.group(2)) if score_m else 0

    return {'score': score, 'columns': columns, 'n_sequences': len(hits), 'hits': hits}


# ===================== 参考锚定 =====================

def match_glam2_to_elements(glam2_results, ref_annotations):
    """
    将 GLAM2 发现的 motif 与参考元件对应。
    对每个 GLAM2 motif, 检查其在参考物种中的位点是否与已知元件重叠。
    投票决定对应关系。

    返回: {glam2_idx: 'CSB-1'}, match_details
    """
    votes = defaultdict(lambda: defaultdict(int))
    details = []

    for idx, txt_path, parsed in glam2_results:
        for hit in parsed['hits']:
            acc, s, e = hit['accession'], hit['ncr_start'], hit['ncr_end']
            for ref in ref_annotations:
                if ref['accession'] != acc: continue
                overlap = max(0, min(e, ref['ncr_pos_end']) - max(s, ref['ncr_pos_start']))
                if overlap >= 5:
                    votes[idx][ref['element_type']] += 1
                    details.append({
                        'glam2_idx': idx, 'reference_acc': acc,
                        'reference_element': ref['element_type'],
                        'glam2_ncr_pos': f"{s}-{e}",
                        'ref_ncr_pos': f"{ref['ncr_pos_start']}-{ref['ncr_pos_end']}",
                        'overlap_bp': overlap,
                    })

    mapping = {}
    for idx, elem_votes in votes.items():
        best = max(elem_votes, key=elem_votes.get)
        mapping[idx] = best

    return mapping, details


# ===================== RNAfold 验证 =====================

def validate_tas_structure(hit, ncr_seq, rnafold_bin=RNAFOLD_BIN):
    """局部窗口折叠 + 茎环检测"""
    center = (hit['ncr_start'] + hit['ncr_end']) // 2
    w = 50
    ls = max(0, center - w)
    le = min(len(ncr_seq), center + w)
    local_seq = ncr_seq[ls:le]

    result = subprocess.run([rnafold_bin, '--noPS'], input=local_seq,
                            capture_output=True, text=True, timeout=60)
    lines = result.stdout.strip().split('\n')
    if len(lines) < 2: return False, 0.3, None, None, 0, ''
    dot = lines[1].split()[0]
    try: mfe = float(lines[1].split()[-1].strip('()'))
    except: mfe = 0

    # 简单茎环检测: 找最长的茎
    stack = []; pairs = {}
    for i, c in enumerate(dot):
        if c == '(': stack.append(i)
        elif c == ')' and stack: pairs[stack.pop()] = i
    best_stem = 0
    for l, r in pairs.items(): best_stem = max(best_stem, 0)
    # 找连续茎
    stems = []
    i = 0
    while i < len(dot):
        if dot[i] == '(':
            j = i
            while j < len(dot) and dot[j] == '(': j += 1
            stems.append(('(', i, j-1, j-i))
            i = j
        else: i += 1
    best_len = max((s[3] for s in stems), default=0)

    has_tacat = bool(re.search(r'TACAT.{2,40}ATGTA', local_seq, re.I))
    pal_match = re.search(r'(TACAT)(.{2,40})(ATGTA)', local_seq, re.I)

    if best_len >= 4:
        score = 0.8 if has_tacat else 0.5
        return True, score, ls + 1, le + 1, mfe, f'stem={best_len}bp, TACAT={has_tacat}'
    elif pal_match:
        ps, pe = pal_match.start(), pal_match.end()
        return True, 0.6, ls + ps + 1, ls + pe + 1, mfe, 'TACAT palindrome'
    elif has_tacat:
        return False, 0.3, None, None, mfe, 'TACAT present, no stem-loop'
    return False, 0.1, None, None, mfe, 'no structure'


# ===================== 生成注释 =====================

def generate_annotations(glam2_results, motif_mapping, ncr_records, family,
                          ref_annotations, run_id):
    """从 GLAM2 alignment 生成注释 CSV 行"""
    rows = []
    ref_accs = set(a['accession'] for a in ref_annotations)

    for idx, txt_path, parsed in glam2_results:
        if idx not in motif_mapping: continue
        etype = motif_mapping[idx]

        for hit in parsed['hits']:
            acc = hit['accession']
            if acc not in ncr_records: continue
            rec = ncr_records[acc]

            # GLAM2 直接给出 NCR 坐标 → 转基因组
            genome_start = rec['ncr_start'] + hit['ncr_start'] - 1
            genome_end = rec['ncr_start'] + hit['ncr_end'] - 1

            # RNAfold 验证 (仅 TAS)
            struct_valid, struct_score, ss, se, dg, note = True, 1.0, None, None, None, ''
            if etype.startswith('TAS'):
                struct_valid, struct_score, ss, se, dg, note = validate_tas_structure(hit, rec['seq'])
                if ss is not None:
                    genome_start = rec['ncr_start'] + ss - 1
                    genome_end = rec['ncr_start'] + se - 1

            confidence = 'high' if (acc in ref_accs or struct_score >= 0.8) else 'medium' if struct_score >= 0.5 else 'low'

            rows.append({
                'accession': acc, 'species_name': rec['species_name'],
                'family': family, 'order': rec['order'], 'class': rec['class'],
                'phylum': rec['phylum'], 'genus': rec['genus'],
                'element_type': etype,
                'start': genome_start, 'end': genome_end,
                'strand': hit['strand'],
                'motif_sequence': hit['aligned_seq'].replace('-','').replace('.',''),
                'glam2_idx': idx, 'glam2_score': hit['score'],
                'glam2_columns': parsed['columns'], 'glam2_total_score': parsed['score'],
                'struct_valid': struct_valid, 'struct_score': struct_score,
                'struct_dG': round(dg, 2) if dg else None,
                'struct_note': note,
                'annotation_method': 'glam2_iterative',
                'annotation_layer': 'L1',
                'confidence': confidence,
                'meme_run_id': run_id, 'meme_params': 'glam2',
                'msa_refined': False,
                'validation_method': 'glam2_reference_overlap',
                'needs_review': confidence == 'low',
                'review_reason': 'low_confidence' if confidence == 'low' else '',
            })

    return rows


# ===================== 主流程 =====================

def process_family(family, args):
    print(f"\n{'='*60}\n处理科: {family}\n{'='*60}")

    detail_df = pd.read_csv(DETAIL_CSV)
    n_total = len(detail_df[detail_df['family'] == family])
    n_ref = len(detail_df[(detail_df['family'] == family) & (detail_df['ncr_status'] == 'detailed')])
    n_ncr = sum(1 for acc in detail_df[detail_df['family']==family]['accession'] if get_ncr_info(acc))
    print(f"  总物种: {n_total}, 有NCR: {n_ncr}, 有参考: {n_ref}")

    if n_ncr < 3: print("  ⚠️ NCR<3, 跳过"); return None
    if n_ref == 0: print("  ⚠️ 无参考物种, 跳过"); return None

    out_dir = os.path.join(OUTPUT_BASE, family.replace(' ', '_'))
    os.makedirs(out_dir, exist_ok=True)
    run_id = f"{family}_glam2_{datetime.now().strftime('%Y%m%d_%H%M%S')}"

    # Step 1: 提取 NCR
    print("  Step 1: 提取 NCR...")
    ncr_records, fasta_path = prepare_family(family, detail_df, out_dir, args.max_seqs)
    print(f"    {len(ncr_records)} 条")

    # Step 2: 加载参考注释
    print("  Step 2: 加载参考注释...")
    ref_anns = load_ref_annotations(family, detail_df)
    ref_anns = normalize_tas_names(ref_anns)
    print(f"    {len(ref_anns)} 条 ({len(set(a['accession'] for a in ref_anns))} ref sp)")

    # Step 3: GLAM2 迭代
    print(f"  Step 3: GLAM2 迭代 (n_iter={args.n_iter})...")
    glam2_results = run_glam2_iterative(fasta_path, out_dir, family, args.n_iter)
    print(f"    发现 {len(glam2_results)} 个 motif")

    if not glam2_results:
        print("  ⚠️ 无 GLAM2 结果"); return None

    for idx, txt, p in glam2_results:
        print(f"      GLAM2-{idx}: {p['n_sequences']} seqs, {p['columns']} cols, score={p['score']:.1f}")

    # Step 4: 参考锚定
    print("  Step 4: 参考锚定...")
    mapping, details = match_glam2_to_elements(glam2_results, ref_anns)
    print(f"    {len(mapping)} 个映射:")
    for idx, etype in sorted(mapping.items()):
        print(f"      GLAM2-{idx} → {etype}")

    # Step 5: 生成注释
    print("  Step 5: 生成注释 CSV...")
    rows = generate_annotations(glam2_results, mapping, ncr_records, family, ref_anns, run_id)
    if not rows: print("  ⚠️ 无注释"); return None

    df = pd.DataFrame(rows)
    df = df.sort_values(['accession', 'element_type']).reset_index(drop=True)

    # 写入 order/family/ 路径
    order = detail_df[detail_df['family']==family]['order'].iloc[0]
    order_dir = str(order).replace(' ', '_')
    csv_dir = os.path.join(OUTPUT_BASE, order_dir, family)
    os.makedirs(csv_dir, exist_ok=True)
    csv_path = os.path.join(csv_dir, f'{family}_elements.csv')
    df.to_csv(csv_path, index=False)
    print(f"    输出: {csv_path}")

    # Summary
    print(f"\n  📊 {family}: {len(df)} elements, {df['accession'].nunique()} sp")
    for et in sorted(df['element_type'].unique()):
        print(f"      {et}: {len(df[df['element_type']==et])} hits")
    return df


# ===================== CLI =====================

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='L1 NCR annotation — GLAM2 iterative')
    parser.add_argument('family', help='科名')
    parser.add_argument('--n-iter', type=int, default=8, help='GLAM2 迭代次数 (default: 8)')
    parser.add_argument('--max-seqs', type=int, default=25, help='最多序列数 (default: 25)')
    args = parser.parse_args()

    os.makedirs(TMP_DIR, exist_ok=True)
    process_family(args.family, args)
