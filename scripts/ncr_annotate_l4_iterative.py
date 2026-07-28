#!/usr/bin/env python3
"""
L4: 迭代 HMM 元件注释 — 参考物种 seed → BLAST → HMM → 迭代收敛
基于 Jemt 2015 方法: 人类(小鼠) query → BLAST → 去冗余 → hmmbuild → nhmmer → 迭代

用法:
  mamba run -n ncr_meme python ncr_annotate_l4_iterative.py --seed Mus_musculus --target Mammalia
  mamba run -n ncr_meme python ncr_annotate_l4_iterative.py --seed Mus_musculus --target_order Rodentia
"""
import os, sys, json, argparse, shutil, tempfile, re, subprocess, logging
import pandas as pd
import numpy as np
from collections import defaultdict, Counter
from datetime import datetime
from pathlib import Path

sys.path.insert(0, os.path.dirname(__file__))
from ncr_annotate_family import (
    get_ncr_info, extract_ncr_sequence, run_cmd
)

# ===================== 配置 =====================
DETAIL_CSV      = "/home/zengjl/WorkSpace/NCR_research/doc/statistics/ncr_species_detail.csv"
CURATED_CSV     = "/home/zengjl/WorkSpace/NCR_research/doc/references/reference_elements_curated.csv"
GB_DIR          = "/home/zengjl/data/mitogenomes/genbank_no_annot"
FASTA_DIR       = "/home/zengjl/data/mitogenomes/fasta_no_annot"
OUTPUT_BASE     = "/home/zengjl/WorkSpace/NCR_research/annotations/L4"
TMP_DIR         = "/mnt/SSD_R0/tmp_zengjl/l4_iterative"
CONDA_ENV       = "ncr_meme"

# 参考物种种子 (Mus musculus)
SEED_ACC        = "NC_005089.1"
SEED_SPECIES    = "Mus musculus"

# ===================== 工具函数 =====================

def get_ncr_seq(acc):
    """获取 NCR 序列 + 信息"""
    info = get_ncr_info(acc)
    if info is None:
        return None, None
    seq = extract_ncr_sequence(acc, info)
    return seq, info


def load_ref_element_seqs(acc, curated_csv=CURATED_CSV, flank=20):
    """从参考物种提取元件序列 (作为 HMM seed)，可附加侧翼序列"""
    curated = pd.read_csv(curated_csv)
    refs = curated[(curated['accession'] == acc) &
                   (curated['qc_status'].isin(['PASS', 'FLAG']))]

    ncr_seq, ncr_info = get_ncr_seq(acc)
    if ncr_seq is None:
        return {}

    elements = {}
    for _, row in refs.iterrows():
        etype = row['element_type']
        s = int(row['ncr_pos_start']) - 1
        e = int(row['ncr_pos_end'])
        # 短元件 (<30bp) 加侧翼序列给 hmmbuild 更多信号
        if (e - s) < 30:
            s = max(0, s - flank)
            e = min(len(ncr_seq), e + flank)
        elem_seq = ncr_seq[s:e]
        if 5 < len(elem_seq) < 500:
            elements[etype] = elem_seq
    return elements


def extract_target_ncrs(detail_df, taxon_filter=None, order_filter=None):
    """提取目标类群所有 NCR 序列"""
    df = detail_df.copy()
    if taxon_filter:
        df = df[df['class'] == taxon_filter]
    if order_filter:
        df = df[df['order'] == order_filter]

    seqs = {}
    for _, row in df.iterrows():
        acc = row['accession']
        seq, info = get_ncr_seq(acc)
        if seq and len(seq) >= 100:
            seqs[acc] = {
                'seq': seq,
                'accession': acc,
                'species_name': str(row['species_name']),
                'family': str(row['family']) if pd.notna(row['family']) else '',
                'order': str(row['order']) if pd.notna(row['order']) else '',
                'ncr_start': info['ncr_start'],
                'ncr_end': info['ncr_end'],
            }
    return seqs


# ===================== BLAST 步骤 =====================

def run_blast_seed_to_ncrs(seed_seq, target_seqs, work_dir, etype):
    """BLAST seed 序列对目标 NCR DB"""
    # 写目标 NCR FASTA (做 DB)
    db_fa = os.path.join(work_dir, f'{etype}_target_ncr.fa')
    with open(db_fa, 'w') as f:
        for acc, info in target_seqs.items():
            f.write(f'>{acc} {info["species_name"]}\n{info["seq"]}\n')

    # makeblastdb (bio_env)
    cmd = (f"/home/zengjl/miniforge3/envs/bio_env/bin/makeblastdb "
           f"-in {db_fa} -dbtype nucl -out {db_fa}")
    subprocess.run(cmd, shell=True, capture_output=True, timeout=60)

    # 写 seed query
    query_fa = os.path.join(work_dir, f'{etype}_seed.fa')
    with open(query_fa, 'w') as f:
        f.write(f'>seed_{etype}\n{seed_seq}\n')

    # blastn-short (bio_env)
    out = os.path.join(work_dir, f'{etype}_blast.tsv')
    cmd = (f"/home/zengjl/miniforge3/envs/bio_env/bin/blastn "
           f"-task blastn-short -query {query_fa} -db {db_fa} "
           f"-outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore' "
           f"-evalue 10 -word_size 4 -out {out}")
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=300)
    if result.returncode != 0:
        return []

    # 解析 hits
    hits = []
    with open(out) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue
            sseqid = parts[1]
            pident = float(parts[2])
            length = int(parts[3])
            evalue = float(parts[8])
            sstart = int(parts[6])
            send = int(parts[7])
            if pident >= 50 and length >= 6:
                hits.append({
                    'accession': sseqid,
                    'pident': pident,
                    'length': length,
                    'evalue': evalue,
                    'ncr_start': min(sstart, send),
                    'ncr_end': max(sstart, send),
                })
    return hits


def dedup_hits(hits, target_seqs, identity=0.90):
    """去冗余: CD-HIT 或简单贪婪聚类"""
    if len(hits) <= 2:
        return hits

    # 简单贪婪法: 按 evalue 排序，逐个加入，与已有序列比对相似度 >90% 则跳过
    sorted_hits = sorted(hits, key=lambda h: h['evalue'])
    kept = []
    kept_seqs = []

    for h in sorted_hits:
        acc = h['accession']
        if acc not in target_seqs:
            continue
        # extract the hit region from NCR
        ncr = target_seqs[acc]['seq']
        s = h['ncr_start'] - 1
        e = h['ncr_end']
        hit_seq = ncr[s:e] if s >= 0 and e <= len(ncr) else ''

        is_dup = False
        for ks in kept_seqs:
            if len(hit_seq) > 0 and len(ks) > 0:
                # 简单长度归一化相似度
                matches = sum(1 for a, b in zip(hit_seq, ks) if a == b)
                sim = matches / max(len(hit_seq), len(ks))
                if sim > identity:
                    is_dup = True
                    break
        if not is_dup:
            kept.append(h)
            kept_seqs.append(hit_seq)

    return kept


# ===================== HMM 迭代 =====================

def get_core_columns(aln_path, min_conservation=0.6):
    """从 MAFFT alignment 识别保守核心列占比。
    返回 (core_start_frac, core_end_frac) — 核心区域在 alignment 中的相对位置。"""
    seqs = []
    with open(aln_path) as f:
        cur_seq = []
        for line in f:
            if line.startswith('>'):
                if cur_seq:
                    seqs.append(''.join(cur_seq))
                cur_seq = []
            else:
                cur_seq.append(line.strip())
        if cur_seq:
            seqs.append(''.join(cur_seq))

    if len(seqs) < 2:
        return 0.0, 1.0  # 全部保留

    aln_len = len(seqs[0])
    core_cols = []
    for col in range(aln_len):
        bases = [s[col].upper() for s in seqs if col < len(s) and s[col] != '-']
        if len(bases) < len(seqs) * 0.3:  # >70% gap → 跳过
            continue
        from collections import Counter
        top_freq = Counter(bases).most_common(1)[0][1] / len(bases)
        if top_freq >= min_conservation:
            core_cols.append(col)

    if not core_cols:
        return 0.0, 1.0

    core_start_frac = core_cols[0] / aln_len
    core_end_frac = (core_cols[-1] + 1) / aln_len
    return core_start_frac, core_end_frac


def build_hmm(seqs, work_dir, etype):
    """从一组序列构建 HMM"""
    fa = os.path.join(work_dir, f'{etype}_train.fa')
    with open(fa, 'w') as f:
        for i, s in enumerate(seqs):
            f.write(f'>seq_{i}\n{s}\n')

    aln = os.path.join(work_dir, f'{etype}_train.aln')
    cmd = f"mafft --auto --quiet {fa} > {aln}"
    r = run_cmd(cmd, timeout=120)
    if r.returncode != 0 or os.path.getsize(aln) < 30:
        return None

    hmm = os.path.join(work_dir, f'{etype}.hmm')
    cmd = f"hmmbuild --dna {hmm} {aln} > /dev/null 2>&1"
    r = run_cmd(cmd, timeout=60)
    if r.returncode != 0 or not os.path.exists(hmm):
        return None, (0.0, 1.0)

    core_frac = get_core_columns(aln, min_conservation=0.6)
    return hmm, core_frac


def scan_with_hmm(hmm_path, target_seqs, work_dir, etype, evalue_cutoff=1.0,
                  core_frac=(0.0, 1.0)):
    """nhmmer 扫描目标 NCR，trim 到保守核心区"""
    target_fa = os.path.join(work_dir, f'{etype}_target.fa')
    with open(target_fa, 'w') as f:
        for acc, info in target_seqs.items():
            f.write(f'>{acc} {info["species_name"]}\n{info["seq"]}\n')

    out = os.path.join(work_dir, f'nhmmer_{etype}.out')
    cmd = (f"nhmmer --dna --noali --tblout {out} -E {evalue_cutoff} "
           f"{hmm_path} {target_fa} > /dev/null 2>&1")
    r = run_cmd(cmd, timeout=120)
    if r.returncode != 0:
        return []

    cs, ce = core_frac
    hits = []
    with open(out) as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.strip().split()
            if len(parts) < 13:
                continue
            try:
                acc = parts[0]
                ali_s, ali_e = int(parts[6]), int(parts[7])
                ali_len = abs(ali_e - ali_s) + 1
                strand = parts[11]
                ev = float(parts[12])
                score = float(parts[13])
                if ev <= evalue_cutoff:
                    # Trim 到保守核心区域 (砍掉侧翼低保守区)
                    core_s = ali_s + int(ali_len * cs)
                    core_e = ali_s + int(ali_len * ce) - 1
                    if core_s < core_e and (core_e - core_s + 1) >= 6:
                        hits.append({
                            'accession': acc,
                            'ncr_start': min(core_s, core_e),
                            'ncr_end': max(core_s, core_e),
                            'strand': strand,
                            'evalue': ev,
                            'score': score,
                        })
            except (ValueError, IndexError):
                continue
    return hits


def iterative_hmm(seed_seq, target_seqs, work_dir, etype,
                  max_iterations=5, evalue_cutoff=1.0):
    """迭代 HMM 主循环"""
    logger = logging.getLogger(__name__)

    # Round 1: BLAST seed → get initial hits
    logger.info(f"  {etype}: BLAST seed ({len(seed_seq)}bp)...")
    blast_hits = run_blast_seed_to_ncrs(seed_seq, target_seqs, work_dir, etype)
    logger.info(f"    BLAST: {len(blast_hits)} hits")

    if len(blast_hits) < 2:
        logger.info(f"    {etype}: 初始 BLAST hits 不足，跳过")
        return []

    # 去冗余
    deduped = dedup_hits(blast_hits, target_seqs)
    logger.info(f"    去冗余: {len(blast_hits)} → {len(deduped)}")

    # 提取 hit 序列
    train_seqs = []
    for h in deduped:
        acc = h['accession']
        if acc in target_seqs:
            ncr = target_seqs[acc]['seq']
            s, e = h['ncr_start'] - 1, h['ncr_end']
            if s >= 0 and e <= len(ncr):
                train_seqs.append(ncr[s:e])
    train_seqs.append(seed_seq)  # 保留 seed

    if len(train_seqs) < 3:
        logger.info(f"    {etype}: 训练序列 < 3")
        return []

    all_hits = {}  # acc → best hit
    prev_count = 0

    for iteration in range(1, max_iterations + 1):
        logger.info(f"    Iter {iteration}: {len(train_seqs)} 训练序列...")

        # 建 HMM
        result = build_hmm(train_seqs, work_dir, f'{etype}_iter{iteration}')
        if result is None:
            break
        hmm_path, core_frac = result if isinstance(result, tuple) else (result, (0.0, 1.0))

        # 扫描
        hits = scan_with_hmm(hmm_path, target_seqs, work_dir,
                            f'{etype}_iter{iteration}', evalue_cutoff,
                            core_frac=core_frac)
        logger.info(f"      nhmmer: {len(hits)} hits (E<{evalue_cutoff})")

        # 合并 hits (保留每个 accession 的最佳 hit)
        for h in hits:
            acc = h['accession']
            if acc not in all_hits or h['evalue'] < all_hits[acc]['evalue']:
                all_hits[acc] = h

        new_count = len(all_hits)
        if new_count <= prev_count:
            logger.info(f"      收敛: {new_count} hits (无新增)")
            break
        prev_count = new_count

        # 用新 hits 扩展训练集
        new_seqs = []
        for h in hits:
            acc = h['accession']
            if acc in target_seqs and h['evalue'] < 0.1:
                ncr = target_seqs[acc]['seq']
                s, e = h['ncr_start'] - 1, h['ncr_end']
                if 0 <= s < e <= len(ncr) and (e - s) >= 6:
                    new_seqs.append(ncr[s:e])

        if new_seqs:
            # 去冗余后加入训练集
            kept = []
            kept_str = set()
            for ns in new_seqs:
                if ns not in kept_str:
                    kept.append(ns)
                    kept_str.add(ns)
            train_seqs = (kept + [seed_seq])[:30]  # 限制训练集大小
        else:
            break

    return [{'accession': acc, **h} for acc, h in all_hits.items()]


# ===================== 主流程 =====================

def main():
    parser = argparse.ArgumentParser(description='L4: Iterative HMM annotation')
    parser.add_argument('--seed', default=SEED_ACC, help='参考物种 accession')
    parser.add_argument('--target-class', default='Mammalia', help='目标纲')
    parser.add_argument('--target-order', default=None, help='目标目 (可选)')
    parser.add_argument('--max-iter', type=int, default=5)
    parser.add_argument('--evalue', type=float, default=0.1)
    args = parser.parse_args()

    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s - %(levelname)s - %(message)s",
                        datefmt="%H:%M:%S")
    logger = logging.getLogger(__name__)

    os.makedirs(TMP_DIR, exist_ok=True)
    os.makedirs(OUTPUT_BASE, exist_ok=True)

    # 加载数据
    detail_df = pd.read_csv(DETAIL_CSV)

    # Step 1: 提取参考元件序列
    logger.info(f"Seed: {args.seed}")
    ref_elements = load_ref_element_seqs(args.seed)
    logger.info(f"  元件: {list(ref_elements.keys())}")
    if not ref_elements:
        logger.error("无参考元件!")
        return

    # Step 2: 提取目标 NCR
    logger.info(f"Target: class={args.target_class}, order={args.target_order}")
    target_seqs = extract_target_ncrs(detail_df, args.target_class, args.target_order)
    logger.info(f"  目标 NCR: {len(target_seqs)} 条")

    # Step 3: 对每个元件类型跑迭代 HMM
    target_label = args.target_order or args.target_class
    out_dir = os.path.join(OUTPUT_BASE, target_label.replace(' ', '_'))
    os.makedirs(out_dir, exist_ok=True)

    all_annotations = []
    for etype, seed_seq in sorted(ref_elements.items()):
        work_dir = os.path.join(TMP_DIR, etype)
        os.makedirs(work_dir, exist_ok=True)

        logger.info(f"\n{'='*40}\n{etype}: {len(seed_seq)}bp seed\n{'='*40}")
        hits = iterative_hmm(seed_seq, target_seqs, work_dir, etype,
                            args.max_iter, args.evalue)

        # 转换为 annotation 格式
        for h in hits:
            acc = h['accession']
            if acc not in target_seqs:
                continue
            t = target_seqs[acc]
            gs = t['ncr_start'] + h['ncr_start'] - 1
            ge = t['ncr_start'] + h['ncr_end'] - 1
            seq = t['seq'][h['ncr_start']-1:h['ncr_end']]
            all_annotations.append({
                'accession': acc,
                'species_name': t['species_name'],
                'family': t['family'],
                'order': t['order'],
                'element_type': etype,
                'start': gs, 'end': ge,
                'strand': h.get('strand', '+'),
                'motif_sequence': seq,
                'hmm_evalue': h['evalue'],
                'hmm_score': h.get('score', 0),
                'annotation_method': 'l4_iterative_hmm',
                'annotation_layer': 'L4',
                'confidence': 'high' if h['evalue'] < 0.001 else
                              ('medium' if h['evalue'] < 0.1 else 'low'),
            })
        logger.info(f"  {etype}: {len(hits)} 最终 hits")

    if not all_annotations:
        logger.error("无注释产出!")
        return

    df = pd.DataFrame(all_annotations)
    # 去重
    df = df.sort_values('hmm_evalue').groupby(
        ['accession', 'element_type'], as_index=False).first()
    df = df.sort_values(['order', 'family', 'accession', 'element_type'])

    csv_out = os.path.join(out_dir, f'{target_label}_elements.csv')
    df.to_csv(csv_out, index=False)
    logger.info(f"\n产出: {csv_out}")
    logger.info(f"  {len(df)} elements, {df['accession'].nunique()} species")
    for et in sorted(df['element_type'].unique()):
        n = len(df[df['element_type'] == et])
        logger.info(f"    {et}: {n}")

    # Plot
    try:
        _plot_order(target_label, out_dir, df, target_seqs)
    except Exception as e:
        logger.warning(f"Plot error: {e}")


def _plot_order(label, out_dir, df, target_seqs):
    """生成 L4 元件分布 plot"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches

    ELEMENT_COLORS = {
        'CSB-1': '#E74C3C', 'CSB-2': '#2980B9', 'CSB-3': '#27AE60',
        'TAS1': '#F39C12', 'TAS2': '#8E44AD', 'TAS3': '#1ABC9C',
    }
    FAM_COLORS = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd',
                  '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf']

    # 按 family 聚类排序
    species_info = {}
    detail = pd.read_csv(DETAIL_CSV)
    ref_accs = set(detail[detail['ncr_status'] == 'detailed']['accession'])
    for acc in df['accession'].unique():
        if acc in target_seqs:
            t = target_seqs[acc]
            species_info[acc] = {
                'ncr_len': len(t['seq']),
                'ncr_start': t['ncr_start'],
                'family': t['family'],
                'species_name': t['species_name'],
                'is_ref': acc in ref_accs,
            }

    # 按 family → NCR len 排序
    families = sorted(set(si['family'] for si in species_info.values()))
    fam_order = []
    for fam in families:
        fam_sp = sorted([(a, si) for a, si in species_info.items() if si['family'] == fam],
                       key=lambda x: x[1]['ncr_len'])
        fam_order.extend(fam_sp)

    n_sp = len(fam_order)
    if n_sp == 0:
        return

    fig_h = max(6, n_sp * 0.28)
    fig, ax = plt.subplots(figsize=(16, fig_h))
    fam_color = {f: FAM_COLORS[i % len(FAM_COLORS)] for i, f in enumerate(families)}
    used_types = set()
    prev_fam = None

    for i, (acc, si) in enumerate(fam_order):
        y = n_sp - 1 - i
        if si['family'] != prev_fam:
            if prev_fam is not None:
                ax.axhline(y=y+0.5, color='#ccc', lw=0.8, ls='--')
            prev_fam = si['family']

        lw = 2.5 if si['is_ref'] else 1.0
        ax.plot([0, si['ncr_len']], [y, y],
                color='#ffcccc' if si['is_ref'] else '#e8e8e8', lw=lw)

        sub = df[df['accession'] == acc]
        for _, row in sub.iterrows():
            s = row['start'] - si['ncr_start'] + 1
            e = row['end'] - si['ncr_start'] + 1
            if s < 1 or e > si['ncr_len']:
                continue
            c = ELEMENT_COLORS.get(row['element_type'], '#95A5A6')
            used_types.add(row['element_type'])
            rect = mpatches.FancyBboxPatch((s, y-0.3), e-s+1, 0.6,
                   boxstyle="round,pad=0.05", facecolor=c, edgecolor='black',
                   lw=0.3, alpha=0.85, zorder=2)
            ax.add_patch(rect)

        sp = si['species_name'][:40]
        ax.text(-max(si['ncr_len'] for _, si in fam_order) * 0.02, y, sp,
                ha='right', va='center', fontsize=6.5, fontstyle='italic',
                color='#cc0000' if si['is_ref'] else 'black',
                fontweight='bold' if si['is_ref'] else 'normal')

    # Family 标签
    max_ncr = max(si['ncr_len'] for _, si in fam_order)
    for fam in families:
        fam_pos = [i for i, (a, si) in enumerate(fam_order) if si['family'] == fam]
        if fam_pos:
            mid = n_sp - 1 - (fam_pos[0] + fam_pos[-1]) / 2
            ax.text(max_ncr * 1.02, mid, fam, ha='left', va='center',
                    fontsize=7, fontweight='bold', color=fam_color.get(fam, '#333'))

    ax.set_xlim(-max_ncr * 0.12, max_ncr * 1.18)
    ax.set_ylim(-1, n_sp)
    ax.set_title(f"L4 Iterative HMM — {label}\n"
                 f"{len(families)} families, {n_sp} species, {len(df)} elements",
                 fontsize=13, fontweight='bold')
    ax.set_yticks([])
    for s in ['top', 'right', 'left']:
        ax.spines[s].set_visible(False)

    leg = [mpatches.Patch(color=ELEMENT_COLORS[t], label=t) for t in sorted(used_types)]
    ax.legend(handles=leg, loc='upper right', fontsize=8, framealpha=0.9)
    plt.tight_layout()
    out = os.path.join(out_dir, f'{label.replace(" ", "_")}_plot.png')
    plt.savefig(out, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Plot: {out}")


if __name__ == '__main__':
    main()
