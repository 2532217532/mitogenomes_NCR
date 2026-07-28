#!/usr/bin/env python3
"""
L2 HMM版: 从L1修正后的元件序列构建profile-HMM，nhmmer检索L2科

策略:
  L1注释(MSA+offset refined) → 提取序列 → MAFFT对齐 → hmmbuild
  → nhmmer扫描L2目标科NCR → 位置约束 → 输出

用法:
  mamba run -n ncr_meme python ncr_annotate_l2_hmm.py --order Rodentia
  mamba run -n ncr_meme python ncr_annotate_l2_hmm.py --all
"""

import os, re, sys, subprocess, tempfile
import pandas as pd
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, os.path.dirname(__file__))
from ncr_annotate_family import (get_ncr_info, extract_ncr_sequence,
    prepare_family_ncr, run_cmd)

DETAIL_CSV   = "/home/zengjl/WorkSpace/NCR_research/doc/statistics/ncr_species_detail.csv"
L1_BASE      = "/home/zengjl/WorkSpace/NCR_research/annotations/L1"
OUTPUT_BASE  = "/home/zengjl/WorkSpace/NCR_research/annotations/L2"
TMP_DIR      = "/mnt/SSD_R0/tmp_zengjl/l2_hmm"
CONDA_ENV    = "ncr_meme"
FASTA_DIR    = "/home/zengjl/data/mitogenomes/fasta_no_annot"
RNAFOLD_BIN  = "/home/zengjl/miniforge3/envs/NCR_research/bin/RNAfold"


def extract_l1_sequences():
    """从L1 CSV提取修正后的元件序列，按order和element_type分组"""
    detail = pd.read_csv(DETAIL_CSV)
    seqs = defaultdict(lambda: defaultdict(list))  # order -> etype -> [(acc, seq), ...]

    for order_dir in os.listdir(L1_BASE):
        od = os.path.join(L1_BASE, order_dir)
        if not os.path.isdir(od): continue
        for fam in os.listdir(od):
            csv = os.path.join(od, fam, f'{fam}_elements.csv')
            if not os.path.exists(csv): continue
            df = pd.read_csv(csv)
            for _, row in df.iterrows():
                if row.get('offset_refined') or row.get('msa_refined'):
                    # Use refined boundary — extract from genome
                    acc = row['accession']
                    etype = row['element_type']
                    info = get_ncr_info(acc)
                    if info is None: continue
                    ncr_seq = extract_ncr_sequence(acc, info)
                    if ncr_seq is None: continue
                    # Element in NCR coords
                    es = row['start'] - info['ncr_start'] + 1
                    ee = row['end'] - info['ncr_start'] + 1
                    if es < 1 or ee > len(ncr_seq): continue
                    elem_seq = ncr_seq[es-1:ee]
                    if 5 < len(elem_seq) < 500:
                        seqs[order_dir][etype].append((acc, elem_seq))

    return seqs


def build_hmm(order, seqs_by_type, out_dir):
    """为每个元件类型构建HMM"""
    os.makedirs(out_dir, exist_ok=True)
    hmm_files = {}

    for etype, entries in seqs_by_type.items():
        if len(entries) < 3: continue  # 至少3条序列
        seqs = [s for _, s in entries]
        # Write fasta
        fa = os.path.join(out_dir, f'{etype}.fa')
        with open(fa, 'w') as f:
            for i, (acc, s) in enumerate(entries):
                f.write(f'>{acc}\n{s}\n')
        # MAFFT
        aln = os.path.join(out_dir, f'{etype}.aln')
        cmd = f"mafft --auto --quiet {fa} > {aln}"
        r = run_cmd(cmd, timeout=120)
        if r.returncode != 0 or os.path.getsize(aln) < 50: continue
        # hmmbuild
        hmm = os.path.join(out_dir, f'{etype}.hmm')
        cmd = f"hmmbuild --dna {hmm} {aln}"
        r = run_cmd(cmd, timeout=60)
        if r.returncode == 0 and os.path.exists(hmm):
            hmm_files[etype] = hmm

    return hmm_files


def scan_with_hmms(fasta_path, hmm_files, out_dir):
    """用nhmmer扫描目标科NCR"""
    all_hits = defaultdict(list)

    for etype, hmm_path in hmm_files.items():
        hmm_out = os.path.join(out_dir, f'nhmmer_{etype}.out')
        cmd = f"nhmmer --dna --noali --tblout {hmm_out} -E 100 {hmm_path} {fasta_path}"
        r = run_cmd(cmd, timeout=120)
        if r.returncode != 0: continue

        # Parse nhmmer tblout
        hits = parse_nhmmer(hmm_out, etype)
        for acc, hit_list in hits.items():
            all_hits[acc].extend(hit_list)

    return dict(all_hits)


def parse_nhmmer(tblout, etype):
    """解析nhmmer --tblout输出
    Format: target acc query - hmm_f hmm_t ali_f ali_t env_f env_t sq_len strand E score bias desc
    Index:   0      1    2   3   4    5     6    7     8    9    10     11    12   13   14   15
    """
    hits = defaultdict(list)
    if not os.path.exists(tblout): return hits
    with open(tblout) as f:
        for line in f:
            if line.startswith('#'): continue
            parts = line.strip().split()
            if len(parts) < 13: continue
            try:
                acc = parts[0]
                ali_start = int(parts[6])   # alignment start in target
                ali_end = int(parts[7])     # alignment end in target
                strand = parts[11]           # strand
                evalue = float(parts[12])    # E-value
                score = float(parts[13])     # score
            except (ValueError, IndexError):
                continue

            if evalue > 100.0: continue  # filter weak hits

            hits[acc].append({
                'motif_id': f'HMM-{etype}',
                'ncr_start': min(ali_start, ali_end),
                'ncr_end': max(ali_start, ali_end),
                'strand': strand,
                'score': score,
                'pvalue': evalue,
                'qvalue': evalue,
                'sequence': '',
                'element_type': etype,
            })

    return hits


def process_l2_family(family, order, hmm_files):
    """用HMM处理一个L2科"""
    detail = pd.read_csv(DETAIL_CSV)
    n_ncr = sum(1 for a in detail[detail['family']==family]['accession'] if get_ncr_info(a))
    if n_ncr < 3: return None

    out_dir = os.path.join(OUTPUT_BASE, order, family)
    os.makedirs(out_dir, exist_ok=True)

    ncr_records, fasta_path = prepare_family_ncr(family, detail, out_dir, max_seqs=50)

    # nhmmer scan
    hits = scan_with_hmms(fasta_path, hmm_files, out_dir)
    if not hits: return None

    # Build rows
    rows = []
    for acc, hit_list in hits.items():
        if acc not in ncr_records: continue
        rec = ncr_records[acc]
        ncr_len = len(rec['seq'])
        for h in hit_list:
            etype = h['element_type']
            # Position constraints
            pos_frac = h['ncr_start'] / ncr_len
            if etype.startswith('TAS') and pos_frac > 0.35: continue
            if etype.startswith('CSB') and pos_frac < 0.45: continue

            genome_start = rec['ncr_start'] + h['ncr_start'] - 1
            genome_end = rec['ncr_start'] + h['ncr_end'] - 1
            seq = rec['seq'][h['ncr_start']-1:h['ncr_end']]

            rows.append({
                'accession': acc, 'species_name': rec['species_name'],
                'family': family, 'order': rec['order'], 'class': rec['class'],
                'phylum': rec['phylum'], 'genus': rec['genus'],
                'element_type': etype,
                'start': genome_start, 'end': genome_end,
                'strand': h['strand'], 'motif_sequence': seq,
                'hmm_evalue': h['pvalue'], 'hmm_score': h['score'],
                'annotation_method': 'l2_hmm',
                'annotation_layer': 'L2',
                'confidence': 'medium',
                'needs_review': False,
            })

    if not rows: return None

    df = pd.DataFrame(rows)
    # Dedup: best per accession+element_type
    df = df.sort_values('hmm_evalue').groupby(
        ['accession', 'element_type'], as_index=False).first()
    df = df.sort_values(['accession', 'element_type']).reset_index(drop=True)
    df.to_csv(os.path.join(out_dir, f'{family}_elements.csv'), index=False)
    print(f'  {family}: {len(df)} elem, {df["accession"].nunique()} sp')
    for et in sorted(df['element_type'].unique()):
        print(f'    {et}: {len(df[df["element_type"]==et])}')
    return df


def process_order(order):
    """处理一个order的所有L2科"""
    print(f"\n{'='*50}\nOrder: {order}\n{'='*50}")

    # Step 1: 提取L1序列
    l1_seqs = extract_l1_sequences()
    if order not in l1_seqs:
        print(f"  No L1 data for {order}"); return
    seqs = l1_seqs[order]

    print(f"  L1 elements: {dict((k, len(v)) for k, v in seqs.items())}")

    # Step 2: 构建HMM
    hmm_dir = os.path.join(TMP_DIR, order, 'hmms')
    hmm_files = build_hmm(order, seqs, hmm_dir)
    print(f"  Built {len(hmm_files)} HMMs: {list(hmm_files.keys())}")

    if not hmm_files: return

    # Step 3: 查找L2目标科
    detail = pd.read_csv(DETAIL_CSV)
    l1_fams = set(detail[detail['ncr_status']=='detailed']['family'])
    order_fams = set(detail[detail['order']==order.replace('_',' ')]['family'].dropna())
    target_fams = sorted(order_fams - l1_fams)

    print(f"  L2 targets: {len(target_fams)} families")

    # Step 4: 逐科处理
    for fam in target_fams:
        try:
            process_l2_family(fam, order, hmm_files)
        except Exception as e:
            print(f"  ❌ {fam}: {e}")


if __name__ == '__main__':
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument('--order', help='Order name (e.g. Rodentia)')
    p.add_argument('--all', action='store_true')
    args = p.parse_args()

    os.makedirs(TMP_DIR, exist_ok=True)

    if args.order:
        process_order(args.order)
    elif args.all:
        l1_seqs = extract_l1_sequences()
        for order in sorted(l1_seqs.keys()):
            process_order(order)
    else:
        # Print available orders
        l1_seqs = extract_l1_sequences()
        for order, seqs in sorted(l1_seqs.items()):
            print(f"{order}: {dict((k,len(v)) for k,v in seqs.items())}")
