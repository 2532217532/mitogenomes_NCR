#!/usr/bin/env python3
"""
L2: 同目跨科 motif 迁移

用 L1 已验证的 MEME motif PWM，在目标科 NCR 中做 FIMO 搜索。
不需要科内参考物种 — motif 来自同目内其他科。

用法:
  mamba run -n ncr_meme python ncr_annotate_l2.py Cricetidae
  mamba run -n ncr_meme python ncr_annotate_l2.py --all
"""

import os, re, sys
import subprocess
import pandas as pd
from collections import defaultdict
from datetime import datetime

sys.path.insert(0, os.path.dirname(__file__))
from ncr_annotate_family import (get_ncr_info, extract_ncr_sequence,
    prepare_family_ncr, _run_fimo_with_meme, run_cmd, parse_fimo_output)
from ncr_structure_validate import validate_all_hits

DETAIL_CSV   = "/home/zengjl/WorkSpace/NCR_research/doc/statistics/ncr_species_detail.csv"
L1_BASE      = "/home/zengjl/WorkSpace/NCR_research/annotations/L1"
OUTPUT_BASE  = "/home/zengjl/WorkSpace/NCR_research/annotations/L2"
RNAFOLD_BIN  = "/home/zengjl/miniforge3/envs/NCR_research/bin/RNAfold"
CONDA_ENV    = "ncr_meme"


def collect_l1_motifs():
    """收集所有 L1 科的 MEME motif + element_type 映射"""
    detail = pd.read_csv(DETAIL_CSV)
    order_motifs = defaultdict(list)  # order -> [(fam, meme_txt_path, motif_to_element), ...]

    for order in os.listdir(L1_BASE):
        od = os.path.join(L1_BASE, order)
        if not os.path.isdir(od): continue
        for fam in os.listdir(od):
            fd = os.path.join(od, fam)
            # Find run_info.json
            info_path = os.path.join(fd, f'{fam}_run_info.json')
            if not os.path.exists(info_path): continue

            import json
            with open(info_path) as f: info = json.load(f)
            mt_map = info.get('motif_to_element', {})
            if not mt_map: continue

            # Find MEME output (merged or regular)
            for meme_dir_name in [f'{fam}_ncr_merged_meme.txt',
                                   f'{fam}_ncr_meme']:
                meme_path = os.path.join(fd, meme_dir_name)
                if os.path.exists(meme_path):
                    order_motifs[order].append((fam, meme_path, mt_map))
                    break

    return dict(order_motifs)


def run_l2_family(family, order, l1_motif_list):
    """对目标科运行 L2 注释"""
    print(f"\nL2: {family} ({order})")

    detail = pd.read_csv(DETAIL_CSV)
    n_ncr = sum(1 for a in detail[detail['family']==family]['accession'] if get_ncr_info(a))
    if n_ncr < 3:
        print(f"  ⚠️ NCR<3, skip"); return None

    out_dir = os.path.join(OUTPUT_BASE, order.replace(' ', '_'), family)
    os.makedirs(out_dir, exist_ok=True)

    # Extract NCR
    ncr_records, fasta_path = prepare_family_ncr(family, detail, out_dir, max_seqs=25)
    print(f"  NCR: {len(ncr_records)} seqs")

    # Run FIMO separately for each source family's MEME output, then merge
    all_fimo_hits = defaultdict(list)
    motif_to_element = {}

    for src_fam, meme_path, mt_map in l1_motif_list:
        # Determine the correct MEME txt path (directory or file)
        if os.path.isdir(meme_path):
            meme_txt = os.path.join(meme_path, 'meme.txt')
        elif os.path.isfile(meme_path):
            meme_txt = meme_path
        else:
            continue

        if not os.path.exists(meme_txt): continue

        # Run FIMO with this source's motifs
        fam_fimo_dir = os.path.join(out_dir, f'fimo_from_{src_fam}')
        os.makedirs(fam_fimo_dir, exist_ok=True)
        cmd = f"fimo --thresh 1e-3 --oc {fam_fimo_dir} {meme_txt} {fasta_path}"
        result = run_cmd(cmd, timeout=300)
        if result.returncode != 0: continue

        fam_hits = parse_fimo_output(fam_fimo_dir)
        if not fam_hits: continue

        # Update motif_to_element (prefix with source family to avoid ID conflicts)
        for mid, etype in mt_map.items():
            key = f"{src_fam}:{mid}"
            motif_to_element[key] = etype

        # Relabel hits with prefixed motif_id
        for acc, hits in fam_hits.items():
            for h in hits:
                h['motif_id'] = f"{src_fam}:{h['motif_id']}"
            all_fimo_hits[acc].extend(hits)

        print(f"    FIMO from {src_fam}: {sum(len(v) for v in fam_hits.values())} hits")

    if not all_fimo_hits:
        print(f"  ⚠️ No FIMO hits from any source family"); return None
    fimo_hits = dict(all_fimo_hits)

    # RNAfold
    fimo_hits = validate_all_hits(fimo_hits, ncr_records, motif_to_element, rnafold_bin=RNAFOLD_BIN)

    # Generate rows
    rows = []
    for acc, hits in fimo_hits.items():
        if acc not in ncr_records: continue
        rec = ncr_records[acc]
        for hit in hits:
            mid = hit['motif_id']
            etype = motif_to_element.get(mid, 'unknown')
            if etype == 'unknown': continue

            genome_start = rec['ncr_start'] + hit['ncr_start'] - 1
            genome_end = rec['ncr_start'] + hit['ncr_end'] - 1

            # Apply position constraints
            ncr_len = len(rec['seq'])
            pos_frac = hit['ncr_start'] / ncr_len
            if etype.startswith('TAS') and pos_frac > 0.3: continue
            if etype.startswith('CSB') and pos_frac < 0.5: continue

            rows.append({
                'accession': acc, 'species_name': rec['species_name'],
                'family': family, 'order': rec['order'], 'class': rec['class'],
                'phylum': rec['phylum'], 'genus': rec['genus'],
                'element_type': etype,
                'start': genome_start, 'end': genome_end,
                'strand': hit['strand'], 'motif_sequence': hit['sequence'],
                'fimo_score': hit['score'], 'fimo_pvalue': hit['pvalue'], 'fimo_qvalue': hit['qvalue'],
                'struct_valid': hit.get('struct_valid', True),
                'struct_score': hit.get('struct_score', 1.0),
                'annotation_method': 'l2_cross_family',
                'annotation_layer': 'L2',
                'confidence': 'medium',
                'needs_review': not hit.get('struct_valid', True),
            })

    if not rows:
        print(f"  ⚠️ No annotations"); return None

    df = pd.DataFrame(rows)
    # Dedup
    df = df.sort_values(['struct_valid', 'fimo_qvalue'], ascending=[False, True]).groupby(
        ['accession', 'element_type'], as_index=False).first()
    df = df.sort_values(['accession', 'element_type']).reset_index(drop=True)
    df.to_csv(os.path.join(out_dir, f'{family}_elements.csv'), index=False)

    print(f"  📊 {family}: {len(df)} elem, {df['accession'].nunique()} sp")
    for et in sorted(df['element_type'].unique()):
        print(f"    {et}: {len(df[df['element_type']==et])}")
    return df


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('family', nargs='?')
    parser.add_argument('--all', action='store_true')
    args = parser.parse_args()

    l1_motifs = collect_l1_motifs()
    print(f"L1 orders with motifs: {len(l1_motifs)}")
    for order, fams in l1_motifs.items():
        fam_names = [f[0] for f in fams]
        print(f"  {order}: {len(fams)} source families — {fam_names}")

    detail = pd.read_csv(DETAIL_CSV)
    l1_fams = set(detail[detail['ncr_status']=='detailed']['family'])

    if args.family:
        order = detail[detail['family']==args.family]['order'].iloc[0]
        order_s = str(order).replace(' ', '_')
        run_l2_family(args.family, order_s, l1_motifs.get(order_s, []))
    elif args.all:
        for order, motif_list in l1_motifs.items():
            # Find non-L1 families in this order
            order_fams = set(detail[detail['order']==order.replace('_',' ')]['family'].dropna())
            target_fams = order_fams - l1_fams
            for fam in sorted(target_fams):
                try:
                    run_l2_family(fam, order, motif_list)
                except Exception as e:
                    print(f"  ❌ {fam}: {e}")
