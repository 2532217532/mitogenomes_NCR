#!/usr/bin/env python3
"""
L4: 模式生物黄金参考跨科注释

用实验验证的模式生物 (Mouse, Xenopus, Human) 的 CSB/TAS 作为参考，
在脊椎动物科内做 MEME de novo 发现 + 黄金参考锚定。

与 L1 的区别: 参考不是来自科内 NCBI GFF3，而是来自模式生物。
进化距离天然过滤假阳性。

用法:
  mamba run -n ncr_meme python ncr_annotate_l4_model.py Cricetidae
  mamba run -n ncr_meme python ncr_annotate_l4_model.py --all-vertebrates
"""

import os, re, sys, json, subprocess
import pandas as pd
from collections import defaultdict
from datetime import datetime
from pathlib import Path

# ===================== 配置 =====================
FASTA_DIR       = "/home/zengjl/data/mitogenomes/fasta_no_annot"
GFF3_DIR        = "/home/zengjl/data/mitogenomes/gff3_no_annot"
DETAIL_CSV      = "/home/zengjl/WorkSpace/NCR_research/doc/statistics/ncr_species_detail.csv"
GOLD_REF_CSV    = "/home/zengjl/WorkSpace/NCR_research/doc/references/gold_reference.csv"
OUTPUT_BASE     = "/home/zengjl/WorkSpace/NCR_research/annotations/L4"
TMP_DIR         = "/mnt/SSD_R0/tmp_zengjl/l4_model"
CONDA_ENV       = "ncr_meme"
RNAFOLD_BIN     = "/home/zengjl/miniforge3/envs/NCR_research/bin/RNAfold"

# ===================== NCR + 参考加载 =====================
# (reuse from ncr_annotate_family.py via import)
sys.path.insert(0, os.path.dirname(__file__))
from ncr_annotate_family import (get_ncr_info, extract_ncr_sequence, prepare_family_ncr,
                                  run_meme, run_fimo, parse_meme_motifs, parse_fimo_output,
                                  match_motifs_to_elements, generate_annotations,
                                  normalize_tas_names, run_cmd,
                                  _create_3prime_fasta, _merge_meme_outputs, _run_fimo_with_meme)
from ncr_msa_refine import (learn_offset_from_reference, apply_offset_refinement,
                              run_mafft, build_alignment_map, get_ref_msa_columns, refine_boundaries)
from ncr_structure_validate import validate_all_hits


def load_gold_reference():
    """加载黄金参考集"""
    df = pd.read_csv(GOLD_REF_CSV)
    refs = []
    for _, row in df.iterrows():
        ncr_info = get_ncr_info(row['accession'])
        if ncr_info is None: continue
        refs.append({
            'accession': row['accession'],
            'element_type': row['element_type'],
            'ncr_pos_start': int(row['ncr_pos_start']),
            'ncr_pos_end': int(row['ncr_pos_end']),
            'genome_start': int(row['genome_start']),
            'genome_end': int(row['genome_end']),
            'note': row.get('source', ''),
        })
    return refs


def process_family_l4(family, gold_refs, args):
    """用黄金参考做跨科注释"""
    print(f"\n{'='*60}\nL4: {family}\n{'='*60}")

    detail_df = pd.read_csv(DETAIL_CSV)
    n_ncr = sum(1 for acc in detail_df[detail_df['family']==family]['accession'] if get_ncr_info(acc))
    if n_ncr < 3:
        print(f"  ⚠️ NCR<3, 跳过"); return None

    # Check if vertebrate
    sp = detail_df[detail_df['family']==family]
    phylum = sp['phylum'].iloc[0]
    if phylum != 'Chordata' and str(sp['class'].iloc[0]) not in ['Mammalia','Amphibia','Actinopteri',
        'Aves','Lepidosauria','Testudines','Chondrichthyes','Actinopterygii']:
        print(f"  ⚠️ 非脊椎动物 ({phylum}), 跳过"); return None

    out_dir = os.path.join(OUTPUT_BASE, family.replace(' ', '_'))
    os.makedirs(out_dir, exist_ok=True)

    # Step 1: NCR (目标科 + 黄金参考物种)
    ncr_records, fasta_path = prepare_family_ncr(family, detail_df, out_dir, args.max_seqs)
    # 添加黄金参考物种的 NCR
    for ref in gold_refs:
        acc = ref['accession']
        if acc in ncr_records: continue
        info = get_ncr_info(acc)
        if info is None: continue
        seq = extract_ncr_sequence(acc, info)
        if seq is None or len(seq) < 50: continue
        ncr_records[acc] = {'seq': seq, 'ncr_start': info['ncr_start'], 'ncr_end': info['ncr_end'],
                            'species_name': acc, 'order': '', 'class': '', 'phylum': '', 'genus': ''}
    # Rewrite fasta with gold refs included
    with open(fasta_path, 'w') as fo:
        for acc, rec in ncr_records.items():
            fo.write(f">{acc}\n{rec['seq']}\n")
    print(f"  NCR: {len(ncr_records)} seqs (incl. {len(set(r['accession'] for r in gold_refs))} gold refs)")

    # Step 2: MEME (全NCR + 3'段)
    motifs, meme_out = run_meme(fasta_path, out_dir, args.nmotifs, args.minw, args.maxw, args.timeout)
    if motifs is None: return None
    csb_fasta = os.path.join(out_dir, f"{family}_ncr_3prime.fa")
    _create_3prime_fasta(fasta_path, csb_fasta, 0.4)
    csb_motifs, csb_meme_out = run_meme(csb_fasta, out_dir, args.csb_nmotifs, args.minw, args.maxw, args.timeout)
    if csb_motifs:
        for m in csb_motifs: m['id'] = 'CSB-' + m['id']
        all_motifs = motifs + csb_motifs
        merged_txt = os.path.join(out_dir, f"{family}_ncr_merged_meme.txt")
        _merge_meme_outputs(meme_out, csb_meme_out, merged_txt)
        fimo_src = merged_txt
    else:
        all_motifs, fimo_src = motifs, meme_out
    print(f"  MEME: {len(all_motifs)} motifs")

    # Step 3: FIMO
    fimo_out, fimo_hits = _run_fimo_with_meme(fimo_src, fasta_path, out_dir, family)
    if fimo_hits is None: return None
    print(f"  FIMO: {sum(len(v) for v in fimo_hits.values())} hits")

    # Step 4: 黄金参考锚定 (key difference from L1!)
    motif_to_element, match_details = match_motifs_to_elements(
        all_motifs, fimo_hits, gold_refs, ncr_records)
    print(f"  Gold anchoring: {len(motif_to_element)} mappings")
    for mid, etype in sorted(motif_to_element.items()):
        print(f"    {mid} → {etype}")

    # Step 5: 参考偏移修正
    offset_map, _ = learn_offset_from_reference(fimo_hits, motif_to_element, gold_refs)
    if offset_map:
        fimo_hits = apply_offset_refinement(fimo_hits, motif_to_element, offset_map, ncr_records)
        print(f"  Offset: {sum(1 for hh in fimo_hits.values() for h in hh if h.get('offset_refined'))} refined")

    # Step 6: RNAfold
    fimo_hits = validate_all_hits(fimo_hits, ncr_records, motif_to_element, rnafold_bin=RNAFOLD_BIN)

    # Step 7: Generate CSV
    rows = generate_annotations(fimo_hits, motif_to_element, ncr_records, family,
                                 all_motifs, {'method': 'l4_gold_reference'}, match_details,
                                 f"L4_{family}_{datetime.now().strftime('%Y%m%d_%H%M%S')}")
    if not rows: print("  ⚠️ 无注释"); return None

    df = pd.DataFrame(rows)
    # 去重: 每物种每元件类型只保留最佳 (优先MSA/offset refined, 其次q-value)
    df['_msa_prio'] = df['msa_refined'].apply(lambda x: 0 if x else 1)
    df['_offset_prio'] = df['offset_refined'].apply(lambda x: 0 if x else 1)
    df = df.sort_values(['_offset_prio', '_msa_prio', 'fimo_qvalue']).groupby(
        ['accession', 'element_type'], as_index=False).first()
    df.drop(columns=['_msa_prio', '_offset_prio'], inplace=True, errors='ignore')
    df = df.sort_values(['accession', 'element_type']).reset_index(drop=True)

    order = str(detail_df[detail_df['family']==family]['order'].iloc[0]).replace(' ', '_')
    csv_dir = os.path.join(OUTPUT_BASE, order, family)
    os.makedirs(csv_dir, exist_ok=True)
    df.to_csv(os.path.join(csv_dir, f'{family}_elements.csv'), index=False)

    print(f"  📊 {family}: {len(df)} elem, {df['accession'].nunique()} sp")
    for et in sorted(df['element_type'].unique()):
        print(f"    {et}: {len(df[df['element_type']==et])}")
    return df


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('family', nargs='?')
    parser.add_argument('--all-vertebrates', action='store_true')
    parser.add_argument('--nmotifs', type=int, default=20)
    parser.add_argument('--csb-nmotifs', type=int, default=10)
    parser.add_argument('--minw', type=int, default=6)
    parser.add_argument('--maxw', type=int, default=30)
    parser.add_argument('--max-seqs', type=int, default=25)
    parser.add_argument('--timeout', type=int, default=1800)
    args = parser.parse_args()

    os.makedirs(TMP_DIR, exist_ok=True)
    gold_refs = load_gold_reference()
    print(f"Gold reference: {len(gold_refs)} annotations from {len(set(r['accession'] for r in gold_refs))} species")

    if args.family:
        process_family_l4(args.family, gold_refs, args)
    elif args.all_vertebrates:
        detail = pd.read_csv(DETAIL_CSV)
        vertebrate_fams = detail[detail['phylum']=='Chordata']['family'].unique()
        for fam in sorted(vertebrate_fams):
            try:
                process_family_l4(fam, gold_refs, args)
            except Exception as e:
                print(f"  ❌ {fam}: {e}")
