#!/usr/bin/env python3
"""
按目分组，对所有 NCR 序列做 MAFFT 比对。
Header 格式: family_genus_species (空格替换为下划线)

输出: /home/zengjl/WorkSpace/NCR_research/msa/order/{order}_ncr.aln
"""
import os, sys, subprocess
from collections import defaultdict
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from ncr_annotate_family import get_ncr_info, extract_ncr_sequence

DETAIL_CSV = "/home/zengjl/WorkSpace/NCR_research/doc/statistics/ncr_species_detail.csv"
OUT_DIR    = "/home/zengjl/WorkSpace/NCR_research/msa/order"
CONDA_ENV  = "ncr_meme"

os.makedirs(OUT_DIR, exist_ok=True)


def sanitize(s):
    """清理字符串，用于序列 header"""
    return str(s).replace(' ', '_').replace(',', '').replace(';', '').replace("'", "")


def build_order_fastas():
    """按目提取 NCR，生成每组一个 FASTA"""
    detail = pd.read_csv(DETAIL_CSV)

    order_seqs = defaultdict(list)
    order_stats = defaultdict(lambda: {"n_species": 0, "n_families": set()})

    for _, row in detail.iterrows():
        acc = row['accession']
        info = get_ncr_info(acc)
        if info is None:
            continue
        seq = extract_ncr_sequence(acc, info)
        if seq is None or len(seq) < 50:
            continue

        order = str(row['order']) if pd.notna(row['order']) else 'Unknown'
        family = sanitize(row['family']) if pd.notna(row['family']) else 'Unknown'
        genus = sanitize(row['genus']) if pd.notna(row['genus']) else 'Unknown'
        species = sanitize(row['species_name']) if pd.notna(row['species_name']) else acc

        header = f"{family}_{genus}_{species}"
        order_seqs[order].append((header, seq))
        order_stats[order]["n_species"] += 1
        order_stats[order]["n_families"].add(family)

    return order_seqs, order_stats


def run_mafft(fasta_path, out_path):
    """运行 MAFFT --auto"""
    cmd = f"mafft --auto --quiet {fasta_path} > {out_path}"
    print(f"  MAFFT: {os.path.basename(fasta_path)}...")
    result = subprocess.run(
        f"mamba run -n {CONDA_ENV} {cmd}",
        shell=True, capture_output=True, text=True, timeout=3600
    )
    if result.returncode != 0:
        print(f"    ⚠️ MAFFT failed: {result.stderr[-200:]}")
        return False
    return True


def main():
    print("提取 NCR 按目分组...")
    order_seqs, order_stats = build_order_fastas()

    # 按物种数排序
    sorted_orders = sorted(order_stats.items(), key=lambda x: x[1]["n_species"], reverse=True)

    print(f"\n{'Order':<30} {'Species':>8} {'Families':>8}")
    print("-" * 48)
    for order, stats in sorted_orders:
        print(f"{order:<30} {stats['n_species']:>8} {len(stats['n_families']):>8}")
    print(f"\nTotal orders: {len(order_seqs)}")

    # 对每个目写 FASTA + 跑 MAFFT
    for order, stats in sorted_orders:
        seqs = order_seqs[order]
        if len(seqs) < 3:
            print(f"\n  {order}: {len(seqs)} seqs, 跳过 (<3)")
            continue

        # 写 FASTA
        fasta_path = os.path.join(OUT_DIR, f"{order.replace(' ', '_')}_ncr.fa")
        with open(fasta_path, 'w') as f:
            for header, seq in seqs:
                f.write(f">{header}\n{seq}\n")

        print(f"\n{order}: {len(seqs)} seqs, {len(stats['n_families'])} families")
        print(f"  FASTA: {fasta_path}")

        # MAFFT
        aln_path = os.path.join(OUT_DIR, f"{order.replace(' ', '_')}_ncr.aln")
        run_mafft(fasta_path, aln_path)
        print(f"  ALN:   {aln_path}")

    print(f"\nDone. Output: {OUT_DIR}")


if __name__ == '__main__':
    main()
