#!/usr/bin/env python3
"""
NCR 数据整理统计脚本
从 18,059 个线粒体基因组的 GFF3/GenBank 文件中提取：
1. 分类信息（phylum/class/order/family/genus）- 通过 taxonkit
2. NCR 注释信息（D-loop 位置，CSB/TAS 等详细元件）
3. 生成物种明细 CSV 和科级汇总 CSV
"""

import os
import re
import sys
import glob
import subprocess
import pandas as pd
import concurrent.futures
from tqdm import tqdm
from collections import defaultdict

# ===================== 配置参数 =====================
GFF3_DIR         = "/home/zengjl/data/mitogenomes/gff3_no_annot"
GB_DIR           = "/home/zengjl/data/mitogenomes/genbank_no_annot"
DOC_DIR          = "/home/zengjl/data/mitogenomes/doc"
OUTPUT_DETAIL    = os.path.join(DOC_DIR, "ncr_species_detail.csv")
OUTPUT_FAMILY    = os.path.join(DOC_DIR, "ncr_family_summary.csv")
TAXONKIT_DB      = os.path.expanduser("~/.taxonkit")  # taxonkit 默认数据目录
MAX_WORKERS      = 8
CONDA_ENV        = "NCR_research"

# NCR 元件匹配模式
# CSB: conserved sequence block，可能有 CSB, CSB-1, CSB1, CSB-2, CSB2, CSB-3, CSB3 等变体
# 也支持罗马数字变体 CSB-I, CSB-II, CSB-III
CSB_PATTERN = re.compile(r'CSB\s*-?\s*[IVX\d]+', re.IGNORECASE)
# TAS: termination associated sequence (需要词边界避免匹配到 transcriptase 中的 tas)
TAS_PATTERN = re.compile(r'\bTAS\b|termination\s*[- ]?\s*associated\s*sequence', re.IGNORECASE)
# 其他 NCR 相关元件
OTHER_NCR_PATTERN = re.compile(r'ETAS|conserved\s*sequence\s*block|control\s*region|regulatory|'
                                r'repeat_region|promoter|OH\b|OL\b|origin\s*of\s*replication|'
                                r'L-strand\s*origin|H-strand\s*origin|'
                                r'mt5|mt3|central\s*domain|'
                                r'extended\s*termination', re.IGNORECASE)


# ===================== 辅助函数 =====================

def build_gff3_index():
    """建立 accession -> GFF3 文件路径的索引"""
    index = {}
    for filepath in glob.glob(os.path.join(GFF3_DIR, "*.gff")):
        filename = os.path.basename(filepath)
        # NC_000834.1.gff -> NC_000834.1
        acc = filename[:-4]
        index[acc] = filepath
        # 也存不带版本号的 key
        if "." in acc:
            acc_no_ver = acc.split(".")[0]
            if acc_no_ver not in index:
                index[acc_no_ver] = filepath
    return index


def build_gb_index():
    """建立 accession -> GenBank 文件路径的索引"""
    index = {}
    for filepath in glob.glob(os.path.join(GB_DIR, "*.gb")):
        filename = os.path.basename(filepath)
        # NC_000834.1.gb -> NC_000834.1
        acc = filename[:-3]
        index[acc] = filepath
        if "." in acc:
            acc_no_ver = acc.split(".")[0]
            if acc_no_ver not in index:
                index[acc_no_ver] = filepath
    return index


def parse_gff3_ncr(filepath):
    """
    解析单个 GFF3 文件的 NCR 相关信息。
    返回 dict: {
        accession, taxon_id,
        ncr_type, ncr_location, ncr_start, ncr_end, ncr_length,
        csb_elements[], tas_elements[], other_elements[]
    }
    """
    result = {
        "accession": os.path.basename(filepath)[:-4],
        "taxon_id": None,
        "ncr_type": "NA",
        "ncr_location": "NA",
        "ncr_start": None,
        "ncr_end": None,
        "ncr_length": None,
        "csb_elements": [],
        "tas_elements": [],
        "other_elements": [],
    }

    try:
        with open(filepath, "r", encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if line.startswith("#") or not line:
                    continue

                parts = line.split("\t")
                if len(parts) < 9:
                    continue

                seqid, source, feat_type, start, end, score, strand, phase, attrs = parts

                # 提取 taxon ID（从 region 行的 Dbxref）
                if feat_type == "region" and "taxon:" in attrs:
                    m = re.search(r'taxon:(\d+)', attrs)
                    if m:
                        result["taxon_id"] = m.group(1)

                # 查找 D_loop 特征（主要的 NCR 标注）
                if feat_type == "D_loop":
                    result["ncr_type"] = feat_type
                    result["ncr_location"] = f"{start}..{end}"
                    try:
                        result["ncr_start"] = int(start)
                        result["ncr_end"] = int(end)
                        result["ncr_length"] = int(end) - int(start) + 1
                    except ValueError:
                        pass

                # 如果没有 D_loop，查找 misc_feature 标记为 non-coding region
                if feat_type == "misc_feature" and result["ncr_type"] == "NA":
                    if re.search(r'non.coding|NCR|control.region', attrs, re.IGNORECASE):
                        result["ncr_type"] = feat_type
                        result["ncr_location"] = f"{start}..{end}"
                        try:
                            result["ncr_start"] = int(start)
                            result["ncr_end"] = int(end)
                            result["ncr_length"] = int(end) - int(start) + 1
                        except ValueError:
                            pass

                # 查找 sequence_feature（可能含 CSB/TAS 等详细 NCR 元件）
                if feat_type == "sequence_feature":
                    note = ""
                    m = re.search(r'Note=([^;]+)', attrs)
                    if m:
                        note = m.group(1)

                    # 检查 CSB
                    csb_matches = CSB_PATTERN.findall(note)
                    for csb in csb_matches:
                        normalized = csb.strip().upper().replace(" ", "-").replace("--", "-")
                        if normalized not in result["csb_elements"]:
                            result["csb_elements"].append(normalized)

                    # 检查 TAS
                    tas_matches = TAS_PATTERN.findall(note)
                    for tas in tas_matches:
                        if tas.upper() not in [t.upper() for t in result["tas_elements"]]:
                            result["tas_elements"].append(tas)

                    # 检查其他 NCR 元件
                    other_matches = OTHER_NCR_PATTERN.findall(note)
                    for o in other_matches:
                        if o not in result["other_elements"]:
                            result["other_elements"].append(o)

                # repeat_region 也记录
                if feat_type == "repeat_region":
                    result["other_elements"].append("repeat_region")

                # origin_of_replication (OH/OL)
                if feat_type == "origin_of_replication":
                    result["other_elements"].append("origin_of_replication")

    except Exception:
        pass

    return result


def parse_gb_species_name(filepath):
    """从 GenBank 文件头部快速提取物种名"""
    try:
        with open(filepath, "r", encoding="utf-8") as f:
            for line in f:
                if line.startswith("  ORGANISM"):
                    return line[12:].strip()
                if line.startswith("FEATURES") or line.startswith("ORIGIN"):
                    break
    except Exception:
        pass
    return "NA"


def run_taxonkit(taxon_ids):
    """
    用 taxonkit 解析 taxonomy。
    输入: taxon_id 列表
    返回: {taxon_id: {phylum, class, order, family, genus, species_name}}
    """
    if not taxon_ids:
        return {}

    # 去重
    unique_ids = sorted(set(taxon_ids))

    # Step 1: taxonkit lineage
    input_str = "\n".join(unique_ids)
    cmd1 = f"mamba run -n {CONDA_ENV} taxonkit lineage --data-dir {TAXONKIT_DB} --threads {MAX_WORKERS}"
    proc1 = subprocess.run(cmd1, shell=True, input=input_str,
                           capture_output=True, text=True, timeout=300)

    if proc1.returncode != 0:
        print(f"  ⚠️  taxonkit lineage 失败: {proc1.stderr}")
        return {}

    # Step 2: taxonkit reformat -t 获取 canonical ranks + taxids
    cmd2 = f"mamba run -n {CONDA_ENV} taxonkit reformat -t --data-dir {TAXONKIT_DB}"
    proc2 = subprocess.run(cmd2, shell=True, input=proc1.stdout,
                           capture_output=True, text=True, timeout=300)

    if proc2.returncode != 0:
        print(f"  ⚠️  taxonkit reformat 失败: {proc2.stderr}")
        return {}

    # 解析输出
    # 格式: taxid\tfull_lineage\treformatted_lineage\ttaxids
    # reformatted_lineage: superkingdom;phylum;class;order;family;genus;species
    taxonomy = {}
    for line in proc2.stdout.strip().split("\n"):
        if not line:
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            continue

        taxid = parts[0].strip()
        reformatted = parts[2].strip()

        # 解析 canonical ranks: superkingdom;phylum;class;order;family;genus;species
        ranks = reformatted.split(";")
        # 移除可能的空串（如首个为空表示无 superkingdom）
        ranks = [r.strip() for r in ranks]

        # 固定位置: [0]=superkingdom, [1]=phylum, [2]=class, [3]=order, [4]=family, [5]=genus, [6]=species
        def get_rank(idx):
            if idx < len(ranks) and ranks[idx]:
                return ranks[idx]
            return "NA"

        # 从 full lineage 获取 scientific name（最后一列）
        full_lineage = parts[1].strip() if len(parts) > 1 else ""
        species_from_lineage = full_lineage.split(";")[-1].strip() if full_lineage else "NA"

        taxonomy[taxid] = {
            "phylum": get_rank(1),
            "class": get_rank(2),
            "order": get_rank(3),
            "family": get_rank(4),
            "genus": get_rank(5),
            "species_name_taxonkit": get_rank(6) if get_rank(6) != "NA" else species_from_lineage,
        }

    return taxonomy


# ===================== 主流程 =====================

def main():
    print("=" * 60)
    print("NCR 数据整理统计")
    print("=" * 60)

    # ---- Step 1: 建立文件索引 ----
    print("\n📂 Step 1: 建立文件索引...")
    gff3_index = build_gff3_index()
    gb_index = build_gb_index()
    # 只取带版本号的 accession（避免重复）
    gff3_files = sorted(set(gff3_index.values()))
    print(f"   GFF3 文件: {len(gff3_files)}")
    print(f"   GenBank 文件: {len(gb_index)}")

    # ---- Step 2: 解析所有 GFF3 文件 ----
    print(f"\n🔍 Step 2: 解析 GFF3 文件提取 NCR 特征和 Taxon ID...")
    ncr_records = []
    taxon_ids_seen = set()

    with concurrent.futures.ProcessPoolExecutor(max_workers=MAX_WORKERS) as executor:
        futures = [executor.submit(parse_gff3_ncr, path) for path in gff3_files]
        pbar = tqdm(total=len(futures), desc="解析 GFF3", position=0,
                    leave=True, dynamic_ncols=True, file=sys.stdout)

        for future in concurrent.futures.as_completed(futures):
            result = future.result()
            ncr_records.append(result)
            if result["taxon_id"]:
                taxon_ids_seen.add(result["taxon_id"])
            pbar.update(1)
        pbar.close()

    print(f"   解析完成: {len(ncr_records)} 条记录")
    print(f"   唯一 Taxon ID: {len(taxon_ids_seen)}")

    # ---- Step 3: 用 taxonkit 解析分类 ----
    print(f"\n🧬 Step 3: 用 taxonkit 解析 Taxonomy...")
    taxonomy_map = run_taxonkit(list(taxon_ids_seen))
    print(f"   taxonkit 解析了 {len(taxonomy_map)} 个分类")

    # ---- Step 4: 补充物种名（从 GenBank 文件） ----
    print(f"\n📝 Step 4: 补充物种名（从 GenBank）...")

    # 收集需要查询的 accession (taxonkit 未覆盖的或因无 taxon_id 的)
    # 收集所有记录对应的 gb 文件路径
    gb_accessions_to_query = []
    for rec in ncr_records:
        acc = rec["accession"]
        if acc in gb_index:
            gb_accessions_to_query.append(acc)

    # 并行提取物种名
    species_names = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=MAX_WORKERS) as executor:
        futures = {executor.submit(parse_gb_species_name, gb_index[acc]): acc
                   for acc in gb_accessions_to_query}
        pbar = tqdm(total=len(futures), desc="提取物种名", position=0,
                    leave=True, dynamic_ncols=True, file=sys.stdout)

        for future in concurrent.futures.as_completed(futures):
            acc = futures[future]
            species_names[acc] = future.result()
            pbar.update(1)
        pbar.close()

    print(f"   提取了 {len(species_names)} 个物种名")

    # ---- Step 5: 合并数据，生成物种明细 ----
    print(f"\n🔄 Step 5: 合并数据生成物种明细...")

    detail_rows = []
    for rec in ncr_records:
        acc = rec["accession"]
        tid = rec["taxon_id"]
        tax = taxonomy_map.get(tid, {}) if tid else {}

        # 判断 NCR 状态
        has_csb = len(rec["csb_elements"]) > 0
        has_tas = len(rec["tas_elements"]) > 0
        has_other = len(rec["other_elements"]) > 0
        has_ncr_location = rec["ncr_type"] != "NA"

        if has_csb or has_tas:
            ncr_status = "detailed"
        elif has_ncr_location:
            ncr_status = "simple"
        else:
            ncr_status = "none"

        # 物种名：优先来自 GenBank，其次 taxonkit
        sp_name = species_names.get(acc, "NA")
        if sp_name == "NA":
            sp_name = tax.get("species_name_taxonkit", "NA")

        row = {
            "accession": acc,
            "taxon_id": tid or "NA",
            "species_name": sp_name,
            "phylum": tax.get("phylum", "NA"),
            "class": tax.get("class", "NA"),
            "order": tax.get("order", "NA"),
            "family": tax.get("family", "NA"),
            "genus": tax.get("genus", "NA"),
            "ncr_status": ncr_status,
            "ncr_type": rec["ncr_type"],
            "ncr_location": rec["ncr_location"],
            "ncr_length": rec["ncr_length"] if rec["ncr_length"] else "",
            "csb_elements": ",".join(sorted(rec["csb_elements"])) if rec["csb_elements"] else "",
            "tas_elements": ",".join(sorted(rec["tas_elements"])) if rec["tas_elements"] else "",
            "other_ncr_elements": ",".join(sorted(set(rec["other_elements"]))) if rec["other_elements"] else "",
        }
        detail_rows.append(row)

    df_detail = pd.DataFrame(detail_rows)
    df_detail = df_detail.sort_values("accession").reset_index(drop=True)

    # ---- Step 6: 生成科级汇总 ----
    print(f"📊 Step 6: 生成科级汇总...")

    # 按 family 分组统计
    family_groups = df_detail.groupby("family")
    family_rows = []

    for family, group in family_groups:
        total = len(group)
        with_any_ncr = (group["ncr_status"] != "none").sum()
        with_detailed = (group["ncr_status"] == "detailed").sum()
        without_ncr = (group["ncr_status"] == "none").sum()

        # 取该科的上层分类（取第一个非 NA 值）
        order = group["order"].replace("NA", pd.NA).dropna()
        cls = group["class"].replace("NA", pd.NA).dropna()
        phylum = group["phylum"].replace("NA", pd.NA).dropna()

        # 有详细元件的 accession 示例
        detailed_accs = group[group["ncr_status"] == "detailed"]["accession"].tolist()

        family_rows.append({
            "family": family if family != "NA" else "NA",
            "phylum": phylum.iloc[0] if len(phylum) > 0 else "NA",
            "class": cls.iloc[0] if len(cls) > 0 else "NA",
            "order": order.iloc[0] if len(order) > 0 else "NA",
            "total_species": total,
            "species_with_any_ncr": with_any_ncr,
            "species_with_detailed_ncr": with_detailed,
            "species_without_ncr": without_ncr,
            "ncr_coverage_pct": round(with_any_ncr / total * 100, 1),
            "detailed_pct": round(with_detailed / total * 100, 1),
            "has_reference": with_detailed > 0,
            "example_detailed_accessions": ",".join(detailed_accs[:5]) if detailed_accs else "",
        })

    df_family = pd.DataFrame(family_rows)
    df_family = df_family.sort_values(["phylum", "class", "order", "family"]).reset_index(drop=True)

    # ---- Step 7: 输出 CSV ----
    print(f"\n💾 Step 7: 输出 CSV 文件...")
    os.makedirs(DOC_DIR, exist_ok=True)

    df_detail.to_csv(OUTPUT_DETAIL, index=False, encoding="utf-8")
    print(f"   物种明细: {OUTPUT_DETAIL}")
    print(f"     {len(df_detail)} 行, {len(df_detail.columns)} 列")

    df_family.to_csv(OUTPUT_FAMILY, index=False, encoding="utf-8")
    print(f"   科级汇总: {OUTPUT_FAMILY}")
    print(f"     {len(df_family)} 行, {len(df_family.columns)} 列")

    # ---- Step 8: 打印摘要统计 ----
    print(f"\n{'=' * 60}")
    print(f"📋 摘要统计")
    print(f"{'=' * 60}")
    print(f"  总物种数:                {len(df_detail)}")
    print(f"  有 NCR 标注 (simple):    {(df_detail['ncr_status'] == 'simple').sum()}")
    print(f"  有详细 NCR 元件 (detailed): {(df_detail['ncr_status'] == 'detailed').sum()}")
    print(f"  无 NCR 标注 (none):      {(df_detail['ncr_status'] == 'none').sum()}")
    print(f"  总科数:                  {len(df_family)}")
    print(f"  有参考物种的科 (has_reference): {(df_family['has_reference'] == True).sum()}")
    print(f"  无任何 NCR 的科:         {(df_family['species_without_ncr'] == df_family['total_species']).sum()}")

    # 打印前几个有详细元件的物种
    detailed = df_detail[df_detail["ncr_status"] == "detailed"]
    if len(detailed) > 0:
        print(f"\n  有详细 NCR 元件的物种示例:")
        for _, row in detailed.head(10).iterrows():
            elements = []
            if row["csb_elements"]:
                elements.append(f"CSB: {row['csb_elements']}")
            if row["tas_elements"]:
                elements.append(f"TAS: {row['tas_elements']}")
            print(f"    {row['accession']} ({row['species_name']}) - {', '.join(elements)}")

    print(f"\n✅ 全部完成!")


if __name__ == "__main__":
    main()
