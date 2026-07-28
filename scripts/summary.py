#!/usr/bin/env python3
import os
import re
import sys
import glob
import pandas as pd
import concurrent.futures
from tqdm import tqdm

# ===================== 配置参数（根据你的路径调整） =====================
ACC_LIST_PATH    = "/home/zengjl/data/mitogenomes/doc/accessions_no_annot.txt"
GB_DIR           = "/home/zengjl/data/mitogenomes/genbank_no_annot"
GFF3_DIR         = "/home/zengjl/data/mitogenomes/gff3_no_annot"
OUTPUT_CSV       = "/home/zengjl/data/mitogenomes/doc/taxon_ncr_summary.csv"
MAX_WORKERS      = 8  # 并行进程数，默认8，可根据CPU核心数调整

# 关键词配置
NCR_KEYWORDS = re.compile(r"control_region|d-loop|ncr|control region", re.IGNORECASE)

# ===================== 核心优化函数 =====================
def build_file_index(directory, suffixes):
    """预先建立 accession -> 文件路径的索引，避免重复检查文件存在"""
    index = {}
    for suffix in suffixes:
        for filepath in glob.glob(os.path.join(directory, f"*{suffix}")):
            filename = os.path.basename(filepath)
            acc = filename[:-len(suffix)]  # 去掉后缀
            index[acc] = filepath
            # 同时存不带版本号的 key（如 "NC_12345" -> "NC_12345.1.gb"）
            if "." in acc:
                acc_no_ver = acc.split(".")[0]
                if acc_no_ver not in index:
                    index[acc_no_ver] = filepath
    return index

def parse_gb_lightweight(gb_file):
    """轻量级 GenBank 解析：只读取头部，不解析序列和特征"""
    organism = "NA"
    taxonomy = "NA"
    try:
        with open(gb_file, "r", encoding="utf-8") as f:
            in_organism = False
            taxon_parts = []
            for line in f:
                # 读到 FEATURES 或 ORIGIN 就停止（后面是序列，不需要）
                if line.startswith("FEATURES") or line.startswith("ORIGIN"):
                    break
                # 提取物种名
                if line.startswith("  ORGANISM"):
                    in_organism = True
                    organism = line[12:].strip()
                # 提取分类层级
                elif in_organism:
                    if line.startswith("            "):
                        taxon_parts.append(line.strip())
                    else:
                        in_organism = False
            # 格式化分类层级（和 Biopython 输出一致：用分号分隔）
            if taxon_parts:
                taxon_str = " ".join(taxon_parts).rstrip(".")
                taxonomy = taxon_str.replace("; ", ";")
    except:
        pass
    return {"species_name": organism, "taxonomy": taxonomy}

def process_single_accession(acc, gb_index, gff_index):
    """处理单个 Accession 的逻辑（独立函数，方便多进程调用）"""
    # 1. 查找 GenBank 文件并解析
    gb_file = gb_index.get(acc) or gb_index.get(acc.split(".")[0])
    if gb_file:
        gb_info = parse_gb_lightweight(gb_file)
    else:
        gb_info = {"species_name": "NA", "taxonomy": "NA"}

    # 2. 查找 GFF3 文件并解析 NCR
    ncr_loc = "NA"
    gff_file = gff_index.get(acc) or gff_index.get(acc.split(".")[0])
    if gff_file:
        try:
            with open(gff_file, "r", encoding="utf-8") as f:
                for line in f:
                    line = line.strip()
                    if line.startswith("#") or not line:
                        continue
                    parts = line.split("\t")
                    if len(parts) < 9:
                        continue
                    _, _, feat_type, start, end, _, _, _, attrs = parts
                    if feat_type == "D_loop" or NCR_KEYWORDS.search(attrs):
                        ncr_loc = f"{start}..{end}"
                        break  # 找到即停止，无需读完整文件
        except:
            pass

    return {
        "accession": acc,
        "species_name": gb_info["species_name"],
        "taxonomy": gb_info["taxonomy"],
        "ncr_location": ncr_loc
    }

# ===================== 主流程 =====================
def read_target_accessions():
    with open(ACC_LIST_PATH, "r", encoding="utf-8") as f:
        return [line.strip() for line in f if line.strip()]

def main():
    acc_list = read_target_accessions()
    print(f"✅ 读取 {len(acc_list)} 个 Accession")

    # 1. 预先建立文件索引（只需扫描一次目录）
    print("🔍 建立 GenBank 索引...")
    gb_index = build_file_index(GB_DIR, [".gb", ".gbk", ".genbank"])
    print(f"   索引到 {len(gb_index)} 个 GenBank 文件")

    print("🔍 建立 GFF3 索引...")
    gff_index = build_file_index(GFF3_DIR, [".gff", ".gff3"])
    print(f"   索引到 {len(gff_index)} 个 GFF3 文件")

    # 2. 多进程并行处理
    print(f"🚀 启动 {MAX_WORKERS} 个进程并行处理...")
    records = []
    
    # 初始化进度条：固定位置、自适应宽度、明确输出流
    pbar = tqdm(total=len(acc_list), desc="处理进度", position=0, leave=True, dynamic_ncols=True, file=sys.stdout)
    
    with concurrent.futures.ProcessPoolExecutor(max_workers=MAX_WORKERS) as executor:
        # 提交所有任务
        futures = {executor.submit(process_single_accession, acc, gb_index, gff_index): acc for acc in acc_list}
        # 处理完成的任务并手动更新进度条
        for future in concurrent.futures.as_completed(futures):
            records.append(future.result())
            pbar.update(1)
    
    pbar.close()

    # 3. 按 Accession 排序（并行处理会打乱顺序）并输出
    df = pd.DataFrame(records).sort_values("accession").reset_index(drop=True)
    df.to_csv(OUTPUT_CSV, index=False, encoding="utf-8")
    print(f"\n✅ 汇总完成！文件保存至：{OUTPUT_CSV}")

if __name__ == "__main__":
    main()