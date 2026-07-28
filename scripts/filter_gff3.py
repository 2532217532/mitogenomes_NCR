#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
筛选GFF3文件：
1. 保留含CSB/ETAS/TAS/HSP/LSP关键词的条目
2. 排除关键词所在位置含putative的条目
3. 输出符合条件的Accession（含版本号）
"""
import os
import re
from typing import List

# ===================== 配置项（按需修改） =====================
# GFF3文件所在目录
GFF_DIR = "/home/zengjl/data/vertebrata_mitogenomes/gff_filted_v1"
# 输出筛选后的Accession文件路径
OUTPUT_ACC_FILE = "/home/zengjl/data/vertebrata_mitogenomes/doc/accession_filted_v2.txt"
# 目标关键词（正则匹配，覆盖CSB-1/CSBI/ETAS1等变体）
TARGET_KEYWORDS = re.compile(r"csb|etas|tas|hsp|lsp", re.IGNORECASE)
# 需排除的关键词（putative，不区分大小写）
EXCLUDE_KEYWORD = re.compile(r"putative", re.IGNORECASE)

# ===================== 核心函数 =====================
def get_accession_from_gff(gff_file: str) -> str:
    """
    从GFF3文件中提取Accession（优先从第一行注释/序列ID中提取，兼容NCBI GFF3格式）
    :param gff_file: GFF3文件路径
    :return: Accession字符串（含版本号，失败返回空）
    """
    try:
        # GFF3第一行通常是##sequence-region <acc> 起始 终止，或##ID=...
        with open(gff_file, "r", encoding="utf-8") as f:
            for line in f.readlines()[:50]:  # 只读前50行，快速提取
                line = line.strip()
                # 匹配##sequence-region行（NCBI GFF3标准格式）
                if line.startswith("##sequence-region"):
                    parts = line.split()
                    if len(parts) >= 2:
                        acc = parts[1]  # 格式：##sequence-region NC_001665.1 1 16569
                        return acc
                # 备用：匹配ID行（兼容部分非标准GFF3）
                elif line.startswith("##ID="):
                    acc = line.split("=")[1].split(".")[0] + "." + line.split(".")[1]
                    return acc
        # 兜底：从文件名提取（若文件名为acc.gff3）
        filename = os.path.basename(gff_file).replace(".gff3", "")
        if re.match(r"^[A-Z0-9]+\.\d+$", filename):  # 匹配含版本号的格式（如AB006673.1）
            return filename
        return ""
    except Exception as e:
        print(f"⚠️ 提取Accession失败 {gff_file}：{str(e)[:50]}")
        return ""

def check_gff_feature(gff_file: str) -> bool:
    """
    检查GFF3文件是否符合筛选条件：
    1. 包含目标关键词（CSB/ETAS/TAS/HSP/LSP）
    2. 关键词所在条目不含putative
    :param gff_file: GFF3文件路径
    :return: True=符合条件，False=不符合
    """
    try:
        with open(gff_file, "r", encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                # 跳过注释行和空行
                if not line or line.startswith("#"):
                    continue
                
                # GFF3每行9列，第9列是属性列（含注释信息）
                parts = line.split("\t")
                if len(parts) < 9:
                    continue
                
                attr_column = parts[8].lower()  # 转小写，方便匹配
                # 1. 检查是否含目标关键词
                if TARGET_KEYWORDS.search(attr_column):
                    # 2. 检查是否含putative（含则排除）
                    if EXCLUDE_KEYWORD.search(attr_column):
                        return False
                    # 含关键词且不含putative，符合条件
                    return True
        # 无匹配关键词
        return False
    except Exception as e:
        print(f"⚠️ 解析GFF3文件失败 {gff_file}：{str(e)[:50]}")
        return False

def main():
    # 1. 遍历目录下所有.gff3文件
    gff_files = [
        os.path.join(GFF_DIR, f) 
        for f in os.listdir(GFF_DIR) 
        if f.endswith(".gff3") and os.path.isfile(os.path.join(GFF_DIR, f))
    ]
    if not gff_files:
        print(f"❌ 未找到任何.gff3文件，目录：{GFF_DIR}")
        return
    
    print(f"✅ 共找到 {len(gff_files)} 个GFF3文件，开始筛选...")
    
    # 2. 筛选符合条件的文件
    filtered_accessions: List[str] = []
    for i, gff_file in enumerate(gff_files, 1):
        # 进度提示
        if i % 10 == 0:
            print(f"🔍 已处理 {i}/{len(gff_files)} 个文件")
        
        # 检查GFF3特征是否符合条件
        if check_gff_feature(gff_file):
            # 提取含版本号的Accession
            acc = get_accession_from_gff(gff_file)
            if acc:
                filtered_accessions.append(acc)
                print(f"✅ 符合条件：{acc} ({os.path.basename(gff_file)})")
    
    # 3. 去重+排序
    filtered_accessions = list(set(filtered_accessions))
    filtered_accessions.sort()  # 排序，方便查看
    
    # 4. 确保输出目录存在
    output_dir = os.path.dirname(OUTPUT_ACC_FILE)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir, exist_ok=True)
    
    # 5. 保存结果
    with open(OUTPUT_ACC_FILE, "w", encoding="utf-8") as f:
        f.write("\n".join(filtered_accessions))
    
    # 6. 输出统计信息
    print(f"\n🎉 筛选完成！")
    print(f"📊 符合条件的Accession数量：{len(filtered_accessions)}")
    print(f"📁 结果已保存至：{OUTPUT_ACC_FILE}")

if __name__ == "__main__":
    main()