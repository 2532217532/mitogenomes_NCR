#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
筛选GenBank文件：保留misc_feature中含CSB/ETAS/TAS/HSP/LSP的文件，输出其Accession（含版本号）
"""
import os
import re
from Bio import SeqIO
from typing import List

# ===================== 配置项（按需修改） =====================
# GenBank文件所在目录
GB_DIR = "/home/zengjl/data/vertebrata_mitogenomes/genbank_files_v1"
# 输出筛选后的Accession文件路径
OUTPUT_ACC_FILE = "/home/zengjl/data/vertebrata_mitogenomes/doc/accession_filted.txt"
# 目标关键词（正则匹配，覆盖CSB-1/CSBI/ETAS1等变体）
TARGET_KEYWORDS = re.compile(r"csb|etas|tas|hsp|lsp", re.IGNORECASE)

# ===================== 核心函数 =====================
def get_accession_from_gb(gb_file: str) -> str:
    """
    从GenBank文件中提取VERSION行的Accession（含版本号，如AB006673.1）
    :param gb_file: GenBank文件路径
    :return: Accession字符串（失败返回空）
    """
    try:
        # 只读前100行，快速提取VERSION
        with open(gb_file, "r", encoding="utf-8") as f:
            for line in f.readlines()[:100]:
                if line.startswith("VERSION"):
                    # 提取VERSION行的完整编号（如AB006673.1）
                    acc = line.strip().split()[1]
                    return acc
        return ""
    except Exception as e:
        print(f"⚠️ 提取Accession失败 {gb_file}：{str(e)[:50]}")
        return ""

def check_misc_feature(gb_file: str) -> bool:
    """
    检查GenBank文件的misc_feature是否含目标关键词
    :param gb_file: GenBank文件路径
    :return: True=符合条件，False=不符合
    """
    try:
        # 解析GenBank文件的特征区域
        for record in SeqIO.parse(gb_file, "genbank"):
            for feature in record.features:
                # 只关注misc_feature特征
                if feature.type == "misc_feature":
                    # 提取note备注（核心注释区）
                    notes = feature.qualifiers.get("note", [])
                    note_text = " ".join(notes).lower()
                    # 匹配目标关键词
                    if TARGET_KEYWORDS.search(note_text):
                        return True
        return False
    except Exception as e:
        print(f"⚠️ 解析文件失败 {gb_file}：{str(e)[:50]}")
        return False

def main():
    # 1. 遍历目录下所有.gb文件
    gb_files = [
        os.path.join(GB_DIR, f) 
        for f in os.listdir(GB_DIR) 
        if f.endswith(".gb") and os.path.isfile(os.path.join(GB_DIR, f))
    ]
    if not gb_files:
        print(f"❌ 未找到任何.gb文件，目录：{GB_DIR}")
        return
    
    print(f"✅ 共找到 {len(gb_files)} 个GenBank文件，开始筛选...")
    
    # 2. 筛选符合条件的文件
    filtered_accessions: List[str] = []
    for i, gb_file in enumerate(gb_files, 1):
        # 进度提示
        if i % 10 == 0:
            print(f"🔍 已处理 {i}/{len(gb_files)} 个文件")
        
        # 检查misc_feature
        if check_misc_feature(gb_file):
            # 提取含版本号的Accession
            acc = get_accession_from_gb(gb_file)
            if acc:
                filtered_accessions.append(acc)
                print(f"✅ 符合条件：{acc} ({os.path.basename(gb_file)})")
    
    # 3. 去重（避免重复文件）
    filtered_accessions = list(set(filtered_accessions))
    filtered_accessions.sort()  # 排序，方便查看
    
    # 4. 保存结果
    with open(OUTPUT_ACC_FILE, "w", encoding="utf-8") as f:
        f.write("\n".join(filtered_accessions))
    
    # 5. 输出统计信息
    print(f"\n🎉 筛选完成！")
    print(f"📊 符合条件的Accession数量：{len(filtered_accessions)}")
    print(f"📁 结果已保存至：{OUTPUT_ACC_FILE}")

if __name__ == "__main__":
    main()