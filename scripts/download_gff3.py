#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""使用accession来下载 GFF3 注释文件（有序+超时保护版）"""
import os
import time
import logging
import socket
from Bio import Entrez

# ===================== 配置 =====================
Entrez.email = "xianyufan34@gmail.com"
Entrez.api_key = "9585d74f0582ddd67a78b201fad1f1706608"
ACC_FILE = "/home/zengjl/data/mitogenomes/doc/accessions_no_annot.txt"
OUTPUT_DIR = "/home/zengjl/data/mitogenomes/gff3_no_annot"  # 改成GFF目录
DELAY = 2
RETRY_TIMES = 5
TIMEOUT = 60
SORT_BY_ACC = True

# ===================== 初始化 =====================
socket.setdefaulttimeout(TIMEOUT)
os.makedirs(OUTPUT_DIR, exist_ok=True)
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S"
)
logger = logging.getLogger(__name__)

# ===================== 核心逻辑 =====================
def load_accessions_ordered():
    """加载Accession列表：有序 + 去重"""
    if not os.path.exists(ACC_FILE):
        logger.error(f"❌ Accession文件不存在：{ACC_FILE}")
        return []
    
    seen = set()
    acc_list = []
    with open(ACC_FILE, "r", encoding="utf-8") as f:
        for line in f:
            acc = line.strip()
            if acc and acc not in seen:
                seen.add(acc)
                acc_list.append(acc)
    
    if SORT_BY_ACC:
        acc_list.sort()
    
    logger.info(f"✅ 加载到 {len(acc_list)} 个有效Accession（已去重+排序）")
    return acc_list

def download_gff3(acc):
    gff_filename = f"{acc}.gff"
    gff_path = os.path.join(OUTPUT_DIR, gff_filename)
    
    if os.path.exists(gff_path):
        return True, "exists"
    
    for retry in range(RETRY_TIMES):
        try:
            time.sleep(DELAY)
            handle = Entrez.efetch(
                db="nucleotide",
                id=acc,
                rettype="gff3",   # 核心：改成 GFF3
                retmode="text"
            )
            gff_content = handle.read()
            handle.close()
            
            with open(gff_path, "w", encoding="utf-8") as f:
                f.write(gff_content)
            return True, "downloaded"
        
        except socket.timeout:
            logger.warning(f"⏱️ 请求超时（重试 {retry+1}/{RETRY_TIMES}）：{acc}")
            time.sleep(DELAY * 2)
        except Exception as e:
            logger.warning(f"⚠️ 下载失败（重试 {retry+1}/{RETRY_TIMES}）：{acc} - {str(e)[:50]}")
            time.sleep(DELAY * 2)
    return False, "failed"

def main():
    acc_list = load_accessions_ordered()
    if not acc_list:
        return
    
    success_count = 0
    skip_count = 0
    fail_count = 0
    
    for i, acc in enumerate(acc_list, 1):
        logger.info(f"📥 正在处理 [{i}/{len(acc_list)}]：{acc}")
        success, status = download_gff3(acc)
        
        if success:
            if status == "exists":
                logger.info(f"✅ 已存在，跳过：{acc}")
                skip_count += 1
            else:
                logger.info(f"✅ 下载成功：{acc}")
                success_count += 1
        else:
            logger.error(f"❌ 下载失败：{acc}")
            fail_count += 1
    
    logger.info(f"\n🎉 处理完成！")
    logger.info(f"📊 成功新下载：{success_count} | 跳过已存在：{skip_count} | 失败：{fail_count} | 总数：{len(acc_list)}")
    logger.info(f"📁 所有GFF3文件保存在：{OUTPUT_DIR}")

if __name__ == "__main__":
    main()