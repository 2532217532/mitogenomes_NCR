#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Step 4: 解压 datasets zip 并整理目录结构

datasets zip 解压后结构:
  ncbi_dataset/data/GCF_xxxxxx/
    ├── GCF_xxxxxx_genomic.fna       → metazoan/fasta/NC_xxxxxx.fasta
    ├── genomic.gbff                 → metazoan/genbank/NC_xxxxxx.gb
    └── genomic.gff                  → metazoan/gff3/NC_xxxxxx.gff

用法:
  mamba run -n dataDownload python ncr_unpack_metazoan.py /path/to/batch_*.zip
  mamba run -n dataDownload python ncr_unpack_metazoan.py --all  # 处理所有 zip
"""
import os
import sys
import re
import zipfile
import shutil
import tempfile
import logging
from pathlib import Path
from collections import defaultdict

# ===================== 配置 =====================
METAZOAN_DIR = "/home/zengjl/data/mitogenomes/metazoan"
ZIP_DIR = os.path.join(METAZOAN_DIR, "zips")  # zip 存放目录
GB_DIR = os.path.join(METAZOAN_DIR, "genbank")
FA_DIR = os.path.join(METAZOAN_DIR, "fasta")
GFF_DIR = os.path.join(METAZOAN_DIR, "gff3")
NC_TO_GCF_TSV = os.path.join(METAZOAN_DIR, "doc/nc_to_gcf.tsv")
TMP_DIR = "/mnt/SSD_R0/tmp_zengjl/metazoan_unpack"

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    datefmt="%H:%M:%S",
    handlers=[logging.StreamHandler()]
)
logger = logging.getLogger(__name__)


# ===================== 工具函数 =====================

def load_gcf_to_nc():
    """从 nc_to_gcf.tsv 加载反向映射 GCF_ → NC_"""
    mapping = {}
    if not os.path.exists(NC_TO_GCF_TSV):
        logger.warning(f"⚠️ 映射文件不存在: {NC_TO_GCF_TSV}")
        return mapping

    with open(NC_TO_GCF_TSV) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) == 2:
                nc, gcf = parts
                # Strip version from GCF for matching (zip dirs may not have version)
                gcf_base = gcf.split(".")[0] if "." in gcf else gcf
                mapping[gcf] = nc      # with version
                mapping[gcf_base] = nc  # without version
    logger.info(f"📊 加载 {len(mapping)//2} 条 GCF→NC 映射")
    return mapping


def extract_nc_from_fna(fna_path):
    """从 FASTA header 提取 NC_ accession"""
    try:
        with open(fna_path) as f:
            header = f.readline().strip()
        # >NC_000834.1 Branchiostoma floridae mitochondrion, complete genome
        match = re.match(r'>(\S+)', header)
        if match:
            acc = match.group(1)
            if acc.startswith("NC_"):
                return acc
        # Fallback: try to find NC_ anywhere in header
        match = re.search(r'NC_\d+\.\d+', header)
        if match:
            return match.group(0)
    except Exception:
        pass
    return None


def process_zip(zip_path, gcf_to_nc):
    """处理单个 datasets zip 文件"""
    zip_name = os.path.basename(zip_path)
    logger.info(f"\n📦 处理: {zip_name}")

    if not os.path.exists(zip_path):
        logger.error(f"  ❌ 文件不存在: {zip_path}")
        return {"success": 0, "skip": 0, "fail": 0}

    stats = {"success": 0, "skip": 0, "fail": 0}

    try:
        with zipfile.ZipFile(zip_path, "r") as zf:
            # 列出所有 GCF_ 目录
            data_dirs = set()
            for name in zf.namelist():
                # ncbi_dataset/data/GCF_xxxxxx/...
                if name.startswith("ncbi_dataset/data/GCF_"):
                    parts = name.split("/")
                    if len(parts) >= 3:
                        data_dirs.add("ncbi_dataset/data/" + parts[2])

            logger.info(f"  发现 {len(data_dirs)} 个 assembly 目录")

            # 在临时目录解压每个 assembly
            for data_dir in sorted(data_dirs):
                gcf_dirname = data_dir.split("/")[-1]  # GCF_xxxxxx or GCF_xxxxxx.x
                gcf_base = gcf_dirname.split(".")[0]

                # 查找 NC_ accession
                nc_acc = gcf_to_nc.get(gcf_dirname) or gcf_to_nc.get(gcf_base)

                # 提取文件
                fna_name = f"{data_dir}/{gcf_dirname}_genomic.fna"
                gbff_name = f"{data_dir}/genomic.gbff"
                gff_name = f"{data_dir}/genomic.gff"

                fna_members = [n for n in zf.namelist() if n.startswith(fna_name)]
                gbff_members = [n for n in zf.namelist() if n.startswith(gbff_name)]
                gff_members = [n for n in zf.namelist() if n.startswith(gff_name)]

                if not fna_members and not gbff_members:
                    logger.warning(f"  ⚠️ {gcf_dirname}: 无数据文件，跳过")
                    stats["skip"] += 1
                    continue

                # 如果不知道 NC_ 映射，尝试从 FASTA header 提取
                if nc_acc is None and fna_members:
                    with zf.open(fna_members[0]) as f:
                        header = f.readline().decode("utf-8", errors="ignore").strip()
                    match = re.search(r'NC_\d+\.\d+', header)
                    if match:
                        nc_acc = match.group(0)

                if nc_acc is None:
                    logger.warning(f"  ⚠️ {gcf_dirname}: 无法确定 NC_ accession，跳过")
                    stats["fail"] += 1
                    continue

                # 检查是否已存在
                gb_dest = os.path.join(GB_DIR, f"{nc_acc}.gb")
                fa_dest = os.path.join(FA_DIR, f"{nc_acc}.fasta")
                gff_dest = os.path.join(GFF_DIR, f"{nc_acc}.gff")

                if os.path.exists(gb_dest) and os.path.exists(fa_dest):
                    stats["skip"] += 1
                    continue

                # 解压并拷贝
                try:
                    if gbff_members and not os.path.exists(gb_dest):
                        member = gbff_members[0]
                        data = zf.read(member)
                        with open(gb_dest, "wb") as f:
                            f.write(data)

                    if fna_members and not os.path.exists(fa_dest):
                        member = fna_members[0]
                        data = zf.read(member)
                        with open(fa_dest, "wb") as f:
                            f.write(data)

                    if gff_members and not os.path.exists(gff_dest):
                        member = gff_members[0]
                        data = zf.read(member)
                        with open(gff_dest, "wb") as f:
                            f.write(data)

                    stats["success"] += 1
                except Exception as e:
                    logger.error(f"  ❌ {nc_acc}: {e}")
                    stats["fail"] += 1

    except zipfile.BadZipFile:
        logger.error(f"  ❌ 损坏的 zip: {zip_name}")
        stats["fail"] = -1

    return stats


def main():
    os.makedirs(GB_DIR, exist_ok=True)
    os.makedirs(FA_DIR, exist_ok=True)
    os.makedirs(GFF_DIR, exist_ok=True)

    gcf_to_nc = load_gcf_to_nc()

    # 确定要处理的 zip 列表
    zip_paths = []
    if len(sys.argv) > 1 and sys.argv[1] != "--all":
        for arg in sys.argv[1:]:
            if os.path.exists(arg):
                zip_paths.append(os.path.abspath(arg))
    elif os.path.exists(ZIP_DIR):
        zip_paths = sorted(
            os.path.join(ZIP_DIR, f) for f in os.listdir(ZIP_DIR)
            if f.endswith(".zip")
        )

    if not zip_paths:
        logger.error("❌ 未找到 zip 文件。")
        logger.error("   用法: python ncr_unpack_metazoan.py <zip文件...>")
        logger.error("   或:   python ncr_unpack_metazoan.py --all  (处理 metazoan/zips/ 下所有)")
        return

    logger.info(f"📦 待处理: {len(zip_paths)} 个 zip 文件")
    logger.info(f"📁 输出: GB={GB_DIR}, FASTA={FA_DIR}, GFF3={GFF_DIR}")

    total = {"success": 0, "skip": 0, "fail": 0}
    for zip_path in zip_paths:
        stats = process_zip(zip_path, gcf_to_nc)
        if stats:
            for k in total:
                total[k] += stats.get(k, 0)

    # 最终统计
    logger.info(f"\n{'='*50}")
    logger.info(f"🎉 解压完成!")
    logger.info(f"  成功: {total['success']}")
    logger.info(f"  跳过(已存在): {total['skip']}")
    logger.info(f"  失败: {total['fail']}")
    logger.info(f"")
    gb_count = len(os.listdir(GB_DIR))
    fa_count = len(os.listdir(FA_DIR))
    gff_count = len(os.listdir(GFF_DIR))
    logger.info(f"  当前文件数: GB={gb_count}, FASTA={fa_count}, GFF3={gff_count}")


if __name__ == "__main__":
    main()
