#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
通用NCBI Accession获取脚本
功能：根据自定义检索式，稳定获取NCBI Nucleotide数据库的Accession列表
特性：断点续跑、自动去重、容错重试、SSL/XML错误处理、进度可视化
"""
import os
import time
import logging
from collections import defaultdict
from Bio import Entrez

# ===================== 【核心配置区】请根据需求修改 =====================
# 1. 必选配置（NCBI要求）
NCBI_EMAIL = "xianyufan34@gmail.com"          # 你的NCBI绑定邮箱
NCBI_API_KEY = "9585d74f0582ddd67a78b201fad1f1706608"  # 你的NCBI API Key
SEARCH_TERM = "927338[BioProject] AND refseq[filter] AND mitochondrion[filter] AND biomol_genomic[PROP]"  # 自定义检索式

# 2. 可选配置
OUTPUT_DIR = "/home/zengjl/data/mitogenomes"  # 根输出目录
# 修改点1：OUTPUT_FILENAME改为相对路径（避免路径拼接冲突）
OUTPUT_FILENAME = "doc/accessions_no_annot.txt"            # 最终Accession列表文件名（相对OUTPUT_DIR）
BATCH_SIZE = 20                                           # 每批获取数量（建议20-50，越小越稳定）
REQUEST_DELAY = 2                                         # 每次请求延时（秒，建议≥2，避免限流）
FILTER_NC_ONLY = False                                     # 是否仅保留RefSeq（NC_开头）的Accession
START_FROM = 0                                            # 起始位置（断点续跑时修改，比如11650）
MAX_TOTAL = 0                                             # 最大获取总数（0=无限制）
RETRY_TIMES = 3                                           # 单批次失败重试次数

# ===================== 【初始化】无需修改 =====================
# 修改点2：创建最终文件的完整目录（包含doc子目录）
final_file = os.path.join(OUTPUT_DIR, OUTPUT_FILENAME)
final_file_dir = os.path.dirname(final_file)
os.makedirs(final_file_dir, exist_ok=True)  # 创建doc子目录
os.makedirs(OUTPUT_DIR, exist_ok=True)      # 创建根目录（兜底）
temp_file = os.path.join(OUTPUT_DIR, "temp_accessions.txt")  # 临时文件（断点续跑用）

# 配置日志（优化：同时输出到控制台+文件，方便后台运行追溯）
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
    handlers=[
        logging.StreamHandler(),  # 控制台输出
        logging.FileHandler(os.path.join(OUTPUT_DIR, "accession_fetch.log"), encoding="utf-8")  # 日志文件
    ]
)
logger = logging.getLogger(__name__)

# 初始化Entrez
Entrez.email = NCBI_EMAIL
if NCBI_API_KEY:
    Entrez.api_key = NCBI_API_KEY
    logger.info(f"✅ 已配置NCBI API Key，下载速率上限提升至10次/秒")
else:
    logger.warning(f"⚠️ 未配置NCBI API Key，下载速率受限（3次/秒），可能触发限流")

# ===================== 【工具函数】无需修改 =====================
def load_existing_accessions(file_path):
    """加载已获取的Accession（去重）"""
    if not os.path.exists(file_path):
        return set()
    with open(file_path, "r", encoding="utf-8") as f:
        acc_set = set([line.strip() for line in f if line.strip()])
    # 过滤NC_开头（如果开启）
    if FILTER_NC_ONLY:
        acc_set = set([acc for acc in acc_set if acc.startswith("NC_")])
    logger.info(f"✅ 加载到 {len(acc_set)} 条已保存的有效Accession")
    return acc_set

def save_accessions(acc_list, file_path, mode="a"):
    """保存Accession到文件（去重+过滤）"""
    # 过滤+去重
    filtered = []
    for acc in acc_list:
        acc_clean = acc.strip()
        if not acc_clean:
            continue
        if FILTER_NC_ONLY and not acc_clean.startswith("NC_"):
            continue
        filtered.append(acc_clean)
    filtered = list(set(filtered))  # 去重
    
    # 写入文件
    with open(file_path, mode, encoding="utf-8") as f:
        f.write("\n".join(filtered) + "\n")
    return len(filtered)

# ===================== 【核心逻辑】无需修改 =====================
def fetch_accessions():
    # 1. 加载已获取的Accession（断点续跑）
    existing_acc = load_existing_accessions(final_file)
    # 临时文件加载（如果有中断）
    temp_acc = load_existing_accessions(temp_file)
    all_acc = existing_acc.union(temp_acc)
    logger.info(f"📊 累计已获取 {len(all_acc)} 条有效Accession（含临时文件）")

    # 2. 获取符合检索式的总序列数
    try:
        logger.info(f"🔍 开始搜索NCBI，检索式：{SEARCH_TERM}")
        handle = Entrez.esearch(
            db="nucleotide",  # 数据库：核酸库（nuccore）
            term=SEARCH_TERM,
            retmax=0,         # 仅获取总数，不返回ID
            usehistory="y"    # 使用历史记录，提升批量效率
        )
        search_res = Entrez.read(handle)
        handle.close()
        total_count = int(search_res["Count"])
        logger.info(f"📊 NCBI返回符合条件的总序列数：{total_count}")
        
        # 确定最终获取上限
        if MAX_TOTAL > 0:
            total_to_get = min(MAX_TOTAL, total_count)
            logger.info(f"📌 已设置最大获取数，实际将获取：{total_to_get} 条")
        else:
            total_to_get = total_count
        
        # 调整起始位置（避免重复获取）
        actual_start = max(START_FROM, len(all_acc))
        if actual_start >= total_to_get:
            logger.info(f"✅ 已获取所有符合条件的Accession（{len(all_acc)} 条），无需继续")
            return

    except Exception as e:
        logger.error(f"❌ 获取总序列数失败：{str(e)}", exc_info=True)
        return

    # 3. 分批获取Accession
    success_count = 0
    fail_batches = defaultdict(int)  # 记录失败批次的重试次数
    webenv = search_res["WebEnv"]
    query_key = search_res["QueryKey"]

    for retstart in range(actual_start, total_to_get, BATCH_SIZE):
        # 计算当前批次的获取数量
        retmax = min(BATCH_SIZE, total_to_get - retstart)
        batch_num = retstart // BATCH_SIZE + 1
        logger.info(f"\n📥 开始获取第 {batch_num} 批 | 位置：{retstart}-{retstart+retmax} / {total_to_get}")

        # 失败重试逻辑
        for retry in range(RETRY_TIMES):
            try:
                # 延时：遵守NCBI访问规则
                time.sleep(REQUEST_DELAY)

                # 批量获取ID
                handle = Entrez.esearch(
                    db="nucleotide",
                    term=SEARCH_TERM,
                    retstart=retstart,
                    retmax=retmax,
                    webenv=webenv,
                    query_key=query_key
                )
                batch_res = Entrez.read(handle)
                handle.close()
                id_list = batch_res["IdList"]

                if not id_list:
                    logger.warning(f"⚠️ 第 {batch_num} 批无数据，终止获取")
                    break

                # 获取Accession（efetch自动处理XML解析）
                handle = Entrez.efetch(
                    db="nucleotide",
                    id=id_list,
                    rettype="acc",
                    retmode="text"
                )
                acc_raw = handle.read().strip()
                handle.close()
                acc_list = acc_raw.split("\n") if acc_raw else []

                # 保存到临时文件（断点续跑）
                saved_num = save_accessions(acc_list, temp_file)
                success_count += saved_num

                # 更新已获取的Accession集合
                new_acc = set([acc.strip() for acc in acc_list if acc.strip()])
                if FILTER_NC_ONLY:
                    new_acc = set([acc for acc in new_acc if acc.startswith("NC_")])
                all_acc.update(new_acc)

                logger.info(f"✅ 第 {batch_num} 批获取成功 | 有效Accession：{saved_num} 条 | 累计：{len(all_acc)} 条")
                break  # 重试成功，跳出重试循环

            except Exception as e:
                fail_batches[retstart] += 1
                logger.warning(f"⚠️ 第 {batch_num} 批获取失败（重试 {retry+1}/{RETRY_TIMES}）：{str(e)[:60]}...")
                if retry + 1 == RETRY_TIMES:
                    logger.error(f"❌ 第 {batch_num} 批重试耗尽，跳过该批次")
                    break
                time.sleep(REQUEST_DELAY * 2)  # 重试前延长延时

    # 4. 最终合并+去重（临时文件 + 已有文件）
    logger.info("\n🔧 开始合并并清洗所有Accession...")
    final_acc = sorted(list(all_acc))
    save_accessions(final_acc, final_file, mode="w")  # 覆盖写入（确保去重）

    # 清理临时文件
    if os.path.exists(temp_file):
        os.remove(temp_file)
        logger.info(f"🗑️ 清理临时文件：{temp_file}")

    # 输出最终统计
    logger.info(f"\n🎉 获取完成！")
    logger.info(f"📊 最终有效Accession数：{len(final_acc)} 条")
    logger.info(f"📁 输出文件路径：{final_file}")
    logger.info(f"📌 前5条Accession示例：{final_acc[:5] if final_acc else '无'}")

# ===================== 【执行入口】 =====================
if __name__ == "__main__":
    # 安全检查
    if not NCBI_EMAIL:
        logger.error("❌ 请先填写NCBI_EMAIL（必填）")
        exit(1)
    # 执行核心逻辑
    fetch_accessions()