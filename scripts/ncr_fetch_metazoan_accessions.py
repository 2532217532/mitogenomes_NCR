#!/usr/bin/env python3
"""
Step 1: 获取 Metazoan RefSeq 线粒体基因组 Accession 列表
使用 curl + SOCKS5 (比 proxychains4+BioPython 更可靠)
Credentials 通过环境变量: NCBI_EMAIL, NCBI_API_KEY
"""
import os
import re
import time
import logging
import subprocess
import xml.etree.ElementTree as ET
from urllib.parse import quote_plus

# ===================== 配置 =====================
NCBI_EMAIL = os.environ.get("NCBI_EMAIL", "")
NCBI_API_KEY = os.environ.get("NCBI_API_KEY", "")
SEARCH_TERM = ('txid33208[Organism:exp] AND mitochondrion[filter] '
               'AND refseq[filter] AND biomol_genomic[PROP]')

OUTPUT_DIR = "/home/zengjl/data/mitogenomes/metazoan"
OUTPUT_FILENAME = "doc/accessions.txt"
BATCH_SIZE = 50
REQUEST_DELAY = 1.5
RETRY_TIMES = 5

PROXY = "socks5h://172.31.150.102:20170"
EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# ===================== 初始化 =====================
final_file = os.path.join(OUTPUT_DIR, OUTPUT_FILENAME)
os.makedirs(os.path.dirname(final_file), exist_ok=True)
os.makedirs(os.path.join(OUTPUT_DIR, "doc/download_logs"), exist_ok=True)
temp_file = os.path.join(OUTPUT_DIR, "temp_accessions.txt")

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    datefmt="%H:%M:%S",
    handlers=[
        logging.StreamHandler(),
        logging.FileHandler(
            os.path.join(OUTPUT_DIR, "doc/download_logs/accession_fetch.log"),
            encoding="utf-8")
    ]
)
logger = logging.getLogger(__name__)

if not NCBI_EMAIL or not NCBI_API_KEY:
    logger.error("请设置环境变量 NCBI_EMAIL 和 NCBI_API_KEY")
    exit(1)


# ===================== curl 工具 =====================

def curl_get(url, timeout=60):
    """通过 SOCKS5 代理执行 HTTP GET"""
    for attempt in range(RETRY_TIMES):
        try:
            result = subprocess.run(
                ["curl", "-x", PROXY, "-s", "--connect-timeout", "15",
                 "--max-time", str(timeout), url],
                capture_output=True, text=True, timeout=timeout + 10
            )
            if result.returncode == 0 and result.stdout.strip():
                return result.stdout
        except Exception as e:
            logger.debug(f"  curl retry {attempt+1}: {e}")
        time.sleep(REQUEST_DELAY * (attempt + 1))
    return None


# ===================== NCBI API =====================

def _auth_params():
    return f"email={quote_plus(NCBI_EMAIL)}&api_key={NCBI_API_KEY}"


def esearch_count(term):
    """查询总数 + 创建 History Server"""
    url = (f"{EUTILS_BASE}/esearch.fcgi?db=nucleotide"
           f"&term={quote_plus(term)}&retmax=0&usehistory=y"
           f"&{_auth_params()}")
    xml_str = curl_get(url)
    if xml_str is None:
        raise ConnectionError("esearch count failed")
    root = ET.fromstring(xml_str)
    err = root.find(".//ERROR")
    if err is not None:
        raise RuntimeError(f"NCBI: {err.text}")
    return (int(root.findtext("Count", "0")),
            root.findtext("WebEnv", ""),
            root.findtext("QueryKey", ""))


def esearch_batch(term, webenv, query_key, retstart, retmax):
    """用 History Server 分页获取 ID 列表"""
    url = (f"{EUTILS_BASE}/esearch.fcgi?db=nucleotide"
           f"&term={quote_plus(term)}"
           f"&query_key={query_key}&WebEnv={quote_plus(webenv)}"
           f"&retstart={retstart}&retmax={retmax}&usehistory=y"
           f"&{_auth_params()}")
    xml_str = curl_get(url)
    if xml_str is None:
        raise ConnectionError("esearch batch failed")
    root = ET.fromstring(xml_str)
    return [e.text for e in root.findall(".//IdList/Id") if e.text]


def efetch_acc(id_list):
    """批量获取 accession"""
    ids = ",".join(id_list)
    url = (f"{EUTILS_BASE}/efetch.fcgi?db=nucleotide&id={ids}"
           f"&rettype=acc&retmode=text&{_auth_params()}")
    text = curl_get(url)
    if text is None:
        raise ConnectionError("efetch failed")
    return [l.strip() for l in text.strip().split("\n") if l.strip()]


# ===================== 文件工具 =====================

def load_acc(path):
    if not os.path.exists(path):
        return set()
    with open(path) as f:
        return set(l.strip() for l in f if l.strip().startswith("NC_"))


def save_acc(acc_list, path, mode="a"):
    filtered = sorted(set(a for a in acc_list if a.startswith("NC_")))
    if not filtered:
        return 0
    with open(path, mode) as f:
        f.write("\n".join(filtered) + "\n")
    return len(filtered)


# ===================== 主逻辑 =====================

def main():
    existing = load_acc(final_file)
    temp_acc = load_acc(temp_file)
    all_acc = existing | temp_acc
    logger.info(f"已有 {len(all_acc)} 条 accession")

    # 获取总数
    logger.info(f"esearch: {SEARCH_TERM}")
    try:
        total_count, webenv, query_key = esearch_count(SEARCH_TERM)
        logger.info(f"总数: {total_count}")
    except Exception as e:
        logger.error(f"esearch 失败: {e}")
        return

    if len(all_acc) >= total_count:
        logger.info(f"已全部获取 ({len(all_acc)} 条)")
        save_acc(sorted(all_acc), final_file, mode="w")
        if os.path.exists(temp_file):
            os.remove(temp_file)
        return

    start_pos = len(all_acc)
    logger.info(f"从位置 {start_pos} 开始, 每批 {BATCH_SIZE}")

    for retstart in range(start_pos, total_count, BATCH_SIZE):
        retmax = min(BATCH_SIZE, total_count - retstart)
        bn = retstart // BATCH_SIZE + 1

        for retry in range(RETRY_TIMES):
            try:
                time.sleep(REQUEST_DELAY)
                id_list = esearch_batch(SEARCH_TERM, webenv, query_key,
                                        retstart, retmax)
                if not id_list:
                    logger.warning(f"[{bn}] 空结果")
                    break

                acc_list = efetch_acc(id_list)
                n = save_acc(acc_list, temp_file)
                all_acc.update(a for a in acc_list if a.startswith("NC_"))
                logger.info(f"[{bn}] +{n}  累计 {len(all_acc)}/{total_count}")
                break
            except Exception as e:
                logger.warning(f"[{bn}] 重试 {retry+1}/{RETRY_TIMES}: {str(e)[:80]}")
                if retry + 1 == RETRY_TIMES:
                    logger.error(f"[{bn}] 最终失败, 跳过")
                time.sleep(REQUEST_DELAY * 3)

    logger.info("合并去重...")
    save_acc(sorted(all_acc), final_file, mode="w")
    if os.path.exists(temp_file):
        os.remove(temp_file)
    logger.info(f"完成! 共 {len(all_acc)} 条")
    logger.info(f"{final_file}")


if __name__ == "__main__":
    main()
