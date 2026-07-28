#!/usr/bin/env python3
"""
Steps 2-3: 下载 Metazoan RefSeq 线粒体基因组 (GB + FASTA + GFF3)
使用 curl + SOCKS5 + NCBI efetch GET (不需要 datasets CLI / GCF_ 映射)
"""
import os
import time
import logging
import subprocess
from urllib.parse import quote_plus

# ===================== 配置 =====================
NCBI_EMAIL = os.environ.get("NCBI_EMAIL", "")
NCBI_API_KEY = os.environ.get("NCBI_API_KEY", "")

METAZOAN_DIR = "/home/zengjl/data/mitogenomes/metazoan"
ACCESSIONS_FILE = os.path.join(METAZOAN_DIR, "doc/accessions.txt")
GB_DIR = os.path.join(METAZOAN_DIR, "genbank")
FA_DIR = os.path.join(METAZOAN_DIR, "fasta")
GFF_DIR = os.path.join(METAZOAN_DIR, "gff3")

BATCH_SIZE = 5          # 无 API key 时保守
RETRY_TIMES = 5
DELAY = 0.4             # 3 req/s 限速内

PROXY = "socks5h://172.31.150.102:20170"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    datefmt="%H:%M:%S",
    handlers=[
        logging.StreamHandler(),
        logging.FileHandler(
            os.path.join(METAZOAN_DIR, "doc/download_logs/download.log"),
            encoding="utf-8")
    ]
)
logger = logging.getLogger(__name__)

if not NCBI_EMAIL:
    logger.error("请设置环境变量 NCBI_EMAIL")
    exit(1)
if NCBI_API_KEY:
    logger.info("已配置 API key")
else:
    logger.info("无 API key，限速 ~3 req/s")

for d in [GB_DIR, FA_DIR, GFF_DIR]:
    os.makedirs(d, exist_ok=True)


# ===================== curl =====================

def curl_get(url, timeout=120):
    for attempt in range(RETRY_TIMES):
        try:
            r = subprocess.run(
                ["curl", "-x", PROXY, "-s", "--connect-timeout", "15",
                 "--max-time", str(timeout), url],
                capture_output=True, text=True, timeout=timeout + 10)
            if r.returncode == 0 and r.stdout.strip():
                return r.stdout
        except Exception:
            pass
        time.sleep(DELAY * (attempt + 1) * 2)
    return None


def auth():
    s = f"email={quote_plus(NCBI_EMAIL)}"
    if NCBI_API_KEY:
        s += f"&api_key={NCBI_API_KEY}"
    return s


# ===================== 下载 + 拆分 =====================

def download_batch(acc_ids, rettype, out_dir, ext):
    """下载一批 accession，拆分为单独文件，跳过已存在的"""
    ids = ",".join(acc_ids)
    params = f"db=nucleotide&id={ids}&rettype={rettype}&retmode=text&{auth()}"
    url = f"{EUTILS}/efetch.fcgi?{params}"
    text = curl_get(url)
    if text is None:
        return 0

    if rettype in ("gb", "gbwithparts"):
        return _split_gb(text, out_dir)
    elif rettype == "fasta":
        return _split_fasta(text, out_dir)
    elif rettype == "gff3":
        return _split_gff(text, out_dir)
    return 0


import re

def _split_gb(text, out_dir):
    """拆分 GenBank multi-record"""
    # 多个 record 以 \nLOCUS 开头分隔
    blocks = re.split(r'\n(?=LOCUS\s+)', text)
    saved = 0
    for block in blocks:
        block = block.strip()
        if not block:
            continue
        # 找 ACCESSION
        m = re.search(r'^ACCESSION\s+(\S+)', block, re.MULTILINE)
        if not m:
            m = re.search(r'^LOCUS\s+(\S+)', block, re.MULTILINE)
        if not m:
            continue
        acc = m.group(1)
        path = os.path.join(out_dir, f"{acc}.gb")
        if not os.path.exists(path):
            with open(path, "w") as f:
                f.write(block + "\n")
            saved += 1
    return saved


def _split_fasta(text, out_dir):
    """拆分 FASTA multi-record"""
    saved = 0
    cur_acc = None
    cur_seq = []
    for line in text.split("\n"):
        if line.startswith(">"):
            if cur_acc:
                path = os.path.join(out_dir, f"{cur_acc}.fasta")
                if not os.path.exists(path):
                    with open(path, "w") as f:
                        f.write(f">{cur_acc}\n{''.join(cur_seq)}\n")
                    saved += 1
            cur_acc = line[1:].split()[0]
            cur_seq = []
        else:
            cur_seq.append(line.strip())
    if cur_acc:
        path = os.path.join(out_dir, f"{cur_acc}.fasta")
        if not os.path.exists(path):
            with open(path, "w") as f:
                f.write(f">{cur_acc}\n{''.join(cur_seq)}\n")
            saved += 1
    return saved


def _split_gff(text, out_dir):
    """拆分 GFF3"""
    saved = 0
    # 找 ##sequence-region 行中的 accession
    blocks = re.split(r'\n(?=##gff-version)', text)
    for block in blocks:
        block = block.strip()
        if not block:
            continue
        m = re.search(r'^##sequence-region\s+(\S+)', block, re.MULTILINE)
        if m:
            acc = m.group(1)
            path = os.path.join(out_dir, f"{acc}.gff")
            if not os.path.exists(path):
                with open(path, "w") as f:
                    f.write(block + "\n")
                saved += 1
    return saved


# ===================== 主逻辑 =====================

def load_accs():
    with open(ACCESSIONS_FILE) as f:
        return [l.strip() for l in f if l.strip().startswith("NC_")]


def count_files(acc_list, out_dir, ext):
    return sum(1 for a in acc_list
               if os.path.exists(os.path.join(out_dir, f"{a}.{ext}")))


def download_all(acc_list, rettype, ext, out_dir, label):
    existing = count_files(acc_list, out_dir, ext)
    missing = len(acc_list) - existing
    if missing == 0:
        logger.info(f"{label}: 全部已下载 ✓")
        return

    logger.info(f"\n{'='*40}\n{label}: 缺失 {missing} 个\n{'='*40}")
    todo = [a for a in acc_list
            if not os.path.exists(os.path.join(out_dir, f"{a}.{ext}"))]

    saved = 0
    for i in range(0, len(todo), BATCH_SIZE):
        batch = todo[i:i + BATCH_SIZE]
        bn = i // BATCH_SIZE + 1
        for retry in range(RETRY_TIMES):
            try:
                time.sleep(DELAY)
                n = download_batch(batch, rettype, out_dir, ext)
                saved += n
                logger.info(f"[{bn}] +{n} ({saved}/{missing})")
                break
            except Exception as e:
                logger.warning(f"[{bn}] retry {retry+1}: {str(e)[:80]}")
                if retry + 1 == RETRY_TIMES:
                    logger.error(f"[{bn}] FAILED")
                time.sleep(DELAY * 3)

    logger.info(f"{label}: +{saved} 完成")


def main():
    acc_list = load_accs()
    logger.info(f"Accessions: {len(acc_list)}")
    logger.info(f"现有: GB={count_files(acc_list, GB_DIR, 'gb')}, "
                f"FA={count_files(acc_list, FA_DIR, 'fasta')}, "
                f"GFF={count_files(acc_list, GFF_DIR, 'gff')}")

    download_all(acc_list, "gb", "gb", GB_DIR, "GenBank")
    download_all(acc_list, "fasta", "fasta", FA_DIR, "FASTA")
    download_all(acc_list, "gff3", "gff", GFF_DIR, "GFF3")

    logger.info(f"\n最终: GB={count_files(acc_list, GB_DIR, 'gb')}, "
                f"FA={count_files(acc_list, FA_DIR, 'fasta')}, "
                f"GFF={count_files(acc_list, GFF_DIR, 'gff')}")


if __name__ == "__main__":
    main()
