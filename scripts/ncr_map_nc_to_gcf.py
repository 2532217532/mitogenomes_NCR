#!/usr/bin/env python3
"""
Step 2: NC_ → GCF_ 映射 (curl + SOCKS5)
将 NC_ nucleotide accession 映射到 GCF_ assembly accession
"""
import os
import time
import logging
import subprocess
import xml.etree.ElementTree as ET
from urllib.parse import quote_plus

# ===================== 配置 =====================
NCBI_EMAIL = os.environ.get("NCBI_EMAIL", "")
NCBI_API_KEY = os.environ.get("NCBI_API_KEY", "")

METAZOAN_DIR = "/home/zengjl/data/mitogenomes/metazoan"
ACCESSIONS_FILE = os.path.join(METAZOAN_DIR, "doc/accessions.txt")
OUTPUT_TSV = os.path.join(METAZOAN_DIR, "doc/nc_to_gcf.tsv")
GCF_LIST = os.path.join(METAZOAN_DIR, "doc/gcf_accessions.txt")
UNMAPPED_FILE = os.path.join(METAZOAN_DIR, "doc/unmapped_nc.txt")

BATCH_SIZE = 100   # elink 可批量处理
DELAY = 0.3
RETRY_TIMES = 5

PROXY = "socks5h://172.31.150.102:20170"
EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    datefmt="%H:%M:%S",
    handlers=[logging.StreamHandler()]
)
logger = logging.getLogger(__name__)

if not NCBI_EMAIL or not NCBI_API_KEY:
    logger.error("请设置环境变量 NCBI_EMAIL 和 NCBI_API_KEY")
    exit(1)


# ===================== curl =====================

def curl_get(url, timeout=60):
    for attempt in range(RETRY_TIMES):
        try:
            result = subprocess.run(
                ["curl", "-x", PROXY, "-s", "--connect-timeout", "15",
                 "--max-time", str(timeout), url],
                capture_output=True, text=True, timeout=timeout + 10)
            if result.returncode == 0 and result.stdout.strip():
                return result.stdout
        except Exception:
            pass
        time.sleep(DELAY * (attempt + 1) * 2)
    return None


def auth_params():
    return f"email={quote_plus(NCBI_EMAIL)}&api_key={NCBI_API_KEY}"


# ===================== elink =====================

def elink_batch(nc_ids):
    """批量映射 nucleotide → assembly"""
    ids = ",".join(nc_ids)
    url = (f"{EUTILS_BASE}/elink.fcgi?dbfrom=nucleotide&db=assembly"
           f"&id={ids}&linkname=nucleotide_assembly&{auth_params()}")
    xml_str = curl_get(url)
    if xml_str is None:
        raise ConnectionError("elink failed")

    root = ET.fromstring(xml_str)
    mapping = {}
    for linkset in root.findall(".//LinkSet"):
        ids_element = linkset.find("IdList/Id")
        if ids_element is None:
            continue
        nc_id = ids_element.text
        for linksetdb in linkset.findall("LinkSetDb"):
            linkname = linksetdb.findtext("LinkName", "")
            if "assembly" in linkname:
                for link in linksetdb.findall("Link"):
                    gcf_id = link.findtext("Id", "")
                    if gcf_id:
                        mapping[nc_id] = gcf_id
    return mapping


# ===================== 文件工具 =====================

def load_accs(path):
    if not os.path.exists(path):
        return []
    with open(path) as f:
        return [l.strip() for l in f if l.strip().startswith("NC_")]


def load_existing_tsv():
    if not os.path.exists(OUTPUT_TSV):
        return {}, set()
    m = {}
    with open(OUTPUT_TSV) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) == 2:
                m[parts[0]] = parts[1]
    return m, set(m.keys())


def save_progress(all_mapped, unmapped):
    with open(OUTPUT_TSV, "w") as f:
        for nc, gcf in sorted(all_mapped.items()):
            f.write(f"{nc}\t{gcf}\n")
    with open(GCF_LIST, "w") as f:
        for gcf in sorted(set(all_mapped.values())):
            f.write(f"{gcf}\n")
    if unmapped:
        with open(UNMAPPED_FILE, "w") as f:
            for nc in sorted(unmapped):
                f.write(f"{nc}\n")


# ===================== 主逻辑 =====================

def main():
    nc_list = load_accs(ACCESSIONS_FILE)
    if not nc_list:
        logger.error("无 accession")
        return

    existing_map, mapped_ids = load_existing_tsv()
    logger.info(f"总数: {len(nc_list)}, 已映射: {len(existing_map)}")

    to_map = [nc for nc in nc_list if nc not in mapped_ids]
    logger.info(f"待映射: {len(to_map)}")

    if not to_map:
        logger.info("已全部映射")
        return

    new_mappings = {}
    unmapped = set()

    for i in range(0, len(to_map), BATCH_SIZE):
        batch = to_map[i:i + BATCH_SIZE]
        bn = i // BATCH_SIZE + 1
        total_bn = (len(to_map) + BATCH_SIZE - 1) // BATCH_SIZE

        for retry in range(RETRY_TIMES):
            try:
                time.sleep(DELAY)
                batch_map = elink_batch(batch)
                for nc_id in batch:
                    if nc_id in batch_map:
                        new_mappings[nc_id] = batch_map[nc_id]
                    else:
                        unmapped.add(nc_id)
                break
            except Exception as e:
                logger.warning(f"[{bn}/{total_bn}] 重试 {retry+1}: {str(e)[:60]}")
                if retry + 1 == RETRY_TIMES:
                    unmapped.update(batch)
                time.sleep(DELAY * 3)

        m = len(existing_map) + len(new_mappings)
        logger.info(f"[{bn}/{total_bn}] 已映射 {m}/{len(nc_list)}, 未映射 {len(unmapped)}")

        if bn % 10 == 0:
            save_progress({**existing_map, **new_mappings}, unmapped)

    save_progress({**existing_map, **new_mappings}, unmapped)
    total = len(existing_map) + len(new_mappings)
    logger.info(f"\n完成! 已映射: {total}/{len(nc_list)}, 未映射: {len(unmapped)}")


if __name__ == "__main__":
    main()
