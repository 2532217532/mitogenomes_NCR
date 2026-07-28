# Metazoan RefSeq 线粒体基因组数据集构建 Plan

> 状态: 执行中 | 更新: 2026-07-27

## Context

在 bioproj927338 (18,059条) 基础上，从 NCBI RefSeq 下载全 Metazoan (动物界, taxid:33208) 线粒体基因组，构建独立数据集。与 bioproj927338 独立存放，各自管理，不做物理合并。

## 数据源

**NCBI RefSeq 线粒体基因组** — `"Metazoa"[Organism] AND mitochondrion[filter] AND refseq[filter] AND biomol_genomic[PROP]`

关键约束:
- `datasets download genome taxon` 会下载该分类下所有 RefSeq assembly（包括核基因组），不可直接用于 Metazoa 级别
- `datasets download genome accession` 只接受 GCF_ assembly accession，不接受 NC_ nucleotide accession
- 必须先获取 NC_ 列表，映射到 GCF_，再用 datasets 按 accession 批量下载

## 目录结构

```
/home/zengjl/data/mitogenomes/metazoan/
├── genbank/            ← GenBank flat files (.gb)
├── fasta/              ← FASTA sequences (.fasta)
├── gff3/               ← GFF3 annotations (.gff)
├── zips/               ← 下载的 zip 文件 (临时)
└── doc/
    ├── accessions.txt          ← NC_ accession 列表
    ├── nc_to_gcf.tsv           ← NC_ → GCF_ 映射表
    ├── gcf_accessions.txt      ← GCF_ 列表 (供 datasets --inputfile)
    ├── unmapped_nc.txt         ← 无法映射的 NC_
    ├── species_detail.csv      ← 物种统计
    └── download_logs/          ← 日志
```

## 实施步骤

### Step 1: 获取 NC_ accession 列表

用 NCBI Entrez API 查询 Metazoa RefSeq 线粒体基因组。
已验证: `curl -x socks5h://...` 可达 NCBI，`mitochondrion[filter] AND refseq[filter]` 返回 ~18,236 条。

**脚本**: `scripts/ncr_fetch_metazoan_accessions.py`

注意: Python BioPython 需要 `proxychains4` 才能通过 SOCKS5 代理访问 NCBI API。

### Step 2: NC_ → GCF_ 映射

通过 Entrez elink 映射 nucleotide → assembly。

**脚本**: `scripts/ncr_map_nc_to_gcf.py`
**产出**: `doc/nc_to_gcf.tsv`, `doc/gcf_accessions.txt`

### Step 3: 批量下载 (datasets CLI)

在 tmux 中，分批次下载 (每批~500条):

```bash
export https_proxy=socks5://172.31.150.102:20170
export http_proxy=socks5://172.31.150.102:20170

datasets download genome accession \
  --inputfile batch_N.txt \
  --include genome,gbff,gff3 \
  --filename metazoan_batch_N.zip
```

### Step 4: 解压和整理

**脚本**: `scripts/ncr_unpack_metazoan.py`

提取 .fna→fasta/, .gbff→genbank/, .gff→gff3/，GCF_→NC_ 重命名。

### Step 5: 生成物种统计

修改 `ncr_stats.py` 指向 metazoan/ 目录。

### Step 6: 质量检查

- 各 phylum/class/order/family 分布
- 与 bioproj927338 重叠度
- 序列完整性 (len > 10000bp)

## 预估

| 指标 | 估算 |
|------|------|
| 线粒体基因组数 | ~18,000 |
| 单条大小 | ~16-20 kb |
| 原始数据总量 | ~300-500 MB (压缩) |
| 解压后总量 | ~1-2 GB |

## 脚本清单

| 脚本 | 用途 | 状态 |
|------|------|------|
| `scripts/ncr_fetch_metazoan_accessions.py` | Step 1: 获取 NC_ 列表 | ✅ |
| `scripts/ncr_map_nc_to_gcf.py` | Step 2: NC_→GCF_ 映射 | ✅ |
| `scripts/ncr_unpack_metazoan.py` | Step 4: 解压整理 | ✅ |
| `scripts/ncr_stats_metazoan.py` | Step 5: 统计 | ⏳ |

## 代理配置速查

```bash
# datasets CLI (Go 静态编译) → 环境变量
export https_proxy=socks5://172.31.150.102:20170
export http_proxy=socks5://172.31.150.102:20170

# Python BioPython → proxychains4
proxychains4 python script.py

# 连通性测试
curl -x socks5h://172.31.150.102:20170 https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi
```
