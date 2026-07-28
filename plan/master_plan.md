# NCR 批量注释工具开发 — 主计划

## 项目背景

线粒体 DNA 的 NCR（Non-Coding Region，也称 D-loop / Control Region）没有工具能批量注释其内部功能元件（CSB、TAS、ETAS 等）。NCBI 上大多数物种只标注了 D-loop 的位置，仅 85 个物种（0.5%）有详细元件注释。

**目标**：开发能批量注释线粒体 NCR 区内部功能元件的工具。

**BioProject**: PRJNA927338 | **数据量**: 18,059 个线粒体基因组 | **存储**: `/home/zengjl/data/mitogenomes/`

## 分层覆盖

| Layer | 科数 | 物种数 | 占比 | 状态 |
|-------|------|--------|------|------|
| L1 科内参考 | 41 | 716 | 4.0% | **17 科已完成，946 元件** |
| L2 目内参考 | 121 | 1,905 | 10.5% | 待 L1 motif 库建完 |
| L3 完全无参考 | 2,650 | 15,355 | 85.0% | 待讨论从头方法 |
| **合计** | **2,812** | **17,976** | | |

详见 `doc/statistics/layer_summary.md`

## 项目目录结构

```
/home/zengjl/WorkSpace/NCR_research/
├── plan/
│   ├── master_plan.md            ← 本文件
│   ├── annotation_workflow.md    ← L1 详细注释流程
│   └── annotation_schema.md      ← 可追溯性 schema
├── doc/
│   ├── statistics/               ← 统计 CSV + 分层覆盖
│   ├── annotations/              ← 注释结果 (order/family/)
│   │   ├── {order}/
│   │   │   └── {family}/
│   │   │       ├── {family}_elements.csv
│   │   │       ├── {family}_plot.png       ← 可视化
│   │   │       ├── {family}_run_info.json
│   │   │       ├── {family}_ncr_meme/       ← MEME 输出
│   │   │       ├── {family}_ncr_fimo/       ← FIMO 输出
│   │   │       └── {family}_ncr_aln.fa      ← MAFFT 比对
│   │   └── reference_elements.csv  ← 所有参考物种元件汇总
│   ├── references/
│   └── logs/
├── data/                         ← NCBI taxonomy dump
└── HMM/                          ← 预留
```

脚本: `/home/zengjl/data/mitogenomes/scripts/`

## L1 注释策略（当前实现）

MEME de novo motif discovery + 参考锚定 + MSA 边界修正 + RNAfold 结构验证。

核心思路：科内参考物种的已知 CSB/TAS 充当"锚"，将 MEME 发现的 motif 映射到具体元件类型，MSA 提供同源边界，RNAfold 提供物理化学验证。

详细流程见 `plan/annotation_workflow.md`

## 完成的工作

### ✅ Phase 1: 数据整理统计 (`ncr_stats.py`)

- `statistics/ncr_species_detail.csv` — 18,059 物种，phylum/class/order/family/genus 100% 完整
- `statistics/ncr_family_summary.csv` — 2,813 科汇总
- `statistics/layer_coverage.csv` — L1/L2/L3 分层覆盖

### ✅ Phase 2: L1 科内注释 (`ncr_annotate_family.py`)

**17 科完成，946 元件，290 物种，9 个目。**

| Order | 科 | 元件 | 物种 | 类型 |
|-------|---|------|------|------|
| Rodentia | Muridae | 103 | 21 | CSB-1/2/3, TAS1/2 |
| Squamata | Lacertidae | 118 | 24 | CSB-1/2/3, TAS1/2 |
| Anura | Pipidae | 75 | 25 | CSB-1/2/3 |
| Anura | Ranidae | 74 | 19 | CSB-1/2/3, TAS1 |
| Squamata | Colubridae | 73 | 25 | CSB-1/2/3 |
| Squamata | Agamidae | 68 | 24 | CSB-1/2/3 |
| Pleuronectiformes | Pleuronectidae | 62 | 16 | CSB-1/2/3, TAS1 |
| Anura | Dicroglossidae | 59 | 20 | CSB-1/2/3 |
| Squamata | Gekkonidae | 51 | 17 | CSB-1/2/3 |
| Testudines | Trionychidae | 51 | 17 | CSB-1/2/3 |
| Cypriniformes | Danionidae | 50 | 25 | CSB-2/3 |
| Squamata | Scincidae | 47 | 16 | CSB-1/2/3 |
| Anabantiformes | Osphronemidae | 39 | 13 | CSB-1/2/3 |
| Squamata | Iguanidae | 36 | 12 | CSB-1/2/3 |
| Primates | Aotidae | 15 | 5 | CSB-1/2/3 |
| Pleuronectiformes | Paralichthyidae | 14 | 7 | CSB-2/3 |
| Squamata | Eublepharidae | 11 | 4 | CSB-1/2/3 |

每科产出含 25+ 列可追溯 CSV、可视化 plot、MEME/FIMO/MSA 原始输出。

### ✅ 辅助产出

- `reference_elements.csv` — 245 条参考元件，82 物种，39 科（验证用）
- `ncr_plot_family.py` — 每科一张可视化图（横线=NCR，矩形=元件，参考物种红色置顶）
- `ncr_structure_validate.py` — RNAfold 结构验证模块（TAS 茎环检测，CSB 配对区检查）
- `ncr_msa_refine.py` — MSA 边界修正模块（参考列 + 保守度修剪）

### 🔴 待做

- Viperidae 及 9 个 NCR 格式不标准的科
- L2 跨科注释（用 L1 的 motif 库在目内迁移）
- L3 无参考方案讨论

## 环境

| 环境名 | 工具 | 用途 |
|--------|------|------|
| `NCR_research` | python 3.12, pandas, taxonkit, viennarna(RNAfold) | Phase 1 + RNAfold |
| `ncr_meme` | meme 5.3, mafft 7.5, fimo 5.3, pandas, matplotlib | Phase 2 |

## 运行命令

```bash
# Phase 1
mamba run -n NCR_research python scripts/ncr_stats.py

# Phase 2: 单科
mamba run -n ncr_meme python scripts/ncr_annotate_family.py Muridae --nmotifs 20 --csb-nmotifs 10 --max-seqs 25

# 可视化
mamba run -n ncr_meme python scripts/ncr_plot_family.py
```
