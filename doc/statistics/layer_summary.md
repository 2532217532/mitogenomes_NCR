# NCR 注释分层覆盖统计

> 更新于 2026-07-22，基于 bioproj927338 数据集 (18,059条)

## 总览

| Layer | 科数 | 物种数(annotated) | 元件数 | 方法 |
|-------|------|-------------------|--------|------|
| L1 科内参考 | 25 | 352 | 1,153 | MEME → FIMO → MSA边界修正 → RNAfold验证 |
| L2 目内HMM迁移 | 62 | 956 | 2,115 | L1序列 → hmmbuild → nhmmer → 位置约束 |
| L3 完全无参考(探索) | 6 | 136 | 446 | MEME de novo (仅脊椎动物可行) |
| **合计** | **93** | **1,444** | **3,714** | |

## 数据集 NCR 状态分布 (18,059 物种)

| ncr_status | 数量 | 占比 | 说明 |
|------------|------|------|------|
| none | 10,034 | 55.6% | 无NCR/D-loop |
| simple | 7,936 | 44.0% | 有NCR但无元件注释 |
| detailed | 85 | 0.5% | 有文献元件注释(参考物种) |
| 其他 | 4 | <0.1% | 特殊格式 |

### 85个参考物种 (detailed) 按目分布

| Order | 参考物种数 |
|-------|-----------|
| Squamata | 54 |
| Anura | 18 |
| Cypriniformes | 3 |
| Testudines | 2 |
| Rodentia | 2 |
| Primates | 2 |
| Pleuronectiformes | 2 |
| Anabantiformes | 2 |

---

## L1 — 科内有参考 (25科, 352物种, 1,153元件)

| Order | 科 | 物种数 | 元件数 | 元件类型 |
|-------|---|--------|--------|---------|
| Rodentia | Muridae | 21 | 103 | CSB-1/2/3, TAS1/2 |
| Squamata | Lacertidae | 24 | 118 | CSB-1/2/3, TAS1/2 |
| Anura | Pipidae | 25 | 75 | CSB-1/2/3 |
| Anura | Ranidae | 19 | 74 | CSB-1/2/3, TAS1 |
| Squamata | Colubridae | 25 | 73 | CSB-1/2/3 |
| Squamata | Agamidae | 24 | 68 | CSB-1/2/3 |
| Squamata | Elapidae | 17 | 65 | CSB-1/3, TAS1/2 |
| Pleuronectiformes | Pleuronectidae | 16 | 62 | CSB-1/2/3, TAS1 |
| Anura | Dicroglossidae | 20 | 59 | CSB-1/2/3 |
| Squamata | Dipsadidae | 17 | 51 | CSB-1/2/3 |
| Squamata | Gekkonidae | 17 | 51 | CSB-1/2/3 |
| Testudines | Trionychidae | 17 | 51 | CSB-1/2/3 |
| Cypriniformes | Danionidae | 25 | 50 | CSB-2/3 |
| Squamata | Chamaeleonidae | 12 | 48 | CSB-1/3, TAS1/2 |
| Squamata | Scincidae | 16 | 47 | CSB-1/2/3 |
| Anabantiformes | Osphronemidae | 13 | 39 | CSB-1/2/3 |
| Squamata | Iguanidae | 12 | 36 | CSB-1/2/3 |
| Primates | Aotidae | 5 | 15 | CSB-1/2/3 |
| Pleuronectiformes | Paralichthyidae | 7 | 14 | CSB-2/3 |
| Squamata | Eublepharidae | 4 | 11 | CSB-1/2/3 |
| Squamata | Phrynosomatidae | 4 | 11 | CSB-1/2/3 |
| Anura | Pelobatidae | 3 | 9 | CSB-1/2/3 |
| Squamata | Sphaerodactylidae | 3 | 9 | CSB-1/2/3 |
| Squamata | Pythonidae | 4 | 8 | CSB-1/3 |
| Squamata | Phyllodactylidae | 2 | 6 | CSB-1/2/3 |

### L1 按目汇总

| Order | 科数 | 物种数 | 元件数 | 元件类型 |
|-------|------|--------|--------|---------|
| Squamata | 14 | 181 | 602 | CSB-1/2/3, TAS1/2 |
| Anura | 4 | 67 | 217 | CSB-1/2/3, TAS1 |
| Pleuronectiformes | 2 | 23 | 76 | CSB-1/2/3, TAS1 |
| Cypriniformes | 1 | 25 | 50 | CSB-2/3 |
| Rodentia | 1 | 21 | 103 | CSB-1/2/3, TAS1/2 |
| Testudines | 1 | 17 | 51 | CSB-1/2/3 |
| Anabantiformes | 1 | 13 | 39 | CSB-1/2/3 |
| Primates | 1 | 5 | 15 | CSB-1/2/3 |

---

## L2 — 目内HMM迁移 (62科, 956物种, 2,115元件)

### L2 按目汇总

| Order | 科数 | 物种数 | 元件数 | 元件类型 |
|-------|------|--------|--------|---------|
| Cypriniformes | 13 | 417 | 831 | CSB-2/3 |
| Primates | 13 | 165 | 329 | CSB-1/2/3 |
| Rodentia | 9 | 138 | 421 | CSB-1/2/3, TAS1/2 |
| Testudines | 5 | 87 | 178 | CSB-1/2/3 |
| Anura | 8 | 67 | 160 | CSB-1/2/3, TAS1 |
| Pleuronectiformes | 6 | 40 | 93 | CSB-1/2/3, TAS1 |
| Squamata | 7 | 26 | 60 | CSB-1/2/3, TAS1/2 |
| Anabantiformes | 1 | 16 | 43 | CSB-1/2/3 |

### L2 Top 10 科 (按物种数)

| Order | 科 | 物种数 | 元件数 | 元件类型 |
|-------|---|--------|--------|---------|
| Cypriniformes | Nemacheilidae | 50 | 99 | CSB-2/3 |
| Cypriniformes | Xenocyprididae | 49 | 98 | CSB-2/3 |
| Cypriniformes | Gobionidae | 48 | 95 | CSB-2/3 |
| Cypriniformes | Cyprinidae | 47 | 94 | CSB-2/3 |
| Cypriniformes | Leuciscidae | 46 | 91 | CSB-2/3 |
| Cypriniformes | Cobitidae | 43 | 86 | CSB-2/3 |
| Rodentia | Sciuridae | 42 | 99 | CSB-1/3, TAS1/2 |
| Primates | Cebidae | 38 | 43 | CSB-1/2 |
| Cypriniformes | Acheilognathidae | 33 | 66 | CSB-2/3 |
| Testudines | Geoemydidae | 31 | 87 | CSB-1/2/3 |

> 鲤形目 L2 产出占优：13 科仅产出 CSB-2/3（因参考目 Danionidae 无 CSB-1/TAS 参考）。鱼类的 TAS 可能需要不同策略。

---

## L3 — 完全无参考探索 (6科, 136物种, 446元件)

| Order | 科 | 物种数 | 元件数 | 元件类型 |
|-------|---|--------|--------|---------|
| Salmoniformes | Salmonidae | 25 | 75 | CSB-2/3, conserved |
| Tetraodontiformes | Tetraodontidae | 24 | 96 | CSB-2/3, TAS, conserved |
| Artiodactyla | Bovidae | 22 | 82 | CSB-2/3, TAS, conserved |
| Cichliformes | Cichlidae | 22 | 66 | CSB-2/3, conserved |
| Gobiiformes | Gobiidae | 22 | 86 | CSB-2/3, TAS, conserved |
| Psittaciformes | Psittacidae | 21 | 41 | CSB-2, conserved |

> **注意**: L3 仅对脊椎动物可行。昆虫纲 NCR 结构与脊椎动物根本不同，MEME de novo 无法产出有意义的 CSB/TAS 元件。L3 产出的 "conserved" 类型元件缺乏参考验证，置信度低。

---

## 项目简化后的层次

| Layer | 含义 | 科数 | 方法 |
|-------|------|------|------|
| L1 | 科内有参考物种 | 25科 | MEME → FIMO → MSA边界修正 → RNAfold验证 |
| L2 | 同目跨科HMM迁移 | 62科 | L1序列 → hmmbuild → nhmmer → 位置约束 |
| L3 | 完全无参考(探索) | 6科+ | 仅脊椎动物MEME de novo可行 |
