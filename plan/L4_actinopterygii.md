# L4: 辐鳍鱼纲 motif 扫描注释

## 文献依据

Satoh et al. / Iwasaki et al. (MitoFish/MitoAnnotator), 其他辐鳍鱼 CR 结构研究。

针对辐鳍鱼纲 (Actinopterygii/Actinopteri) NCR 元件有已知共识 motif：

| 元件 | Motif 模式 | 位置 |
|------|-----------|------|
| **TAS** | `ATGN(8-9)CAT` 或 `ATGN(8-9)TAT` | NCR 5' 端 |
| **CSB-D** | `TTC(11)T` 或 `TTA(11)CTC` | 中央域 |
| **CSB-1 (CSB-I)** | `ATA(15)ATA` | CSB 域 |
| **CSB-2 (CSB-II)** | `AAACCCC NNNN CCCCC` | CSB 域 |
| **CSB-3 (CSB-III)** | `AAACCCCC` | CSB 域, CSB-2 下游 ~50bp |
| **T-homopolymer** | `TTTTTT` | — |
| **Teleost conserved** | `GCGGG` | 3' 端 |
| **OL (L-strand origin)** | Mfold 二级结构预测 | — |

## 覆盖范围

| 类群 | 物种数 | 科数 | 说明 |
|------|--------|------|------|
| L1 辐鳍鱼 (已有参考) | 149 | 3 | Cypriniformes, Pleuronectiformes, Anabantiformes |
| **L4 辐鳍鱼 (motif扫描)** | **2,692** | **347** | 其余 64 个 order |
| 非辐鳍鱼 | 15,218 | 2,462 | 不在 L4 范围内 |
| **合计** | **18,059** | **2,812** | |

### L4 最大目标目

| Order | 物种数 | NCR 已知 |
|-------|--------|---------|
| Perciformes | 425 | 299 |
| Siluriformes | 208 | 160 |
| Gobiiformes | 171 | 143 |
| Tetraodontiformes | 137 | 124 |
| Cichliformes | 114 | 100 |
| Scombriformes | 109 | 91 |
| Clupeiformes | 106 | 99 |
| Anguilliformes | 99 | 86 |
| Syngnathiformes | 92 | 80 |
| Cyprinodontiformes | 86 | 43 |

## 方法

与 L1 的 MEME de novo 不同，L4 用文献共识 motif 做 regex 扫描：

```
对每个辐鳍鱼物种 NCR:
  1. 扫描 TAS:  regex ATGN{8,9}CAT 或 ATGN{8,9}TAT → 限制前30% NCR
  2. 扫描 CSB-2: regex AAACCCC.{4}CCCCC → 限制后50% NCR
  3. 扫描 CSB-3: regex AAACCCCC → 限制 CSB-2 下游 30-80bp
  4. 扫描 CSB-1: regex ATA.{15}ATA → 限制 CSB-2 上游 80-150bp
  5. 扫描 GCGGG: 限制后10% NCR
  6. RNAfold 验证 TAS 候选（茎环 + 回文）
```

### 与 L1 的关系

- **L1 已覆盖的 3 个 fish order**: 不重复处理（L1 的 MEME+MSA 注释更精确）
- **L4 可作为 L1 fish 的补充**: CSB-D, GCGGG, T-homopolymer 是 L1 没注释的元件类型
- **置信度**: L4 motif 扫描 < L1 MEME 锚定，标记为中/低置信度

## 元件命名

| L4 元件 | CSV element_type | 说明 |
|---------|-----------------|------|
| TAS | TAS | |
| CSB-1 | CSB-1 | 也称 CSB-I |
| CSB-2 | CSB-2 | 也称 CSB-II |
| CSB-3 | CSB-3 | 也称 CSB-III |
| CSB-D | CSB-D | 中央域元件，仅鱼类 |
| Teleost conserved | teleost_GCGGG | 鱼类特有 |
| T-homopolymer | T-homopolymer | |

## 实现

新建 `scripts/ncr_annotate_l4_fish.py`：

1. 加载所有辐鳍鱼纲物种（过滤掉 L1 已处理的 3 个 order）
2. 按科分组，对每个物种的 NCR 序列扫描 motif
3. 应用位置约束
4. RNAfold 验证 TAS
5. 输出到 `doc/annotations/{order}/{family}/{family}_elements_l4.csv`

## 验证

先在 Cypriniformes (L1 已完成) 上对比 L4 motif 扫描 vs L1 MEME 注释，评估：

- L4 TAS vs L1 TAS: 重叠率
- L4 CSB-2 vs L1 CSB-2: 重叠率
- 分析差异原因（假阳性 vs 假阴性）
