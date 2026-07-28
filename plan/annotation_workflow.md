# L1 注释工作流详细说明

> 2025-07-17: GLAM2 尝试失败（每个物种产生 60+ 假阳性命中），MEME 流水线仍是唯一可靠方案。

## 总流程

```
ncr_annotate_family.py <family_name>

Step 1: 提取 NCR 序列 (三级回退检测)
Step 2: 加载参考注释 (解析 GFF3 sequence_feature, Note 内精确坐标优先)
Step 3: MEME 全NCR motif discovery
Step 3b: MEME NCR 3'段 CSB 域 motif discovery (补充低复杂度 CSB-3)
Step 4: FIMO 定位所有 motif
Step 5: 参考锚定 (投票: MEME motif ↔ CSB/TAS)
Step 5b: MSA 边界修正 (MAFFT + 参考列 + 保守度修剪)
Step 5c: RNAfold 结构验证 (TAS 茎环验证 + CSB 配对区检查)
Step 6: 生成注释 CSV + run_info.json
```

环境: `ncr_meme` | 脚本: `ncr_annotate_family.py`

## Step 1: NCR 序列提取

`get_ncr_info(acc)` — 三级回退:

1. **D_loop 特征** — GFF3 中直接标注的 D_loop
2. **misc_feature / sequence_feature / repeat_region** — 含 "non-coding", "NCR", "control region", "origin for replicat" 关键字
3. **基因间区分析** — 收集 gene/CDS/tRNA/rRNA → 排序 → 找最大 gap → 该 gap = NCR（支持环状基因组）

TAS 元件命名归一化: 按 NCR 5'→3' 位置统一编号 TAS1, TAS2, TAS3...

## Step 2: 参考注释加载

`load_reference_annotations(family)` — 从 GFF3 sequence_feature 行提取。

解析优先级:
1. **Note 内精确坐标** — `CSBI (14022..14045)` → 取 Note 内坐标
2. **feature 边界** — `sequence_feature 16035 16058 Note=CSB-1` → 取 feature 坐标
3. **大片段过滤** — feature >200bp 且无精确坐标 → 跳过（可能是整个 NCR 标注）

CSB 名称归一化: CSB1/CSB-I/CSBI → CSB-1

异常值过滤: ncr_pos 超出 NCR 长度的标注被丢弃

## Step 3 & 3b: MEME motif discovery

**全 NCR (Step 3)**: 捕获中央域 + TAS 域 + CSB 域 motif
**NCR 3'段 (Step 3b)**: 仅用后 40% NCR，聚焦 CSB-1/2/3 低复杂度元件

参数: `-dna -mod zoops -nmotifs 15-20 -minw 6 -maxw 30`

两轮 motif 合并后统一 FIMO 扫描。

## Step 4: FIMO 定位

输入: MEME motif PWM + 各物种 NCR 序列
输出: 每个 motif 在每个物种中的精确位置 (start, end, p-value, q-value)

阈值: q < 0.001

## Step 5: 参考锚定

`match_motifs_to_elements()` — 投票机制。

对每个参考物种的每个已知元件，找 FIMO hit 中重叠 ≥5bp 的 MEME motif → 投票。多个参考物种投票后多数决定。

输出: `{MEME-9: 'CSB-1', MEME-6: 'CSB-2', ...}`

## Step 5b: MSA 边界修正

`ncr_msa_refine.py`

```
MAFFT 比对科内所有 NCR
    ↓
构建列→NCR位置映射 (aln_map)
    ↓
参考物种元件 NCR 位置 → MSA 列 [C_start, C_end]
    ↓
trim_by_conservation(): 列范围两端遇到保守度<40%就停止
    ↓
refine_boundaries():
  MEME seed MSA 列 ∈ [C_start-5, C_end+5]? → 替换为权威列范围
  → 每个物种获得物种特异性的精确边界 (非统一 MEME 宽度)
```

## Step 5c: RNAfold 结构验证

`ncr_structure_validate.py`

### TAS 验证 (validate_tas)
```
局部窗口 ±50bp → RNAfold 折叠
  ├── 茎环覆盖 TAS 中心? → valid, 边界修正为茎环起止
  ├── TACAT...ATGTA 回文存在? → valid (0.6), 边界修正为回文起止
  └── 都不满足 → invalid (0.1-0.3)
```

### CSB 验证 (validate_csb)
```
元件区域在 dot-bracket 中:
  ├── . > 60% → valid (非配对区, 功能合理)
  ├── . 40-60% → valid (混合, score=0.5)
  └── . < 40% → invalid (在茎区, 可能假阳性)
```

结构修正的 TAS 边界**替代** MSA union 边界，每个物种独立。

## Step 6: 输出

### 每科产出

```
doc/annotations/{order}/{family}/
├── {family}_elements.csv       ← 注释结果 (30+列)
├── {family}_plot.png           ← 可视化 (参考物种红色置顶)
├── {family}_run_info.json      ← motif→元件映射 + 参数
├── {family}_ncr.fa             ← NCR 序列
├── {family}_ncr_aln.fa         ← MAFFT 比对
├── {family}_ncr_meme/          ← MEME 全NCR 输出
├── {family}_ncr_3prime_meme/   ← MEME NCR 3'段 输出
└── {family}_ncr_fimo/          ← FIMO 输出
```

### CSV 关键字段

| 类别 | 字段 | 说明 |
|------|------|------|
| 标识 | accession, species_name, family, order | |
| 注释 | element_type, start, end, motif_sequence | TAS边界可被结构修正 |
| FIMO | meme_motif_id, fimo_pvalue, fimo_qvalue | |
| MEME | meme_motif_consensus, meme_motif_evalue | |
| MSA | msa_refined, msa_col_range, ncr_start_before_msa | |
| 结构 | struct_valid, struct_score, struct_dG, struct_boundary_refined, struct_note | |
| 质控 | confidence, validation_method, needs_review | |
