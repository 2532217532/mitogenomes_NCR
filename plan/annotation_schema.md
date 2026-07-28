# NCR 元件注释 Schema — 可追溯性设计

## 追溯链

每条注释记录的完整证据链：

```
基因组位置 (start, end)
  ← RNAfold 结构修正 (struct_dG, struct_boundary_refined) [TAS]
  ← MSA 列范围 (msa_col_range, msa_refined)
    ← FIMO 定位 (fimo_score, fimo_pvalue)
      ← MEME motif PWM (meme_motif_id, meme_motif_consensus, meme_motif_evalue)
        ← 参考物种锚定 (reference_overlap in run_info.json)
          ← NCBI GFF3 原始注释 (sequence_feature Note)
```

## CSV 字段定义

### 标识

| 字段 | 类型 | 说明 |
|------|------|------|
| `accession` | str | NCBI accession |
| `species_name` | str | 物种名 |
| `family` | str | 科 |
| `order` | str | 目 |
| `class` | str | 纲 |
| `phylum` | str | 门 |
| `genus` | str | 属 |

### 注释结果

| 字段 | 类型 | 说明 |
|------|------|------|
| `element_type` | str | CSB-1 / CSB-2 / CSB-3 / TAS1 / TAS2 / TAS3 / ETAS |
| `start` | int | 基因组起始位置 (1-based) |
| `end` | int | 基因组终止位置 (1-based) |
| `strand` | str | + |
| `motif_sequence` | str | 元件序列 |

### MEME 证据

| 字段 | 类型 | 说明 |
|------|------|------|
| `meme_motif_id` | str | MEME-9 或 CSB-MEME-3 |
| `meme_motif_consensus` | str | PWM 共识序列 |
| `meme_motif_evalue` | float | MEME 统计显著性 |
| `meme_run_id` | str | 运行标识 (family_timestamp) |
| `meme_params` | str | JSON: nmotifs, minw, maxw |

### FIMO 证据

| 字段 | 类型 | 说明 |
|------|------|------|
| `fimo_score` | float | FIMO 匹配分数 |
| `fimo_pvalue` | float | 统计显著性 |
| `fimo_qvalue` | float | 多重检验校正 |

### MSA 证据

| 字段 | 类型 | 说明 |
|------|------|------|
| `msa_refined` | bool | 是否被 MSA 修正 |
| `msa_col_range` | str | MSA 参考列范围 "748-793" |
| `ncr_start_before_msa` | int | MEME 原始 NCR 起始 |
| `ncr_end_before_msa` | int | MEME 原始 NCR 终止 |

### 结构验证 (RNAfold)

| 字段 | 类型 | 说明 |
|------|------|------|
| `struct_valid` | bool | 通过了结构验证 |
| `struct_score` | float | 结构支持度 (0.0-1.0) |
| `struct_dG` | float | 茎环 ΔG (kcal/mol)，仅 TAS |
| `struct_boundary_refined` | bool | TAS 边界被茎环/回文修正 |
| `struct_note` | str | 结构检查备注 |

### 质量控制

| 字段 | 类型 | 说明 |
|------|------|------|
| `confidence` | str | high / medium / low |
| `validation_method` | str | meme_reference_overlap |
| `needs_review` | bool | 是否需人工复核 |
| `review_reason` | str | 复核原因 |
| `notes` | str | 备注 |

## 置信度判定

| 条件 | 置信度 |
|------|--------|
| FIMO q<1e-4 + 参考重叠>10bp + ≥2 参考物种一致 + struct_valid | **high** |
| FIMO q<0.01 + 参考重叠>5bp + ≥1 参考物种一致 | **medium** |
| FIMO q<0.05, 无参考重叠或位置不匹配 | **low** |
| needs_review=True | 需人工 |

## TAS 命名规范

按 NCR 5'→3' 位置编号: TAS1, TAS2, TAS3...
参考注释中的 ETAS1, ETAS2, TAS 按基因组位置排序后重编号。
