#!/usr/bin/env python3
"""
NCR 元件边界 MSA 修正模块
用法: 在 ncr_annotate_family.py 的 process_family 中调用

核心思路:
  参考物种的 CSB 元件在 MSA 中占据列 [C_start, C_end]
  = 该科所有物种该元件的权威边界
  目标物种的 MEME seed → MSA 列 → 替换为权威列 → 转回 NCR 坐标
"""

import os, re, subprocess
from collections import defaultdict


def run_cmd(cmd, timeout=300):
    env = os.environ.get('CONDA_DEFAULT_ENV', '')
    if env == 'ncr_meme':
        full_cmd = cmd
    else:
        full_cmd = f"mamba run -n ncr_meme {cmd}"
    return subprocess.run(full_cmd, shell=True, capture_output=True, text=True, timeout=timeout)


def run_mafft(fasta_path, out_dir):
    """运行 MAFFT 多序列比对"""
    aln_path = os.path.join(out_dir, f"{os.path.basename(fasta_path).replace('.fa', '')}_aln.fa")
    if os.path.exists(aln_path) and os.path.getsize(aln_path) > 0:
        return aln_path
    cmd = f"mafft --auto --quiet {fasta_path} > {aln_path}"
    result = run_cmd(cmd, timeout=600)
    if result.returncode != 0 or not os.path.exists(aln_path):
        return None
    return aln_path


def build_alignment_map(aln_path):
    """
    构建 MSA 列 ↔ NCR 位置的映射
    返回:
      aln_map:  {accession: [(msa_col, ncr_pos), ...]}
          ncr_pos 为 None 表示该列是 gap
      aln_length: MSA 总列数
    """
    aln_map = {}
    aln_length = 0
    try:
        with open(aln_path) as f:
            current_acc = None
            current_seq = []
            for line in f:
                line = line.strip()
                if line.startswith('>'):
                    if current_acc and current_seq:
                        full_seq = ''.join(current_seq)
                        mapping = []
                        ncr_pos = 0
                        for i, c in enumerate(full_seq):
                            if c != '-':
                                ncr_pos += 1
                                mapping.append((i, ncr_pos))
                            else:
                                mapping.append((i, None))
                        aln_map[current_acc] = mapping
                        aln_length = max(aln_length, len(mapping))
                    current_acc = line[1:].split()[0]
                    current_seq = []
                else:
                    current_seq.append(line)

            if current_acc and current_seq:
                full_seq = ''.join(current_seq)
                mapping = []
                ncr_pos = 0
                for i, c in enumerate(full_seq):
                    if c != '-':
                        ncr_pos += 1
                        mapping.append((i, ncr_pos))
                    else:
                        mapping.append((i, None))
                aln_map[current_acc] = mapping
                aln_length = max(aln_length, len(mapping))
    except Exception as e:
        print(f"    ⚠️ MSA parse error: {e}")
    return aln_map, aln_length


def ncr_to_msa_col(aln_map, acc, ncr_pos):
    """NCR 位置 → MSA 列号"""
    if acc not in aln_map:
        return None
    for msa_col, ncr in aln_map[acc]:
        if ncr == ncr_pos:
            return msa_col
    # 近似: 找最近的
    best = None
    for msa_col, ncr in aln_map[acc]:
        if ncr is not None:
            if best is None or abs(ncr - ncr_pos) < abs(aln_map[acc][best][1] - ncr_pos):
                best = msa_col
    return best


def msa_col_to_ncr(aln_map, acc, msa_col):
    """MSA 列号 → NCR 位置"""
    if acc not in aln_map:
        return None
    mapping = aln_map[acc]
    if 0 <= msa_col < len(mapping):
        return mapping[msa_col][1]
    return None


def get_ref_msa_columns(aln_map, ref_annotations, verbose=True):
    """
    从参考物种注释确定每种元件类型在 MSA 中的权威列范围
    保持原始参考元件类型（不合并 TAS/ETAS1/ETAS2）
    返回: {element_type: (msa_col_start, msa_col_end)}
    """
    elem_msa_ranges = defaultdict(list)

    for ref_ann in ref_annotations:
        acc = ref_ann['accession']
        etype = ref_ann['element_type']  # 保持原始类型
        if acc not in aln_map:
            continue

        col_start = ncr_to_msa_col(aln_map, acc, ref_ann['ncr_pos_start'])
        col_end = ncr_to_msa_col(aln_map, acc, ref_ann['ncr_pos_end'])

        if col_start is not None and col_end is not None:
            elem_msa_ranges[etype].append((col_start, col_end, acc))

    result = {}
    for etype, ranges in elem_msa_ranges.items():
        if not ranges:
            continue
        min_col = min(r[0] for r in ranges)
        max_col = max(r[1] for r in ranges)
        # 小元件加小 padding，大元件缩小 padding
        raw_width = max_col - min_col + 1
        padding = min(2, raw_width // 4)  # 最多 ±2
        result[etype] = (max(0, min_col - padding), max_col + padding)
        if verbose:
            print(f"    MSA ref columns {etype}: raw [{min_col}, {max_col}], "
                  f"padded+{padding} [{result[etype][0]}, {result[etype][1]}] "
                  f"(from {len(ranges)} ref: {[r[2][:15] for r in ranges]})")

    return result


def trim_by_conservation(aln_map, col_start, col_end, min_conservation=0.4):
    """
    保守度修剪: 从列范围两端向内收缩，遇到保守度不足的列就停止
    保守度 = 该列非 gap 物种数 / 总物种数

    返回修剪后的 (col_start, col_end)
    """
    n_species = len(aln_map)

    # 从左端修剪
    new_start = col_start
    for col in range(col_start, col_end + 1):
        non_gap = sum(1 for acc, mapping in aln_map.items()
                      if col < len(mapping) and mapping[col][1] is not None)
        cons = non_gap / n_species
        if cons >= min_conservation:
            new_start = col
            break

    # 从右端修剪
    new_end = col_end
    for col in range(col_end, col_start - 1, -1):
        non_gap = sum(1 for acc, mapping in aln_map.items()
                      if col < len(mapping) and mapping[col][1] is not None)
        cons = non_gap / n_species
        if cons >= min_conservation:
            new_end = col
            break

    return new_start, new_end


def refine_boundaries(fimo_hits, motif_to_element, ncr_records,
                      aln_map, ref_msa_cols):
    """
    用 MSA 修正元件边界

    fimo_hits: {acc: [{motif_id, ncr_start, ncr_end, ...}]}
    motif_to_element: {MEME-X: 'CSB-1'}
    ncr_records: {acc: {seq, ncr_start, ncr_end, ...}}
    aln_map: {acc: [(msa_col, ncr_pos)]}
    ref_msa_cols: {element_type: (msa_col_start, msa_col_end)}

    返回: refined_hits (same structure as fimo_hits)
    """
    refined = defaultdict(list)

    for acc, hits in fimo_hits.items():
        if acc not in ncr_records or acc not in aln_map:
            for h in hits:
                h['msa_refined'] = False
                refined[acc].append(h)
            continue

        for hit in hits:
            motif_id = hit['motif_id']
            if motif_id not in motif_to_element:
                hit['msa_refined'] = False
                refined[acc].append(hit)
                continue

            etype = motif_to_element[motif_id]
            if etype not in ref_msa_cols:
                hit['msa_refined'] = False
                refined[acc].append(hit)
                continue

            ref_start_col, ref_end_col = ref_msa_cols[etype]

            # 保守度修剪: 收紧列范围
            ref_start_col, ref_end_col = trim_by_conservation(
                aln_map, ref_start_col, ref_end_col)

            # MEME seed → MSA 列
            seed_s = ncr_to_msa_col(aln_map, acc, hit['ncr_start'])
            seed_e = ncr_to_msa_col(aln_map, acc, hit['ncr_end'])

            if seed_s is None or seed_e is None:
                hit['msa_refined'] = False
                refined[acc].append(hit)
                continue

            # 验证 MEME seed 是否在参考列范围内
            overlap = max(0, min(seed_e, ref_end_col) - max(seed_s, ref_start_col))
            seed_center = (seed_s + seed_e) // 2
            in_range = (ref_start_col <= seed_center <= ref_end_col)

            if overlap < 3 and not in_range:
                # MEME seed 不在参考范围 → 保留但标记
                new_hit = dict(hit)
                new_hit['msa_refined'] = False
                new_hit['msa_warning'] = 'seed_outside_ref_range'
                refined[acc].append(new_hit)
                continue

            # --- 核心: 用参考 MSA 列修正边界 ---
            new_start = msa_col_to_ncr(aln_map, acc, ref_start_col)
            new_end = msa_col_to_ncr(aln_map, acc, ref_end_col)

            # 处理 gap 情况: 参考列在目标物种中是 gap
            if new_start is None:
                for col in range(ref_start_col, -1, -1):
                    ncr = msa_col_to_ncr(aln_map, acc, col)
                    if ncr is not None:
                        new_start = ncr
                        break
            if new_end is None:
                aln_len = len(aln_map[acc])
                for col in range(ref_end_col, aln_len):
                    ncr = msa_col_to_ncr(aln_map, acc, col)
                    if ncr is not None:
                        new_end = ncr
                        break

            if new_start is None or new_end is None:
                new_hit = dict(hit)
                new_hit['msa_refined'] = False
                new_hit['msa_warning'] = 'boundary_is_gap'
                refined[acc].append(new_hit)
                continue

            # 提取修正后的序列
            ncr_seq = ncr_records[acc]['seq']
            try:
                new_seq = ncr_seq[new_start - 1:new_end]
            except IndexError:
                new_seq = hit['sequence']

            new_hit = dict(hit)
            new_hit.update({
                'ncr_start': new_start,
                'ncr_end': new_end,
                'sequence': new_seq,
                'msa_refined': True,
                'msa_col_range': f"{ref_start_col}-{ref_end_col}",
                'msa_seed_overlap': overlap,
                'ncr_start_before_msa': hit['ncr_start'],
                'ncr_end_before_msa': hit['ncr_end'],
            })
            refined[acc].append(new_hit)

    return refined


def extract_elements_from_msa(aln_map, ref_msa_cols, missing_types, ncr_records, ref_annotations):
    """
    MSA 直接提取: MEME 无法捕获的元件类型 (如 A-rich CSB-3)，
    直接从 MSA 参考列范围提取所有物种的对应序列。

    返回: {accession: [{motif_id, ncr_start, ncr_end, sequence, ...}]}
    """
    from collections import defaultdict
    result = defaultdict(list)

    for etype in missing_types:
        if etype not in ref_msa_cols:
            continue
        col_start, col_end = ref_msa_cols[etype]

        # 保守度修剪
        col_start, col_end = trim_by_conservation(aln_map, col_start, col_end)

        for acc in aln_map:
            if acc not in ncr_records:
                continue

            ncr_start = msa_col_to_ncr(aln_map, acc, col_start)
            ncr_end = msa_col_to_ncr(aln_map, acc, col_end)

            if ncr_start is None or ncr_end is None:
                # 处理 gap: 向两侧找非 gap 位置
                for col in range(col_start, -1, -1):
                    ncr = msa_col_to_ncr(aln_map, acc, col)
                    if ncr is not None:
                        ncr_start = ncr
                        break
                aln_len = len(aln_map[acc])
                for col in range(col_end, aln_len):
                    ncr = msa_col_to_ncr(aln_map, acc, col)
                    if ncr is not None:
                        ncr_end = ncr
                        break

            if ncr_start is None or ncr_end is None or ncr_end <= ncr_start:
                continue

            ncr_seq = ncr_records[acc].get('seq', '')
            motif_seq = ncr_seq[ncr_start - 1:ncr_end] if ncr_start <= len(ncr_seq) and ncr_end <= len(ncr_seq) else ''

            result[acc].append({
                'motif_id': f'MSA-DIRECT-{etype}',
                'ncr_start': ncr_start,
                'ncr_end': ncr_end,
                'strand': '+',
                'score': 0.0,
                'pvalue': 1.0,
                'qvalue': 1.0,
                'sequence': motif_seq,
                'msa_refined': True,
                'msa_direct': True,
                'msa_col_range': f'{col_start}-{col_end}',
            })

    return dict(result)


def learn_offset_from_reference(fimo_hits, motif_to_element, ref_annotations):
    """
    从参考物种学习 MEME→真实元件的边界偏移量。

    对每个参考物种的已知元件：
      找 FIMO 中与之重叠的 MEME 命中
      计算偏移: delta_start = ref_ncr_start - fimo_ncr_start
               delta_end   = ref_ncr_end   - fimo_ncr_end

    返回: {element_type: (median_delta_start, median_delta_end)}
    """
    offsets = defaultdict(list)  # element_type -> [(ds, de), ...]

    for ref in ref_annotations:
        acc = ref['accession']
        etype = ref['element_type']
        if acc not in fimo_hits: continue

        for hit in fimo_hits[acc]:
            motif_id = hit['motif_id']
            if motif_to_element.get(motif_id) != etype: continue

            overlap = max(0, min(hit['ncr_end'], ref['ncr_pos_end']) -
                             max(hit['ncr_start'], ref['ncr_pos_start']))
            if overlap < 5: continue

            ds = ref['ncr_pos_start'] - hit['ncr_start']
            de = ref['ncr_pos_end'] - hit['ncr_end']
            offsets[etype].append((ds, de, acc))

    result = {}
    for etype, vals in offsets.items():
        ds_list = [v[0] for v in vals]
        de_list = [v[1] for v in vals]
        # 用中位数，抗异常值
        import statistics
        result[etype] = (statistics.median(ds_list), statistics.median(de_list))

    return result, dict(offsets)


def apply_offset_refinement(fimo_hits, motif_to_element, offset_map, ncr_records):
    """
    将参考偏移应用到所有物种的 FIMO 命中。

    对每个命中: new_start = fimo_start + delta_start
               new_end   = fimo_end   + delta_end
    """
    for acc, hits in fimo_hits.items():
        for hit in hits:
            motif_id = hit['motif_id']
            etype = motif_to_element.get(motif_id)
            if etype is None or etype not in offset_map: continue

            ds, de = offset_map[etype]
            new_start = int(hit['ncr_start'] + ds)
            new_end = int(hit['ncr_end'] + de)

            # 边界检查
            ncr_len = len(ncr_records[acc]['seq']) if acc in ncr_records else 99999
            new_start = max(1, min(new_start, ncr_len))
            new_end = max(1, min(new_end, ncr_len))

            if new_end > new_start:
                hit['ncr_start_offset'] = hit.get('ncr_start', hit['ncr_start'])
                hit['ncr_end_offset'] = hit.get('ncr_end', hit['ncr_end'])
                hit['ncr_start'] = new_start
                hit['ncr_end'] = new_end
                hit['offset_refined'] = True
                hit['offset_delta'] = f"{ds:+.0f},{de:+.0f}"

    return fimo_hits


def msa_refinement_report(refined_hits):
    """MSA 修正统计报告"""
    total = 0
    refined_count = 0
    for acc, hits in refined_hits.items():
        for h in hits:
            total += 1
            if h.get('msa_refined'):
                refined_count += 1
    return {
        'total_hits': total,
        'refined': refined_count,
        'unchanged': total - refined_count,
        'refined_pct': round(refined_count / total * 100, 1) if total > 0 else 0,
    }
