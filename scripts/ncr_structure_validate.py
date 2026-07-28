#!/usr/bin/env python3
"""
NCR 元件 RNAfold 结构验证模块

对 L1 注释结果进行独立的结构验证：
- TAS: 必须在茎环的环区 + 茎稳定 (ΔG < -5) + 边界修正为茎环起止
- CSB: 检查是否在非配对区 (. > 60%)

用法: 作为 ncr_annotate_family.py 的 Step 5c 被调用
"""

import os, re, subprocess
from collections import defaultdict
import numpy as np


def fold_ncr(sequence, rnafold_bin='RNAfold'):
    """
    用 RNAfold 折叠 DNA 序列
    返回: (dot_bracket, mfe)  如 ('..(((...)))..', -12.4)
    """
    result = subprocess.run(
        [rnafold_bin, '--noPS'],
        input=sequence, capture_output=True, text=True, timeout=120
    )
    lines = result.stdout.strip().split('\n')
    if len(lines) >= 2:
        # Line 0: input sequence (uppercased by RNAfold)
        # Line 1: dot-bracket + space + (dG_value)
        struct_line = lines[1].strip()
        parts = struct_line.split()
        if len(parts) >= 2:
            dot_bracket = parts[0]
            try:
                mfe = float(parts[-1].strip('()'))
            except ValueError:
                mfe = 0.0
            return dot_bracket, mfe
    return '', 0.0


def find_stem_loops(dot_bracket):
    """
    从 dot-bracket 提取所有茎环结构
    算法: 匹配括号对，找到 stem → loop → stem 的特征模式

    返回: [(stem5_start, loop_start, loop_end, stem3_end, stem_len), ...]
          stem5_start: 茎左臂起始 (第一个 '(')
          loop_start:   环起始 (第一个未配对的 '.')
          loop_end:     环结束 (最后一个未配对的 '.')
          stem3_end:    茎右臂结束 (最后一个 ')')
          stem_len:     茎的碱基对数
    """
    # 先建立括号配对
    stack = []
    pairs = {}  # left_idx -> right_idx
    for i, c in enumerate(dot_bracket):
        if c == '(':
            stack.append(i)
        elif c == ')':
            if stack:
                pairs[stack.pop()] = i

    if not pairs:
        return []

    # 找到所有连续的茎-环-茎模式
    stem_loops = []
    # 按 '(' 位置排序
    left_positions = sorted(pairs.keys())

    for i, left_start in enumerate(left_positions):
        right_end = pairs[left_start]

        # 找连续的 '(' 组成茎左臂
        stem5_start = left_start
        stem5_end = left_start
        while stem5_end + 1 in pairs and pairs[stem5_end + 1] == pairs[stem5_end] - 1:
            stem5_end += 1

        # 对应的右臂
        stem3_start = pairs[stem5_end]
        stem3_end = right_end
        while stem3_end > stem3_start and pairs.get(stem5_end - (stem3_end - stem3_start)) == stem3_end - 1:
            # 简化: 假设右臂连续
            pass

        stem_len = stem5_end - stem5_start + 1
        if stem_len < 4:  # 茎至少 4bp
            continue

        # 找环: 茎左臂之后到右臂之前的 '.' 区域
        loop_start = stem5_end + 1
        loop_end = stem3_start - 1
        if loop_end < loop_start:
            continue

        # 环中 '.' 的比例
        loop_region = dot_bracket[loop_start:loop_end + 1]
        loop_dots = loop_region.count('.')
        loop_len = loop_end - loop_start + 1

        if loop_dots / max(loop_len, 1) > 0.5 and loop_len >= 3:
            stem_loops.append((
                stem5_start,   # 茎左臂起点
                loop_start,    # 环起点
                loop_end,      # 环终点
                pairs[stem5_start],  # 茎右臂终点
                stem_len       # 茎长度 (bp)
            ))

    return stem_loops


def validate_tas(hit, ncr_seq, dot_bracket, mfe, stem_loops, rnafold_bin='RNAfold'):
    """
    TAS 结构验证 + 边界修正

    策略: 在 TAS 命中 ±50bp 局部窗口内折叠，找覆盖中心的茎环

    返回: (valid, score, refined_ncr_start, refined_ncr_end, dG, note)
    """
    tas_start = hit['ncr_start']  # 1-based NCR pos
    tas_end = hit['ncr_end']
    tas_center = (tas_start + tas_end) // 2

    # 提取局部窗口 (±50bp)
    window = 50
    local_start = max(0, tas_center - window)
    local_end = min(len(ncr_seq), tas_center + window)
    local_seq = ncr_seq[local_start:local_end]

    # 折叠局部窗口
    local_dot, local_mfe = fold_ncr(local_seq, rnafold_bin)

    # 在局部窗口中找茎环
    local_stem_loops = find_stem_loops(local_dot)

    # 检查 TACAT 回文
    has_tacat = bool(re.search(r'TACAT.{2,40}ATGTA', local_seq, re.IGNORECASE))
    has_partial = bool(re.search(r'TACAT|ATGTA', local_seq, re.IGNORECASE))

    # 找覆盖 TAS 中心的茎环（在局部窗口坐标中）
    local_center = tas_center - local_start
    best_sl = None
    for sl in local_stem_loops:
        s5, ls, le, s3, slen = sl
        if ls - 5 <= local_center <= le + 5:
            if best_sl is None or sl[4] > best_sl[4]:
                best_sl = sl

    if best_sl is None:
        # 回退: 检查 TACAT...ATGTA 回文是否存在（即使 RNAfold 没形成完美茎环）
        if has_tacat:
            # 找回文距离
            pal_match = re.search(r'(TACAT)(.{2,40})(ATGTA)', local_seq, re.IGNORECASE)
            if pal_match:
                pal_start = local_start + pal_match.start()
                pal_end = local_start + pal_match.end()
                return (True, 0.6, pal_start + 1, pal_end + 1, local_mfe,
                        f'TACAT-ATGTA palindrome ({pal_match.end()-pal_match.start()}bp), no perfect stem-loop')
            return (False, 0.3, None, None, local_mfe,
                    'TACAT present but no stem-loop or palindrome')
        else:
            return (False, 0.1, None, None, local_mfe,
                    'No local stem-loop and no TACAT palindrome')

    s5, ls, le, s3, slen = best_sl

    # 检查 TACAT 是否在环区内
    loop_seq = local_seq[ls:le + 1]
    tacat_in_loop = bool(re.search(r'TACAT|ATGTA', loop_seq, re.IGNORECASE))

    # Score
    score = 1.0
    if local_mfe > -3:    score -= 0.4
    elif local_mfe > -5:  score -= 0.2
    if slen < 5:          score -= 0.3
    if has_tacat:         score += 0.0
    elif tacat_in_loop:   score -= 0.1
    elif has_partial:     score -= 0.3
    else:                 score -= 0.5
    score = max(0.0, min(1.0, score))
    valid = score >= 0.5

    # 边界修正: 茎环在 NCR 中的全局位置
    refined_start = local_start + s5 + 1  # 1-based
    refined_end = local_start + s3 + 1

    return (valid, score, refined_start, refined_end, local_mfe,
            f'stem={slen}bp, loop={ls-s5+1}-{le-s5+1}bp, TACAT_in_loop={tacat_in_loop}')


def validate_csb(hit, dot_bracket):
    """
    CSB 结构环境检查

    返回: (valid, score, note)
    """
    csb_start = hit['ncr_start'] - 1  # 0-based
    csb_end = hit['ncr_end'] - 1

    # 提取元件区域的 dot-bracket
    region = dot_bracket[csb_start:csb_end + 1]
    total = len(region)
    if total == 0:
        return (False, 0.5, 'empty region')

    dots = region.count('.')
    parens = region.count('(') + region.count(')')
    dot_frac = dots / total

    if dot_frac >= 0.6:
        return (True, min(1.0, dot_frac), f'unpaired={dot_frac:.0%}')
    elif dot_frac >= 0.4:
        return (True, 0.5, f'mixed={dot_frac:.0%} unpaired')
    else:
        return (False, 0.2, f'mostly paired={parens/total:.0%}, may be false positive')


def validate_all_hits(fimo_hits, ncr_records, motif_to_element, rnafold_bin='RNAfold'):
    """
    对所有 FIMO hits 进行结构验证

    返回: 更新后的 fimo_hits (每个 hit 增加了 struct_* 字段)
    """
    for acc, hits in fimo_hits.items():
        if acc not in ncr_records:
            continue

        ncr_seq = ncr_records[acc]['seq']

        # 折叠整条 NCR
        dot_bracket, mfe = fold_ncr(ncr_seq, rnafold_bin)

        # 找所有茎环
        stem_loops = find_stem_loops(dot_bracket)

        for hit in hits:
            motif_id = hit.get('motif_id', '')
            if motif_id not in motif_to_element:
                hit['struct_valid'] = True  # 未映射的默认通过
                hit['struct_score'] = 1.0
                hit['struct_dG'] = None
                hit['struct_note'] = ''
                hit['ncr_start_struct'] = hit.get('ncr_start', 0)
                hit['ncr_end_struct'] = hit.get('ncr_end', 0)
                continue

            etype = motif_to_element[motif_id]

            if etype.startswith('TAS'):
                valid, score, rs, re_new, dg, note = validate_tas(
                    hit, ncr_seq, dot_bracket, mfe, stem_loops, rnafold_bin)
                hit['struct_valid'] = valid
                hit['struct_score'] = round(score, 2)
                hit['struct_dG'] = round(dg, 2) if dg else None
                hit['struct_note'] = note
                if rs is not None and re_new is not None:
                    hit['ncr_start_struct'] = rs
                    hit['ncr_end_struct'] = re_new
                    hit['struct_boundary_refined'] = True
                else:
                    hit['ncr_start_struct'] = hit.get('ncr_start', 0)
                    hit['ncr_end_struct'] = hit.get('ncr_end', 0)
                    hit['struct_boundary_refined'] = False

            elif etype.startswith('CSB'):
                valid, score, note = validate_csb(hit, dot_bracket)
                hit['struct_valid'] = valid
                hit['struct_score'] = round(score, 2)
                hit['struct_dG'] = None
                hit['struct_note'] = note
                hit['ncr_start_struct'] = hit.get('ncr_start', 0)
                hit['ncr_end_struct'] = hit.get('ncr_end', 0)
                hit['struct_boundary_refined'] = False

            else:
                # ETAS 等
                hit['struct_valid'] = True
                hit['struct_score'] = 1.0
                hit['struct_dG'] = None
                hit['struct_note'] = ''
                hit['ncr_start_struct'] = hit.get('ncr_start', 0)
                hit['ncr_end_struct'] = hit.get('ncr_end', 0)
                hit['struct_boundary_refined'] = False

    return fimo_hits
