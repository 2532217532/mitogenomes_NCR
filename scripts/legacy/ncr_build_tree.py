#!/usr/bin/env python3
"""
L4 系统发育树构建

从 GenBank 提取 13 个 PCG + 2 个 rRNA → 翻译比对 → 回译 → 串联 → IQ-TREE

用法:
  mamba run -n ncr_meme python ncr_build_tree.py Muridae
  mamba run -n ncr_meme python ncr_build_tree.py --all-l4
"""

import os, re, sys, subprocess
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, os.path.dirname(__file__))

# ===================== 配置 =====================
GB_DIR         = "/home/zengjl/data/mitogenomes/genbank_no_annot"
DETAIL_CSV     = "/home/zengjl/WorkSpace/NCR_research/doc/statistics/ncr_species_detail.csv"
TREE_BASE      = "/home/zengjl/WorkSpace/NCR_research/tree"
MAFFT_BIN      = "mafft"
IQTREE_BIN     = "/home/zengjl/miniforge3/envs/bio_env/bin/iqtree"
CONDA_ENV      = "ncr_meme"

# 13 PCGs (standard vertebrate mitochondrial)
PCG_GENES = ['ND1', 'ND2', 'COX1', 'COX2', 'ATP8', 'ATP6', 'COX3',
             'ND3', 'ND4L', 'ND4', 'ND5', 'ND6', 'CYTB']
# 2 rRNAs
RRNA_GENES = ['12S', '16S']

# GenBank gene name → standard name
GENE_ALIASES = {
    'NADH dehydrogenase subunit 1': 'ND1', 'NADH dehydrogenase subunit 2': 'ND2',
    'cytochrome c oxidase subunit I': 'COX1', 'cytochrome c oxidase subunit 1': 'COX1',
    'cytochrome c oxidase subunit II': 'COX2', 'cytochrome c oxidase subunit 2': 'COX2',
    'ATP synthase F0 subunit 8': 'ATP8', 'ATP synthase F0 subunit 6': 'ATP6',
    'cytochrome c oxidase subunit III': 'COX3', 'cytochrome c oxidase subunit 3': 'COX3',
    'NADH dehydrogenase subunit 3': 'ND3', 'NADH dehydrogenase subunit 4L': 'ND4L',
    'NADH dehydrogenase subunit 4': 'ND4', 'NADH dehydrogenase subunit 5': 'ND5',
    'NADH dehydrogenase subunit 6': 'ND6', 'cytochrome b': 'CYTB',
    '12S ribosomal RNA': '12S', 's-rRNA': '12S', 'small subunit ribosomal RNA': '12S',
    '16S ribosomal RNA': '16S', 'l-rRNA': '16S', 'large subunit ribosomal RNA': '16S',
}


def run_cmd(cmd, timeout=300):
    full = f"mamba run -n {CONDA_ENV} {cmd}"
    return subprocess.run(full, shell=True, capture_output=True, text=True, timeout=timeout)


def run_cmd_bioenv(cmd, timeout=600):
    """Run command in bio_env (for IQ-TREE)"""
    full = f"mamba run -n bio_env {cmd}"
    return subprocess.run(full, shell=True, capture_output=True, text=True, timeout=timeout)


# ===================== Gene Extraction =====================

def extract_genes_from_gb(acc):
    """从 GenBank file 提取基因序列"""
    gb_file = os.path.join(GB_DIR, f"{acc}.gb")
    if not os.path.exists(gb_file):
        return {}

    # Parse GenBank
    genes = {}
    current_gene = None
    current_seq = []
    in_features = False
    in_origin = False
    full_seq = None
    transl_table = 2  # default vertebrate mitochondrial

    with open(gb_file, errors='ignore') as f:
        for line in f:
            # Get full sequence
            if line.startswith('ORIGIN'):
                in_origin = True
                continue
            if in_origin:
                if line.startswith('//'):
                    full_seq = ''.join(current_seq).upper()
                    break
                parts = line.strip().split()
                current_seq.extend(parts[1:])  # skip line number

            # Parse FEATURES
            if line.startswith('FEATURES'):
                in_features = True
                continue
            if not in_features or in_origin:
                continue

            # Feature line
            if line.startswith('     gene') or line.startswith('     CDS') or line.startswith('     rRNA'):
                feat_type = 'CDS' if 'CDS' in line else 'rRNA' if 'rRNA' in line else 'gene'
                # Get location
                loc_match = re.search(r'(\d+)\.\.(\d+)', line)
                if loc_match:
                    current_gene = {
                        'type': feat_type,
                        'start': int(loc_match.group(1)),
                        'end': int(loc_match.group(2)),
                        'product': '',
                        'gene_name': '',
                    }
                elif 'complement' in line:
                    loc_match = re.search(r'complement\((\d+)\.\.(\d+)\)', line)
                    if loc_match:
                        current_gene = {
                            'type': feat_type,
                            'start': int(loc_match.group(1)),
                            'end': int(loc_match.group(2)),
                            'complement': True,
                            'product': '',
                            'gene_name': '',
                        }

            # Qualifiers
            if current_gene:
                # /gene=
                m = re.search(r'/gene="([^"]+)"', line)
                if m: current_gene['gene_name'] = m.group(1)
                # /product=
                m = re.search(r'/product="([^"]+)"', line)
                if m: current_gene['product'] = m.group(1)
                # /transl_table=
                m = re.search(r'/transl_table=(\d+)', line)
                if m: transl_table = int(m.group(1))

                # End of feature: save if we have both type and product
                if current_gene['type'] in ('CDS', 'rRNA') and current_gene['product']:
                    # Identify gene
                    gname = GENE_ALIASES.get(current_gene['product'])
                    if not gname:
                        gname = GENE_ALIASES.get(current_gene['gene_name'])
                    if gname and gname in PCG_GENES + RRNA_GENES:
                        genes[gname] = current_gene
                    current_gene = None

    if full_seq is None:
        return {}

    # Extract sequences
    result = {}
    for gname, ginfo in genes.items():
        s, e = ginfo['start'] - 1, ginfo['end']
        seq = full_seq[s:e]
        if ginfo.get('complement'):
            # Reverse complement
            comp = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'N': 'N'}
            seq = ''.join(comp.get(c, c) for c in reversed(seq))
        result[gname] = seq

    result['_transl_table'] = transl_table
    return result


def extract_family_genes(family, max_species=40):
    """提取科内所有物种的基因"""
    import pandas as pd
    detail = pd.read_csv(DETAIL_CSV)
    sp = detail[detail['family'] == family]
    # Take up to max_species
    accessions = sp['accession'].tolist()[:max_species]

    gene_seqs = defaultdict(dict)  # gene → {acc: seq}
    for acc in accessions:
        genes = extract_genes_from_gb(acc)
        for gname, seq in genes.items():
            if gname.startswith('_'): continue
            gene_seqs[gname][acc] = seq

    return gene_seqs, accessions


# ===================== Alignment =====================

GENETIC_CODE = {
    'Vertebrate': 2,
    'Invertebrate': 5,
}

def translate(seq, code=2):
    """简单翻译 (不需要 Biopython)"""
    codons = {'ATA': 'M', 'ATC': 'I', 'ATT': 'I', 'ATG': 'M',
              'ACA': 'T', 'ACC': 'T', 'ACG': 'T', 'ACT': 'T',
              'AAC': 'N', 'AAT': 'N', 'AAA': 'K', 'AAG': 'K',
              'AGC': 'S', 'AGT': 'S', 'AGA': '*', 'AGG': '*',  # vertebrate stop
              'CTA': 'L', 'CTC': 'L', 'CTG': 'L', 'CTT': 'L', 'TTA': 'L', 'TTG': 'L',
              'CCA': 'P', 'CCC': 'P', 'CCG': 'P', 'CCT': 'P',
              'CAC': 'H', 'CAT': 'H', 'CAA': 'Q', 'CAG': 'Q',
              'CGA': 'R', 'CGC': 'R', 'CGG': 'R', 'CGT': 'R',
              'GTA': 'V', 'GTC': 'V', 'GTG': 'V', 'GTT': 'V',
              'GCA': 'A', 'GCC': 'A', 'GCG': 'A', 'GCT': 'A',
              'GAC': 'D', 'GAT': 'D', 'GAA': 'E', 'GAG': 'E',
              'GGA': 'G', 'GGC': 'G', 'GGG': 'G', 'GGT': 'G',
              'TCA': 'S', 'TCC': 'S', 'TCG': 'S', 'TCT': 'S',
              'TGC': 'C', 'TGT': 'C', 'TGA': 'W', 'TGG': 'W',
              'TTC': 'F', 'TTT': 'F', 'TAC': 'Y', 'TAT': 'Y',
              'TAA': '*', 'TAG': '*', 'TGA': '*'}  # TGA = Trp in vertebrate mito
    # Vertebrate mito: TGA = W, not stop
    if code == 2:
        codons['TGA'] = 'W'
    prot = []
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i+3]
        aa = codons.get(codon, 'X')
        prot.append(aa)
    return ''.join(prot)


def back_translate(prot_aln_seq, nuc_seq):
    """从蛋白质比对回译核苷酸"""
    nuc_aln = []
    nuc_pos = 0
    for aa in prot_aln_seq:
        if aa == '-':
            nuc_aln.append('---')
        else:
            if nuc_pos + 3 <= len(nuc_seq):
                nuc_aln.append(nuc_seq[nuc_pos:nuc_pos+3])
                nuc_pos += 3
            else:
                nuc_aln.append('---')
    return ''.join(nuc_aln)


def align_pcg(gene_name, seqs_dict, tmp_dir):
    """翻译→蛋白质比对→回译"""
    # Write nucleotide fasta
    nuc_fa = os.path.join(tmp_dir, f'{gene_name}.fa')
    with open(nuc_fa, 'w') as f:
        for acc, seq in seqs_dict.items():
            f.write(f'>{acc}\n{seq}\n')

    # Translate
    prot_fa = os.path.join(tmp_dir, f'{gene_name}_prot.fa')
    with open(prot_fa, 'w') as f:
        for acc, seq in seqs_dict.items():
            prot = translate(seq, code=2)  # vertebrate mitochondrial
            f.write(f'>{acc}\n{prot}\n')

    # Align protein with MAFFT
    prot_aln = os.path.join(tmp_dir, f'{gene_name}_prot_aln.fa')
    r = run_cmd(f"{MAFFT_BIN} --auto --quiet {prot_fa} > {prot_aln}", timeout=120)
    if r.returncode != 0:
        return None

    # Read protein alignment
    prot_aln_seqs = {}
    with open(prot_aln) as f:
        cur = None; cs = []
        for line in f:
            if line.startswith('>'):
                if cur: prot_aln_seqs[cur] = ''.join(cs)
                cur = line[1:].strip().split()[0]; cs = []
            else: cs.append(line.strip())
        if cur: prot_aln_seqs[cur] = ''.join(cs)

    # Back-translate
    nuc_aln_fa = os.path.join(tmp_dir, f'{gene_name}_aln.fa')
    with open(nuc_aln_fa, 'w') as f:
        for acc in seqs_dict:
            if acc in prot_aln_seqs and acc in seqs_dict:
                bt = back_translate(prot_aln_seqs[acc], seqs_dict[acc])
                f.write(f'>{acc}\n{bt}\n')

    return nuc_aln_fa


def align_rrna(gene_name, seqs_dict, tmp_dir):
    """MAFFT Q-INS-i 比对 rRNA"""
    fa = os.path.join(tmp_dir, f'{gene_name}.fa')
    with open(fa, 'w') as f:
        for acc, seq in seqs_dict.items():
            f.write(f'>{acc}\n{seq}\n')

    aln = os.path.join(tmp_dir, f'{gene_name}_aln.fa')
    # Try Q-INS-i first, fall back to --auto
    r = run_cmd(f"{MAFFT_BIN} --auto --quiet {fa} > {aln}", timeout=120)
    if r.returncode != 0:
        return None
    return aln


# ===================== Concatenate + IQ-TREE =====================

def concatenate_alignments(aln_files, out_path):
    """串联多个基因的比对"""
    # Load all alignments
    alns = {}
    gene_names = []
    aln_lengths = []
    for gname, aln_path in aln_files.items():
        if aln_path is None or not os.path.exists(aln_path):
            continue
        gene_names.append(gname)
        seqs = {}
        with open(aln_path) as f:
            cur = None; cs = []
            for line in f:
                if line.startswith('>'):
                    if cur: seqs[cur] = ''.join(cs)
                    cur = line[1:].strip().split()[0]; cs = []
                else: cs.append(line.strip())
            if cur: seqs[cur] = ''.join(cs)
        alns[gname] = seqs
        aln_lengths.append(len(list(seqs.values())[0]) if seqs else 0)

    # Collect all accessions
    all_accs = set()
    for seqs in alns.values():
        all_accs.update(seqs.keys())

    # Write concatenated alignment
    partition_info = []
    col_start = 1
    with open(out_path, 'w') as f:
        for acc in sorted(all_accs):
            concat_seq = []
            for gname in gene_names:
                if acc in alns[gname]:
                    concat_seq.append(alns[gname][acc])
                else:
                    concat_seq.append('?' * aln_lengths[gene_names.index(gname)])
            f.write(f'>{acc}\n{"".join(concat_seq)}\n')

    return gene_names, aln_lengths


def write_partition_file(gene_names, aln_lengths, out_path):
    """写入 IQ-TREE 分区文件"""
    # Each PCG: 3 codon position partitions
    # Each rRNA: 1 partition
    lines = []
    col = 1
    for gname, length in zip(gene_names, aln_lengths):
        if gname in RRNA_GENES:
            lines.append(f"DNA, {gname} = {col}-{col+length-1}")
        else:
            for pos in range(3):
                lines.append(f"DNA, {gname}_pos{pos+1} = {col+pos}-{col+length-1}\\3")
        col += length

    with open(out_path, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    return out_path


def build_family_tree(family):
    """为一个科构建系统发育树"""
    print(f"\n{'='*50}\nBuilding tree: {family}\n{'='*50}")

    import pandas as pd
    detail = pd.read_csv(DETAIL_CSV)
    order = str(detail[detail['family']==family]['order'].iloc[0]).replace(' ', '_')
    out_dir = os.path.join(TREE_BASE, order, family)
    tmp_dir = os.path.join(out_dir, 'tmp')
    genes_dir = os.path.join(out_dir, 'genes')
    os.makedirs(tmp_dir, exist_ok=True)
    os.makedirs(genes_dir, exist_ok=True)

    # Step 1: Extract genes
    print("  Extracting genes...")
    gene_seqs, accessions = extract_family_genes(family)
    print(f"    {len(accessions)} species")

    genes_found = [g for g in PCG_GENES + RRNA_GENES if g in gene_seqs and len(gene_seqs[g]) >= 3]
    print(f"    Genes found: {genes_found}")

    if len(genes_found) < 5:
        print(f"  ⚠️ Too few genes ({len(genes_found)}), skip")
        return None

    # Step 2: Align each gene
    print("  Aligning genes...")
    aln_files = {}
    for gname in genes_found:
        seqs = gene_seqs[gname]
        # Save raw sequences
        raw_fa = os.path.join(genes_dir, f'{gname}.fa')
        with open(raw_fa, 'w') as f:
            for acc, seq in seqs.items():
                f.write(f'>{acc}\n{seq}\n')

        if gname in RRNA_GENES:
            aln = align_rrna(gname, seqs, tmp_dir)
        else:
            aln = align_pcg(gname, seqs, tmp_dir)

        if aln:
            # Copy to genes dir
            aln_final = os.path.join(genes_dir, f'{gname}_aln.fa')
            import shutil
            shutil.copy(aln, aln_final)
            aln_files[gname] = aln_final
            print(f"    ✓ {gname}: {len(seqs)} seqs")

    # Step 3: Concatenate
    print("  Concatenating...")
    combined = os.path.join(out_dir, f'{family}_combined_aln.fa')
    gene_names, aln_lengths = concatenate_alignments(aln_files, combined)
    print(f"    {sum(aln_lengths)} bp total")

    # Step 4: Partition file
    part_file = os.path.join(out_dir, f'{family}_partition.txt')
    write_partition_file(gene_names, aln_lengths, part_file)

    # Step 5: IQ-TREE
    print("  Running IQ-TREE...")
    cmd = (f"{IQTREE_BIN} -s {combined} -p {part_file} "
           f"-m MFP+MERGE -B 1000 --bnni -T 80 --prefix {out_dir}/{family}")
    r = run_cmd_bioenv(cmd, timeout=3600)
    if r.returncode == 0:
        treefile = f'{out_dir}/{family}.treefile'
        if os.path.exists(treefile):
            print(f"    ✓ Tree: {treefile}")
            return out_dir

    print(f"  ⚠️ IQ-TREE failed: {r.stderr[-200:] if r.stderr else 'unknown'}")
    return None


if __name__ == '__main__':
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument('family', nargs='?')
    p.add_argument('--all-l4', action='store_true')
    args = p.parse_args()

    os.makedirs(TREE_BASE, exist_ok=True)
    import pandas as pd
    detail = pd.read_csv(DETAIL_CSV)

    if args.family:
        build_family_tree(args.family)
    elif args.all_l4:
        # L4 = L1 families with >=10 species
        l1_fams = detail[detail['ncr_status']=='detailed']['family'].unique()
        for fam in sorted(l1_fams):
            n = len(detail[detail['family']==fam])
            if n >= 10:
                try:
                    build_family_tree(fam)
                except Exception as e:
                    print(f"  ❌ {fam}: {e}")
