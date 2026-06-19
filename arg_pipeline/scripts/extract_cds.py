#!/usr/bin/env python3
"""
extract_cds.py — Extract spliced CDS from Miniprot GFF3 output and translate
to protein, for an arbitrary set of samples and species.

Usage:
    python3 extract_cds.py \
        --fasta-dir   <dir with sample assemblies>      \
        --gff-dir     <dir with <sample>_miniprot.gff>  \
        --species-map <TSV: sample<TAB>species>          \
        --out-dir     <dir to write <gene>_proteins.faa> \
        [--bedtools   <path to bedtools binary>]

For each sample's Miniprot GFF3, picks the best-ranked alignment per gene
(lowest Miniprot Rank, ties broken by alignment score), stitches the CDS
exons together respecting strand, translates with the standard genetic code
(stopping at the first stop codon), and writes one multi-FASTA per gene
family across all samples. Headers are ">SAMPLE|GENE|SPECIES". Proteins
shorter than MIN_PROT_LEN are skipped (usually partial/failed alignments).

This is a generalized version of the extraction logic used in the batch2
ARG pipeline — same algorithm, but species and sample list now come from
files instead of being hardcoded.
"""
import argparse
import glob
import os
import subprocess
from collections import defaultdict

MIN_PROT_LEN = 50

CODON_TABLE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L', 'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M', 'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S', 'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T', 'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*', 'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K', 'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W', 'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R', 'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}


def translate(seq):
    seq = seq.upper()
    prot = []
    for i in range(0, len(seq) - 2, 3):
        aa = CODON_TABLE.get(seq[i:i + 3], 'X')
        if aa == '*':
            break
        prot.append(aa)
    return ''.join(prot)


def fetch_seq(bedtools, fasta, chrom, start, end, strand):
    bed = f"{chrom}\t{start - 1}\t{end}\t.\t0\t{strand}"
    cmd = [bedtools, "getfasta", "-fi", fasta, "-bed", "/dev/stdin", "-s"]
    r = subprocess.run(cmd, input=bed, capture_output=True, text=True)
    lines = [l for l in r.stdout.strip().split('\n') if not l.startswith('>')]
    return ''.join(lines).upper()


def find_fasta(fasta_dir, sample):
    for ext in ('.fa', '.fasta', '.fna'):
        p = os.path.join(fasta_dir, sample + ext)
        if os.path.exists(p):
            return p
    for p in glob.glob(os.path.join(fasta_dir, sample + "*")):
        if p.endswith(('.fa', '.fasta', '.fna')):
            return p
    return None


def load_species_map(path):
    species = {}
    with open(path) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                species[parts[0]] = parts[1]
    return species


def load_ref_proteins(faa_path):
    """Parse ARG_all_proteins.faa and return {gene: sequence} for the first
    sequence per gene. Header format: >GENE|DrugClass|Organism (pipe-delimited).
    Returned sequences are prepended as >REF|GENE entries so annotate_mutations.py
    can find the wildtype reference in each per-gene alignment FASTA."""
    refs = {}
    current_gene, current_seq = None, []
    with open(faa_path) as f:
        for line in f:
            line = line.rstrip()
            if line.startswith(">"):
                if current_gene and current_gene not in refs:
                    refs[current_gene] = "".join(current_seq)
                current_gene = line[1:].split("|")[0]
                current_seq = []
            else:
                current_seq.append(line)
    if current_gene and current_gene not in refs:
        refs[current_gene] = "".join(current_seq)
    print(f"Loaded {len(refs)} reference sequences from {faa_path}")
    return refs


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta-dir", required=True)
    ap.add_argument("--gff-dir", required=True)
    ap.add_argument("--species-map", required=True, help="TSV: sample<TAB>species")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--bedtools", default="bedtools")
    ap.add_argument("--ref-proteins", default=None,
                    help="ARG_all_proteins.faa — if supplied, prepends >REF|GENE "
                         "to each per-gene FASTA so annotate_mutations.py can "
                         "find the wildtype reference.")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    species_map = load_species_map(args.species_map)
    ref_proteins = load_ref_proteins(args.ref_proteins) if args.ref_proteins else {}
    if not ref_proteins:
        print("WARNING: --ref-proteins not supplied — REF sequences will NOT be "
              "prepended. annotate_mutations.py will report 0 mutations.")

    gff_files = sorted(glob.glob(os.path.join(args.gff_dir, "*_miniprot.gff")))
    samples = [os.path.basename(g).replace("_miniprot.gff", "") for g in gff_files]

    print(f"Discovered {len(samples)} samples from GFF files")
    print(f"\n{'Sample':<20} {'Species'}")
    print("-" * 55)
    for s in samples:
        print(f"  {s:<20} {species_map.get(s, 'Unknown_sp')}")

    fasta_by_sample = {s: find_fasta(args.fasta_dir, s) for s in samples}
    cds_data = defaultdict(list)

    for sample in samples:
        gff = os.path.join(args.gff_dir, f"{sample}_miniprot.gff")
        if fasta_by_sample.get(sample) is None:
            print(f"\n[SKIP] No FASTA found for sample '{sample}' in {args.fasta_dir}")
            continue

        mrna_info = {}
        with open(gff) as f:
            for line in f:
                if line.startswith('#'):
                    continue
                cols = line.rstrip("\n").split('\t')
                if len(cols) < 9 or cols[2] != 'mRNA':
                    continue
                attrs = dict(x.split('=', 1) for x in cols[8].split(';') if '=' in x)
                mrna_id = attrs.get('ID', '')
                rank = int(attrs.get('Rank', 99))
                target = attrs.get('Target', '')
                gene = target.split('|')[0] if target else ''
                score = int(cols[5]) if cols[5].lstrip('-').isdigit() else 0
                if gene and mrna_id:
                    mrna_info[mrna_id] = (gene, rank, score)

        best = {}
        for mid, (gene, rank, score) in mrna_info.items():
            if gene not in best or rank < best[gene][1] or (rank == best[gene][1] and score > best[gene][2]):
                best[gene] = (mid, rank, score)
        best_ids = {v[0]: gene for gene, v in best.items()}

        with open(gff) as f:
            for line in f:
                if line.startswith('#'):
                    continue
                cols = line.rstrip("\n").split('\t')
                if len(cols) < 9 or cols[2] != 'CDS':
                    continue
                attrs = dict(x.split('=', 1) for x in cols[8].split(';') if '=' in x)
                parent = attrs.get('Parent', '')
                if parent not in best_ids:
                    continue
                gene = best_ids[parent]
                cds_data[(gene, sample)].append((cols[0], int(cols[3]), int(cols[4]), cols[6]))

    print(f"\n\n{'Gene':<25} {'Sample':<20} {'Species':<28} {'Exons':>6} {'AAs':>6}  Notes")
    print("-" * 95)

    gene_seqs = defaultdict(list)
    ok_count, skip_count = 0, 0

    for (gene, sample), cds_list in sorted(cds_data.items()):
        if not cds_list:
            continue
        fasta = fasta_by_sample.get(sample)
        if fasta is None:
            continue

        sp = species_map.get(sample, "Unknown_sp")
        strand = cds_list[0][3]
        cds_sorted = sorted(cds_list, key=lambda x: x[1], reverse=(strand == '-'))

        spliced = ''.join(fetch_seq(args.bedtools, fasta, ch, st, en, s) for ch, st, en, s in cds_sorted)
        prot = translate(spliced)
        notes = 'TOO SHORT — skipped' if len(prot) < MIN_PROT_LEN else ''

        print(f"  {gene:<25} {sample:<20} {sp:<28} {len(cds_list):>6} {len(prot):>6}  {notes}")

        if len(prot) >= MIN_PROT_LEN:
            gene_seqs[gene].append((f">{sample}|{gene}|{sp}", prot))
            ok_count += 1
        else:
            skip_count += 1

    print(f"\nExtracted: {ok_count} OK, {skip_count} too short/skipped")
    print("\nWriting protein FASTAs...")

    for gene in sorted(gene_seqs.keys()):
        outfile = os.path.join(args.out_dir, f"{gene}_proteins.faa")
        with open(outfile, 'w') as f:
            # Prepend REF sequence first so annotate_mutations.py can find it
            if gene in ref_proteins:
                f.write(f">REF|{gene}\n")
                ref_seq = ref_proteins[gene]
                for i in range(0, len(ref_seq), 60):
                    f.write(ref_seq[i:i + 60] + '\n')
            else:
                print(f"  WARNING: no REF sequence found for {gene} in ref_proteins.faa")
            for header, prot in gene_seqs[gene]:
                f.write(header + '\n')
                for i in range(0, len(prot), 60):
                    f.write(prot[i:i + 60] + '\n')
        n_seqs = len(gene_seqs[gene]) + (1 if gene in ref_proteins else 0)
        print(f"  {gene}: {n_seqs} sequences (1 REF + {len(gene_seqs[gene])} samples) -> {outfile}")

    print("\nDone.")


if __name__ == "__main__":
    main()
