#!/usr/bin/env python3
"""
Mutation annotator — corrected positions based on actual reference sequences.

Position mappings confirmed by pairwise alignment:
- CYP51A_Foxy: Af293 G54→Foxy G489, L98→Foxy I601, G138→Foxy P654,
               M220→Foxy Q731, G448→Foxy G972
  NOTE: Foxy wildtype at 601=I, 654=P, 731=Q differs from Af293 L,G,M
  so Aspergillus resistance mutations may not apply directly to Fusarium
- sdhB_Foxy: H119 = resistance His (H272 Af293 numbering, context AIEH)
- hapE:      P95  = P88L resistance site confirmed

Usage: python3 annotate_mutations.py
Run from mahak working directory.
"""

import os
import csv
from collections import Counter

ALNDIR  = "./ARG_protein_alignments"
OUTDIR  = "./ARG_mutations"
MATRIX  = "./ARG_best_hits/ARG_presence_matrix.tsv"   # injected by pipeline
os.makedirs(OUTDIR, exist_ok=True)

# ── Identity thresholds ───────────────────────────────────────────────────────
THRESHOLD_FUSARIUM    = 60.0
THRESHOLD_ASPERGILLUS = 80.0

# Aspergillus-specific genes: require 80% for ALL species to prevent
# false positives from distant homologs in Fusarium.
GENE_THRESHOLD_OVERRIDE = {
    "hapE": 80.0,
    "FKS2": 80.0,
    "FKS1": 80.0,
    "AbcA": 80.0,
    "AbcC": 80.0,
}

def is_aspergillus(species_str):
    return "aspergillus" in species_str.lower()

def get_threshold(gene, species_str):
    if gene in GENE_THRESHOLD_OVERRIDE:
        return GENE_THRESHOLD_OVERRIDE[gene]
    return THRESHOLD_ASPERGILLUS if is_aspergillus(species_str) else THRESHOLD_FUSARIUM

def load_identity_matrix(matrix_path):
    """
    Load ARG_presence_matrix.tsv produced by the batch pipeline.
    Format: genes as rows, samples as columns.
      Col 0 : Gene
      Col 1 : DrugClass
      Col 2+: sample|species  (e.g. C289|Fusarium_falciforme)
    Values: "72.3%" or "\u2014" for absent.
    Returns dict {(sample_id, gene): identity_float} or None if file missing.
    """
    if not os.path.exists(matrix_path):
        print(f"[WARN] Presence matrix not found: {matrix_path}")
        print("       Identity gating DISABLED — all samples will be annotated.")
        return None
    identity = {}
    with open(matrix_path) as f:
        reader = csv.reader(f, delimiter="\t")
        headers = next(reader)
        # headers[2+] are "sample|species"
        sample_cols = [h.split("|")[0] for h in headers[2:]]
        for row in reader:
            if not row:
                continue
            gene = row[0]
            for sample_id, val in zip(sample_cols, row[2:]):
                val = val.strip().rstrip("%").replace("\u2014", "").replace("\u2013", "").replace("-", "").strip()
                try:
                    identity[(sample_id, gene)] = float(val)
                except (ValueError, TypeError):
                    identity[(sample_id, gene)] = 0.0
    return identity

IDENTITY_MATRIX = load_identity_matrix(MATRIX)

def get_blast_identity(sample_id, gene):
    if IDENTITY_MATRIX is None:
        return None
    return IDENTITY_MATRIX.get((sample_id, gene), 0.0)

KNOWN = {
    "CYP51A_Foxy": [
        # Positions in XP_018247892.1 (F. oxysporum, 1002aa)
        # Mapped from Af293 CYP51A (XP_752137.1, 515aa) by pairwise alignment
        # NOTE: Foxy wildtype at 601=I, 654=P, 731=Q — different from Af293 L,G,M
        # G489 (=Af293 G54) — conserved, pan-azole resistance if mutated
        (489, "G", ["E","R","W","K"],     "azole",  "G489 (=Af293 G54) pan-azole resistance"),
        # I601 (=Af293 L98) — Foxy WT is I not L; H substitution may still confer resistance
        (601, "I", ["H"],                 "azole",  "I601H (=Af293 L98H equiv) — verify in Fusarium"),
        # P654 (=Af293 G138) — Foxy WT is P not G; resistance relevance unclear
        (654, "P", ["C","S","R"],         "azole",  "P654 (=Af293 G138 equiv) — verify in Fusarium"),
        # Q731 (=Af293 M220) — Foxy WT is Q not M; resistance relevance unclear
        (731, "Q", ["I","T","V","K"],     "azole",  "Q731 (=Af293 M220 equiv) — verify in Fusarium"),
        # G972 (=Af293 G448) — conserved
        (972, "G", ["S"],                 "azole",  "G972S (=Af293 G448S) azole resistance"),
    ],
    "CYP51B_Foxy": [
        # Same reference and positions as CYP51A_Foxy (same locus found in Fusarium)
        (489, "G", ["E","R","W","K"],     "azole",  "G489 (=Af293 G54) pan-azole resistance"),
        (601, "I", ["H"],                 "azole",  "I601H (=Af293 L98H equiv)"),
        (972, "G", ["S"],                 "azole",  "G972S (=Af293 G448S)"),
    ],
    "hapE": [
        # XP_748472.1 (A. fumigatus, 740aa)
        # P88L in Af293 = P95 in this reference (confirmed by sequence inspection)
        (95,  "P", ["L"],                 "azole",  "P95L (=P88L Af293) voriconazole resistance"),
        (94,  "P", ["L"],                 "azole",  "P94L (alt numbering) voriconazole resistance"),
    ],
    "FKS2": [
        # XP_751023.1 (A. fumigatus, 1069aa) — same as Af293 reference
        (659, "S", ["P","F","Y","T"],     "echinocandin", "HS1 S659 caspofungin resistance"),
        (1360,"R", ["H","S","G"],         "echinocandin", "HS2 R1360"),
    ],
    "sdhB_Foxy": [
        # XP_018254021.1 (F. oxysporum, 145aa)
        # H119 = resistance His (H272 in Af293 numbering, context AIEH confirmed)
        (119, "H", ["Y","R","L"],         "SDHI",   "H119Y/R/L (=H272 Af293) boscalid/fluxapyroxad resistance"),
    ],
    "sdhC_Foxy": [
        # XP_018250603.1 (F. oxysporum, 261aa)
        # H267 in Af293 sdhC — need to verify position in Foxy
        # Tentative based on approximate offset
        (79,  "H", ["Y","R"],             "SDHI",   "H79Y/R tentative — needs Af293 sdhC alignment"),
    ],
    "Erg3": [
        (155, "H", ["Y","R","N"],         "polyene", "catalytic His — loss of function"),
    ],
    "Erg3_Foxy": [
        (155, "H", ["Y","R","N"],         "polyene", "catalytic His — loss of function"),
    ],
    "Erg6": [
        (132, "G", ["R","W","K","T","S"],             "polyene", "sterol methyltransferase active site"),
    ],
    "Erg6_Foxy": [
        (132, "G", ["R","W","K","T","S"],             "polyene", "sterol methyltransferase active site"),
    ],
}

CONSERVATIVE = {
    frozenset(["I","L"]), frozenset(["I","V"]), frozenset(["L","V"]),
    frozenset(["D","E"]), frozenset(["K","R"]), frozenset(["S","T"]),
    frozenset(["F","Y"]), frozenset(["F","W"]), frozenset(["S","A"]),
    frozenset(["N","Q"]), frozenset(["G","A"]),
}

def is_conservative(aa1, aa2):
    return frozenset([aa1, aa2]) in CONSERVATIVE

def parse_fasta(path):
    seqs = []
    h, s = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if h is not None:
                    seqs.append((h, ''.join(s)))
                h, s = line[1:], []
            else:
                s.append(line.upper())
    if h is not None:
        seqs.append((h, ''.join(s)))
    return seqs

def get_ref_pos_map(ref_seq):
    m = {}
    pos = 0
    for col, aa in enumerate(ref_seq):
        if aa != '-':
            pos += 1
            m[col] = pos
    return m

def annotate_gene(gene, aln_path):
    seqs = parse_fasta(aln_path)
    if not seqs:
        return []

    ref_header, ref_seq = None, None
    samples = []
    for h, s in seqs:
        if h.startswith("REF|"):
            ref_header, ref_seq = h, s
        else:
            samples.append((h, s))

    if ref_seq is None:
        print(f"  [WARN] No REF sequence in {aln_path}")
        return []

    col_to_ref = get_ref_pos_map(ref_seq)
    known_list = KNOWN.get(gene, [])
    rows      = []
    skipped   = 0

    for sample_header, sample_seq in samples:
        parts     = sample_header.split("|")
        sample_id = parts[0]
        species   = parts[2] if len(parts) > 2 else ""

        # ── IDENTITY GATE ────────────────────────────────────────────────────
        threshold = get_threshold(gene, species)
        identity  = get_blast_identity(sample_id, gene)
        if identity is not None and identity < threshold:
            skipped += 1
            continue
        # ────────────────────────────────────────────────────────────────────

        if len(sample_seq) != len(ref_seq):
            print(f"  [WARN] Length mismatch {sample_id}")
            continue

        for col, (ref_aa, samp_aa) in enumerate(zip(ref_seq, sample_seq)):
            if ref_aa == '-' or ref_aa == samp_aa or samp_aa == '-':
                continue

            ref_pos = col_to_ref.get(col)
            if ref_pos is None:
                continue

            category, drug, note = None, "", ""

            for pos, wt, resistant_aas, d, n in known_list:
                if pos == ref_pos and wt == ref_aa:
                    if samp_aa in resistant_aas:
                        category, drug, note = "KNOWN_RESISTANCE", d, n
                    else:
                        category, drug = "KNOWN_SITE_NOVEL_AA", d
                        note = f"Known site ({wt}{pos}), found {samp_aa}"
                    break

            if category is None:
                category = "CONSERVATIVE" if is_conservative(ref_aa, samp_aa) \
                           else "NOVEL_NONCONSERVATIVE"

            rows.append({
                "Gene":          gene,
                "Sample":        sample_id,
                "Species":       species,
                "RefPos":        ref_pos,
                "RefAA":         ref_aa,
                "SampleAA":      samp_aa,
                "Mutation":      f"{ref_aa}{ref_pos}{samp_aa}",
                "Category":      category,
                "Drug":          drug,
                "Note":          note,
                "BLAST_Identity": identity if identity is not None else "N/A",
            })

    if skipped:
        print(f"  [GATE] {gene}: {skipped} sample(s) skipped (below identity threshold)")

    return rows

GENES = [
    "CYP51A_Foxy","CYP51B_Foxy","sdhB_Foxy","sdhC_Foxy",
    "FKS2","MfsA","MfsA_Foxy","Erg3","Erg3_Foxy",
    "Erg6","Erg6_Foxy","AbcC_Foxy","hapE","AbcA","AbcC",
]

FIELDS = ["Gene","Sample","Species","RefPos","RefAA","SampleAA",
          "Mutation","Category","Drug","Note","BLAST_Identity"]

all_rows = []

print(f"\n{'Gene':<20} {'KNOWN':>8} {'KNOWN_SITE':>11} {'NOVEL_NC':>9} {'CONSERV':>8}")
print("-"*60)

for gene in GENES:
    aln = os.path.join(ALNDIR, f"{gene}_prot_aligned.faa")
    if not os.path.exists(aln):
        print(f"  {gene:<20} [SKIP]")
        continue

    rows = annotate_gene(gene, aln)
    all_rows.extend(rows)

    cats = Counter(r["Category"] for r in rows)
    print(f"  {gene:<20} {cats.get('KNOWN_RESISTANCE',0):>8} "
          f"{cats.get('KNOWN_SITE_NOVEL_AA',0):>11} "
          f"{cats.get('NOVEL_NONCONSERVATIVE',0):>9} "
          f"{cats.get('CONSERVATIVE',0):>8}")

    with open(os.path.join(OUTDIR, f"{gene}_mutations.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

with open(os.path.join(OUTDIR, "ALL_mutations.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t")
    w.writeheader()
    w.writerows(all_rows)

print(f"\nTotal mutations: {len(all_rows)}")

known_hits = [r for r in all_rows if r["Category"] == "KNOWN_RESISTANCE"]
if known_hits:
    print(f"\n{'='*70}")
    print(f"  KNOWN RESISTANCE MUTATIONS ({len(known_hits)})")
    print(f"{'='*70}")
    print(f"  {'Gene':<18} {'Sample':<8} {'Mutation':<12} {'Drug':<14} Note")
    print("  " + "-"*65)
    for r in sorted(known_hits, key=lambda x: (x["Gene"], x["Sample"])):
        print(f"  {r['Gene']:<18} {r['Sample']:<8} {r['Mutation']:<12} "
              f"{r['Drug']:<14} {r['Note']}")
else:
    print("\n  No known resistance mutations found at annotated positions.")

site_hits = [r for r in all_rows if r["Category"] == "KNOWN_SITE_NOVEL_AA"]
if site_hits:
    print(f"\n{'='*70}")
    print(f"  KNOWN SITES WITH NOVEL AA ({len(site_hits)}) — investigate")
    print(f"{'='*70}")
    print(f"  {'Gene':<18} {'Sample':<8} {'Mutation':<12} {'Drug':<14} Note")
    print("  " + "-"*65)
    for r in sorted(site_hits, key=lambda x: (x["Gene"], x["Sample"])):
        print(f"  {r['Gene']:<18} {r['Sample']:<8} {r['Mutation']:<12} "
              f"{r['Drug']:<14} {r['Note']}")

print(f"\nOutput: {OUTDIR}/")

