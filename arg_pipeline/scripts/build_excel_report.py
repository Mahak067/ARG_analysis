#!/usr/bin/env python3
"""
build_excel_report.py — Consolidate ARG pipeline outputs into one Excel
workbook.

Usage:
    python3 build_excel_report.py \
        --outbase <pipeline output dir> \
        --report  <output.xlsx>          \
        [--species-map <sample/species TSV>]

Reads, if present:
    <outbase>/ARG_best_hits/ARG_presence_matrix.tsv
    <outbase>/ARG_best_hits/ARG_best_hits.tsv
    <outbase>/ARG_best_hits/ARG_missing_genes.tsv
    <outbase>/ARG_mutations/ALL_mutations.tsv

Writes a workbook with:
    Sample_Overview        sample, species, genus
    Presence_Absence       gene x sample matrix
    BLAST_Best_Hits         one best hit per gene per sample
    Missing_Genes           genes absent per sample, with reason
    All_Mutations            full mutation table (if present)
    Known_Resistance         mutations tagged as known resistance sites
    Known_Site_Novel_AA      known position, novel amino acid
    Novel_Nonconservative    novel non-conservative substitutions elsewhere
    Methods_Notes            what ran, and what was skipped and why

The three category sheets are built by SCANNING the columns of
ALL_mutations.tsv for one whose values match the category labels used by
the existing mutation-annotation script (KNOWN_RESISTANCE,
KNOWN_SITE_NOVEL_AA, NOVEL_NONCONSERVATIVE), rather than assuming a fixed
column position — this keeps the report robust to minor schema changes in
that script. If no matching column is found, only All_Mutations is written
and the Methods_Notes sheet explains why the category sheets were skipped.
"""
import argparse
import csv
import os
from datetime import datetime

import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

HEADER_FILL = PatternFill(start_color="2F5496", end_color="2F5496", fill_type="solid")
HEADER_FONT = Font(color="FFFFFF", bold=True)
ALT_FILL = PatternFill(start_color="F2F2F2", end_color="F2F2F2", fill_type="solid")

CATEGORY_HINTS = {
    "Known_Resistance": ["KNOWN_RESISTANCE"],
    "Known_Site_Novel_AA": ["KNOWN_SITE_NOVEL_AA", "KNOWN_SITE_NOVEL"],
    "Novel_Nonconservative": ["NOVEL_NONCONSERVATIVE", "NOVEL_NON_CONSERVATIVE"],
}


def read_tsv(path):
    if not path or not os.path.isfile(path):
        return None
    with open(path, newline='') as f:
        rows = list(csv.reader(f, delimiter='\t'))
    return rows if rows else None


def write_sheet(wb, name, rows, freeze_header=True):
    if not rows:
        return None
    ws = wb.create_sheet(title=name[:31])  # Excel sheet-name length limit
    for r_idx, row in enumerate(rows, start=1):
        for c_idx, val in enumerate(row, start=1):
            cell = ws.cell(row=r_idx, column=c_idx, value=val)
            if r_idx == 1:
                cell.font = HEADER_FONT
                cell.fill = HEADER_FILL
                cell.alignment = Alignment(horizontal="center")
            elif r_idx % 2 == 0:
                cell.fill = ALT_FILL
    for c_idx in range(1, len(rows[0]) + 1):
        maxlen = max((len(str(row[c_idx - 1])) for row in rows if len(row) >= c_idx), default=10)
        ws.column_dimensions[get_column_letter(c_idx)].width = min(max(maxlen + 2, 10), 45)
    if freeze_header:
        ws.freeze_panes = "A2"
    return ws


def find_category_column(rows):
    """Return the 0-based column index whose values best match known category labels."""
    if not rows or len(rows) < 2:
        return None
    header, body = rows[0], rows[1:]
    all_hints = {h for hints in CATEGORY_HINTS.values() for h in hints}
    best_idx, best_score = None, 0
    for c in range(len(header)):
        vals = [r[c] for r in body if len(r) > c]
        score = sum(1 for v in vals if v.strip().upper() in all_hints)
        if score > best_score:
            best_score, best_idx = score, c
    return best_idx if best_score > 0 else None


def filter_rows_by_category(rows, col_idx, hints):
    header, body = rows[0], rows[1:]
    hints_upper = {h.upper() for h in hints}
    filtered = [r for r in body if len(r) > col_idx and r[col_idx].strip().upper() in hints_upper]
    return [header] + filtered


def load_species_map(path):
    species = {}
    if path and os.path.isfile(path):
        with open(path) as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 2:
                    species[parts[0]] = parts[1]
    return species


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outbase", required=True, help="Pipeline output directory")
    ap.add_argument("--report", required=True, help="Path to write the .xlsx report")
    ap.add_argument("--species-map", default=None, help="TSV: sample<TAB>species, for Sample_Overview")
    args = ap.parse_args()

    best_dir = os.path.join(args.outbase, "ARG_best_hits")
    mut_dir = os.path.join(args.outbase, "ARG_mutations")

    matrix_rows = read_tsv(os.path.join(best_dir, "ARG_presence_matrix.tsv"))
    best_rows = read_tsv(os.path.join(best_dir, "ARG_best_hits.tsv"))
    missing_rows = read_tsv(os.path.join(best_dir, "ARG_missing_genes.tsv"))
    mutation_rows = read_tsv(os.path.join(mut_dir, "ALL_mutations.tsv"))
    species_map = load_species_map(args.species_map)

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    notes = []

    if species_map:
        overview = [["Sample", "Species", "Genus"]]
        for s in sorted(species_map.keys()):
            sp = species_map[s]
            genus = sp.split('_')[0] if '_' in sp else sp
            overview.append([s, sp, genus])
        write_sheet(wb, "Sample_Overview", overview)
    else:
        notes.append("Sample_Overview skipped: no --species-map supplied.")

    if matrix_rows:
        write_sheet(wb, "Presence_Absence", matrix_rows)
    else:
        notes.append("Presence_Absence skipped: ARG_presence_matrix.tsv not found.")

    if best_rows:
        write_sheet(wb, "BLAST_Best_Hits", best_rows)
    else:
        notes.append("BLAST_Best_Hits skipped: ARG_best_hits.tsv not found.")

    if missing_rows:
        write_sheet(wb, "Missing_Genes", missing_rows)
    else:
        notes.append("Missing_Genes skipped: ARG_missing_genes.tsv not found.")

    if mutation_rows and len(mutation_rows) > 1:
        write_sheet(wb, "All_Mutations", mutation_rows)
        cat_col = find_category_column(mutation_rows)
        if cat_col is not None:
            for sheet_name, hints in CATEGORY_HINTS.items():
                filtered = filter_rows_by_category(mutation_rows, cat_col, hints)
                if len(filtered) > 1:
                    write_sheet(wb, sheet_name, filtered)
                else:
                    notes.append(f"{sheet_name}: no rows matched in ALL_mutations.tsv.")
        else:
            notes.append(
                "Known_Resistance / Known_Site_Novel_AA / Novel_Nonconservative skipped: "
                "no column in ALL_mutations.tsv matched the expected category labels "
                "(KNOWN_RESISTANCE, KNOWN_SITE_NOVEL_AA, NOVEL_NONCONSERVATIVE). Check the "
                "mutation annotation script's output schema if these were expected."
            )
    else:
        notes.append("All_Mutations and category sheets skipped: ALL_mutations.tsv not found or empty.")

    methods = [
        ["Report generated", datetime.now().strftime("%Y-%m-%d %H:%M:%S")],
        ["Pipeline output directory", args.outbase],
    ]
    if notes:
        methods.append(["", ""])
        methods.append(["Notes", ""])
        for n in notes:
            methods.append(["", n])
    write_sheet(wb, "Methods_Notes", methods, freeze_header=False)

    wb.save(args.report)
    print(f"Report written: {args.report}")
    if notes:
        print("\nNotes:")
        for n in notes:
            print(f"  - {n}")


if __name__ == "__main__":
    main()
