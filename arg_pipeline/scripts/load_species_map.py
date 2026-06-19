#!/usr/bin/env python3
"""
load_species_map.py — Read a sample/species Excel sheet and emit a clean TSV.

Usage:
    python3 load_species_map.py <input.xlsx> <output.tsv> [sheet_name]

Looks for a header row containing recognizable "sample" and "species" column
names (case-insensitive, tolerant of spaces/underscores), then writes every
row below it as:  sample<TAB>species

If no such header is found, falls back to column A = sample, column B =
species, and prints a warning so you can sanity-check the result.
"""
import sys
import openpyxl

SAMPLE_ALIASES = {"sample", "sample_id", "sampleid", "isolate", "id", "samplename"}
SPECIES_ALIASES = {"species", "kraken_species", "organism", "taxon", "speciesname"}


def normalize(cell):
    if cell is None:
        return ""
    return str(cell).strip().lower().replace(" ", "_")


def find_header(rows):
    for i, row in enumerate(rows):
        if not row:
            continue
        norm = [normalize(c) for c in row]
        sample_idx = next((j for j, c in enumerate(norm) if c in SAMPLE_ALIASES), None)
        species_idx = next((j for j, c in enumerate(norm) if c in SPECIES_ALIASES), None)
        if sample_idx is not None and species_idx is not None:
            return i, sample_idx, species_idx
    return None, None, None


def looks_like_header(row):
    """Heuristic: a header row is unlikely to contain any digits."""
    if not row:
        return False
    return not any(c is not None and any(ch.isdigit() for ch in str(c)) for c in row)


def main():
    if len(sys.argv) < 3:
        print("Usage: load_species_map.py <input.xlsx> <output.tsv> [sheet_name]", file=sys.stderr)
        sys.exit(1)

    xlsx_path, out_path = sys.argv[1], sys.argv[2]
    sheet_name = sys.argv[3] if len(sys.argv) > 3 else None

    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    ws = wb[sheet_name] if sheet_name else wb.active

    rows = list(ws.iter_rows(values_only=True))
    if not rows:
        print(f"ERROR: sheet is empty: {xlsx_path}", file=sys.stderr)
        sys.exit(1)

    header_row, sample_idx, species_idx = find_header(rows)

    if header_row is None:
        print(
            "WARNING: no recognizable 'sample'/'species' header found — "
            "falling back to column A = sample, column B = species. "
            "Check the output TSV before trusting it.",
            file=sys.stderr,
        )
        sample_idx, species_idx = 0, 1
        data_rows = rows[1:] if looks_like_header(rows[0]) else rows
    else:
        print(
            f"Found header at row {header_row + 1}: "
            f"sample=col{sample_idx + 1}, species=col{species_idx + 1}",
            file=sys.stderr,
        )
        data_rows = rows[header_row + 1:]

    n_written, n_skipped = 0, 0
    with open(out_path, "w") as out:
        for row in data_rows:
            if not row or sample_idx >= len(row) or species_idx >= len(row):
                n_skipped += 1
                continue
            sample, species = row[sample_idx], row[species_idx]
            if sample is None or species is None:
                n_skipped += 1
                continue
            sample = str(sample).strip()
            species = str(species).strip().replace(" ", "_")
            if not sample or not species:
                n_skipped += 1
                continue
            out.write(f"{sample}\t{species}\n")
            n_written += 1

    print(
        f"Wrote {n_written} sample/species pairs to {out_path} "
        f"({n_skipped} rows skipped — missing/blank data)",
        file=sys.stderr,
    )
    if n_written == 0:
        print("ERROR: no valid sample/species rows found — check the input sheet.", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
