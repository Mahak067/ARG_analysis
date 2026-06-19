#!/usr/bin/env bash
# =============================================================================
# setup.sh — One-time setup for the ARG analysis pipeline
#
# Run this once from your working directory (e.g. ~/mahak) before submitting
# any jobs. It:
#   1. Creates the conda environment from arg_analysis.yml
#   2. Verifies all tools are available
#   3. Creates the arg_pipeline/database/ folder and reminds you to copy
#      the required database files into it
#
# Usage:
#   bash arg_pipeline/setup.sh
# =============================================================================

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

GREEN='\033[0;32m'; YELLOW='\033[1;33m'; RED='\033[0;31m'; NC='\033[0m'
ok()   { echo -e "${GREEN}[OK]${NC}    $*"; }
warn() { echo -e "${YELLOW}[WARN]${NC}  $*"; }
fail() { echo -e "${RED}[FAIL]${NC}  $*"; }

echo ""
echo "============================================================"
echo "  ARG Pipeline — Setup"
echo "============================================================"
echo ""

# --- Step 1: Conda environment ---
echo ">>> Step 1: Conda environment"

# Auto-detect conda path
CONDA_SH=""
if command -v conda &>/dev/null; then
    CONDA_SH="$(conda info --base)/etc/profile.d/conda.sh"
fi
if [[ -z "$CONDA_SH" || ! -f "$CONDA_SH" ]]; then
    for p in \
        "/apps/miniconda3/etc/profile.d/conda.sh" \
        "/apps/anaconda3/etc/profile.d/conda.sh" \
        "$HOME/miniconda3/etc/profile.d/conda.sh" \
        "$HOME/anaconda3/etc/profile.d/conda.sh" \
        "/opt/miniconda3/etc/profile.d/conda.sh" \
        "/opt/anaconda3/etc/profile.d/conda.sh"; do
        [[ -f "$p" ]] && CONDA_SH="$p" && break
    done
fi

if [[ -z "$CONDA_SH" || ! -f "$CONDA_SH" ]]; then
    fail "Cannot find conda.sh — is conda installed and on PATH?"
    echo "     Locate it with:  conda info --base"
    echo "     Then add that path to the search list in setup.sh"
    exit 1
fi

source "$CONDA_SH"

if conda env list | grep -q "^arg_analysis "; then
    ok "Conda environment 'arg_analysis' already exists"
else
    echo "     Creating conda environment from arg_analysis.yml..."
    conda env create -f "$SCRIPT_DIR/arg_analysis.yml"
    ok "Conda environment 'arg_analysis' created"
fi

conda activate arg_analysis

# --- Step 2: Tool check ---
echo ""
echo ">>> Step 2: Tool verification"

ALL_OK=true
for tool in tblastn makeblastdb miniprot mafft bedtools python3; do
    path=$(which "$tool" 2>/dev/null || true)
    if [[ -n "$path" ]]; then
        ver=$("$path" --version 2>&1 | head -1 || echo "version unknown")
        ok "$tool — $path ($ver)"
    else
        fail "$tool not found in environment"
        ALL_OK=false
    fi
done

python3 -c "import openpyxl" 2>/dev/null && ok "openpyxl (Python)" \
    || { fail "openpyxl not found — run: pip install openpyxl"; ALL_OK=false; }

if [[ "$ALL_OK" == false ]]; then
    echo ""
    fail "Some tools are missing. Try recreating the environment:"
    echo "     conda env remove -n arg_analysis"
    echo "     conda env create -f arg_pipeline/arg_analysis.yml"
    exit 1
fi

# --- Step 3: Database folder ---
echo ""
echo ">>> Step 3: Database files"

DB_DIR="$SCRIPT_DIR/database"
mkdir -p "$DB_DIR"

REF_PROT="$DB_DIR/ARG_all_proteins.faa"
ANNOTATE="$DB_DIR/annotate_motations.py"

if [[ -f "$REF_PROT" ]]; then
    NREF=$(grep -c "^>" "$REF_PROT")
    ok "ARG_all_proteins.faa — $NREF sequences"
else
    warn "ARG_all_proteins.faa not found in $DB_DIR"
    echo "     Copy it with:"
    echo "       cp ARG_analysis/ARG_queries/ARG_all_proteins.faa $DB_DIR/"
fi

if [[ -f "$ANNOTATE" ]]; then
    ok "annotate_motations.py"
else
    warn "annotate_motations.py not found in $DB_DIR"
    echo "     Copy it with:"
    echo "       cp ARG_analysis/scripts/annotate_motations.py $DB_DIR/"
fi

# --- Step 4: Script check ---
echo ""
echo ">>> Step 4: Pipeline scripts"

for f in arg_pipeline.sh scripts/load_species_map.py scripts/extract_cds.py scripts/build_excel_report.py; do
    full="$SCRIPT_DIR/$f"
    if [[ -f "$full" ]]; then
        ok "$f"
    else
        fail "$f not found in $SCRIPT_DIR"
    fi
done

# --- Summary ---
echo ""
echo "============================================================"

if [[ -f "$REF_PROT" && -f "$ANNOTATE" ]]; then
    echo -e "${GREEN}Setup complete. You are ready to run the pipeline.${NC}"
    echo ""
    echo "Example submission:"
    echo "  qsub -v \"SHEET=samples.xlsx,FASTA=fasta_files,OUTDIR=ARG_analysis_batch3\" \\"
    echo "      arg_pipeline/arg_pipeline.sh"
else
    echo -e "${YELLOW}Setup almost complete — copy the missing database files above, then you are ready.${NC}"
fi
echo "============================================================"
echo ""
