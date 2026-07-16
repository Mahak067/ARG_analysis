#!/usr/bin/env bash
#PBS -N ARG_pipeline
#PBS -q cpu
#PBS -l walltime=12:00:00
#PBS -j oe
#PBS -o arg_pipeline.log

# =============================================================================
# ARG PIPELINE — Generalized antifungal/antimicrobial resistance gene analysis
#
# Generalized from ARG_master_pipeline.sh (batch2, 58 fungal isolates). Same
# algorithm at every stage; species map and FASTA folder are now inputs
# instead of hardcoded, identity thresholds are an editable per-genus table,
# and a final step builds one consolidated Excel report.
#
# Steps:
#   0. Validate inputs/tools, load species map, discover + match FASTA files
#   1. Build BLAST protein database
#   2. tBLASTn — all samples vs ARG protein database
#   3. Filter hits by genus-aware identity + coverage thresholds
#   4. Select best hit per gene per sample + presence/absence + missing genes
#   5. Miniprot — protein-to-genome alignment (splice-aware)
#   6. Extract spliced CDS and translate to protein (extract_cds.py)
#   7. MAFFT — protein multiple sequence alignment
#   8. Mutation annotation (calls your existing annotate_mutations script —
#      see NOTE below)
#   9. Build consolidated Excel report (build_excel_report.py)
#
# Usage:
#   qsub -F "<sample_sheet.xlsx> <fasta_dir> <output_dir> [ref_proteins.faa] [annotate_script.py]" arg_pipeline.sh
#   (or run directly, not via PBS:  bash arg_pipeline.sh <sample_sheet.xlsx> <fasta_dir> <output_dir> ...)
#
# NOTE on mutation annotation (step 8):
#   This step calls your EXISTING annotate_mutations script unmodified except
#   for path redirection, the same way the original batch2 pipeline did. The
#   actual "which position in which gene means resistance, for which
#   species" knowledge lives in that file, not here — it is not regenerated
#   or guessed at by this script. If you add genuinely new species that
#   aren't covered by that script's resistance-site lookup, mutation calls
#   for those samples will simply have no KNOWN_RESISTANCE / KNOWN_SITE
#   entries (everything will fall through to novel-variant categories) until
#   that script's reference data is extended.
#
# Companion scripts expected alongside this file:
#   load_species_map.py, extract_cds.py, build_excel_report.py
# =============================================================================

# Change to PBS submit directory so relative paths work correctly
[ -n "${PBS_O_WORKDIR:-}" ] && cd "$PBS_O_WORKDIR"

# SELF_DIR: where load_species_map.py, extract_cds.py, build_excel_report.py live
# BASH_SOURCE[0] resolves to PBS spool path when run via qsub, so we use
# PBS_O_WORKDIR (submit dir) + the known subfolder instead.
if [ -n "${PBS_O_WORKDIR:-}" ]; then
    SELF_DIR="${PBS_O_WORKDIR}/arg_pipeline/scripts"
else
    SELF_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
fi

usage() {
    cat <<EOF
Usage: $0 <sample_sheet.xlsx> <fasta_dir> <output_dir> [ref_proteins.faa] [annotate_script.py]

  sample_sheet.xlsx   Excel file with a sample-ID column and a Kraken
                      species column (headers like "Sample"/"Species" are
                      auto-detected; see load_species_map.py).
  fasta_dir           Folder containing one assembly per sample
                      (.fa / .fasta / .fna).
  output_dir          Where all pipeline output will be written.
  ref_proteins.faa    (optional) ARG reference protein database.
                      Default: $DEFAULT_REF_PROT
  annotate_script.py  (optional) Existing mutation-annotation script
                      (known resistance sites). Default: $DEFAULT_ANNOTATE_SCRIPT

Example:
  qsub -F "samples.xlsx ./fasta_files ./ARG_analysis_batch3" arg_pipeline.sh
EOF
    exit 1
}

# =============================================================================
# CONFIGURATION
# =============================================================================

# --- Conda environment ---
# Install once with:  conda env create -f arg_analysis.yml
# The script activates it automatically; tools are called by name (no paths).
CONDA_ENV="arg_analysis"

# Activate conda — works whether conda is on PATH or needs sourcing
_activate_conda() {
    local env="$1"
    if command -v conda &>/dev/null; then
        # shellcheck disable=SC1091
        source "$(conda info --base)/etc/profile.d/conda.sh" 2>/dev/null || true
        conda activate "$env" 2>&1 | tee -a "$LOG" \
            || die "Failed to activate conda environment '$env'. " \
                   "Create it with: conda env create -f arg_analysis.yml"
    else
        die "conda not found on PATH. Install conda or activate '$env' manually before running."
    fi
    log "INFO" "Conda environment '$env' active ($(conda info --envs | grep '*' || echo 'see conda info'))"
    log "INFO" "Tool versions:"
    log "INFO" "  tblastn    : $(tblastn   -version 2>&1 | head -1)"
    log "INFO" "  miniprot   : $(miniprot  --version 2>&1 | head -1)"
    log "INFO" "  mafft      : $(mafft     --version 2>&1 | head -1)"
    log "INFO" "  bedtools   : $(bedtools  --version 2>&1 | head -1)"
    log "INFO" "  python3    : $(python3   --version 2>&1)"
}

# --- Conda activation ---
# Auto-detect conda installation path so this works for any user.
_find_conda_sh() {
    # 1. already on PATH
    if command -v conda &>/dev/null; then
        echo "$(conda info --base)/etc/profile.d/conda.sh"
        return
    fi
    # 2. common HPC / personal locations
    for p in         "/apps/miniconda3/etc/profile.d/conda.sh"         "/apps/anaconda3/etc/profile.d/conda.sh"         "$HOME/miniconda3/etc/profile.d/conda.sh"         "$HOME/anaconda3/etc/profile.d/conda.sh"         "/opt/miniconda3/etc/profile.d/conda.sh"         "/opt/anaconda3/etc/profile.d/conda.sh"; do
        [[ -f "$p" ]] && echo "$p" && return
    done
    echo ""
}

CONDA_SH=$(_find_conda_sh)
if [[ -z "$CONDA_SH" || ! -f "$CONDA_SH" ]]; then
    echo "FATAL: Cannot find conda.sh — is conda installed?" >&2
    echo "       Set the correct path manually in arg_pipeline.sh" >&2
    exit 1
fi
source "$CONDA_SH"
conda activate arg_analysis

# --- Tool commands (resolved from activated conda environment) ---
BLAST_TBLASTN="tblastn"
BLAST_MAKEBLASTDB="makeblastdb"
MINIPROT_CMD="miniprot"
MAFFT_CMD="mafft"
BEDTOOLS_CMD="bedtools"

DEFAULT_REF_PROT="./arg_pipeline/database/ARG_all_proteins.faa"
DEFAULT_ANNOTATE_SCRIPT="./arg_pipeline/database/annotate_motations.py"

THREADS=8
QCOV_THRESH=60
DEFAULT_IDENTITY=60     # fallback for any genus not listed below

# Per-genus identity threshold overrides — edit/extend as you add species.
# Genus is taken as the text before the first underscore in the species
# string (e.g. "Aspergillus_flavus" -> "Aspergillus").
declare -A IDENTITY_BY_GENUS=(
    [Aspergillus]=80
)

# ---------------------------------------------------------------------------
# Argument resolution — supports two calling conventions:
#
#   1. PBS qsub -v  (recommended):
#        qsub -v "SHEET=samples.xlsx,FASTA=fasta_dir,OUTDIR=out_dir" arg_pipeline.sh
#      Optional extras: REF_PROT=<path>  ANNOTATE=<path>
#
#   2. Direct bash or qsub -F:
#        bash arg_pipeline.sh samples.xlsx fasta_dir out_dir
#        qsub -F "samples.xlsx fasta_dir out_dir" arg_pipeline.sh
#
# PBS -v variables take precedence over positional arguments if both are set.
# ---------------------------------------------------------------------------

SAMPLE_SHEET="${SHEET:-${1:-}}"
FASTA_DIR="${FASTA:-${2:-}}"
OUTBASE="${OUTDIR:-${3:-}}"
QUERY_PROT="${REF_PROT:-${4:-$DEFAULT_REF_PROT}}"
ANNOTATE_SCRIPT="${ANNOTATE:-${5:-$DEFAULT_ANNOTATE_SCRIPT}}"

if [[ -z "$SAMPLE_SHEET" || -z "$FASTA_DIR" || -z "$OUTBASE" ]]; then
    echo "ERROR: SHEET, FASTA, and OUTDIR must all be provided." >&2
    usage
fi

DB_DIR="$OUTBASE/ARG_database"
BLAST_DIR="$OUTBASE/ARG_blast_results"
FILTERED_DIR="$OUTBASE/ARG_filtered"
BEST_DIR="$OUTBASE/ARG_best_hits"
MINIPROT_DIR="$OUTBASE/ARG_miniprot"
PROT_DIR="$MINIPROT_DIR/proteins"
ALN_DIR="$OUTBASE/ARG_protein_alignments"
MUT_DIR="$OUTBASE/ARG_mutations"
LOG_DIR="$OUTBASE/logs"

mkdir -p "$DB_DIR" "$BLAST_DIR" "$FILTERED_DIR" "$BEST_DIR" \
         "$MINIPROT_DIR" "$PROT_DIR" "$ALN_DIR" "$MUT_DIR" "$LOG_DIR"

LOG="$OUTBASE/arg_pipeline.log"
SPECIES_TSV_RAW="$OUTBASE/species_map_from_excel.tsv"
SPECIES_TSV_RESOLVED="$OUTBASE/sample_species_resolved.tsv"
REPORT_XLSX="$OUTBASE/ARG_analysis_report.xlsx"

# =============================================================================
# LOGGING / HELPER FUNCTIONS
# =============================================================================

log() {
    local level="$1"; shift
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [$level] $*" | tee -a "$LOG"
}

log_section() {
    echo "" | tee -a "$LOG"
    echo "================================================================================" | tee -a "$LOG"
    echo "  $1" | tee -a "$LOG"
    echo "  $(date '+%Y-%m-%d %H:%M:%S')" | tee -a "$LOG"
    echo "================================================================================" | tee -a "$LOG"
    echo "" | tee -a "$LOG"
}

step_banner() {
    echo "" | tee -a "$LOG"
    echo "┌──────────────────────────────────────────────────────────────────────────────┐" | tee -a "$LOG"
    printf "│  STEP %-2s: %-68s│\n" "$1" "$2" | tee -a "$LOG"
    echo "└──────────────────────────────────────────────────────────────────────────────┘" | tee -a "$LOG"
    echo "" | tee -a "$LOG"
}

die() {
    log "FATAL" "$*"
    log "FATAL" "Pipeline aborted. Check log: $LOG"
    exit 1
}

check_tool() {
    local name="$1" path="$2"
    [[ -x "$path" ]] || die "Tool not found or not executable: $name -> $path"
    local ver; ver=$("$path" --version 2>&1 | head -1 || echo "version unknown")
    log "INFO" "Tool OK: $name ($ver)"
}

check_file() {
    [[ -f "$2" ]] || die "Required file not found: $1 -> $2"
    log "INFO" "File OK: $1 -> $2"
}

# Find the species-map key that best matches a FASTA basename: exact match
# first, else the longest species-map key that is a prefix of the basename
# (handles cases like "C142_fungi.p_ctg" matching map key "C142").
match_species_key() {
    local base="$1"
    if [[ -n "${SPECIES[$base]:-}" ]]; then
        echo "$base"; return
    fi
    local best="" best_len=0
    for key in "${!SPECIES[@]}"; do
        if [[ "$base" == "$key"* && ${#key} -gt $best_len ]]; then
            best="$key"; best_len=${#key}
        fi
    done
    echo "$best"
}

# =============================================================================
# STEP 0 — VALIDATE INPUTS, LOAD SPECIES MAP, DISCOVER FASTA FILES
# =============================================================================

log_section "ARG PIPELINE — START"
log "INFO" "Working directory : $PWD"
log "INFO" "Sample sheet      : $SAMPLE_SHEET"
log "INFO" "FASTA directory   : $FASTA_DIR"
log "INFO" "Output base       : $OUTBASE"
log "INFO" "Reference proteins: $QUERY_PROT"
log "INFO" "Annotate script   : $ANNOTATE_SCRIPT"
log "INFO" "Threads           : $THREADS"
log "INFO" "PBS job ID        : ${PBS_JOBID:-local}"
log "INFO" "Node              : $(hostname)"

log_section "STEP 0 — Tool Validation"

check_tool "tblastn"     "$(which tblastn     2>/dev/null || echo missing)"
check_tool "makeblastdb" "$(which makeblastdb 2>/dev/null || echo missing)"
check_tool "miniprot"    "$(which miniprot    2>/dev/null || echo missing)"
check_tool "mafft"       "$(which mafft       2>/dev/null || echo missing)"
check_tool "bedtools"    "$(which bedtools    2>/dev/null || echo missing)"
check_tool "python3"     "$(which python3     2>/dev/null || echo missing)"

check_file "Sample/species sheet"  "$SAMPLE_SHEET"
check_file "ARG reference proteins" "$QUERY_PROT"
check_file "annotate_mutations script" "$ANNOTATE_SCRIPT"
check_file "load_species_map.py" "$SELF_DIR/load_species_map.py"
check_file "extract_cds.py"      "$SELF_DIR/extract_cds.py"
check_file "build_excel_report.py" "$SELF_DIR/build_excel_report.py"

[[ -d "$FASTA_DIR" ]] || die "FASTA directory not found: $FASTA_DIR"

NREF=$(grep -c "^>" "$QUERY_PROT")
log "INFO" "Reference proteins: $NREF sequences"

# Genes expected, derived from the reference protein headers (GENE|DRUG|ORG)
mapfile -t EXPECTED_GENES < <(grep "^>" "$QUERY_PROT" | sed 's/^>//' | cut -d'|' -f1 | sort -u)
log "INFO" "Expected genes (from reference DB): ${#EXPECTED_GENES[@]}"

log "INFO" "Parsing sample/species sheet..."
python3 "$SELF_DIR/load_species_map.py" "$SAMPLE_SHEET" "$SPECIES_TSV_RAW" 2>&1 | tee -a "$LOG"
[[ -s "$SPECIES_TSV_RAW" ]] || die "Failed to parse sample/species sheet — see messages above"

declare -A SPECIES
while IFS=$'\t' read -r samp sp; do
    [[ -n "$samp" ]] && SPECIES["$samp"]="$sp"
done < "$SPECIES_TSV_RAW"
log "INFO" "Loaded ${#SPECIES[@]} sample/species pairs from sheet"

mapfile -t FASTA_FILES < <(find "$FASTA_DIR" -maxdepth 1 \( -name "*.fa" -o -name "*.fasta" -o -name "*.fna" \) | sort)
NSAMPLES=${#FASTA_FILES[@]}
[[ $NSAMPLES -gt 0 ]] || die "No FASTA files (.fa/.fasta/.fna) found in $FASTA_DIR"

mapfile -t SAMPLES < <(for FA in "${FASTA_FILES[@]}"; do
    basename "$FA" | sed 's/\.fa$//;s/\.fasta$//;s/\.fna$//'
done)

declare -A SAMPLE_SPECIES
NUNMATCHED=0
log "INFO" ""
log "INFO" "Found $NSAMPLES assembly files. Sample -> Species (matched against sheet):"
log "INFO" "  $(printf '%-25s %-30s %s' 'Sample (from FASTA)' 'Species' 'Matched sheet key')"
for i in "${!SAMPLES[@]}"; do
    S="${SAMPLES[$i]}"
    KEY=$(match_species_key "$S")
    if [[ -z "$KEY" ]]; then
        SAMPLE_SPECIES["$S"]="Unknown_sp"
        (( NUNMATCHED++ )) || true
        log "WARN" "  $(printf '%-25s %-30s %s' "$S" "Unknown_sp" "NO MATCH")"
    else
        SAMPLE_SPECIES["$S"]="${SPECIES[$KEY]}"
        log "INFO" "  $(printf '%-25s %-30s %s' "$S" "${SPECIES[$KEY]}" "$KEY")"
    fi
done

if [[ $NUNMATCHED -gt 0 ]]; then
    log "WARN" "$NUNMATCHED FASTA file(s) had no match in the sample sheet — labeled Unknown_sp."
    log "WARN" "These will use the default identity threshold and will likely get no"
    log "WARN" "known-resistance calls in step 8 unless your annotate script handles Unknown_sp."
fi

# Write the resolved sample/species map (keyed by FASTA basename) for
# downstream scripts (extract_cds.py, build_excel_report.py).
: > "$SPECIES_TSV_RESOLVED"
for S in "${SAMPLES[@]}"; do
    echo -e "${S}\t${SAMPLE_SPECIES[$S]}" >> "$SPECIES_TSV_RESOLVED"
done

log "INFO" ""
log "INFO" "Validation complete — all inputs and tools OK."

# =============================================================================
# STEP 1 — BUILD BLAST PROTEIN DATABASE
# =============================================================================

step_banner "1" "Build BLAST protein database from ARG reference sequences"

DB_PATH="$DB_DIR/ARG_proteins"

if [[ -f "${DB_PATH}.pin" || -f "${DB_PATH}.phr" ]]; then
    log "INFO" "BLAST database already exists at $DB_PATH — skipping rebuild."
else
    log "INFO" "Building BLAST protein database from $QUERY_PROT ($NREF sequences)..."
    "$BLAST_MAKEBLASTDB" \
        -in "$QUERY_PROT" \
        -dbtype prot \
        -out "$DB_PATH" \
        -title "ARG_proteins" \
        -parse_seqids \
        2>&1 | tee -a "$LOG" \
        || die "makeblastdb failed"
    log "INFO" "BLAST database built successfully."
fi
ls -lh "$DB_DIR"/ | tee -a "$LOG"

# =============================================================================
# STEP 2 — tBLASTn: ALL SAMPLES vs ARG DATABASE
# =============================================================================

step_banner "2" "tBLASTn — $NSAMPLES assemblies vs ARG protein database"

OUTFMT="6 qseqid sseqid pident length qlen qcovs sstart send evalue bitscore"
BLAST_OK=0; BLAST_SKIP=0; BLAST_FAIL=0

for i in "${!FASTA_FILES[@]}"; do
    FA="${FASTA_FILES[$i]}"
    SAMPLE="${SAMPLES[$i]}"
    SP="${SAMPLE_SPECIES[$SAMPLE]}"
    OUT="$BLAST_DIR/${SAMPLE}_tblastn.tsv"

    if [[ -s "$OUT" ]]; then
        NHITS=$(wc -l < "$OUT")
        log "INFO" "[$((i+1))/$NSAMPLES] SKIP $SAMPLE ($SP) — already exists ($NHITS hits)"
        (( BLAST_SKIP++ )) || true
        continue
    fi

    log "INFO" "[$((i+1))/$NSAMPLES] tBLASTn: $SAMPLE ($SP)"
    "$BLAST_TBLASTN" \
        -query "$QUERY_PROT" \
        -subject "$FA" \
        -out "$OUT" \
        -outfmt "$OUTFMT" \
        -evalue 1e-5 \
        -num_threads "$THREADS" \
        2>&1 | tee -a "$LOG"

    if [[ ${PIPESTATUS[0]} -ne 0 ]]; then
        log "ERROR" "tBLASTn FAILED for $SAMPLE — skipping"
        rm -f "$OUT"
        (( BLAST_FAIL++ )) || true
        continue
    fi

    NHITS=$(wc -l < "$OUT")
    log "INFO" "  -> $NHITS raw hits -> $OUT"
    (( BLAST_OK++ )) || true
done

log "INFO" ""
log "INFO" "tBLASTn summary: $BLAST_OK run, $BLAST_SKIP skipped, $BLAST_FAIL failed"
[[ $BLAST_FAIL -gt 0 ]] && log "WARN" "$BLAST_FAIL samples failed — absent from downstream results"

# =============================================================================
# STEP 3 — FILTER BLAST HITS (genus-aware identity thresholds)
# =============================================================================

step_banner "3" "Filter BLAST hits by genus-aware identity and coverage thresholds"

SUMMARY="$FILTERED_DIR/ARG_hits_filtered.tsv"
echo -e "Sample\tSpecies\tGene\tDrugClass\tOrganism\tContig\tIdentity\tAlnLen\tQlen\tQcov\tStart\tEnd\tEvalue\tBitscore" \
    > "$SUMMARY"

TOTAL_PASS=0

for i in "${!FASTA_FILES[@]}"; do
    SAMPLE="${SAMPLES[$i]}"
    SP="${SAMPLE_SPECIES[$SAMPLE]}"
    GENUS="${SP%%_*}"
    INFILE="$BLAST_DIR/${SAMPLE}_tblastn.tsv"
    OUTFILE="$FILTERED_DIR/${SAMPLE}_filtered.tsv"

    [[ -f "$INFILE" ]] || { log "WARN" "No BLAST results for $SAMPLE — skipping"; continue; }

    ID_THRESH="${IDENTITY_BY_GENUS[$GENUS]:-$DEFAULT_IDENTITY}"

    log "INFO" "Filtering $SAMPLE ($SP) — identity >=${ID_THRESH}%, qcov >=${QCOV_THRESH}%"

    echo -e "Sample\tSpecies\tGene\tDrugClass\tOrganism\tContig\tIdentity\tAlnLen\tQlen\tQcov\tStart\tEnd\tEvalue\tBitscore" \
        > "$OUTFILE"

    awk -v sample="$SAMPLE" \
        -v species="$SP" \
        -v id_thresh="$ID_THRESH" \
        -v qcov_thresh="$QCOV_THRESH" \
        'BEGIN { OFS="\t"; pass=0; fail=0 }
        {
            qseqid=$1; sseqid=$2; pident=$3; alnlen=$4; qlen=$5
            qcovs=$6; sstart=$7; send=$8; evalue=$9; bitscore=$10
            n = split(qseqid, parts, "|")
            gene = parts[1]
            drug = (n>=2) ? parts[2] : "unknown"
            org  = (n>=3) ? parts[3] : "unknown"
            if (pident+0 >= id_thresh && qcovs+0 >= qcov_thresh) {
                print sample, species, gene, drug, org, sseqid, pident, alnlen, qlen, qcovs, sstart, send, evalue, bitscore
                pass++
            } else { fail++ }
        }
        END {
            printf "  -> %s (%s): PASS=%d  FAIL=%d\n", sample, species, pass, fail > "/dev/stderr"
        }' "$INFILE" 2>&1 >> "$OUTFILE" | tee -a "$LOG"

    tail -n +2 "$OUTFILE" >> "$SUMMARY"
    NPASS=$(tail -n +2 "$OUTFILE" | wc -l)
    log "INFO" "  $SAMPLE: $NPASS hits passed -> $OUTFILE"
    (( TOTAL_PASS += NPASS )) || true
done

log "INFO" ""
log "INFO" "Filtering complete. Total PASS hits: $TOTAL_PASS"
log "INFO" "Combined filtered table: $SUMMARY"
log "INFO" ""
log "INFO" "Per-gene hit counts across all samples:"
tail -n +2 "$SUMMARY" | awk -F'\t' '{print $3}' | sort | uniq -c | sort -rn | \
    awk '{printf "  %-25s %d hits\n", $2, $1}' | tee -a "$LOG"

# =============================================================================
# STEP 4 — BEST HIT PER GENE PER SAMPLE + PRESENCE/ABSENCE MATRIX
# =============================================================================

step_banner "4" "Select best hit per gene per sample — build presence/absence matrix"

BEST="$BEST_DIR/ARG_best_hits.tsv"
MATRIX="$BEST_DIR/ARG_presence_matrix.tsv"
MISSING="$BEST_DIR/ARG_missing_genes.tsv"

[[ -s "$SUMMARY" ]] || die "No filtered hits ($SUMMARY empty) — cannot proceed"

log "INFO" "Selecting best hit per gene per sample (by bitscore)..."
head -1 "$SUMMARY" > "$BEST"

awk -F'\t' '
NR==1 { next }
{
    key = $1 "\t" $3   # sample + gene
    bitscore = $14 + 0
    if (!(key in best) || bitscore > best_score[key]) {
        best[key] = $0
        best_score[key] = bitscore
    }
}
END { for (key in best) print best[key] }
' "$SUMMARY" | sort -k1,1 -k3,3 >> "$BEST"

NBEST=$(tail -n +2 "$BEST" | wc -l)
log "INFO" "  Best hits selected: $NBEST"

log "INFO" "Building presence/absence matrix..."
mapfile -t MATRIX_SAMPLES < <(tail -n +2 "$BEST" | awk -F'\t' '{print $1}' | sort -u)
mapfile -t MATRIX_GENES   < <(tail -n +2 "$BEST" | awk -F'\t' '{print $3}' | sort -u)

printf "Gene\tDrugClass" > "$MATRIX"
for S in "${MATRIX_SAMPLES[@]}"; do
    SP="${SAMPLE_SPECIES[$S]:-Unknown_sp}"
    printf "\t%s|%s" "$S" "$SP" >> "$MATRIX"
done
printf "\n" >> "$MATRIX"

for GENE in "${MATRIX_GENES[@]}"; do
    DRUG=$(awk -F'\t' -v g="$GENE" 'NR>1 && $3==g {print $4; exit}' "$BEST")
    printf "%s\t%s" "$GENE" "$DRUG" >> "$MATRIX"
    for S in "${MATRIX_SAMPLES[@]}"; do
        HIT=$(awk -F'\t' -v g="$GENE" -v s="$S" \
            'NR>1 && $3==g && $1==s {printf "%.1f%%", $7}' "$BEST")
        printf "\t%s" "${HIT:-—}" >> "$MATRIX"
    done
    printf "\n" >> "$MATRIX"
done

log "INFO" ""
log "INFO" "Presence/absence matrix:"
column -t -s $'\t' "$MATRIX" | tee -a "$LOG"

printf "Gene\tSample\tSpecies\tBestRawIdentity\tBestRawCoverage\tReason\n" > "$MISSING"
NMISSING=0
for GENE in "${EXPECTED_GENES[@]}"; do
    for S in "${MATRIX_SAMPLES[@]}"; do
        HIT=$(awk -F'\t' -v g="$GENE" -v s="$S" 'NR>1 && $3==g && $1==s' "$BEST")
        if [[ -z "$HIT" ]]; then
            SP="${SAMPLE_SPECIES[$S]:-Unknown_sp}"
            RAW_FILE="$BLAST_DIR/${S}_tblastn.tsv"
            RAW=""
            [[ -f "$RAW_FILE" ]] && RAW=$(grep "^${GENE}|" "$RAW_FILE" 2>/dev/null | sort -t$'\t' -k3 -rn | head -1 || true)
            if [[ -z "$RAW" ]]; then
                printf "%s\t%s\t%s\t—\t—\tNo BLAST hit found\n" "$GENE" "$S" "$SP" >> "$MISSING"
            else
                RAW_ID=$(echo  "$RAW" | awk -F'\t' '{printf "%.1f%%", $3}')
                RAW_COV=$(echo "$RAW" | awk -F'\t' '{printf "%.0f%%", $6}')
                printf "%s\t%s\t%s\t%s\t%s\tBelow threshold\n" "$GENE" "$S" "$SP" "$RAW_ID" "$RAW_COV" >> "$MISSING"
            fi
            (( NMISSING++ )) || true
        fi
    done
done

log "INFO" ""
log "INFO" "Missing gene report: $NMISSING gene x sample combinations absent -> $MISSING"

# =============================================================================
# STEP 5 — MINIPROT
# =============================================================================

step_banner "5" "Miniprot — splice-aware protein-to-genome alignment ($NSAMPLES samples)"

log "INFO" "Miniprot version: $("$MINIPROT_CMD" --version 2>&1)"
MINIPROT_OK=0; MINIPROT_FAIL=0

for i in "${!FASTA_FILES[@]}"; do
    FA="${FASTA_FILES[$i]}"
    SAMPLE="${SAMPLES[$i]}"
    SP="${SAMPLE_SPECIES[$SAMPLE]}"
    OUTGFF="$MINIPROT_DIR/${SAMPLE}_miniprot.gff"
    MINILOG="$LOG_DIR/${SAMPLE}_miniprot.log"

    if [[ -s "$OUTGFF" ]]; then
        NHITS=$(grep -c "^##PAF" "$OUTGFF" 2>/dev/null || echo 0)
        log "INFO" "[$((i+1))/$NSAMPLES] SKIP $SAMPLE ($SP) — GFF exists ($NHITS hits)"
        continue
    fi

    log "INFO" "[$((i+1))/$NSAMPLES] Miniprot: $SAMPLE ($SP)"
    "$MINIPROT_CMD" \
        --gff \
        --outs=0.5 \
        --outc=0.5 \
        -t "$THREADS" \
        "$FA" \
        "$QUERY_PROT" \
        > "$OUTGFF" \
        2> "$MINILOG"

    if [[ $? -ne 0 ]]; then
        log "ERROR" "Miniprot FAILED for $SAMPLE ($SP) — see $MINILOG"
        rm -f "$OUTGFF"
        (( MINIPROT_FAIL++ )) || true
        continue
    fi

    NHITS=$(grep -c "^##PAF" "$OUTGFF" 2>/dev/null || echo 0)
    log "INFO" "  -> $NHITS protein mappings -> $OUTGFF"
    (( MINIPROT_OK++ )) || true
done

log "INFO" ""
log "INFO" "Miniprot summary: $MINIPROT_OK run, $MINIPROT_FAIL failed"

# =============================================================================
# STEP 6 — EXTRACT SPLICED CDS AND TRANSLATE (extract_cds.py)
# =============================================================================

step_banner "6" "Extract spliced CDS from Miniprot GFF and translate to protein"

log "INFO" "Running extract_cds.py..."
python3 "$SELF_DIR/extract_cds.py" \
    --fasta-dir "$FASTA_DIR" \
    --gff-dir "$MINIPROT_DIR" \
    --species-map "$SPECIES_TSV_RESOLVED" \
    --out-dir "$PROT_DIR" \
    --bedtools "$BEDTOOLS_CMD" \
    --ref-proteins "$QUERY_PROT" \
    2>&1 | tee -a "$LOG"

NPROT=$(ls "$PROT_DIR"/*.faa 2>/dev/null | wc -l)
log "INFO" "Protein FASTAs written: $NPROT files in $PROT_DIR"
for F in "$PROT_DIR"/*.faa; do
    [[ -f "$F" ]] || continue
    NSEQ=$(grep -c "^>" "$F" 2>/dev/null || echo 0)
    log "INFO" "  $(basename "$F"): $NSEQ sequences"
done

# =============================================================================
# STEP 7 — MAFFT PROTEIN MSA
# =============================================================================

step_banner "7" "MAFFT — protein multiple sequence alignment"

log "INFO" "MAFFT version: $("$MAFFT_CMD" --version 2>&1 | head -1)"
MSA_OK=0; MSA_SKIP=0; MSA_FAIL=0

for INFILE in "$PROT_DIR"/*.faa; do
    [[ -f "$INFILE" ]] || continue
    GENE=$(basename "$INFILE" _proteins.faa)
    ALNFILE="$ALN_DIR/${GENE}_prot_aligned.faa"
    MAFFT_LOG="$LOG_DIR/${GENE}_mafft.log"

    if [[ -s "$ALNFILE" ]]; then
        NOUT=$(grep -c "^>" "$ALNFILE" 2>/dev/null || echo 0)
        log "INFO" "SKIP $GENE — alignment exists ($NOUT sequences)"
        (( MSA_SKIP++ )) || true; continue
    fi

    NSEQ=$(grep -c "^>" "$INFILE")
    log "INFO" "Aligning $GENE ($NSEQ sequences)..."

    if [[ $NSEQ -lt 2 ]]; then
        log "WARN" "  Only $NSEQ sequence — copying as-is (no alignment needed)"
        cp "$INFILE" "$ALNFILE"
        (( MSA_OK++ )) || true; continue
    fi

    "$MAFFT_CMD" --localpair --maxiterate 1000 --reorder --thread "$THREADS" \
        "$INFILE" > "$ALNFILE" 2> "$MAFFT_LOG"

    if [[ $? -ne 0 || ! -s "$ALNFILE" ]]; then
        log "ERROR" "MAFFT FAILED for $GENE — see $MAFFT_LOG"
        rm -f "$ALNFILE"
        (( MSA_FAIL++ )) || true; continue
    fi

    NOUT=$(grep -c "^>" "$ALNFILE")
    ALN_LEN=$(awk '!/^>/{seq=seq$0} /^>/{if(seq){print length(seq);seq=""}} END{if(seq)print length(seq)}' \
              "$ALNFILE" | head -1)
    log "INFO" "  -> $NOUT sequences, alignment length ${ALN_LEN} aa -> $ALNFILE"
    (( MSA_OK++ )) || true
done

log "INFO" ""
log "INFO" "MAFFT summary: $MSA_OK aligned, $MSA_SKIP skipped, $MSA_FAIL failed"

# =============================================================================
# STEP 8 — MUTATION ANNOTATION (calls your existing annotate script)
# =============================================================================

step_banner "8" "Mutation annotation — known resistance sites + novel variants"

ANNOT_WRAPPER="$OUTBASE/annotate_mutations_run.py"
sed \
    "s|ALNDIR  = \"./ARG_protein_alignments\"|ALNDIR  = \"$ALN_DIR\"|g" \
    "$ANNOTATE_SCRIPT" | \
sed \
    "s|OUTDIR  = \"./ARG_mutations\"|OUTDIR  = \"$MUT_DIR\"|g" | \
sed \
    "s|MATRIX  = \"./ARG_best_hits/ARG_presence_matrix.tsv\"|MATRIX  = \"$MATRIX\"|g" \
    > "$ANNOT_WRAPPER"

# Sanity check that the path substitution actually took effect — if your
# annotate script uses different variable names than ALNDIR/OUTDIR, this
# will catch it instead of silently running against the wrong directories.
if ! grep -q "ALNDIR = \"$ALN_DIR\"" "$ANNOT_WRAPPER"; then
    log "WARN" "Could not confirm ALNDIR substitution in $ANNOTATE_SCRIPT — check that"
    log "WARN" "variable name and quoting match 'ALNDIR = \"./ARG_protein_alignments\"' exactly."
fi
if ! grep -q "OUTDIR = \"$MUT_DIR\"" "$ANNOT_WRAPPER"; then
    log "WARN" "Could not confirm OUTDIR substitution in $ANNOTATE_SCRIPT — check that"
    log "WARN" "variable name and quoting match 'OUTDIR = \"./ARG_mutations\"' exactly."
fi

log "INFO" "Running mutation annotator ($ANNOTATE_SCRIPT)..."
python3 "$ANNOT_WRAPPER" 2>&1 | tee -a "$LOG"

# =============================================================================
# STEP 9 — BUILD CONSOLIDATED EXCEL REPORT
# =============================================================================

step_banner "9" "Build consolidated Excel report"

python3 "$SELF_DIR/build_excel_report.py" \
    --outbase "$OUTBASE" \
    --report "$REPORT_XLSX" \
    --species-map "$SPECIES_TSV_RESOLVED" \
    2>&1 | tee -a "$LOG"

if [[ -f "$REPORT_XLSX" ]]; then
    log "INFO" "Excel report written: $REPORT_XLSX"
else
    log "WARN" "Excel report was not created — check messages above."
fi

# =============================================================================
# FINAL SUMMARY
# =============================================================================

log_section "PIPELINE COMPLETE — FINAL SUMMARY"

log "INFO" "All output in: $OUTBASE"
log "INFO" "Final report  : $REPORT_XLSX"
log "INFO" ""

if [[ -f "$MUT_DIR/ALL_mutations.tsv" ]]; then
    NKNOWN=$(awk -F'\t' 'NR>1 && $8=="KNOWN_RESISTANCE"' "$MUT_DIR/ALL_mutations.tsv" | wc -l)
    NNOVEL=$(awk -F'\t' 'NR>1 && $8=="NOVEL_NONCONSERVATIVE"' "$MUT_DIR/ALL_mutations.tsv" | wc -l)
    NTOTAL=$(tail -n +2 "$MUT_DIR/ALL_mutations.tsv" | wc -l)
    log "INFO" "Mutation annotation summary:"
    log "INFO" "  Total mutations annotated : $NTOTAL"
    log "INFO" "  Known resistance mutations: $NKNOWN"
    log "INFO" "  Novel non-conservative    : $NNOVEL"
fi

log "INFO" ""
log "INFO" "Samples processed : $NSAMPLES (${NUNMATCHED} unmatched to sample sheet)"
log "INFO" "tBLASTn           : $BLAST_OK run, $BLAST_SKIP skipped, $BLAST_FAIL failed"
log "INFO" "Miniprot          : $MINIPROT_OK run, $MINIPROT_FAIL failed"
log "INFO" "MAFFT             : $MSA_OK aligned, $MSA_SKIP skipped, $MSA_FAIL failed"
log "INFO" "Finished at       : $(date '+%Y-%m-%d %H:%M:%S')"
