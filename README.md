# ARG Analysis Pipeline

Antifungal resistance gene (ARG) detection pipeline for fungal genome assemblies.
Given a folder of FASTA assemblies and an Excel sample sheet with Kraken species
assignments, the pipeline runs tBLASTn → hit filtering → Miniprot splice-aware
alignment → CDS extraction → MAFFT multiple sequence alignment → mutation
annotation, and produces a consolidated Excel report.

Developed and validated on 58 fungal keratitis isolates (*Fusarium falciforme*,
*Fusarium keratoplasticum*, *Aspergillus flavus*, *Aspergillus fumigatus*).

---

## Folder structure

```
arg_pipeline/
├── arg_pipeline.sh              # main pipeline script (submit this)
├── arg_analysis.yml             # conda environment definition
├── setup.sh                     # one-time setup helper
├── scripts/
│   ├── load_species_map.py      # parses the Excel sample sheet
│   ├── extract_cds.py           # extracts spliced CDS from Miniprot GFF
│   └── build_excel_report.py   # assembles the final Excel report
├── database/
│   └── ARG_all_proteins.faa    # 21 ARG reference protein sequences
│       annotate_motations.py   # mutation annotation script
└── docs/
    └── README.md               # this file
```

---

## Requirements

- Linux HPC with PBS job scheduler
- [Miniconda3](https://docs.conda.io/en/latest/miniconda.html) installed
- All tools installed via the provided conda environment (see Setup)

---

## Setup (one time only)

### 1. Clone or copy the pipeline folder

Copy the entire `arg_pipeline/` folder to your working directory on the HPC.
All commands below assume you are in the **parent** directory that contains
`arg_pipeline/` — for example `~/mahak`.

```bash
cd ~/mahak
ls arg_pipeline/   # should show arg_pipeline.sh, scripts/, database/, etc.
```

### 2. Create the conda environment

```bash
conda env create -f arg_pipeline/arg_analysis.yml
```

This installs BLAST+, Miniprot, MAFFT, bedtools, Python 3.11, and openpyxl.
It only needs to be done once. To verify:

```bash
conda activate arg_analysis
which tblastn miniprot mafft bedtools   # should all print paths
conda deactivate
```

---

## Running the pipeline

### Step 1 — Prepare your FASTA folder

Put all your assembly FASTA files in one folder. Supported extensions:
`.fa`, `.fasta`, `.fna`. Example:

```
fasta_files/
├── C142_fungi.p_ctg.fa
├── C144_fungi.p_ctg.fa
└── ...
```

### Step 2 — Prepare the sample sheet

Create an Excel file (`.xlsx`) with at minimum two columns:

| Sample_ID | Kraken_Species |
|-----------|----------------|
| C142 | Aspergillus flavus |
| C144 | Fusarium falciforme |
| C148 | Fusarium falciforme |

- The column headers are flexible — the pipeline auto-detects any header
  containing "sample" or "species" (case-insensitive).
- Species names can have spaces or underscores — they are normalised
  automatically (e.g. `Fusarium falciforme` → `Fusarium_falciforme`).
- Sample IDs must be a **prefix** of the FASTA filename
  (e.g. `C142` matches `C142_fungi.p_ctg.fa`).



### Step 3 — Submit the pipeline

From your working directory (e.g. `~/mahak`):

```bash
qsub -v "SHEET=my_samples.xlsx,FASTA=fasta_files,OUTDIR=ARG_analysis_batch3" \
    arg_pipeline/arg_pipeline.sh
```

| Variable | Description |
|----------|-------------|
| `SHEET`  | Path to your Excel sample sheet |
| `FASTA`  | Path to folder containing assembly FASTA files |
| `OUTDIR` | Output directory (will be created automatically) |

Optional variables:

| Variable | Default | Description |
|----------|---------|-------------|
| `REF_PROT` | `arg_pipeline/database/ARG_all_proteins.faa` | ARG reference proteins |
| `ANNOTATE` | `arg_pipeline/database/annotate_motations.py` | Mutation annotation script |

Monitor the job:

```bash
qstat -u $USER
tail -f ARG_analysis_batch3/arg_pipeline.log
```

### Step 4 — Check the output

When the job finishes, you should see:

```
ARG_analysis_batch3/
├── arg_pipeline.log             # full run log
├── ARG_analysis_report.xlsx     # final consolidated report  ← main output
├── ARG_blast_results/           # raw tBLASTn hit tables
├── ARG_filtered/                # hits after identity/coverage filtering
├── ARG_best_hits/               # best hit per gene per sample
│   ├── ARG_best_hits.tsv
│   ├── ARG_presence_matrix.tsv
│   └── ARG_missing_genes.tsv
├── ARG_miniprot/                # Miniprot GFF3 files + extracted proteins
├── ARG_protein_alignments/      # MAFFT alignments per gene family
├── ARG_mutations/               # mutation tables per gene + ALL_mutations.tsv
└── logs/                        # per-sample tool logs
```

The main deliverable is **`ARG_analysis_report.xlsx`**, which contains:

| Sheet | Contents |
|-------|----------|
| `Sample_Overview` | Sample ID, species, genus for all samples |
| `Presence_Absence` | Gene × sample matrix with identity % |
| `BLAST_Best_Hits` | Best tBLASTn hit per gene per sample |
| `Missing_Genes` | Genes absent per sample with reason |
| `All_Mutations` | All annotated amino acid changes |
| `Known_Site_Novel_AA` | Mutations at known resistance positions |
| `Novel_Nonconservative` | Novel non-conservative substitutions |
| `Methods_Notes` | Run metadata and any warnings |

---

## Pipeline stages

| Step | Tool | What it does |
|------|------|--------------|
| 0 | — | Validates all inputs, tools, and the sample sheet |
| 1 | makeblastdb | Builds BLAST protein database from ARG references |
| 2 | tBLASTn | Searches all assemblies against ARG reference proteins |
| 3 | awk | Filters hits by identity (Aspergillus ≥80%, Fusarium ≥60%) and query coverage ≥60% |
| 4 | awk/bash | Selects best hit per gene per sample; builds presence/absence matrix |
| 5 | Miniprot | Splice-aware protein-to-genome alignment (handles unannotated genomes) |
| 6 | Python + bedtools | Extracts spliced CDS, translates to protein, prepends reference sequence |
| 7 | MAFFT | Multiple sequence alignment per gene family |
| 8 | Python | Mutation annotation against known resistance sites |
| 9 | Python + openpyxl | Builds consolidated Excel report |

Each step is **idempotent** — if output files already exist they are skipped,
so a failed job can be resubmitted and will continue from where it left off
without redoing completed work.

---

## Identity thresholds

The pipeline applies genus-aware identity thresholds during hit filtering:

| Genus | Identity threshold | Rationale |
|-------|--------------------|-----------|
| *Aspergillus* | 80% | Reference proteins derived from *A. fumigatus* Af293 (close relative) |
| *Fusarium* | 60% (default) | Reference proteins derived from *F. oxysporum* (more divergent) |
| Any other genus | 60% (default) | Conservative fallback |

To change thresholds, edit the `IDENTITY_BY_GENUS` array near the top of
`arg_pipeline.sh`:

```bash
declare -A IDENTITY_BY_GENUS=(
    [Aspergillus]=80
    [Candida]=70    # add new genera here
)
```

---

## Reference genes

The pipeline searches for 21 antifungal resistance gene targets:

| Gene family | Drug class |
|-------------|------------|
| CYP51A, CYP51A_TR34, CYP51A_Foxy, CYP51B_Foxy, CYP51C_Foxy | Azoles |
| hapE | Triazoles |
| FKS1, FKS2, FKS1_Fsol | Echinocandins |
| sdhB_Foxy, sdhC_Foxy, sdhD_Foxy | SDHIs |
| AbcA, AbcC, AbcC_Foxy, MfsA, MfsA_Foxy | Efflux pumps |
| Erg3, Erg3_Foxy, Erg6, Erg6_Foxy | Polyenes |

---

## Troubleshooting

**Job fails immediately with "directory not created"**
- Check `arg_pipeline.log` in your working directory (not in OUTDIR)
- Usually means a tool was not found or the sample sheet could not be parsed

**"No REF sequence" warnings in mutation step**
- Means `--ref-proteins` was not passed to `extract_cds.py`
- This is handled automatically — if you see 0 mutations, check the log for this warning

**0 mutations annotated**
- Check that species names in your sample sheet match what `annotate_motations.py` expects
- Samples labeled `Unknown_sp` will not get known-resistance calls

**tBLASTn takes too long**
- Increase walltime in the PBS header: `#PBS -l walltime=20:00:00`
- Each sample takes ~10–20 min; 58 samples ≈ 10–20 hours

**"Failed to activate conda environment"**
- Run `conda env create -f arg_pipeline/arg_analysis.yml` first
- Check that `/apps/miniconda3/etc/profile.d/conda.sh` exists on your system;
  if not, update the `source` line in `arg_pipeline.sh` to match your conda installation path

---

## Adding a new batch

1. Add new sample IDs and species to your Excel sheet
2. Place assemblies in the FASTA folder
3. Submit with a new `OUTDIR`:

```bash
qsub -v "SHEET=batch4_samples.xlsx,FASTA=batch4_fastas,OUTDIR=ARG_analysis_batch4" \
    arg_pipeline/arg_pipeline.sh
```

---

## Citation / pipeline origin

Pipeline developed by the Genomics Lab. Validated on 58 fungal keratitis
isolates (Batch 2, June 2026). Core tools:

- **BLAST+** — Camacho et al. (2009) BMC Bioinformatics
- **Miniprot** — Li (2023) Bioinformatics
- **MAFFT** — Katoh & Standley (2013) Molecular Biology and Evolution
- **bedtools** — Quinlan & Hall (2010) Bioinformatics
