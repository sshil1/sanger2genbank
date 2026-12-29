# sanger2genbank

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![DOI](https://img.shields.io/badge/DOI-pending_Zenodo_v1.0.0-lightgrey.svg)](https://zenodo.org/)

A reproducible **Snakemake** workflow for converting raw Sanger `.ab1` chromatograms into QC-filtered consensus sequences, BLAST-verified taxa, 6-frame protein-guided NCBI 5-column feature tables (`.tbl`), and validated `table2asn` (`.sqn`) submission packages.

## Workflow Overview

1. **`01_ab1_qc_merge.py`** — Phred/Mott quality trimming, optional forward/reverse mate-pair quality-weighted consensus merging, and length/ambiguity filtering.
2. **`02_blast_verify.py`** — Chunked, resumable `blastn` taxonomy verification (`remote` NCBI `nt` or `local` BLAST DB) with Entrez organism enrichment.
3. **`03_route_batches.py`** — Dynamic Snakemake `checkpoint` routing sequences into:
   - **Track A (`TrackA_Portal_Wizard/`)**: Inline-header `.fsa` files for NCBI web portal wizards (e.g., 16S rRNA and Influenza A).
   - **Track B (`TrackB_table2asn_SQN/`)**: Batch-grouped `.fsa` + `_source_modifiers.tsv` packages for `table2asn`.
4. **`04_annotate_tbl.py`** — Generates strand-oriented `.fsa` files (with `[gcode=...]`, `[moltype=...]`, and mitochondrial tags) and `.tbl` annotations using 6-frame protein-guided `CDS` mapping (plus `HSPA1A` 5'UTR/CDS, `D-loop`, `16S`/`18S rRNA`, and genomic marker fallbacks).
5. **`compile_and_validate_sqn`** — Runs NCBI `table2asn -V vb` per Track B batch, generates `.gbf` flatfiles, and parses `.val` reports (handling absent `.val` files cleanly when zero errors/warnings occur).
6. **`05_email_sqn.py`** — Standalone, opt-in Gmail SMTP dispatcher targeting `gb-sub@ncbi.nlm.nih.gov` (intentionally excluded from `rule all` to prevent accidental submissions).

## Installation

### 1. Clone and create the Conda/Mamba environment

```bash
git clone [https://github.com/replace_with_your_username/sanger2genbank.git](https://github.com/replace_with_your_username/sanger2genbank.git)
cd sanger2genbank
mamba env create -f workflow/envs/sanger2genbank.yaml
conda activate sanger2genbank
```

### 2. Install NCBI `table2asn`

Download the latest Linux `table2asn` binary from NCBI's ASN.1 converters FTP directory (`https://ftp.ncbi.nlm.nih.gov/asn1-converters/by_program/table2asn/`), extract it, make it executable, and place it on your `$PATH` (for example, inside `$CONDA_PREFIX/bin/`).

## Configuration

1. Copy the sanitized submission template and fill in your lab details locally (gitignored):
   ```bash
   cp config/template.sbt.example config/template.sbt
   ```
2. Edit `config/config.yaml` with your input `.ab1` folder, `sample_metadata.tsv`, `entrez_email`, QC cutoffs, BLAST mode (`remote` or `local`), and optional `--rename-tsv` / `--exclude-tsv` hygiene tables.
3. On WSL2, you can set `windows_mirror_dir` to automatically mirror final Track A and Track B outputs to a Windows drive.

## Usage

### Dry-run the DAG

```bash
snakemake --configfile config/config.yaml -n -p
```

### Execute the full `.ab1` → validated `.sqn` workflow

```bash
snakemake --configfile config/config.yaml --cores 4 --use-conda
```

*(On Snakemake 8+/9+, replace `--use-conda` with `--software-deployment-method conda` if prompted.)*

### Review outputs

Check `results/<run_name>/06_final/FINAL_SUBMISSION_MANIFEST.tsv` and inspect sample `.gbf` records under `results/<run_name>/05_sqn/<batch>/` before submitting.

### Dispatch Track B `.sqn` files (optional, manual confirmation required)

```bash
# Safe dry-run (lists validated batches and sizes; sends nothing)
snakemake --configfile config/config.yaml email_sqn_dryrun --cores 1

# Live send via Gmail App Password (prompts for YES + hidden password)
python3 workflow/scripts/05_email_sqn.py \
  --sqn-dir results/<run_name>/05_sqn \
  --sender your.email@example.org \
  --send
```

Track A batches (`07a_Bacterial_16S_rRNA.fsa` and `04_Viral_Influenza_A_H5.fsa`) are uploaded directly via the NCBI Submission Portal (`https://submit.ncbi.nlm.nih.gov/`).

## Reproducibility & Citation

See [CITATION.cff](CITATION.cff) for machine-readable citation metadata. After archiving a release on Zenodo, replace the placeholder DOI badge above with your **Concept DOI** badge and cite the specific **Version DOI** in manuscripts.

## License

Released under the [MIT License](LICENSE).
