# DeepVir 2.0: Reproducible Viral Discovery Pipeline

[![Version](https://img.shields.io/badge/version-2.0-emerald.svg)](README.md)
[![Python](https://img.shields.io/badge/python-≥3.8-blue.svg)](https://www.python.org/)
[![Snakemake](https://img.shields.io/badge/snakemake-≥9.0.0-brightgreen.svg)](https://snakemake.readthedocs.io)
[![Conda-Env](https://img.shields.io/badge/conda-env-green.svg)](pipeline/workflow/envs/DeepVir.yaml)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-yellow.svg)](docs/LICENSE)

<p align="center">
  <img src="pipeline/resources/logo/DeepVir_Logo.png" width="300" alt="DeepVir Logo">
</p>

> [!TIP]
> **New to DeepVir?** Start with our **[Local Usage & 1st Time Setup](docs/local_use.md)** to quickly set up Conda, prepare lightweight test databases, and run the pipeline via the **Python CLI** or **1-Click Desktop GUI**.

---

## Table of Contents

- [Introduction](#introduction)
- [Repository Architecture](#repository-architecture)
- [Pipeline Presentation](#pipeline-presentation)
- [Requirements & Dependencies](#requirements--dependencies)
- [Quick Start & Execution (Python)](#quick-start--execution-python)
- [Tutorials & Guides](#tutorials--guides)
- [Contributing](#contributing)
- [License](#license)
- [Author](#author)

## Introduction

**DeepVir** is a comprehensive and scalable Snakemake workflow orchestrated in **pure Python** for the detection of novel viruses within High-Throughput Sequencing (HTS) data. The pipeline works seamlessly with both short-read (Illumina) and long-read (Nanopore/PacBio) metagenomic and metatranscriptomic datasets across **Linux**, **macOS** (Intel & Apple Silicon), **Windows (via WSL2 bridge)**, and **HPC (Slurm)** clusters.

## Repository Architecture

DeepVir is organized into three main directories plus root launchers:

```text
DeepVir/
├── DeepVir.py                  # Universal Cross-Platform Python Executor (CLI + GUI + WSL Bridge)
├── DeepVir_gui.bat             # 1-Click Desktop Launcher for Windows (with WSL fallback)
├── DeepVir_gui.command         # 1-Click Desktop Launcher for macOS (Finder)
├── DeepVir_gui.sh              # 1-Click Desktop Launcher for Linux / WSL
├── pipeline/                   # 1. Pipeline Backend & Shiny Web UI Engine
│   ├── config/                 # Global workflow parameters (config.yaml)
│   ├── web/                    # Shiny for Python Web Dashboard & Detached Job Manager
│   ├── gui/                    # Legacy Tkinter Desktop GUI (optional via --legacy-tk-gui)
│   ├── profiles/               # Snakemake execution profiles (local, profile_slurm)
│   ├── resources/              # Databases, HMM models (PalmAnnot), and logos
│   └── workflow/               # Snakemake Snakefile, modular rules (.smk), Conda envs & scripts
├── docs/                       # 2. License & Markdown Documentation / Tutorials
└── logs/                       # 3. Centralized Execution Logs, Rule Logs & Run Overrides
```

## Pipeline Presentation

```mermaid
graph TD;
    A[Raw Reads fastq.gz] --> B(fastp Quality Control);
    B -->|Filtered Reads| C{Analysis Path};
    C -->|Read-Level Taxonomy| D[Kraken2, Diamond & MEGAN];
    C -->|De Novo Assembly| E[SPAdes / Megahit / Flye / Raven];
    
    E -->|Contigs| F(Diamond Annotation vs NR);
    E -->|Contigs| G(Kraken2 Annotation);
    E -->|Contigs| H(Dark Matter Module);
    
    H -->|ORF Prediction & HMM| I(PalmAnnot2);
    H -->|Optional| J(RVDB Screening);
    I -->|Taxonomy Summarization| K[Final RdRp Hits & Annotations];

    D --> L[Krona & MultiQC Report Dashboards];
    F --> L;
    K --> L;
    F --> K;
    J --> K;
```

## Requirements & Dependencies

### Recommended Hardware Specs
- **Memory (RAM)**: Minimum 32GB (for metaSPAdes/rnaviral assembly). 64GB+ recommended for large metatranscriptomic datasets.
- **CPU**: 8–16+ cores recommended.
- **Disk Space**: At least 100GB+ available space to store external databases on local machines or HPC clusters.

### Dependencies (Python, Conda & Databases)
- **Python 3.8+** (standard library only for the orchestrator `DeepVir.py`).
- **Conda / Mamba / Miniforge**: DeepVir uses Snakemake's native `--use-conda` integration to automatically provision isolated tool environments defined in [`pipeline/workflow/envs/`](pipeline/workflow/envs).
- **Databases**: See **[Local Usage & 1st Time Setup](docs/local_use.md)** for lightweight test databases and **[Full Databases Setup](docs/full_databases_setup.md)** for full production databases (Kraken2 & NCBI NR for DIAMOND).

## Quick Start & Execution (Python)

The [`DeepVir.py`](DeepVir.py) script is the universal Python entry point. It detects your operating system (Linux, macOS, or Windows with automatic WSL path translation), activates the `DeepVir` Conda environment, generates `logs/run_overrides.yaml`, and orchestrates Snakemake.

### 1. Clone the repository

```bash
git clone https://github.com/matheus-cosentino/DeepVir.git
cd DeepVir
```

### 2. Launch the Interactive Web Dashboard (Shiny for Python — 1-Click or CLI)

- **Windows (WSL2, zero WSLg)**: Double-click **`DeepVir_gui.bat`**
- **macOS**: Double-click **`DeepVir_gui.command`**
- **Linux / VM / HPC**: Run **`./DeepVir_gui.sh`**
- **Any OS via Python**:
  ```bash
  python3 DeepVir.py --web
  # Remote VM / HPC (access via SSH tunnel: ssh -L 8765:127.0.0.1:8765 user@host):
  python3 DeepVir.py --web --host 127.0.0.1 --port 8765 --no-browser
  ```
  *(Note: Running `python3 DeepVir.py` with no arguments also launches the Shiny Web Dashboard automatically. Jobs run completely detached, so you can close the browser or shut down the UI after launching.)*

### 3. Command-Line Interface (CLI) Usage

Verify the CLI options with:

```bash
python DeepVir.py --help
```

```text
usage: DeepVir.py [-h] [-v] [-g] [--input DIR] [--output DIR] [--sra FILE]
                  [--jobs INT] [--profile NAME] [--temp-dir DIR]
                  [--diamond_db FILE] [--kraken2_db DIR] [--reads-kraken]
                  [--reads-diamond] [--assembly]
                  [--assembler {spades,megahit,flye,raven,medaka_flye,medaka_raven}]
                  [--fastp-length INT] [--fastp-quality INT] [--kraken2]
                  [--diamond] [--darkmatter] [--rvdb] [--remove-download]
                  [--download-only] [--dry-run]

DeepVir: Viral Metagenomics & 'Dark Matter' Discovery (Universal Python Executor)

options:
  -h, --help            show this help message and exit
  -v, --version         Show version
  -g, --gui             Launch interactive Desktop GUI (Python/Tkinter)

Input / Output & Execution:
  --input DIR           Directory containing raw reads (.fastq.gz) or contigs (.fasta)
  --output DIR          Directory where results will be saved
  --sra FILE            Text file containing SRA Accession IDs for download
  --jobs INT            Number of parallel jobs/cores (default: 15)
  --profile NAME        Snakemake profile under pipeline/profiles/ (default: local)
  --temp-dir DIR        Temporary scratch directory (default: /tmp)

Database Overrides:
  --diamond_db FILE     External Diamond database (.dmnd)
  --kraken2_db DIR      External Kraken2 database directory (hash.k2d, opts.k2d, taxo.k2d)

Analysis Module Toggles:
  --reads-kraken        Taxonomic classification of raw reads using Kraken2
  --reads-diamond       Taxonomic classification of raw reads using DIAMOND + MEGAN
  --assembly            Enable de novo assembly of reads into contigs
  --assembler {spades,megahit,flye,raven,medaka_flye,medaka_raven}
                        Select de novo assembler engine (default: spades)
  --fastp-length INT    Minimum read length filter for fastp
  --fastp-quality INT   Minimum Phred quality score for fastp
  --kraken2             Taxonomic classification of assembled contigs using Kraken2
  --diamond             Taxonomic classification of assembled contigs using DIAMOND
  --darkmatter          Enable 'dark matter' module to search for RdRp signatures
  --rvdb                Enable optional RVDB validation on dark matter ORFs
  --remove-download     Remove SRA raw files after workflow completion
  --download-only       Download SRA files only and stop before analysis
  --dry-run             Run Snakemake in dry-run mode (preview DAG only)
```

## Tutorials & Guides

To make it easier to navigate, all documentation is available in [`docs/`](docs/):

- **[Local Usage & 1st Time Setup](docs/local_use.md)**: Start here! Learn how to install Conda, prepare lightweight test databases, and run DeepVir locally with Python.
- **[Web Dashboard Guide (Shiny for Python)](docs/web_gui.md)**: Setup, remote VM/HPC SSH tunneling, detached background job execution, and shutting down the UI while Snakemake continues.
- **[Desktop GUI Guide (Legacy Tkinter)](docs/desktop_gui.md)**: Reference for the legacy desktop interface (`--legacy-tk-gui`).
- **[Full Databases Setup](docs/full_databases_setup.md)**: Instructions on how to download and format full production databases for Kraken2 and DIAMOND (NR).
- **[HPC (Slurm) Usage Guide](docs/hpc_use.md)**: Instructions for running the pipeline on an HPC cluster using `python3 DeepVir.py --profile profile_slurm`.
- **[Advanced Configuration Tutorial](docs/advanced_tutorial.md)**: Practical guidance on `fastp` tuning, assembler selection, SPAdes settings, and long-read assembly parameters.
- **[Working with Public Data (SRA)](docs/public_data_usage.md)**: Learn how to incorporate publicly available NCBI SRA runs directly into the pipeline.
- **[Expected Outputs & Logs](docs/expected_outputs.md)**: Detailed reference of the files generated in `results/` and execution logs in `logs/`.
- **[Pipeline Structure & DAGs](docs/structure_and_dags/workflow_structure.md)**: Detailed documentation of the 3-directory repository architecture and execution DAGs (EN / PT / FR).

## Contributing
Contributions are welcome! If you find a bug or have a suggestion for improvement, please open an issue.

## License
This project is licensed under the [GNU General Public License v3.0](docs/LICENSE).

## Author
MSc. Matheus Cosentino

---
<div align="center">
  <img src="pipeline/resources/logo/LDDV.png" width="200" alt="LDDV Logo" style="display: inline-block; margin-left: 10px;">
  <img src="pipeline/resources/logo/index.png" width="200" alt="Transvhmi Logo" style="display: inline-block; margin-left: 10px;">
</div>
