#!/usr/bin/env python3
"""
DeepVir Web Backend - Pure Python Utilities (Zero GUI Toolkit Dependency)
=============================================================================
Extracts profile YAML management, CLI argument construction, log stage parsing,
server-side directory browsing, results scanning, and Dark Matter (RdRp & RVDB)
Hit-to-FASTA linking so the Shiny for Python UI stays lightweight and stateless.
=============================================================================
"""

from __future__ import annotations

import os
import re
from datetime import datetime
from pathlib import Path
from typing import Any

# Regular expression to strip ANSI escape sequences (colors and cursor control)
ANSI_ESCAPE_RE = re.compile(r"\x1b\[[0-9;?]*[a-zA-Z]|\x1b\][^\x07]*\x07")

# =============================================================================
# CORE PROJECT PATHS
# =============================================================================
WEB_DIR = Path(__file__).resolve().parent
PIPELINE_DIR = WEB_DIR.parent
PROJECT_DIR = PIPELINE_DIR.parent if (PIPELINE_DIR.parent / "DeepVir.py").exists() else PIPELINE_DIR
DOCS_DIR = PROJECT_DIR / "docs"
LOGS_DIR = PROJECT_DIR / "logs"
RUNS_DIR = LOGS_DIR / "runs"
PROFILES_DIR = PIPELINE_DIR / "profiles"
LOGO_DIR = PIPELINE_DIR / "resources" / "logo"

# Canonical rules and their descriptions for the Per-Rule Resource Editor
RULE_DEFINITIONS: list[tuple[str, str, str]] = [
    ("dedup_rvdb_prot_fasta", "RVDB DB Exact Deduplication (seqkit rmdup)", "Database Prep"),
    ("linclust_rvdb_prot_fasta", "RVDB DB 90% Clustering (DIAMOND linclust)", "Database Prep"),
    ("makedb_rvdb_prot_diamond", "Build Default DIAMOND DB (diamond makedb)", "Database Prep"),
    ("bwa_index_host", "BWA Index Host Genome", "Host Filtering"),
    ("host_filter_paired", "Host Read Depletion via BWA (Paired)", "Host Filtering"),
    ("host_filter_unpaired", "Host Read Depletion via BWA (Unpaired)", "Host Filtering"),
    ("spades", "De Novo Assembly (SPAdes)", "Assembly"),
    ("megahit", "De Novo Assembly (MEGAHIT)", "Assembly"),
    ("flye", "De Novo Assembly (Flye Long-Read)", "Assembly"),
    ("diamond_blastx_contigs", "DIAMOND BLASTx on Assembled Contigs", "DIAMOND & Taxonomy"),
    ("diamond_blastx_reads", "DIAMOND BLASTx on Filtered Reads", "DIAMOND & Taxonomy"),
    ("reads_diamond_daa", "DIAMOND DAA Alignment for MEGAN", "DIAMOND & Taxonomy"),
    ("map_accession_to_taxid", "NCBI Accession-to-TaxID Mapping", "DIAMOND & Taxonomy"),
    ("basta_search", "BASTA LCA Taxonomic Classification", "DIAMOND & Taxonomy"),
    ("kraken2_contigs", "Kraken2 Classification on Contigs", "Kraken2"),
    ("kraken2_reads_paired", "Kraken2 Classification on Paired Reads", "Kraken2"),
    ("kraken2_reads_unpaired", "Kraken2 Classification on Unpaired Reads", "Kraken2"),
    ("cd_hit", "CD-HIT ORF Clustering (Dark Matter)", "Dark Matter & Reports"),
    ("rvdb_search", "HMMER Search vs RVDB Viral Profiles", "Dark Matter & Reports"),
    ("krona_update_taxonomy", "Krona Taxonomy Database Update", "Dark Matter & Reports"),
]

RULE_LOOKUP: dict[str, tuple[str, str]] = {
    name: (desc, cat) for name, desc, cat in RULE_DEFINITIONS
}


# =============================================================================
# PROFILE YAML PARSER & WRITER (STDLIB ONLY)
# =============================================================================
def list_available_profiles() -> list[str]:
    profiles: list[str] = []
    if PROFILES_DIR.is_dir():
        for entry in sorted(PROFILES_DIR.iterdir()):
            if entry.is_dir() and (entry / "config.yaml").is_file():
                profiles.append(entry.name)
    return profiles or ["local", "profile_slurm"]


def get_profile_config_path(profile_name: str) -> Path:
    return PROFILES_DIR / profile_name / "config.yaml"


def parse_profile_yaml(profile_path: Path) -> dict[str, Any]:
    """
    Lightweight parser for Snakemake profile `config.yaml` (`local` or `profile_slurm`).
    Extracts top-level settings, `default-resources`, and `set-resources` per rule
    without requiring PyYAML.
    """
    data: dict[str, Any] = {
        "jobs": 8,
        "restart_times": 2,
        "latency_wait": 600,
        "runtime": "1-00:00:00",
        "is_slurm": False,
        "default_threads": 1,
        "default_mem_mb": 2000,
        "rules": {},
    }
    for rule_name, _, _ in RULE_DEFINITIONS:
        data["rules"][rule_name] = {"threads": 6, "mem_mb": 12000}

    if not profile_path.is_file():
        return data

    text = profile_path.read_text(encoding="utf-8", errors="replace")
    if "executor: slurm" in text or "profile_slurm" in str(profile_path):
        data["is_slurm"] = True
        data["default_mem_mb"] = 4000
        for rule_name, _, _ in RULE_DEFINITIONS:
            data["rules"][rule_name] = {"threads": 12, "mem_mb": 60000}

    section: str | None = None
    current_rule: str | None = None

    for raw_line in text.splitlines():
        line = raw_line.split("#", 1)[0].rstrip()
        if not line.strip():
            continue

        indent = len(line) - len(line.lstrip(" "))
        stripped = line.strip()

        if indent == 0:
            current_rule = None
            if stripped.startswith("default-resources:"):
                section = "default-resources"
                continue
            elif stripped.startswith("set-resources:"):
                section = "set-resources"
                continue
            else:
                section = None
                if ":" in stripped:
                    k, v = [p.strip() for p in stripped.split(":", 1)]
                    if k == "jobs" and v.isdigit():
                        data["jobs"] = int(v)
                    elif k == "restart-times" and v.isdigit():
                        data["restart_times"] = int(v)
                    elif k == "latency-wait" and v.isdigit():
                        data["latency_wait"] = int(v)
                    elif k == "runtime" and v:
                        data["runtime"] = v.strip("'\"")
                    elif k == "executor" and "slurm" in v:
                        data["is_slurm"] = True

        elif section == "default-resources" and indent >= 2:
            if ":" in stripped:
                k, v = [p.strip() for p in stripped.split(":", 1)]
                if k == "threads" and v.isdigit():
                    data["default_threads"] = int(v)
                elif k == "mem_mb" and v.isdigit():
                    data["default_mem_mb"] = int(v)

        elif section == "set-resources":
            if indent == 2 and stripped.endswith(":"):
                current_rule = stripped[:-1].strip()
                if current_rule not in data["rules"]:
                    data["rules"][current_rule] = {"threads": 6, "mem_mb": 12000}
            elif indent >= 4 and current_rule and ":" in stripped:
                k, v = [p.strip() for p in stripped.split(":", 1)]
                if k in ("threads", "cpus_per_task") and v.isdigit():
                    data["rules"][current_rule]["threads"] = int(v)
                elif k == "mem_mb" and v.isdigit():
                    data["rules"][current_rule]["mem_mb"] = int(v)

    return data


def write_profile_yaml(profile_path: Path, data: dict[str, Any]) -> None:
    """
    Serializes the profile settings (`default-resources` and `set-resources` per rule)
    back to `pipeline/profiles/<profile>/config.yaml`.
    """
    profile_path.parent.mkdir(parents=True, exist_ok=True)
    is_slurm = bool(data.get("is_slurm", False))
    title_str = "Unified Slurm Profile" if is_slurm else "Local Profile"

    lines = [
        "###################################################################################",
        f"#                              {title_str:<43}#",
        "#                         MSc. Matheus Cosentino                                  #",
        "#                         version: 2.0  |  10.2026                                #",
        "###################################################################################",
        "",
        "######################",
        "# --- 1. Params --- #",
        "#####################",
        f"jobs: {int(data.get('jobs', 8))}",
    ]

    if is_slurm:
        lines.extend([
            "executor: slurm",
            f"restart-times: {int(data.get('restart_times', 0))}",
            f"latency-wait: {int(data.get('latency_wait', 600))}",
            "keep-going: true",
            "rerun-incomplete: true",
            "use-conda: true",
            "show-failed-logs: true",
            f"runtime: {data.get('runtime', '1-00:00:00')}",
        ])
    else:
        lines.extend([
            f"restart-times: {int(data.get('restart_times', 2))}",
            "keep-going: true",
            "rerun-incomplete: true",
            "use-conda: true",
            "show-failed-logs: true",
        ])

    lines.extend([
        "",
        "#######################################",
        "# --- 2. Default Generic Resources --- #",
        "#######################################",
        "default-resources:",
        f"  threads: {int(data.get('default_threads', 1))}",
    ])
    if is_slurm:
        lines.append(f"  cpus_per_task: {int(data.get('default_threads', 1))}")
    lines.append(f"  mem_mb: {int(data.get('default_mem_mb', 2000))}")

    lines.extend([
        "",
        "#######################################",
        "# --- 3. Specific Rule Resources  --- #",
        "#######################################",
        "set-resources:",
    ])

    rules_dict = data.get("rules", {})
    ordered_names = [name for name, _, _ in RULE_DEFINITIONS]
    for extra in rules_dict:
        if extra not in ordered_names:
            ordered_names.append(extra)

    for rule_name in ordered_names:
        r_cfg = rules_dict.get(rule_name, {"threads": 6, "mem_mb": 12000})
        t_val = max(1, int(r_cfg.get("threads", 6)))
        m_val = max(512, int(r_cfg.get("mem_mb", 12000)))
        lines.append(f"  {rule_name}:")
        lines.append(f"    mem_mb: {m_val}")
        lines.append(f"    threads: {t_val}")
        if is_slurm:
            lines.append(f"    cpus_per_task: {t_val}")

    profile_path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


# =============================================================================
# TOKEN PARSERS & CLI ARGUMENT BUILDER
# =============================================================================
def parse_tokens(raw_text: str) -> list[str]:
    """Extracts unique comma/semicolon/whitespace-separated non-comment tokens."""
    tokens: list[str] = []
    if not raw_text:
        return tokens
    for line in raw_text.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        for tok in re.split(r"[,;\s]+", stripped):
            clean = tok.strip()
            if clean and not clean.startswith("#") and clean not in tokens:
                tokens.append(clean)
    return tokens


def validate_run_config(cfg: dict[str, Any]) -> list[str]:
    """Returns a list of blocking validation error messages, or empty list if valid."""
    errors: list[str] = []
    if not str(cfg.get("input_dir", "")).strip():
        errors.append("Input Directory (--input) cannot be empty.")
    if not str(cfg.get("output_dir", "")).strip():
        errors.append("Output Directory (--output) cannot be empty.")

    if cfg.get("mod_host_filter") and not parse_tokens(str(cfg.get("host_accession", ""))):
        errors.append(
            "Host Genome Filtering (--host-filter) is enabled, but no NCBI Host Accession was provided."
        )

    if cfg.get("mod_assembly"):
        assemblers = cfg.get("assemblers") or []
        if not assemblers:
            errors.append(
                "De Novo Assembly (--assembly) is enabled, but no assembler engine was selected."
            )

    return errors


def build_deepvir_command_args(cfg: dict[str, Any], dry_run: bool = False) -> list[str]:
    """
    Translates the web UI configuration dictionary into a CLI argument list
    suitable for invoking `DeepVir.py` (without the leading python executable).
    """
    args: list[str] = ["DeepVir.py"]

    input_dir = str(cfg.get("input_dir", str(PROJECT_DIR / "data"))).strip()
    output_dir = str(cfg.get("output_dir", str(PROJECT_DIR / "results"))).strip()
    temp_dir = str(cfg.get("temp_dir", "")).strip()
    profile = str(cfg.get("profile", "local")).strip()
    jobs = max(1, int(cfg.get("jobs", 4) or 4))

    args += ["--input", input_dir]
    args += ["--output", output_dir]
    if temp_dir:
        args += ["--temp-dir", temp_dir]
    if profile:
        args += ["--profile", profile]
    args += ["--jobs", str(jobs)]

    # SRA Options
    if cfg.get("mod_sra"):
        sra_file = str(cfg.get("sra_file", "")).strip()
        if sra_file:
            args += ["--sra", sra_file]

        direct_sra_tokens = parse_tokens(str(cfg.get("sra_direct", "")))
        if direct_sra_tokens:
            LOGS_DIR.mkdir(parents=True, exist_ok=True)
            sra_gui_file = LOGS_DIR / "sra_accessions_gui.txt"
            sra_gui_file.write_text("\n".join(direct_sra_tokens) + "\n", encoding="utf-8", newline="\n")
            args += ["--sra-list", ",".join(direct_sra_tokens)]

        if cfg.get("mod_download_only"):
            args.append("--download-only")
        if cfg.get("mod_remove_download"):
            args.append("--remove-download")

    # External Databases (only passed if relevant modules are enabled)
    mod_assembly = bool(cfg.get("mod_assembly"))
    need_diamond = bool(cfg.get("mod_reads_diamond") or (mod_assembly and cfg.get("mod_diamond")))
    need_kraken = bool(cfg.get("mod_reads_kraken") or (mod_assembly and cfg.get("mod_kraken2")))

    diamond_db = str(cfg.get("diamond_db", "")).strip()
    kraken2_db = str(cfg.get("kraken2_db", "")).strip()
    if need_diamond and diamond_db:
        args += ["--diamond_db", diamond_db]
    if need_kraken and kraken2_db:
        args += ["--kraken2_db", kraken2_db]

    # QC parameters
    try:
        fastp_len = int(cfg.get("fastp_length") or 0)
        if fastp_len > 0:
            args += ["--fastp-length", str(fastp_len)]
    except (TypeError, ValueError):
        pass

    try:
        fastp_qual = int(cfg.get("fastp_quality") or 0)
        if fastp_qual > 0:
            args += ["--fastp-quality", str(fastp_qual)]
    except (TypeError, ValueError):
        pass

    # Host Filter
    if cfg.get("mod_host_filter"):
        args.append("--host-filter")
        host_tokens = parse_tokens(str(cfg.get("host_accession", "")))
        host_acc = ",".join(host_tokens) if host_tokens else "GCA_022682495.2"
        args += ["--host-accession", host_acc]

    # Assembly & Assemblers
    if mod_assembly:
        args.append("--assembly")
        assemblers = [str(a).strip() for a in (cfg.get("assemblers") or []) if str(a).strip()]
        if assemblers:
            args += ["--assembler", ",".join(assemblers)]

    if cfg.get("mod_reads_kraken"):
        args.append("--reads-kraken")
    if cfg.get("mod_reads_diamond"):
        args.append("--reads-diamond")
    if mod_assembly and cfg.get("mod_kraken2"):
        args.append("--kraken2")
    if mod_assembly and cfg.get("mod_diamond"):
        args.append("--diamond")

    # Dark Matter
    if cfg.get("mod_darkmatter"):
        args.append("--darkmatter")
        try:
            ms_val = int(cfg.get("rdrp_minscore", 75))
            args += ["--rdrp-minscore", str(max(0, min(100, ms_val)))]
        except (TypeError, ValueError):
            args += ["--rdrp-minscore", "75"]
        if cfg.get("mod_rvdb"):
            args.append("--rvdb")

    # Platform & Nanopore
    platform_val = str(cfg.get("platform", "illumina")).strip().lower()
    if platform_val not in ("illumina", "nanopore"):
        platform_val = "illumina"
    args += ["--platform", platform_val]

    if platform_val == "nanopore":
        if cfg.get("mod_nanopore_dm"):
            args.append("--nanopore-darkmatter")
        if cfg.get("mod_nanopore_consensus"):
            args.append("--nanopore-consensus")
        if cfg.get("mod_nanopore_frameshift"):
            args.append("--nanopore-frameshift")
        try:
            args += ["--nanopore-min-len", str(int(cfg.get("nanopore_min_len", 500)))]
        except (TypeError, ValueError):
            args += ["--nanopore-min-len", "500"]

    if dry_run:
        args.append("--dry-run")

    return args


# =============================================================================
# LOG STAGE PARSER
# =============================================================================
def strip_ansi(text: str) -> str:
    """Strips ANSI escape codes and simulates terminal carriage-return overwrite."""
    no_ansi = ANSI_ESCAPE_RE.sub("", text).replace("\r\n", "\n")
    if "\r" not in no_ansi:
        return no_ansi
    # For lines containing progress-bar carriage returns (`foo\rbar\rbaz`), keep the latest segment
    cleaned_lines = []
    for line in no_ansi.split("\n"):
        if "\r" in line:
            parts = [p for p in line.split("\r") if p]
            cleaned_lines.append(parts[-1] if parts else "")
        else:
            cleaned_lines.append(line)
    return "\n".join(cleaned_lines)


def parse_stage_from_lines(lines: list[str]) -> str:
    """Scans recent log lines to determine the latest Snakemake stage or rule."""
    stage = "Idle"
    for raw in lines:
        stripped = strip_ansi(raw).strip()
        if not stripped:
            continue
        if "Checking Conda environment" in stripped:
            stage = "Checking Conda Env"
        elif "Generating sample list" in stripped:
            stage = "Scanning Samples"
        elif "Unlocking working directory" in stripped:
            stage = "Unlocking Workdir"
        elif "Performing a dry-run" in stripped:
            stage = "Snakemake Dry-Run (DAG)"
        elif "Starting main execution" in stripped:
            stage = "Main Execution"
        elif stripped.startswith("Creating conda environment"):
            env_name = stripped.split("/")[-1].replace(".yaml...", "")
            stage = f"Creating Conda Env ({env_name})"
        elif stripped.startswith("rule ") and stripped.endswith(":"):
            rule_name = stripped[5:-1]
            stage = f"Rule: {rule_name}"
        elif "steps (" in stripped and ") done" in stripped:
            stage = f"Progress: {stripped}"
        elif "Creating DAG & Report" in stripped:
            stage = "Generating HTML Report"
        elif "[OK] Done. Thank you for using DeepVir!" in stripped or "[OK] Snakemake dry-run completed successfully." in stripped:
            stage = "Completed"
        elif "[ERROR]" in stripped or "Execution failed" in stripped:
            stage = "Error Detected"
    return stage


# =============================================================================
# SERVER-SIDE DIRECTORY BROWSER & RESULTS SCANNER
# =============================================================================
def format_size(num_bytes: int) -> str:
    val = float(num_bytes)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if val < 1024.0 or unit == "TB":
            return f"{val:.1f} {unit}" if unit != "B" else f"{int(val)} B"
        val /= 1024.0
    return f"{num_bytes} B"


def list_directory_entries(path_str: str, show_files: bool = True) -> dict[str, Any]:
    """
    Lists subdirectories and (optionally) files on the server for the web Browse modal.
    Falls back to PROJECT_DIR if the requested path does not exist.
    """
    raw = (path_str or "").strip()
    target = Path(raw).expanduser() if raw else PROJECT_DIR
    if target.is_file():
        target = target.parent
    if not target.exists() or not target.is_dir():
        target = PROJECT_DIR

    try:
        resolved = target.resolve()
    except OSError:
        resolved = target

    dirs: list[dict[str, str]] = []
    files: list[dict[str, str]] = []
    error_msg = ""

    try:
        for entry in sorted(resolved.iterdir(), key=lambda p: (not p.is_dir(), p.name.lower())):
            if entry.name.startswith("."):
                continue
            try:
                if entry.is_dir():
                    dirs.append({"name": entry.name, "path": str(entry)})
                elif show_files and entry.is_file():
                    sz = format_size(entry.stat().st_size)
                    files.append({"name": entry.name, "path": str(entry), "size": sz})
            except OSError:
                continue
    except OSError as exc:
        error_msg = str(exc)

    parent = str(resolved.parent) if resolved.parent != resolved else str(resolved)
    return {
        "current": str(resolved),
        "parent": parent,
        "dirs": dirs[:200],
        "files": files[:200],
        "error": error_msg,
    }


def classify_result_file(path: Path) -> str:
    suf = path.suffix.lower()
    if suf in (".html", ".htm"):
        return "html"
    if suf in (".tsv", ".csv", ".txt", ".json"):
        return "table"
    if suf in (".fasta", ".fa", ".fas", ".fna", ".faa"):
        return "fasta"
    if suf in (".log", ".yaml", ".yml"):
        return "log"
    return "other"


def scan_results_files(out_dir_str: str, filter_key: str = "all", search_term: str = "") -> list[dict[str, Any]]:
    """
    Scans `output_dir` and `logs/` for inspectable outputs without loading file contents.
    """
    out_dir = Path(out_dir_str.strip()) if out_dir_str.strip() else (PROJECT_DIR / "results")
    roots: list[tuple[str, Path]] = []
    if out_dir.is_dir():
        roots.append(("results", out_dir))
    if LOGS_DIR.is_dir():
        roots.append(("logs", LOGS_DIR))

    skip_exts = {".bam", ".bai", ".gz", ".xz", ".zip", ".tar", ".daa", ".dmnd", ".k2d", ".h3f", ".h3i", ".h3m", ".h3p", ".sqlite", ".png", ".jpg", ".pyc"}
    skip_dirs = {".snakemake", "__pycache__", "benchmarks", ".git"}

    items: list[dict[str, Any]] = []
    search_low = (search_term or "").strip().lower()

    for label, root in roots:
        for dirpath, dirnames, filenames in os.walk(root):
            dirnames[:] = [d for d in sorted(dirnames) if d not in skip_dirs and not d.startswith(".")]
            for fname in sorted(filenames):
                if fname.startswith("."):
                    continue
                fp = Path(dirpath) / fname
                if fp.suffix.lower() in skip_exts:
                    continue
                cat = classify_result_file(fp)
                if filter_key != "all" and cat != filter_key:
                    continue
                try:
                    rel = fp.relative_to(root).as_posix()
                except ValueError:
                    rel = fp.name
                display_rel = f"[{label}] {rel}"
                if search_low and search_low not in display_rel.lower():
                    continue
                try:
                    st = fp.stat()
                    sz = st.st_size
                    mtime = st.st_mtime
                except OSError:
                    sz = 0
                    mtime = 0.0
                items.append({
                    "path": str(fp.resolve()),
                    "display": display_rel,
                    "name": fp.name,
                    "category": cat,
                    "size_bytes": sz,
                    "size_human": format_size(sz),
                    "mtime": mtime,
                    "mtime_str": datetime.fromtimestamp(mtime).strftime("%Y-%m-%d %H:%M") if mtime else "-",
                })

    # Prioritize HTML reports first, then most recently modified
    cat_rank = {"html": 0, "table": 1, "fasta": 2, "log": 3, "other": 4}
    items.sort(key=lambda x: (cat_rank.get(x["category"], 9), -x["mtime"]))
    return items[:600]


# =============================================================================
# DARK MATTER (RdRp & RVDB) HIT-TO-FASTA LINKER & THRESHOLD EXTRACTOR
# =============================================================================
def extract_contig_id_from_orf_label(label: str) -> str:
    if not label:
        return "-"
    m = re.search(r"^gc_\d+_(.+?)_\d+_\[", label.strip())
    if m:
        return m.group(1)
    return label.strip().split()[0]


def parse_fasta_dict(
    fasta_paths: list[Path], target_ids: set[str] | None = None
) -> dict[str, tuple[str, str]]:
    records: dict[str, tuple[str, str]] = {}
    if target_ids is not None and len(target_ids) == 0:
        return records

    for fp in fasta_paths:
        if target_ids is not None and len(records) >= len(target_ids):
            break
        if not fp or not fp.is_file():
            continue
        try:
            with open(fp, "r", encoding="utf-8", errors="replace") as f:
                cur_id: str | None = None
                cur_hdr = ""
                cur_seq: list[str] = []
                keep_cur = False
                for raw_line in f:
                    if raw_line.startswith(">"):
                        if keep_cur and cur_id and cur_id not in records:
                            records[cur_id] = (cur_hdr, "".join(cur_seq))
                            if target_ids is not None and len(records) >= len(target_ids):
                                keep_cur = False
                                break
                        cur_hdr = raw_line[1:].strip()
                        cur_id = cur_hdr.split()[0] if cur_hdr else None
                        keep_cur = (
                            bool(cur_id)
                            and (target_ids is None or cur_id in target_ids)
                            and (cur_id not in records)
                        )
                        cur_seq = []
                    elif keep_cur:
                        cur_seq.append(raw_line.strip())
                if keep_cur and cur_id and cur_id not in records:
                    records[cur_id] = (cur_hdr, "".join(cur_seq))
        except OSError:
            pass
    return records


def format_fasta_entry(header: str, seq: str, width: int = 80) -> str:
    clean_seq = re.sub(r"\s+", "", seq or "")
    wrapped = "\n".join(clean_seq[i : i + width] for i in range(0, len(clean_seq), width))
    return f">{header}\n{wrapped}\n"


def discover_darkmatter_contexts(out_dir_str: str) -> list[dict[str, Any]]:
    out_dir = Path(out_dir_str.strip()) if out_dir_str.strip() else (PROJECT_DIR / "results")
    if not out_dir.is_dir():
        return []

    contexts_map: dict[tuple[str, str], dict[str, Any]] = {}
    for sample_dir in sorted(out_dir.iterdir()):
        if not sample_dir.is_dir() or sample_dir.name in ("benchmarks", "multiqc", "kraken2_all"):
            continue
        sample = sample_dir.name
        for sub in sorted(sample_dir.iterdir()):
            if not sub.is_dir():
                continue
            if sub.name.startswith("darkmatter_"):
                tool = sub.name[len("darkmatter_") :]
            elif sub.name.startswith("rvdb_"):
                tool = sub.name[len("rvdb_") :]
            else:
                continue
            key = (sample, tool)
            if key not in contexts_map:
                contexts_map[key] = {
                    "sample": sample,
                    "tool": tool,
                    "sample_dir": sample_dir,
                    "dm_dir": sample_dir / f"darkmatter_{tool}",
                    "rvdb_dir": sample_dir / f"rvdb_{tool}",
                }

    return list(contexts_map.values())


def collect_linked_hits_for_context(
    ctx: dict[str, Any], minscore: float, max_evalue: float, rvdb_cat: str
) -> dict[str, Any]:
    sample = ctx["sample"]
    tool = ctx["tool"]
    sample_dir: Path = ctx["sample_dir"]
    dm_dir: Path = ctx["dm_dir"]
    rvdb_dir: Path = ctx["rvdb_dir"]

    target_orf_ids: set[str] = set()
    target_contig_ids: set[str] = set()
    inline_orf_seqs: dict[str, tuple[str, str]] = {}

    rdrp_tsv = next(
        (
            p
            for p in (
                dm_dir / f"{sample}_fev2tsv_single_{tool}.tsv",
                dm_dir / f"{sample}_{tool}_RdRp.tsv",
                dm_dir / f"{sample}_RdRp.tsv",
            )
            if p.is_file()
        ),
        dm_dir / f"{sample}_fev2tsv_single_{tool}.tsv",
    )
    rdrp_hits: list[dict[str, Any]] = []
    total_rdrp_raw = 0
    if rdrp_tsv.is_file():
        try:
            lines = [ln for ln in rdrp_tsv.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
            if len(lines) > 1:
                hdr = [h.strip() for h in lines[0].split("\t")]
                col_map = {name: i for i, name in enumerate(hdr)}
                for ln in lines[1:]:
                    total_rdrp_raw += 1
                    parts = ln.split("\t")
                    label = parts[col_map["Label"]].strip() if "Label" in col_map and col_map["Label"] < len(parts) else ""
                    raw_sc = parts[col_map["rdrp"]].strip() if "rdrp" in col_map and col_map["rdrp"] < len(parts) else "0"
                    pssm_sc = parts[col_map["pssm_score"]].strip() if "pssm_score" in col_map and col_map["pssm_score"] < len(parts) else "-"
                    gdd = parts[col_map["gdd"]].strip() if "gdd" in col_map and col_map["gdd"] < len(parts) else "-"
                    group = parts[col_map["pssm_group"]].strip() if "pssm_group" in col_map and col_map["pssm_group"] < len(parts) else "-"
                    aaseq = parts[col_map["aaseq"]].strip() if "aaseq" in col_map and col_map["aaseq"] < len(parts) else ""
                    try:
                        score_f = float(raw_sc)
                    except ValueError:
                        score_f = 0.0

                    if score_f >= minscore and label:
                        contig_id = extract_contig_id_from_orf_label(label)
                        target_orf_ids.add(label)
                        if contig_id != "-":
                            target_contig_ids.add(contig_id)
                        if aaseq:
                            inline_orf_seqs[label] = (f"{label} RdRp_score={score_f} motif_GDD={gdd}", aaseq)
                        rdrp_hits.append({
                            "orf_id": label,
                            "contig_id": contig_id,
                            "rdrp_score": score_f,
                            "pssm_score": pssm_sc,
                            "gdd": gdd,
                            "group": group,
                        })
        except OSError:
            pass

    rdrp_hits.sort(key=lambda x: -x["rdrp_score"])

    rvdb_csv = next(
        (
            p
            for p in (
                rvdb_dir / f"{sample}_rvdb_summarize_{tool}.tsv",
                rvdb_dir / f"{sample}_{tool}_RVDB_Summary.csv",
                rvdb_dir / f"{sample}_RVDB_Summary.csv",
            )
            if p.is_file()
        ),
        rvdb_dir / f"{sample}_rvdb_summarize_{tool}.tsv",
    )
    rvdb_hits: list[dict[str, Any]] = []
    total_rvdb_raw = 0
    if rvdb_csv.is_file():
        try:
            lines = [ln for ln in rvdb_csv.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
            if len(lines) > 1:
                hdr = [h.strip() for h in lines[0].split("\t")]
                col_map = {name: i for i, name in enumerate(hdr)}
                for ln in lines[1:]:
                    total_rvdb_raw += 1
                    parts = ln.split("\t")
                    seq_id = parts[col_map["Sequence_ID"]].strip() if "Sequence_ID" in col_map and col_map["Sequence_ID"] < len(parts) else ""
                    annot = parts[col_map["Annotation"]].strip() if "Annotation" in col_map and col_map["Annotation"] < len(parts) else "-"
                    sci_name = parts[col_map["Scientific_Name"]].strip() if "Scientific_Name" in col_map and col_map["Scientific_Name"] < len(parts) else "-"
                    conf = parts[col_map["Confidence"]].strip() if "Confidence" in col_map and col_map["Confidence"] < len(parts) else "-"
                    eval_str = parts[col_map["E_value"]].strip() if "E_value" in col_map and col_map["E_value"] < len(parts) else "1.0"
                    bit_str = parts[col_map["Bit_Score"]].strip() if "Bit_Score" in col_map and col_map["Bit_Score"] < len(parts) else "0"
                    hmm_fam = parts[col_map["HMM_Family"]].strip() if "HMM_Family" in col_map and col_map["HMM_Family"] < len(parts) else "-"
                    try:
                        eval_f = float(eval_str)
                    except ValueError:
                        eval_f = 1.0

                    is_pol = any(
                        kw in annot.lower()
                        for kw in ("rdrp", "polymerase", "replicase", "reverse transcriptase", "rna-dependent")
                    )
                    is_struct = any(
                        kw in annot.lower()
                        for kw in ("capsid", "coat", "envelope", "glycoprotein", "nucleocapsid", "matrix", "structural", "virion")
                    )
                    cat_label = "Polymerase/RdRp" if is_pol else ("Structural" if is_struct else "Other Viral")

                    if rvdb_cat == "Polymerase / RdRp" and not is_pol:
                        continue
                    if rvdb_cat == "Structural Only" and not is_struct:
                        continue

                    if eval_f <= max_evalue and seq_id:
                        contig_id = extract_contig_id_from_orf_label(seq_id)
                        target_orf_ids.add(seq_id)
                        if contig_id != "-":
                            target_contig_ids.add(contig_id)
                        rvdb_hits.append({
                            "orf_id": seq_id,
                            "contig_id": contig_id,
                            "category": cat_label,
                            "confidence": conf,
                            "evalue": eval_f,
                            "evalue_str": eval_str,
                            "bit_score": bit_str,
                            "hmm_family": hmm_fam,
                            "scientific_name": sci_name,
                            "annotation": annot,
                        })
        except OSError:
            pass

    rvdb_hits.sort(key=lambda x: x["evalue"])

    orf_sources = [
        dm_dir / f"{sample}_dm_validate_{tool}_orfs.fasta",
        dm_dir / f"{sample}_palm_annot_{tool}.fasta",
        rvdb_dir / f"{sample}_rvdb_validate_pol_{tool}_orfs.fasta",
        rvdb_dir / f"{sample}_rvdb_validate_structural_{tool}_orfs.fasta",
        dm_dir / f"{sample}_cd_hit_{tool}.fasta",
        dm_dir / f"{sample}_RdRp_Orfs.fasta",
        dm_dir / f"{sample}_RdRp.fasta",
        rvdb_dir / f"{sample}_pol_Orfs.fasta",
        rvdb_dir / f"{sample}_structural_Orfs.fasta",
        dm_dir / f"{sample}_ORFs.fasta",
    ]
    orf_seqs = parse_fasta_dict(orf_sources, target_ids=target_orf_ids)
    for oid, val in inline_orf_seqs.items():
        if oid not in orf_seqs:
            orf_seqs[oid] = val

    contig_sources = [
        dm_dir / f"{sample}_dm_validate_{tool}_contigs.fasta",
        rvdb_dir / f"{sample}_rvdb_validate_pol_{tool}_contigs.fasta",
        rvdb_dir / f"{sample}_rvdb_validate_structural_{tool}_contigs.fasta",
        dm_dir / f"{sample}_get_nohit_fasta_{tool}.fasta",
        sample_dir / tool / f"{sample}_{tool}.fasta",
        dm_dir / f"{sample}_RdRp_contigs.fasta",
        rvdb_dir / f"{sample}_pol_contigs.fasta",
        rvdb_dir / f"{sample}_structural_contigs.fasta",
        dm_dir / f"{sample}_{tool}_nohit.fasta",
        sample_dir / tool / "final.contigs.fa",
        sample_dir / tool / "contigs.fasta",
        sample_dir / tool / "assembly.fasta",
        sample_dir / tool / "consensus.fasta",
    ]
    if tool.startswith("spades_k"):
        kval = tool[len("spades_k") :]
        contig_sources.insert(4, sample_dir / "spades" / f"kmer_{kval}" / f"{sample}_spades_k{kval}.fasta")
        contig_sources.append(sample_dir / "spades" / f"kmer_{kval}" / "contigs.fasta")
    elif tool.startswith("medaka_"):
        asm_base = tool.split("medaka_", 1)[1]
        contig_sources.insert(4, sample_dir / tool / f"{sample}_medaka_polish_{asm_base}.fasta")
    contig_seqs = parse_fasta_dict(contig_sources, target_ids=target_contig_ids)

    for h in rdrp_hits:
        h["has_orf_seq"] = h["orf_id"] in orf_seqs
        h["has_contig_seq"] = h["contig_id"] in contig_seqs
    for h in rvdb_hits:
        h["has_orf_seq"] = h["orf_id"] in orf_seqs
        h["has_contig_seq"] = h["contig_id"] in contig_seqs

    return {
        "sample": sample,
        "tool": tool,
        "dm_dir": dm_dir,
        "rvdb_dir": rvdb_dir,
        "total_rdrp_raw": total_rdrp_raw,
        "rdrp_hits": rdrp_hits,
        "total_rvdb_raw": total_rvdb_raw,
        "rvdb_hits": rvdb_hits,
        "orf_seqs": orf_seqs,
        "contig_seqs": contig_seqs,
    }


def extract_and_save_linked_fastas(
    out_dir_str: str, minscore: float, max_evalue: float, rvdb_cat: str
) -> dict[str, Any]:
    contexts = discover_darkmatter_contexts(out_dir_str)
    if not contexts:
        return {"saved_files": [], "total_orfs": 0, "total_contigs": 0, "contexts": []}

    saved_files: list[str] = []
    total_orfs_saved = 0
    total_contigs_saved = 0
    collected: list[dict[str, Any]] = []

    for ctx in contexts:
        res = collect_linked_hits_for_context(ctx, minscore, max_evalue, rvdb_cat)
        collected.append(res)
        sample = res["sample"]
        dm_dir: Path = res["dm_dir"]
        rvdb_dir: Path = res["rvdb_dir"]
        rdrp_hits = res["rdrp_hits"]
        rvdb_hits = res["rvdb_hits"]
        orf_seqs = res["orf_seqs"]
        contig_seqs = res["contig_seqs"]

        if dm_dir.is_dir():
            ms_tag = f"{int(minscore)}" if float(minscore).is_integer() else f"{minscore}"
            out_rdrp_orfs = dm_dir / f"{sample}_RdRp_minscore{ms_tag}_Orfs.fasta"
            out_rdrp_contigs = dm_dir / f"{sample}_RdRp_minscore{ms_tag}_contigs.fasta"
            std_rdrp_orfs = dm_dir / f"{sample}_RdRp_Orfs.fasta"
            std_rdrp_contigs = dm_dir / f"{sample}_RdRp_contigs.fasta"

            written_orfs: set[str] = set()
            orf_fasta_chunks: list[str] = []
            for h in rdrp_hits:
                oid = h["orf_id"]
                if oid not in written_orfs and oid in orf_seqs:
                    written_orfs.add(oid)
                    hdr, seq = orf_seqs[oid]
                    orf_fasta_chunks.append(
                        format_fasta_entry(
                            f"{hdr} | RdRp_score={h['rdrp_score']:.1f} | Contig={h['contig_id']}", seq
                        )
                    )

            written_contigs: set[str] = set()
            contig_fasta_chunks: list[str] = []
            for h in rdrp_hits:
                cid = h["contig_id"]
                if cid not in written_contigs and cid in contig_seqs:
                    written_contigs.add(cid)
                    hdr, seq = contig_seqs[cid]
                    contig_fasta_chunks.append(
                        format_fasta_entry(
                            f"{hdr} | Linked_RdRp_ORF={h['orf_id']} | RdRp_score={h['rdrp_score']:.1f}", seq
                        )
                    )

            orf_text = "".join(orf_fasta_chunks)
            contig_text = "".join(contig_fasta_chunks)
            out_rdrp_orfs.write_text(orf_text, encoding="utf-8", newline="\n")
            out_rdrp_contigs.write_text(contig_text, encoding="utf-8", newline="\n")
            std_rdrp_orfs.write_text(orf_text, encoding="utf-8", newline="\n")
            std_rdrp_contigs.write_text(contig_text, encoding="utf-8", newline="\n")

            saved_files.extend([str(out_rdrp_orfs), str(out_rdrp_contigs)])
            total_orfs_saved += len(written_orfs)
            total_contigs_saved += len(written_contigs)

        if rvdb_dir.is_dir() and rvdb_hits:
            out_rvdb_orfs = rvdb_dir / f"{sample}_RVDB_filtered_Orfs.fasta"
            out_rvdb_contigs = rvdb_dir / f"{sample}_RVDB_filtered_contigs.fasta"

            v_orfs: set[str] = set()
            v_orf_chunks: list[str] = []
            for h in rvdb_hits:
                oid = h["orf_id"]
                if oid not in v_orfs and oid in orf_seqs:
                    v_orfs.add(oid)
                    hdr, seq = orf_seqs[oid]
                    v_orf_chunks.append(
                        format_fasta_entry(
                            f"{hdr} | RVDB_eval={h['evalue_str']} | {h['category']} | {h['scientific_name']}",
                            seq,
                        )
                    )

            v_contigs: set[str] = set()
            v_contig_chunks: list[str] = []
            for h in rvdb_hits:
                cid = h["contig_id"]
                if cid not in v_contigs and cid in contig_seqs:
                    v_contigs.add(cid)
                    hdr, seq = contig_seqs[cid]
                    v_contig_chunks.append(
                        format_fasta_entry(
                            f"{hdr} | Linked_RVDB_ORF={h['orf_id']} | RVDB_eval={h['evalue_str']} | {h['scientific_name']}",
                            seq,
                        )
                    )

            out_rvdb_orfs.write_text("".join(v_orf_chunks), encoding="utf-8", newline="\n")
            out_rvdb_contigs.write_text("".join(v_contig_chunks), encoding="utf-8", newline="\n")
            saved_files.extend([str(out_rvdb_orfs), str(out_rvdb_contigs)])
            total_orfs_saved += len(v_orfs)
            total_contigs_saved += len(v_contigs)

    return {
        "saved_files": saved_files,
        "total_orfs": total_orfs_saved,
        "total_contigs": total_contigs_saved,
        "contexts": collected,
    }
