#!/usr/bin/env python3
"""
DeepVir 2.0 - Shiny for Python Web Dashboard
=============================================================================
Author: MSc. Matheus Cosentino / DeepVir Team
Description:
  Lightweight web interface in Shiny for Python for configuring, launching,
  monitoring, and inspecting DeepVir viral metagenomics pipelines on VMs,
  local machines (Linux / macOS / Windows+WSL), and HPC (Slurm) clusters.

  Key architecture benefits over the legacy desktop Tkinter GUI:
  - Zero X11 / WSLg / desktop graphics VM overhead.
  - Detached background execution (`start_new_session`): you can close the
    browser tab OR shut down this Shiny server completely after launching a
    run, and Snakemake continues executing with 100% of available RAM.
  - Bounded-memory log tailing (reads only the tail of execution.log).
  - Native browser rendering of MultiQC, Krona, Diversity, and Snakemake
    HTML reports via iframe / new tab.
=============================================================================
"""

from __future__ import annotations

import html
import mimetypes
import os
import signal
import sys
import threading
from pathlib import Path
from typing import Any
from urllib.parse import quote

# Ensure project root is importable when launched via `shiny run pipeline/web/app.py`
_THIS_FILE = Path(__file__).resolve()
_PROJECT_ROOT = _THIS_FILE.parent.parent.parent
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from shiny import App, Inputs, Outputs, Session, reactive, render, ui
from starlette.applications import Starlette
from starlette.requests import Request
from starlette.responses import FileResponse, PlainTextResponse
from starlette.routing import Mount, Route

from pipeline.web.backend import (
    LOGO_DIR,
    LOGS_DIR,
    PROJECT_DIR,
    RULE_DEFINITIONS,
    build_deepvir_command_args,
    collect_linked_hits_for_context,
    discover_darkmatter_contexts,
    extract_and_save_linked_fastas,
    format_size,
    get_profile_config_path,
    list_available_profiles,
    list_directory_entries,
    parse_profile_yaml,
    parse_tokens,
    scan_results_files,
    validate_run_config,
    write_profile_yaml,
)
from pipeline.web.job_manager import (
    delete_job_record,
    get_job,
    get_running_jobs,
    launch_detached_job,
    list_jobs,
    stop_job,
    tail_job_log,
)

# Allowed root directories for safe file serving via `/deepvir-file`
ALLOWED_FILE_ROOTS: set[Path] = {
    PROJECT_DIR.resolve(),
    LOGS_DIR.resolve(),
    (PROJECT_DIR / "results").resolve(),
}

ALLOWED_SERVE_EXTS = {
    ".html", ".htm", ".tsv", ".csv", ".txt", ".json", ".log",
    ".fasta", ".fa", ".fas", ".fna", ".faa", ".yaml", ".yml",
    ".png", ".jpg", ".jpeg", ".svg", ".pdf",
}


def _register_allowed_root(path_str: str) -> None:
    if not path_str:
        return
    try:
        p = Path(path_str.strip()).expanduser().resolve()
        if p.is_dir():
            ALLOWED_FILE_ROOTS.add(p)
    except OSError:
        pass


def _is_path_allowed(target: Path) -> bool:
    try:
        resolved = target.resolve()
    except OSError:
        return False
    if resolved.suffix.lower() not in ALLOWED_SERVE_EXTS:
        return False
    for root in list(ALLOWED_FILE_ROOTS):
        try:
            resolved.relative_to(root)
            return True
        except ValueError:
            continue
    return False


async def serve_deepvir_file(request: Request):
    """Serves HTML reports and output files safely inside allowed DeepVir roots."""
    raw_path = request.query_params.get("path", "")
    if not raw_path:
        return PlainTextResponse("Missing 'path' query parameter.", status_code=400)
    target = Path(raw_path)
    if not target.is_file():
        return PlainTextResponse(f"File not found: {raw_path}", status_code=404)
    if not _is_path_allowed(target):
        return PlainTextResponse("Access denied for requested file path.", status_code=403)
    media_type, _ = mimetypes.guess_type(str(target))
    return FileResponse(path=str(target), media_type=media_type or "application/octet-stream")


# =============================================================================
# CUSTOM DARK SLATE & EMERALD CSS THEME
# =============================================================================
CUSTOM_CSS = """
:root {
  --dv-bg: #0f172a;
  --dv-card: #1e293b;
  --dv-card-alt: #162033;
  --dv-border: #334155;
  --dv-text: #f8fafc;
  --dv-muted: #cbd5e1;
  --dv-primary: #10b981;
  --dv-primary-hover: #059669;
  --dv-accent: #38bdf8;
  --dv-purple: #a855f7;
  --dv-danger: #ef4444;
  --dv-warn: #f59e0b;
  --dv-console-bg: #090d16;
}

body {
  background-color: var(--dv-bg) !important;
  color: var(--dv-text) !important;
  font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "DejaVu Sans", sans-serif;
  font-size: 14px;
}

.dv-shell {
  max-width: 1560px;
  margin: 0 auto;
  padding: 12px 16px 28px 16px;
}

/* Header Banner */
.dv-header {
  background: var(--dv-card);
  border: 1px solid var(--dv-border);
  border-radius: 10px;
  padding: 12px 18px;
  margin-bottom: 12px;
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  justify-content: space-between;
  gap: 12px;
}

.dv-brand {
  display: flex;
  align-items: center;
  gap: 12px;
}

.dv-brand img {
  height: 36px;
  width: auto;
  border-radius: 6px;
}

.dv-brand-title {
  font-size: 1.35rem;
  font-weight: 800;
  color: var(--dv-primary);
  letter-spacing: 0.3px;
}

.dv-brand-sub {
  font-size: 0.92rem;
  color: var(--dv-muted);
}

.dv-header-right {
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  gap: 10px;
}

.dv-badge {
  display: inline-block;
  padding: 5px 12px;
  border-radius: 999px;
  font-weight: 700;
  font-size: 0.82rem;
  letter-spacing: 0.4px;
}

.dv-badge-ready { background: #064e3b; color: #34d399; border: 1px solid #059669; }
.dv-badge-running { background: #451a03; color: #fbbf24; border: 1px solid #d97706; }
.dv-badge-error { background: #450a0a; color: #f87171; border: 1px solid #dc2626; }
.dv-badge-info { background: #0c4a6e; color: #38bdf8; border: 1px solid #0284c7; }

/* Navigation Tabs */
.nav-tabs {
  border-bottom: 1px solid var(--dv-border) !important;
  margin-bottom: 14px;
  gap: 6px;
}

.nav-tabs .nav-link {
  background: var(--dv-card) !important;
  color: var(--dv-muted) !important;
  border: 1px solid var(--dv-border) !important;
  border-bottom: none !important;
  border-radius: 8px 8px 0 0 !important;
  font-weight: 700;
  padding: 9px 18px;
}

.nav-tabs .nav-link.active {
  background: var(--dv-primary) !important;
  color: #ffffff !important;
  border-color: var(--dv-primary) !important;
}

/* Cards */
.dv-card {
  background: var(--dv-card);
  border: 1px solid var(--dv-border);
  border-radius: 10px;
  padding: 14px 16px;
  margin-bottom: 12px;
}

.dv-subcard {
  background: var(--dv-card-alt);
  border: 1px solid var(--dv-border);
  border-radius: 8px;
  padding: 10px 14px;
  margin-top: 8px;
  margin-bottom: 8px;
}

.dv-card-title {
  font-size: 1.02rem;
  font-weight: 700;
  color: var(--dv-accent);
  margin-bottom: 8px;
  display: flex;
  align-items: center;
  justify-content: space-between;
}

.dv-sub-title {
  font-size: 0.92rem;
  font-weight: 700;
  color: var(--dv-primary);
  margin-bottom: 6px;
}

.dv-muted {
  color: var(--dv-muted);
  font-size: 0.84rem;
}

/* Form Controls */
.form-control, .form-select, textarea.form-control {
  background-color: #0f172a !important;
  color: #f8fafc !important;
  border: 1px solid #475569 !important;
  border-radius: 6px !important;
  font-size: 0.9rem !important;
}

.form-control:focus, .form-select:focus {
  border-color: var(--dv-primary) !important;
  box-shadow: 0 0 0 2px rgba(16, 185, 129, 0.25) !important;
}

label, .control-label, .form-check-label {
  color: var(--dv-text) !important;
}

.shiny-input-container {
  margin-bottom: 8px !important;
}

.dv-path-row {
  display: flex;
  align-items: flex-end;
  gap: 8px;
  margin-bottom: 8px;
}

.dv-path-row > .shiny-input-container {
  flex: 1 1 auto;
  margin-bottom: 0 !important;
}

/* Buttons */
.btn-dv-primary {
  background-color: var(--dv-primary) !important;
  border-color: var(--dv-primary) !important;
  color: #ffffff !important;
  font-weight: 700 !important;
}
.btn-dv-primary:hover {
  background-color: var(--dv-primary-hover) !important;
}

.btn-dv-danger {
  background-color: var(--dv-danger) !important;
  border-color: var(--dv-danger) !important;
  color: #ffffff !important;
  font-weight: 700 !important;
}

.btn-dv-secondary {
  background-color: #334155 !important;
  border-color: #475569 !important;
  color: #f8fafc !important;
  font-weight: 600 !important;
}
.btn-dv-secondary:hover {
  background-color: #475569 !important;
}

.btn-dv-warn {
  background-color: #b45309 !important;
  border-color: #d97706 !important;
  color: #ffffff !important;
  font-weight: 700 !important;
}

.btn-dv-sm {
  padding: 4px 10px !important;
  font-size: 0.82rem !important;
}

/* Action Bar */
.dv-action-bar {
  background: #131e33;
  border: 1px solid var(--dv-primary);
  border-radius: 10px;
  padding: 12px 16px;
  margin-bottom: 12px;
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  justify-content: space-between;
  gap: 10px;
}

.dv-alert-warn {
  background: #451a03;
  border: 1px solid #d97706;
  color: #fde68a;
  border-radius: 8px;
  padding: 10px 14px;
  margin-bottom: 10px;
  font-size: 0.88rem;
}

.dv-alert-info {
  background: #0c4a6e;
  border: 1px solid #0284c7;
  color: #e0f2fe;
  border-radius: 8px;
  padding: 10px 14px;
  margin-bottom: 10px;
  font-size: 0.88rem;
}

/* Terminal Console */
.dv-console {
  background: var(--dv-console-bg);
  border: 1px solid var(--dv-border);
  border-radius: 8px;
  padding: 12px 14px;
  font-family: Consolas, "DejaVu Sans Mono", "Ubuntu Mono", monospace;
  font-size: 0.84rem;
  line-height: 1.42;
  color: #e2e8f0;
  max-height: 540px;
  overflow: auto;
  white-space: pre-wrap;
  word-break: break-word;
}

.log-info { color: #38bdf8; }
.log-warn { color: #facc15; }
.log-err  { color: #f87171; font-weight: 700; }
.log-ok   { color: #4ade80; font-weight: 700; }
.log-rule { color: #c084fc; font-weight: 700; }

/* Tables */
.dv-table-wrap {
  max-height: 520px;
  overflow: auto;
  border: 1px solid var(--dv-border);
  border-radius: 8px;
}

.dv-table {
  width: 100%;
  border-collapse: collapse;
  font-size: 0.84rem;
}

.dv-table th {
  position: sticky;
  top: 0;
  background: #0f172a;
  color: var(--dv-accent);
  text-align: left;
  padding: 8px 10px;
  border-bottom: 1px solid var(--dv-border);
  white-space: nowrap;
}

.dv-table td {
  padding: 6px 10px;
  border-bottom: 1px solid #1e293b;
  color: var(--dv-text);
  vertical-align: middle;
}

.dv-table tr:nth-child(even) td {
  background: rgba(15, 23, 42, 0.45);
}

.dv-cmd-preview {
  background: #090d16;
  border: 1px solid var(--dv-border);
  border-radius: 6px;
  padding: 8px 12px;
  font-family: Consolas, "DejaVu Sans Mono", monospace;
  font-size: 0.82rem;
  color: #34d399;
  white-space: pre-wrap;
  word-break: break-all;
}

/* Rule editor grid */
.dv-rule-row {
  display: grid;
  grid-template-columns: 2.2fr 1.6fr 110px 140px 80px;
  gap: 8px;
  align-items: center;
  padding: 6px 8px;
  border-bottom: 1px solid #1e293b;
}

.dv-rule-row:hover {
  background: rgba(56, 189, 248, 0.06);
}

.dv-rule-cat {
  background: #0f172a;
  color: var(--dv-primary);
  font-weight: 700;
  padding: 6px 10px;
  margin-top: 8px;
  border-left: 3px solid var(--dv-primary);
  border-radius: 4px;
  font-size: 0.88rem;
}

/* Modals */
.modal-content {
  background-color: var(--dv-card) !important;
  color: var(--dv-text) !important;
  border: 1px solid var(--dv-border) !important;
}
.modal-header, .modal-footer {
  border-color: var(--dv-border) !important;
}
.btn-close {
  filter: invert(1);
}
"""

CUSTOM_JS = """
(function() {
  function scrollConsoleToBottom() {
    var box = document.getElementById('dv-console-scroll');
    if (box) {
      box.scrollTop = box.scrollHeight;
    }
  }

  function maybeAutoScroll() {
    var cb = document.getElementById('log_autoscroll');
    if (!cb || cb.checked) {
      scrollConsoleToBottom();
    }
  }

  function attachConsoleObserver() {
    var target = document.getElementById('console_tail_ui');
    if (!target || target.dataset.dvObserved === '1') return;
    target.dataset.dvObserved = '1';
    var obs = new MutationObserver(function() {
      requestAnimationFrame(maybeAutoScroll);
    });
    obs.observe(target, { childList: true, subtree: true, characterData: true });
    requestAnimationFrame(maybeAutoScroll);
  }

  window.dvJumpConsoleBottom = scrollConsoleToBottom;

  document.addEventListener('DOMContentLoaded', function() {
    attachConsoleObserver();
    document.addEventListener('shown.bs.tab', function() {
      attachConsoleObserver();
      requestAnimationFrame(maybeAutoScroll);
    });
    // Fallback check in case Shiny hydrates slightly after DOMContentLoaded
    setTimeout(attachConsoleObserver, 500);
    setTimeout(attachConsoleObserver, 1500);
  });
})();
"""


def _path_row(input_id: str, label: str, value: str, browse_btn_id: str, placeholder: str = ""):
    return ui.div(
        ui.input_text(input_id, label, value=value, placeholder=placeholder),
        ui.input_action_button(browse_btn_id, "Browse...", class_="btn-dv-secondary btn-dv-sm"),
        class_="dv-path-row",
    )


def _build_rule_editor_rows():
    """Builds the per-rule Threads & Memory editor controls grouped by category."""
    elements = []
    by_cat: dict[str, list[tuple[str, str]]] = {}
    for rname, rdesc, rcat in RULE_DEFINITIONS:
        by_cat.setdefault(rcat, []).append((rname, rdesc))

    elements.append(
        ui.div(
            ui.span("Rule Name", style="font-weight:700; color:#38bdf8;"),
            ui.span("Description", style="font-weight:700; color:#38bdf8;"),
            ui.span("Threads", style="font-weight:700; color:#38bdf8;"),
            ui.span("Memory (MB)", style="font-weight:700; color:#38bdf8;"),
            ui.span("RAM (GB)", style="font-weight:700; color:#38bdf8;"),
            class_="dv-rule-row",
            style="border-bottom: 2px solid #334155;",
        )
    )

    for cat, items in by_cat.items():
        elements.append(ui.div(cat, class_="dv-rule-cat"))
        for rname, rdesc in items:
            elements.append(
                ui.div(
                    ui.span(rname, style="font-family:monospace; color:#f8fafc; font-weight:600;"),
                    ui.span(rdesc, class_="dv-muted"),
                    ui.input_numeric(f"rule_thr_{rname}", None, value=6, min=1, max=128, step=1),
                    ui.input_numeric(f"rule_mem_{rname}", None, value=12000, min=512, max=1000000, step=1000),
                    ui.output_text(f"rule_gb_{rname}", inline=True),
                    class_="dv-rule-row",
                )
            )
    return elements


def _colorize_log_lines(lines: list[str]) -> str:
    html_parts: list[str] = []
    for ln in lines:
        esc = html.escape(ln)
        stripped = ln.strip()
        cls = ""
        if "[ERROR]" in ln or "Execution failed" in ln or "FAILED" in ln or "Bus error" in ln or "Segmentation fault" in ln:
            cls = "log-err"
        elif "[WARNING]" in ln:
            cls = "log-warn"
        elif "[INFO]" in ln:
            cls = "log-info"
        elif stripped.startswith("rule ") and stripped.endswith(":"):
            cls = "log-rule"
        elif stripped.startswith("> Snakemake:") or "[OK]" in ln or "OK (" in ln:
            cls = "log-ok"
        if cls:
            html_parts.append(f'<span class="{cls}">{esc}</span>')
        else:
            html_parts.append(esc)
    return "\n".join(html_parts)


# =============================================================================
# UI DEFINITION
# =============================================================================
_default_data_dir = str(PROJECT_DIR / "data")
_default_output_dir = str(PROJECT_DIR / "results")
_default_scratch_dir = str(PROJECT_DIR / "tmp_scratch")
_profiles = list_available_profiles()
_logo_img = (
    ui.tags.img(src="/logos/DeepVir_Logo.png", alt="DeepVir")
    if (LOGO_DIR / "DeepVir_Logo.png").is_file()
    else ui.span("")
)

app_ui = ui.page_fluid(
    ui.head_content(
        ui.tags.title("DeepVir 2.0 | Web Dashboard (Shiny for Python)"),
        ui.tags.style(CUSTOM_CSS),
        ui.tags.script(CUSTOM_JS),
    ),
    ui.div(
        # ---------------------------------------------------------------------
        # TOP HEADER BANNER
        # ---------------------------------------------------------------------
        ui.div(
            ui.div(
                _logo_img,
                ui.div(
                    ui.div("DeepVir 2.0", class_="dv-brand-title"),
                    ui.div(
                        "Viral Metagenomics & Dark Matter Discovery | Detached Web Engine",
                        class_="dv-brand-sub",
                    ),
                ),
                class_="dv-brand",
            ),
            ui.div(
                ui.input_radio_buttons(
                    "exec_mode",
                    None,
                    choices={"local": "[Local] VM / PC / WSL", "slurm": "[HPC] Cluster (Slurm)"},
                    selected="local",
                    inline=True,
                ),
                ui.output_ui("header_status_badge"),
                ui.input_action_button(
                    "btn_shutdown_ui",
                    "Shutdown UI (Keep Jobs)",
                    class_="btn-dv-warn btn-dv-sm",
                ),
                class_="dv-header-right",
            ),
            class_="dv-header",
        ),
        # ---------------------------------------------------------------------
        # MAIN TABBED INTERFACE
        # ---------------------------------------------------------------------
        ui.navset_tab(
            # =================================================================
            # TAB 1: CONFIGURATION & EXECUTION
            # =================================================================
            ui.nav_panel(
                "1. Configuration & Execution",
                # Top Action Bar
                ui.div(
                    ui.div(
                        ui.input_action_button("btn_dryrun", "[Preview] Dry-Run", class_="btn-dv-secondary"),
                        ui.input_action_button("btn_run", "[RUN] Launch Detached Pipeline", class_="btn-dv-primary"),
                        ui.input_action_button("btn_stop_active", "[STOP] Abort Active Job", class_="btn-dv-danger"),
                        style="display:flex; flex-wrap:wrap; gap:10px; align-items:center;",
                    ),
                    ui.div(
                        "Detached mode: after launching, you can close this browser tab or shut down the UI while Snakemake keeps running.",
                        class_="dv-muted",
                    ),
                    class_="dv-action-bar",
                ),
                ui.output_ui("temp_dir_warning_banner"),
                ui.panel_conditional(
                    "input.exec_mode == 'slurm'",
                    ui.div(
                        ui.strong("Slurm HPC Mode Active: "),
                        "Set ",
                        ui.tags.code("--temp-dir"),
                        " to a shared cluster scratch filesystem (e.g., ",
                        ui.tags.code("/scratch/$USER"),
                        ") visible to all compute nodes — never ",
                        ui.tags.code("/tmp"),
                        ". If your cluster kills background processes on the login node after logout, "
                        "you can copy the command in 'Generated CLI Command Preview' into an ",
                        ui.tags.code("sbatch"),
                        " script (1 CPU / 2-4 GB RAM) to orchestrate the Slurm worker jobs.",
                        class_="dv-alert-info",
                    ),
                ),
                ui.row(
                    # ---------------- LEFT COLUMN ----------------
                    ui.column(
                        6,
                        # Card 1: Paths & SRA
                        ui.div(
                            ui.div("Input, Output & SRA Libraries", class_="dv-card-title"),
                            _path_row("input_dir", "Input Directory (--input):", _default_data_dir, "browse_input"),
                            _path_row("output_dir", "Output Directory (--output):", _default_output_dir, "browse_output"),
                            _path_row(
                                "temp_dir",
                                "Temporary Scratch Directory (--temp-dir, avoid small /tmp for 40GB DBs):",
                                _default_scratch_dir,
                                "browse_temp",
                                placeholder="/path/to/large/scratch",
                            ),
                            ui.input_checkbox("mod_sra", "Download & Process Data from NCBI SRA (--sra)", value=False),
                            ui.panel_conditional(
                                "input.mod_sra",
                                ui.div(
                                    ui.div("Direct SRA Accessions (comma / space / newline separated):", class_="dv-sub-title"),
                                    ui.input_text_area(
                                        "sra_direct",
                                        None,
                                        placeholder="SRR10677983, SRR25008973",
                                        rows=3,
                                    ),
                                    ui.row(
                                        ui.column(
                                            7,
                                            ui.input_file("sra_upload", "Upload accessions .txt (optional):", accept=[".txt", ".csv"]),
                                        ),
                                        ui.column(
                                            5,
                                            ui.div(
                                                ui.output_text("sra_count_lbl"),
                                                ui.input_action_button("btn_clear_sra", "Clear IDs", class_="btn-dv-secondary btn-dv-sm"),
                                                style="display:flex; flex-direction:column; gap:6px; margin-top:22px;",
                                            ),
                                        ),
                                    ),
                                    _path_row("sra_file", "Or Server SRA Accessions File (--sra, optional .txt):", "", "browse_sra"),
                                    ui.input_checkbox("mod_download_only", "Download SRA accessions only without running analysis (--download-only)", value=False),
                                    ui.input_checkbox("mod_remove_download", "Remove downloaded raw SRA archives after run (--remove-download)", value=False),
                                    class_="dv-subcard",
                                ),
                            ),
                            class_="dv-card",
                        ),
                        # Card 2: External Reference Databases (Progressive Disclosure)
                        ui.panel_conditional(
                            "input.mod_reads_kraken || input.mod_reads_diamond || (input.mod_assembly && (input.mod_kraken2 || input.mod_diamond))",
                            ui.div(
                                ui.div("External Reference Databases (Auto-Downloads if Blank)", class_="dv-card-title"),
                                ui.div(
                                    "Leave blank to auto-download default viral databases, or point to pre-built local/HPC databases.",
                                    class_="dv-muted",
                                    style="margin-bottom:8px;",
                                ),
                                ui.panel_conditional(
                                    "input.mod_reads_kraken || (input.mod_assembly && input.mod_kraken2)",
                                    ui.div(
                                        _path_row("kraken2_db", "Kraken2 Taxonomic Database (Folder):", "", "browse_kraken2"),
                                        ui.div("Auto-downloads RefSeq Viral Kraken2 DB (~500 MB) if blank.", class_="dv-muted"),
                                    ),
                                ),
                                ui.panel_conditional(
                                    "input.mod_reads_diamond || (input.mod_assembly && input.mod_diamond)",
                                    ui.div(
                                        _path_row("diamond_db", "DIAMOND Protein Database (.dmnd):", "", "browse_diamond"),
                                        ui.div("Auto-downloads & clusters RVDB Viral Protein DB (needs ~40 GB scratch space on first build) if blank.", class_="dv-muted"),
                                    ),
                                ),
                                class_="dv-card",
                            ),
                        ),
                        # Card 3: Resources & Profile
                        ui.div(
                            ui.div("Resources & Snakemake Profile", class_="dv-card-title"),
                            ui.row(
                                ui.column(6, ui.input_select("profile", "Snakemake Profile (--profile):", choices=_profiles, selected="local")),
                                ui.column(6, ui.input_numeric("jobs", "Max Concurrent Jobs / Cores (--jobs):", value=2, min=1, max=128)),
                            ),
                            ui.input_action_button(
                                "btn_goto_profile_tab",
                                "Configure Per-Rule Threads & Memory (Tab 2) ->",
                                class_="btn-dv-secondary btn-dv-sm",
                            ),
                            class_="dv-card",
                        ),
                        # Card 4: Read QC & Quality Filtering
                        ui.div(
                            ui.output_ui("qc_card_header"),
                            ui.row(
                                ui.column(6, ui.input_numeric("fastp_length", "Min Length (bp):", value=30, min=15, max=50000, step=5)),
                                ui.column(6, ui.input_numeric("fastp_quality", "Min Phred Quality (Q):", value=30, min=1, max=45, step=1)),
                            ),
                            ui.panel_conditional(
                                "input.platform == 'illumina'",
                                ui.div(
                                    ui.span("Illumina Presets: ", class_="dv-muted"),
                                    ui.input_action_button("qc_ill_std", "Standard (L:30, Q:30)", class_="btn-dv-secondary btn-dv-sm"),
                                    ui.input_action_button("qc_ill_strict", "Strict (L:50, Q:30)", class_="btn-dv-secondary btn-dv-sm"),
                                    ui.input_action_button("qc_ill_relax", "Relaxed (L:30, Q:20)", class_="btn-dv-secondary btn-dv-sm"),
                                    style="display:flex; flex-wrap:wrap; gap:6px; align-items:center;",
                                ),
                            ),
                            ui.panel_conditional(
                                "input.platform == 'nanopore'",
                                ui.div(
                                    ui.span("Nanopore Chopper Presets: ", class_="dv-muted"),
                                    ui.input_action_button("qc_ont_low", "Low Load (L:300, Q:9)", class_="btn-dv-secondary btn-dv-sm"),
                                    ui.input_action_button("qc_ont_std", "Standard (L:500, Q:10)", class_="btn-dv-secondary btn-dv-sm"),
                                    ui.input_action_button("qc_ont_hac", "HAC (L:500, Q:12)", class_="btn-dv-secondary btn-dv-sm"),
                                    ui.input_action_button("qc_ont_sup", "R10.4 SUP (L:500, Q:14)", class_="btn-dv-secondary btn-dv-sm"),
                                    style="display:flex; flex-wrap:wrap; gap:6px; align-items:center;",
                                ),
                            ),
                            class_="dv-card",
                        ),
                    ),
                    # ---------------- RIGHT COLUMN ----------------
                    ui.column(
                        6,
                        ui.div(
                            ui.div("Analysis Modules Selection", class_="dv-card-title"),
                            # Platform Selector
                            ui.div(
                                ui.div("Sequencing Platform & Data Type", class_="dv-sub-title"),
                                ui.input_radio_buttons(
                                    "platform",
                                    None,
                                    choices={"illumina": "Illumina (Short Reads)", "nanopore": "Nanopore / MinION (Long Reads)"},
                                    selected="illumina",
                                    inline=True,
                                ),
                                ui.output_ui("platform_matrix_ui"),
                                class_="dv-subcard",
                            ),
                            # Host Filter
                            ui.div(
                                ui.div("Host Genome Filtering / Depletion (BWA - Multi-Host)", class_="dv-sub-title"),
                                ui.input_checkbox("mod_host_filter", "Filter out host reads via BWA & quantify host % (--host-filter)", value=False),
                                ui.panel_conditional(
                                    "input.mod_host_filter",
                                    ui.div(
                                        ui.input_text("host_accession", "Target Host NCBI Accession(s) (comma-separated):", value="GCA_022682495.2, GCF_000819615.1"),
                                        ui.div(
                                            ui.input_action_button("host_phix", "+/- PhiX174", class_="btn-dv-secondary btn-dv-sm"),
                                            ui.input_action_button("host_drot", "+/- D. rotundus", class_="btn-dv-secondary btn-dv-sm"),
                                            ui.input_action_button("host_hsap", "+/- H. sapiens", class_="btn-dv-secondary btn-dv-sm"),
                                            ui.input_action_button("host_aaeg", "+/- A. aegypti", class_="btn-dv-secondary btn-dv-sm"),
                                            ui.input_action_button("host_clear", "Clear", class_="btn-dv-secondary btn-dv-sm"),
                                            style="display:flex; flex-wrap:wrap; gap:6px; margin-top:4px;",
                                        ),
                                    ),
                                ),
                                class_="dv-subcard",
                            ),
                            # Read-Level Taxonomy
                            ui.div(
                                ui.div("Read-Level Taxonomy (Fast Screening)", class_="dv-sub-title"),
                                ui.input_checkbox("mod_reads_kraken", "Taxonomic classification of reads via Kraken2 (--reads-kraken)", value=False),
                                ui.input_checkbox("mod_reads_diamond", "Reads alignment via DIAMOND + MEGAN LCA (--reads-diamond)", value=False),
                                class_="dv-subcard",
                            ),
                            # De Novo Assembly & Contigs
                            ui.div(
                                ui.div("De Novo Assembly & Contigs", class_="dv-sub-title"),
                                ui.input_checkbox("mod_assembly", "De Novo Reads Assembly (--assembly)", value=True),
                                ui.panel_conditional(
                                    "input.mod_assembly",
                                    ui.div(
                                        ui.panel_conditional(
                                            "input.platform == 'illumina'",
                                            ui.input_checkbox_group(
                                                "assemblers_illumina",
                                                "Illumina Assembler Engines:",
                                                choices={
                                                    "spades": "SPAdes (RNA/viral - default)",
                                                    "megahit": "MEGAHIT (Fast / Low RAM - recommended for VMs)",
                                                },
                                                selected=["megahit"],
                                            ),
                                        ),
                                        ui.panel_conditional(
                                            "input.platform == 'nanopore'",
                                            ui.input_checkbox_group(
                                                "assemblers_nanopore",
                                                "Nanopore Assembler Engines:",
                                                choices={
                                                    "flye": "Flye (Long reads)",
                                                    "raven": "Raven (Fast long reads)",
                                                    "medaka_flye": "Medaka + Flye (ONP polished)",
                                                    "medaka_raven": "Medaka + Raven (ONP polished)",
                                                },
                                                selected=["flye"],
                                            ),
                                        ),
                                        ui.div("Downstream Contig Classification:", class_="dv-muted", style="margin-top:6px; font-weight:700;"),
                                        ui.input_checkbox("mod_kraken2", "Taxonomic classification of contigs via Kraken2 (--kraken2)", value=True),
                                        ui.input_checkbox("mod_diamond", "Protein annotation of contigs via DIAMOND (--diamond)", value=True),
                                        style="padding-left:10px; border-left:2px solid #334155;",
                                    ),
                                ),
                                class_="dv-subcard",
                            ),
                            # Dark Matter
                            ui.div(
                                ui.div("Viral Discovery / Dark Matter Module", class_="dv-sub-title"),
                                ui.input_checkbox("mod_darkmatter", "RdRp catalytic motif detection via PalmAnnot (--darkmatter)", value=True),
                                ui.panel_conditional(
                                    "input.mod_darkmatter",
                                    ui.div(
                                        ui.row(
                                            ui.column(5, ui.input_numeric("rdrp_minscore", "RdRp MinScore (0-100):", value=75, min=0, max=100, step=5)),
                                            ui.column(
                                                7,
                                                ui.div(
                                                    ui.input_action_button("dm_ms_50", "50", class_="btn-dv-secondary btn-dv-sm"),
                                                    ui.input_action_button("dm_ms_65", "65", class_="btn-dv-secondary btn-dv-sm"),
                                                    ui.input_action_button("dm_ms_75", "75 (Def)", class_="btn-dv-secondary btn-dv-sm"),
                                                    ui.input_action_button("dm_ms_90", "90", class_="btn-dv-secondary btn-dv-sm"),
                                                    style="display:flex; gap:6px; margin-top:26px;",
                                                ),
                                            ),
                                        ),
                                        ui.panel_conditional(
                                            "input.platform == 'nanopore'",
                                            ui.div(
                                                ui.input_checkbox("mod_nanopore_dm", "Direct Read-Level Dark Matter (--nanopore-darkmatter)", value=True),
                                                ui.input_checkbox("mod_nanopore_consensus", "Strategy 1: Back-mapping Consensus (minimap2 + Racon)", value=True),
                                                ui.input_checkbox("mod_nanopore_frameshift", "Strategy 2: Frameshift-Tolerant ORF Stitching", value=True),
                                                ui.input_numeric("nanopore_min_len", "Nanopore Min Read Length (bp):", value=500, min=200, max=10000, step=100),
                                                style="background:#0b1329; padding:8px 10px; border-radius:6px; margin-bottom:6px;",
                                            ),
                                        ),
                                        ui.input_checkbox("mod_rvdb", "Cross-validation against Reference Viral DB (--rvdb)", value=False),
                                        style="padding-left:10px; border-left:2px solid #334155;",
                                    ),
                                ),
                                class_="dv-subcard",
                            ),
                            # Live Command Preview
                            ui.div(
                                ui.div("Generated CLI Command Preview", class_="dv-sub-title"),
                                ui.output_ui("cmd_preview_ui"),
                                class_="dv-subcard",
                            ),
                            class_="dv-card",
                        ),
                    ),
                ),
                value="tab_config",
            ),
            # =================================================================
            # TAB 2: PROFILE & PER-RULE RESOURCES EDITOR
            # =================================================================
            ui.nav_panel(
                "2. Profile & Rule Resources",
                ui.div(
                    ui.div(
                        ui.input_action_button("btn_save_profile", "[SAVE] Save Resources to config.yaml", class_="btn-dv-primary"),
                        ui.input_action_button("btn_reload_profile", "[Reload from Disk]", class_="btn-dv-secondary"),
                        style="display:flex; gap:10px; flex-wrap:wrap;",
                    ),
                    ui.output_text("profile_file_label"),
                    class_="dv-action-bar",
                ),
                ui.div(
                    ui.div("Global Profile Settings & Hardware Presets", class_="dv-card-title"),
                    ui.row(
                        ui.column(3, ui.input_select("prof_edit_name", "Editing Profile:", choices=_profiles, selected="local")),
                        ui.column(2, ui.input_numeric("prof_jobs", "Max Jobs:", value=2, min=1, max=256)),
                        ui.column(2, ui.input_numeric("prof_restarts", "Restart Times:", value=1, min=0, max=10)),
                        ui.column(2, ui.input_numeric("prof_def_thr", "Default Threads:", value=4, min=1, max=128)),
                        ui.column(3, ui.input_numeric("prof_def_mem", "Default Mem (MB):", value=8000, min=512, max=512000, step=1000)),
                    ),
                    ui.panel_conditional(
                        "input.prof_edit_name == 'profile_slurm'",
                        ui.row(
                            ui.column(4, ui.input_numeric("prof_latency", "Slurm Latency Wait (s):", value=600, min=10, max=7200)),
                            ui.column(4, ui.input_text("prof_runtime", "Slurm Runtime:", value="1-00:00:00")),
                        ),
                    ),
                    ui.div(
                        ui.span("1-Click Hardware Presets: ", class_="dv-muted"),
                        ui.input_action_button("preset_vm16", "VM / Laptop 16 GB (4T / 10GB)", class_="btn-dv-secondary btn-dv-sm"),
                        ui.input_action_button("preset_desk32", "Workstation 32 GB (6T / 20GB)", class_="btn-dv-secondary btn-dv-sm"),
                        ui.input_action_button("preset_srv64", "Server 64 GB (12T / 48GB)", class_="btn-dv-secondary btn-dv-sm"),
                        ui.input_action_button("preset_hpc", "HPC Slurm (12T / 60GB)", class_="btn-dv-secondary btn-dv-sm"),
                        style="display:flex; flex-wrap:wrap; gap:8px; align-items:center; margin-top:8px;",
                    ),
                    class_="dv-card",
                ),
                ui.div(
                    ui.div("Per-Rule Resource Allocation (set-resources)", class_="dv-card-title"),
                    ui.div(
                        "Includes heavy database preparation rules (dedup_rvdb_prot_fasta, linclust_rvdb_prot_fasta, makedb_rvdb_prot_diamond) to safely cap RAM on VMs.",
                        class_="dv-muted",
                        style="margin-bottom:8px;",
                    ),
                    *_build_rule_editor_rows(),
                    class_="dv-card",
                ),
                value="tab_profile",
            ),
            # =================================================================
            # TAB 3: DETACHED JOBS & LIVE CONSOLE
            # =================================================================
            ui.nav_panel(
                "3. Detached Jobs & Live Console",
                ui.div(
                    "All jobs run completely detached from this web interface in their own OS session. "
                    "Closing this browser tab or clicking 'Shutdown UI (Keep Jobs)' will NOT stop running analyses. "
                    "Only the last 350 log lines are loaded here to keep RAM usage minimal.",
                    class_="dv-alert-info",
                ),
                ui.row(
                    ui.column(
                        4,
                        ui.div(
                            ui.div(
                                ui.span("Recorded Pipeline Runs (logs/runs/)"),
                                ui.input_action_button("btn_refresh_jobs", "Refresh", class_="btn-dv-secondary btn-dv-sm"),
                                class_="dv-card-title",
                            ),
                            ui.input_select("selected_run_id", "Select Run to Inspect:", choices={}, size=12, selectize=False),
                            ui.div(
                                ui.input_action_button("btn_stop_selected", "[STOP] Abort Selected", class_="btn-dv-danger btn-dv-sm"),
                                ui.input_action_button("btn_delete_selected", "Delete Record", class_="btn-dv-secondary btn-dv-sm"),
                                ui.download_button("btn_download_log", "Download Full Log", class_="btn-dv-secondary btn-dv-sm"),
                                style="display:flex; flex-wrap:wrap; gap:6px; margin-top:8px;",
                            ),
                            ui.div(style="margin-top:12px;"),
                            ui.output_ui("selected_job_meta_ui"),
                            class_="dv-card",
                        ),
                    ),
                    ui.column(
                        8,
                        ui.div(
                            ui.div(
                                ui.span("Live Detached Execution Log (Tail)"),
                                ui.output_ui("console_stage_badges"),
                                class_="dv-card-title",
                            ),
                            ui.div(
                                ui.input_checkbox("log_autoscroll", "Auto-scroll to bottom", value=True),
                                ui.div(
                                    ui.span("Tail lines:", class_="dv-muted", style="margin-right:6px;"),
                                    ui.input_select(
                                        "log_tail_lines",
                                        None,
                                        choices={"200": "200", "500": "500", "1000": "1000", "2000": "2000"},
                                        selected="500",
                                        width="95px",
                                    ),
                                    style="display:flex; align-items:center;",
                                ),
                                ui.tags.button(
                                    "Jump to Bottom",
                                    type="button",
                                    class_="btn btn-dv-secondary btn-dv-sm",
                                    onclick="window.dvJumpConsoleBottom && window.dvJumpConsoleBottom()",
                                ),
                                style="display:flex; flex-wrap:wrap; gap:14px; align-items:center; justify-content:space-between; margin-bottom:8px;",
                            ),
                            ui.div(
                                ui.output_ui("console_tail_ui"),
                                id="dv-console-scroll",
                                class_="dv-console",
                            ),
                            class_="dv-card",
                        ),
                    ),
                ),
                value="tab_jobs",
            ),
            # =================================================================
            # TAB 4: RESULTS, REPORTS & DARK MATTER EXTRACTOR
            # =================================================================
            ui.nav_panel(
                "4. Results & Reports",
                ui.row(
                    ui.column(
                        4,
                        ui.div(
                            ui.div(
                                ui.span("Output Files Explorer"),
                                ui.input_action_button("btn_refresh_results", "Refresh", class_="btn-dv-primary btn-dv-sm"),
                                class_="dv-card-title",
                            ),
                            ui.input_radio_buttons(
                                "results_filter",
                                None,
                                choices={"all": "All", "html": "HTML", "table": "TSV/JSON", "fasta": "FASTA", "log": "Logs"},
                                selected="all",
                                inline=True,
                            ),
                            ui.input_text("results_search", None, placeholder="Filter files by sample or name..."),
                            ui.output_text("results_count_lbl"),
                            ui.input_select("selected_result_file", None, choices={}, size=18, selectize=False),
                            class_="dv-card",
                        ),
                        # Dark Matter Linker & Extractor Card
                        ui.div(
                            ui.div("Dark Matter (RdRp & RVDB) Hit-to-FASTA Extractor", class_="dv-card-title"),
                            ui.row(
                                ui.column(6, ui.input_numeric("dm_res_minscore", "RdRp MinScore:", value=75, min=0, max=100, step=5)),
                                ui.column(6, ui.input_text("dm_res_evalue", "RVDB Max E-val:", value="1e-5")),
                            ),
                            ui.input_select(
                                "dm_res_cat",
                                "RVDB Category:",
                                choices=["All Viral Hits", "Polymerase / RdRp", "Structural Only"],
                                selected="All Viral Hits",
                            ),
                            ui.div(
                                ui.input_action_button("btn_dm_preview", "Preview Linked Hits", class_="btn-dv-secondary btn-dv-sm"),
                                ui.input_action_button("btn_dm_extract", "Extract & Save FASTAs", class_="btn-dv-primary btn-dv-sm"),
                                style="display:flex; gap:8px; flex-wrap:wrap; margin-top:6px;",
                            ),
                            class_="dv-card",
                        ),
                    ),
                    ui.column(
                        8,
                        ui.div(
                            ui.div(
                                ui.output_text("viewer_title_lbl"),
                                ui.output_ui("viewer_actions_ui"),
                                class_="dv-card-title",
                            ),
                            ui.output_ui("result_viewer_ui"),
                            class_="dv-card",
                        ),
                    ),
                ),
                value="tab_results",
            ),
            id="main_tabs",
        ),
        class_="dv-shell",
    ),
)


# =============================================================================
# SERVER LOGIC
# =============================================================================
def server(input: Inputs, output: Outputs, session: Session):
    # Reactive state
    jobs_refresh_tick = reactive.value(0)
    preferred_run_id = reactive.value("")
    last_job_choices_sig = reactive.value(None)
    results_refresh_tick = reactive.value(0)
    dm_preview_html = reactive.value("")
    viewer_mode = reactive.value("file")  # "file" or "dm_preview"

    # Server-side directory/file browser modal state
    browse_target_id = reactive.value("")
    browse_mode = reactive.value("dir")
    browse_current_dir = reactive.value(str(PROJECT_DIR))

    # -------------------------------------------------------------------------
    # HELPER: Collect current Tab 1 config dict
    # -------------------------------------------------------------------------
    @reactive.calc
    def current_config() -> dict[str, Any]:
        plat = input.platform() or "illumina"
        assemblers = list(input.assemblers_nanopore() or []) if plat == "nanopore" else list(input.assemblers_illumina() or [])
        return {
            "input_dir": input.input_dir() or "",
            "output_dir": input.output_dir() or "",
            "temp_dir": input.temp_dir() or "",
            "profile": input.profile() or "local",
            "jobs": input.jobs() or 2,
            "mod_sra": bool(input.mod_sra()),
            "sra_direct": input.sra_direct() or "",
            "sra_file": input.sra_file() or "",
            "mod_download_only": bool(input.mod_download_only()),
            "mod_remove_download": bool(input.mod_remove_download()),
            "diamond_db": input.diamond_db() or "",
            "kraken2_db": input.kraken2_db() or "",
            "fastp_length": input.fastp_length() or 30,
            "fastp_quality": input.fastp_quality() or 30,
            "mod_host_filter": bool(input.mod_host_filter()),
            "host_accession": input.host_accession() or "",
            "mod_reads_kraken": bool(input.mod_reads_kraken()),
            "mod_reads_diamond": bool(input.mod_reads_diamond()),
            "mod_assembly": bool(input.mod_assembly()),
            "assemblers": assemblers,
            "mod_kraken2": bool(input.mod_kraken2()),
            "mod_diamond": bool(input.mod_diamond()),
            "mod_darkmatter": bool(input.mod_darkmatter()),
            "rdrp_minscore": input.rdrp_minscore() if input.rdrp_minscore() is not None else 75,
            "mod_rvdb": bool(input.mod_rvdb()),
            "platform": plat,
            "mod_nanopore_dm": bool(input.mod_nanopore_dm()),
            "mod_nanopore_consensus": bool(input.mod_nanopore_consensus()),
            "mod_nanopore_frameshift": bool(input.mod_nanopore_frameshift()),
            "nanopore_min_len": input.nanopore_min_len() or 500,
        }

    # Register output_dir as allowed root whenever it changes
    @reactive.effect
    def _track_allowed_output_root():
        _register_allowed_root(input.output_dir() or "")

    # -------------------------------------------------------------------------
    # HEADER: EXECUTION MODE, STATUS BADGE & SHUTDOWN UI
    # -------------------------------------------------------------------------
    @reactive.effect
    @reactive.event(input.exec_mode)
    def _on_exec_mode_change():
        mode = input.exec_mode()
        if mode == "slurm":
            ui.update_select("profile", selected="profile_slurm")
            ui.update_select("prof_edit_name", selected="profile_slurm")
            ui.update_numeric("jobs", value=15)
        else:
            ui.update_select("profile", selected="local")
            ui.update_select("prof_edit_name", selected="local")
            prof_data = parse_profile_yaml(get_profile_config_path("local"))
            ui.update_numeric("jobs", value=prof_data.get("jobs", 2))

    @reactive.calc
    def all_jobs() -> list[dict[str, Any]]:
        _ = jobs_refresh_tick()
        jobs = list_jobs(limit=40)
        # Poll automatically every 2.5s ONLY if any job is actively running
        if any(j.get("status") in ("running", "starting") for j in jobs):
            reactive.invalidate_later(2.5)
        return jobs

    @render.ui
    def header_status_badge():
        jobs = all_jobs()
        running = [j for j in jobs if j.get("status") in ("running", "starting")]
        if running:
            pids = ", ".join(str(j.get("pid", "?")) for j in running[:3])
            return ui.span(f"RUNNING ({len(running)} job | PID {pids})", class_="dv-badge dv-badge-running")
        if jobs:
            latest = jobs[0].get("status", "ready")
            if latest == "failed":
                return ui.span("LAST RUN FAILED", class_="dv-badge dv-badge-error")
            if latest == "finished":
                return ui.span("READY (LAST RUN OK)", class_="dv-badge dv-badge-ready")
        return ui.span("READY", class_="dv-badge dv-badge-ready")

    @reactive.effect
    @reactive.event(input.btn_shutdown_ui)
    def _confirm_shutdown_ui():
        running = get_running_jobs()
        running_msg = (
            f"There are currently {len(running)} active detached job(s) running. "
            "They will CONTINUE running in the background after the UI stops."
            if running
            else "No jobs are currently running."
        )
        ui.modal_show(
            ui.modal(
                ui.p("Shut down the DeepVir Shiny web server now to free 100% of UI memory for your VM?"),
                ui.div(running_msg, class_="dv-alert-info"),
                ui.p(
                    "You can reconnect anytime later by running ",
                    ui.tags.code("python3 DeepVir.py --gui"),
                    " (or ",
                    ui.tags.code("./DeepVir_gui.sh"),
                    ").",
                    class_="dv-muted",
                ),
                title="Shutdown Web Interface (Keep Background Jobs)",
                easy_close=True,
                footer=ui.div(
                    ui.modal_button("Cancel", class_="btn-dv-secondary"),
                    ui.input_action_button("btn_confirm_shutdown", "Shutdown UI Now", class_="btn-dv-warn"),
                    style="display:flex; gap:8px;",
                ),
            )
        )

    @reactive.effect
    @reactive.event(input.btn_confirm_shutdown)
    def _do_shutdown_ui():
        ui.modal_remove()
        ui.notification_show(
            "DeepVir Web UI is shutting down. Detached jobs will keep running. You may close this browser tab.",
            type="warning",
            duration=None,
        )

        def _terminate_self():
            os.kill(os.getpid(), signal.SIGTERM)

        threading.Timer(0.6, _terminate_self).start()

    # -------------------------------------------------------------------------
    # TAB 1: WARNINGS, PRESETS, PLATFORM & COMMAND PREVIEW
    # -------------------------------------------------------------------------
    @render.ui
    def temp_dir_warning_banner():
        td = (input.temp_dir() or "").strip()
        if td == "/tmp" or td.startswith("/tmp/"):
            return ui.div(
                ui.div(
                    ui.strong("VM / WSL Disk Space Warning: "),
                    "Temporary scratch is set to ",
                    ui.tags.code(td),
                    ". On VMs and WSL2, /tmp often sits in limited virtual disk or RAM (tmpfs), "
                    "which can trigger 'Read-only file system' / 'Bus error' during the 40 GB RVDB DIAMOND reduction.",
                ),
                ui.div(
                    ui.input_action_button(
                        "btn_fix_tmpdir",
                        f"Use Project Scratch ({_default_scratch_dir})",
                        class_="btn-dv-warn btn-dv-sm",
                    ),
                    style="margin-top:6px;",
                ),
                class_="dv-alert-warn",
            )
        return ui.div()

    @reactive.effect
    @reactive.event(input.btn_fix_tmpdir)
    def _apply_safe_tmpdir():
        ui.update_text("temp_dir", value=_default_scratch_dir)
        ui.notification_show(f"Temporary scratch updated to {_default_scratch_dir}", type="message", duration=3)

    @render.ui
    def qc_card_header():
        if input.platform() == "nanopore":
            return ui.div("Read QC & Filtering: Chopper (Nanopore Long Reads)", class_="dv-card-title")
        return ui.div("Read QC & Adapter Trimming: Fastp (Illumina Short Reads)", class_="dv-card-title")

    @render.ui
    def platform_matrix_ui():
        if input.platform() == "nanopore":
            return ui.div(
                ui.div("• QC: Chopper Rust streaming filter (Phred Q >= 10, Length >= 500 bp)", style="color:#38bdf8; font-size:0.82rem;"),
                ui.div("• Assemblers: Flye, Raven & Medaka polishing", style="color:#38bdf8; font-size:0.82rem;"),
                ui.div("• Dark Matter: Direct Read-Level Discovery (Racon consensus + Frameshift stitching)", style="color:#38bdf8; font-size:0.82rem;"),
                style="background:#0b1329; padding:8px 10px; border-radius:6px; margin-top:4px;",
            )
        return ui.div(
            ui.div("• QC: Fastp short-read adapter trimming (Phred Q >= 30, Length >= 30 bp)", style="color:#c084fc; font-size:0.82rem;"),
            ui.div("• Assemblers: SPAdes (RNA/viral) & MEGAHIT (low RAM)", style="color:#c084fc; font-size:0.82rem;"),
            ui.div("• Dark Matter: Contig-level 6-frame ORF translation + CD-HIT + PalmAnnot", style="color:#c084fc; font-size:0.82rem;"),
            style="background:#0b1329; padding:8px 10px; border-radius:6px; margin-top:4px;",
        )

    @reactive.effect
    @reactive.event(input.platform)
    def _sync_platform_defaults():
        if input.platform() == "nanopore":
            ui.update_numeric("fastp_length", value=500)
            ui.update_numeric("fastp_quality", value=10)
        else:
            ui.update_numeric("fastp_length", value=30)
            ui.update_numeric("fastp_quality", value=30)

    # QC Presets
    @reactive.effect
    @reactive.event(input.qc_ill_std)
    def _qc1():
        ui.update_numeric("fastp_length", value=30)
        ui.update_numeric("fastp_quality", value=30)

    @reactive.effect
    @reactive.event(input.qc_ill_strict)
    def _qc2():
        ui.update_numeric("fastp_length", value=50)
        ui.update_numeric("fastp_quality", value=30)

    @reactive.effect
    @reactive.event(input.qc_ill_relax)
    def _qc3():
        ui.update_numeric("fastp_length", value=30)
        ui.update_numeric("fastp_quality", value=20)

    @reactive.effect
    @reactive.event(input.qc_ont_low)
    def _qc4():
        ui.update_numeric("fastp_length", value=300)
        ui.update_numeric("fastp_quality", value=9)

    @reactive.effect
    @reactive.event(input.qc_ont_std)
    def _qc5():
        ui.update_numeric("fastp_length", value=500)
        ui.update_numeric("fastp_quality", value=10)

    @reactive.effect
    @reactive.event(input.qc_ont_hac)
    def _qc6():
        ui.update_numeric("fastp_length", value=500)
        ui.update_numeric("fastp_quality", value=12)

    @reactive.effect
    @reactive.event(input.qc_ont_sup)
    def _qc7():
        ui.update_numeric("fastp_length", value=500)
        ui.update_numeric("fastp_quality", value=14)

    # Host Presets
    def _toggle_host(acc: str):
        tokens = parse_tokens(input.host_accession() or "")
        if acc in tokens:
            tokens.remove(acc)
        else:
            tokens.append(acc)
        ui.update_text("host_accession", value=", ".join(tokens))

    @reactive.effect
    @reactive.event(input.host_phix)
    def _hp1():
        _toggle_host("GCF_000819615.1")

    @reactive.effect
    @reactive.event(input.host_drot)
    def _hp2():
        _toggle_host("GCA_022682495.2")

    @reactive.effect
    @reactive.event(input.host_hsap)
    def _hp3():
        _toggle_host("GCF_000001405.40")

    @reactive.effect
    @reactive.event(input.host_aaeg)
    def _hp4():
        _toggle_host("GCF_002204515.2")

    @reactive.effect
    @reactive.event(input.host_clear)
    def _hp5():
        ui.update_text("host_accession", value="")

    # Dark Matter MinScore Presets & sync to Tab 4
    @reactive.effect
    @reactive.event(input.dm_ms_50)
    def _dm50():
        ui.update_numeric("rdrp_minscore", value=50)

    @reactive.effect
    @reactive.event(input.dm_ms_65)
    def _dm65():
        ui.update_numeric("rdrp_minscore", value=65)

    @reactive.effect
    @reactive.event(input.dm_ms_75)
    def _dm75():
        ui.update_numeric("rdrp_minscore", value=75)

    @reactive.effect
    @reactive.event(input.dm_ms_90)
    def _dm90():
        ui.update_numeric("rdrp_minscore", value=90)

    @reactive.effect
    @reactive.event(input.rdrp_minscore)
    def _sync_ms_tab4():
        if input.rdrp_minscore() is not None:
            ui.update_numeric("dm_res_minscore", value=int(input.rdrp_minscore()))

    # SRA Helpers
    @render.text
    def sra_count_lbl():
        n = len(parse_tokens(input.sra_direct() or ""))
        return f"{n} SRA ID{'s' if n != 1 else ''}"

    @reactive.effect
    @reactive.event(input.btn_clear_sra)
    def _clear_sra():
        ui.update_text_area("sra_direct", value="")

    @reactive.effect
    @reactive.event(input.sra_upload)
    def _import_sra_upload():
        file_infos = input.sra_upload()
        if not file_infos:
            return
        try:
            content = Path(file_infos[0]["datapath"]).read_text(encoding="utf-8", errors="replace")
            existing = parse_tokens(input.sra_direct() or "")
            for tok in parse_tokens(content):
                if tok not in existing:
                    existing.append(tok)
            ui.update_text_area("sra_direct", value="\n".join(existing))
            ui.notification_show(f"Imported {len(existing)} SRA ID(s).", type="message", duration=3)
        except OSError as exc:
            ui.notification_show(f"Failed to read uploaded file: {exc}", type="error")

    @reactive.effect
    @reactive.event(input.btn_goto_profile_tab)
    def _goto_profile():
        ui.update_select("prof_edit_name", selected=input.profile() or "local")
        ui.update_navs("main_tabs", selected="tab_profile")

    @render.ui
    def cmd_preview_ui():
        args = build_deepvir_command_args(current_config(), dry_run=False)
        cmd_str = "python3 " + " ".join(args)
        return ui.div(cmd_str, class_="dv-cmd-preview")

    # -------------------------------------------------------------------------
    # SERVER-SIDE DIRECTORY / FILE BROWSER MODAL
    # -------------------------------------------------------------------------
    def _open_browser_modal(target_id: str, mode: str, initial_path: str):
        browse_target_id.set(target_id)
        browse_mode.set(mode)
        info = list_directory_entries(initial_path, show_files=(mode == "file"))
        browse_current_dir.set(info["current"])

        dir_choices = {d["path"]: f"[DIR] {d['name']}" for d in info["dirs"]}
        file_choices = {f["path"]: f"{f['name']}  ({f['size']})" for f in info["files"]}

        body_items = [
            ui.div(
                ui.input_action_button("br_up", "Up ..", class_="btn-dv-secondary btn-dv-sm"),
                ui.input_action_button("br_proj", "Project Root", class_="btn-dv-secondary btn-dv-sm"),
                ui.input_action_button("br_home", "Home", class_="btn-dv-secondary btn-dv-sm"),
                style="display:flex; gap:6px; margin-bottom:8px;",
            ),
            ui.input_text("br_path_input", "Current Server Path:", value=info["current"]),
            ui.input_action_button("br_go_path", "Go to Path", class_="btn-dv-secondary btn-dv-sm"),
            ui.div(style="margin-top:10px;"),
            ui.input_select("br_dir_list", "Subdirectories (select and click 'Open Folder'):", choices=dir_choices, size=8, selectize=False),
            ui.input_action_button("br_open_dir", "Open Selected Folder", class_="btn-dv-secondary btn-dv-sm"),
        ]
        if mode == "file":
            body_items.extend([
                ui.div(style="margin-top:10px;"),
                ui.input_select("br_file_list", "Files in Current Directory:", choices=file_choices, size=7, selectize=False),
            ])

        footer_btns = [ui.modal_button("Cancel", class_="btn-dv-secondary")]
        if mode == "dir":
            footer_btns.append(ui.input_action_button("br_confirm_dir", "Use Current Folder", class_="btn-dv-primary"))
        else:
            footer_btns.append(ui.input_action_button("br_confirm_file", "Select Highlighted File", class_="btn-dv-primary"))

        ui.modal_show(
            ui.modal(
                *body_items,
                title=f"Browse Server {'Directory' if mode == 'dir' else 'File'}",
                size="l",
                easy_close=True,
                footer=ui.div(*footer_btns, style="display:flex; gap:8px;"),
            )
        )

    def _refresh_browser_modal_path(new_path: str):
        mode = browse_mode()
        info = list_directory_entries(new_path, show_files=(mode == "file"))
        browse_current_dir.set(info["current"])
        ui.update_text("br_path_input", value=info["current"])
        dir_choices = {d["path"]: f"[DIR] {d['name']}" for d in info["dirs"]}
        ui.update_select("br_dir_list", choices=dir_choices)
        if mode == "file":
            file_choices = {f["path"]: f"{f['name']}  ({f['size']})" for f in info["files"]}
            ui.update_select("br_file_list", choices=file_choices)

    @reactive.effect
    @reactive.event(input.browse_input)
    def _b1():
        _open_browser_modal("input_dir", "dir", input.input_dir() or str(PROJECT_DIR))

    @reactive.effect
    @reactive.event(input.browse_output)
    def _b2():
        _open_browser_modal("output_dir", "dir", input.output_dir() or str(PROJECT_DIR))

    @reactive.effect
    @reactive.event(input.browse_temp)
    def _b3():
        _open_browser_modal("temp_dir", "dir", input.temp_dir() or str(PROJECT_DIR))

    @reactive.effect
    @reactive.event(input.browse_sra)
    def _b4():
        _open_browser_modal("sra_file", "file", input.sra_file() or str(PROJECT_DIR))

    @reactive.effect
    @reactive.event(input.browse_kraken2)
    def _b5():
        _open_browser_modal("kraken2_db", "dir", input.kraken2_db() or str(PROJECT_DIR))

    @reactive.effect
    @reactive.event(input.browse_diamond)
    def _b6():
        _open_browser_modal("diamond_db", "file", input.diamond_db() or str(PROJECT_DIR))

    @reactive.effect
    @reactive.event(input.br_up)
    def _br_up():
        cur = Path(browse_current_dir())
        _refresh_browser_modal_path(str(cur.parent))

    @reactive.effect
    @reactive.event(input.br_proj)
    def _br_proj():
        _refresh_browser_modal_path(str(PROJECT_DIR))

    @reactive.effect
    @reactive.event(input.br_home)
    def _br_home():
        _refresh_browser_modal_path(str(Path.home()))

    @reactive.effect
    @reactive.event(input.br_go_path)
    def _br_go():
        _refresh_browser_modal_path(input.br_path_input() or str(PROJECT_DIR))

    @reactive.effect
    @reactive.event(input.br_open_dir)
    def _br_open():
        sel = input.br_dir_list()
        if sel:
            _refresh_browser_modal_path(sel)

    @reactive.effect
    @reactive.event(input.br_confirm_dir)
    def _br_confirm_dir():
        target = browse_target_id()
        chosen = browse_current_dir()
        if target and chosen:
            ui.update_text(target, value=chosen)
        ui.modal_remove()

    @reactive.effect
    @reactive.event(input.br_confirm_file)
    def _br_confirm_file():
        target = browse_target_id()
        chosen = input.br_file_list()
        if target and chosen:
            ui.update_text(target, value=chosen)
            ui.modal_remove()
        else:
            ui.notification_show("Please select a file from the list first.", type="warning", duration=3)

    # -------------------------------------------------------------------------
    # TAB 2: PROFILE & RULE RESOURCES EDITOR
    # -------------------------------------------------------------------------
    def _load_profile_into_ui(prof_name: str, notify: bool = False):
        cfg_path = get_profile_config_path(prof_name)
        data = parse_profile_yaml(cfg_path)
        ui.update_numeric("prof_jobs", value=int(data.get("jobs", 2)))
        ui.update_numeric("prof_restarts", value=int(data.get("restart_times", 1)))
        ui.update_numeric("prof_def_thr", value=int(data.get("default_threads", 4)))
        ui.update_numeric("prof_def_mem", value=int(data.get("default_mem_mb", 8000)))
        ui.update_numeric("prof_latency", value=int(data.get("latency_wait", 600)))
        ui.update_text("prof_runtime", value=str(data.get("runtime", "1-00:00:00")))

        rules = data.get("rules", {})
        for rname, _, _ in RULE_DEFINITIONS:
            rcfg = rules.get(rname, {"threads": 6, "mem_mb": 12000})
            ui.update_numeric(f"rule_thr_{rname}", value=int(rcfg.get("threads", 6)))
            ui.update_numeric(f"rule_mem_{rname}", value=int(rcfg.get("mem_mb", 12000)))

        if notify:
            ui.notification_show(f"Loaded profile '{prof_name}' from disk.", type="message", duration=3)

    @reactive.effect
    @reactive.event(input.prof_edit_name)
    def _on_prof_edit_change():
        _load_profile_into_ui(input.prof_edit_name() or "local", notify=False)

    @reactive.effect
    @reactive.event(input.btn_reload_profile)
    def _on_reload_prof():
        _load_profile_into_ui(input.prof_edit_name() or "local", notify=True)

    @render.text
    def profile_file_label():
        prof = input.prof_edit_name() or "local"
        return f"Target file: pipeline/profiles/{prof}/config.yaml"

    def _collect_profile_from_ui() -> dict[str, Any]:
        prof = input.prof_edit_name() or "local"
        is_slurm = "slurm" in prof.lower()
        rules_out: dict[str, dict[str, int]] = {}
        for rname, _, _ in RULE_DEFINITIONS:
            t_raw = getattr(input, f"rule_thr_{rname}")()
            m_raw = getattr(input, f"rule_mem_{rname}")()
            rules_out[rname] = {
                "threads": max(1, int(t_raw or 4)),
                "mem_mb": max(512, int(m_raw or 8000)),
            }
        return {
            "is_slurm": is_slurm,
            "jobs": max(1, int(input.prof_jobs() or 2)),
            "restart_times": max(0, int(input.prof_restarts() or 1)),
            "latency_wait": max(10, int(input.prof_latency() or 600)),
            "runtime": (input.prof_runtime() or "1-00:00:00").strip(),
            "default_threads": max(1, int(input.prof_def_thr() or 4)),
            "default_mem_mb": max(512, int(input.prof_def_mem() or 8000)),
            "rules": rules_out,
        }

    @reactive.effect
    @reactive.event(input.btn_save_profile)
    def _on_save_profile():
        prof = input.prof_edit_name() or "local"
        data = _collect_profile_from_ui()
        cfg_path = get_profile_config_path(prof)
        write_profile_yaml(cfg_path, data)
        if prof == (input.profile() or "local"):
            ui.update_numeric("jobs", value=data["jobs"])
        ui.notification_show(f"Saved profile '{prof}' to {cfg_path.name}.", type="message", duration=4)

    def _apply_hw_preset(jobs: int, threads: int, mem_mb: int, def_mem: int):
        ui.update_numeric("prof_jobs", value=jobs)
        ui.update_numeric("prof_def_thr", value=min(threads, 4))
        ui.update_numeric("prof_def_mem", value=def_mem)
        for rname, _, _ in RULE_DEFINITIONS:
            ui.update_numeric(f"rule_thr_{rname}", value=threads)
            ui.update_numeric(f"rule_mem_{rname}", value=mem_mb)

    @reactive.effect
    @reactive.event(input.preset_vm16)
    def _p_vm16():
        _apply_hw_preset(1, 4, 10000, 4000)

    @reactive.effect
    @reactive.event(input.preset_desk32)
    def _p_d32():
        _apply_hw_preset(2, 6, 20000, 8000)

    @reactive.effect
    @reactive.event(input.preset_srv64)
    def _p_s64():
        _apply_hw_preset(4, 12, 48000, 12000)

    @reactive.effect
    @reactive.event(input.preset_hpc)
    def _p_hpc():
        _apply_hw_preset(15, 12, 60000, 4000)

    # Dynamic RAM GB labels for each rule
    for _rname, _, _ in RULE_DEFINITIONS:
        def _make_gb_renderer(rule_name: str):
            @output(id=f"rule_gb_{rule_name}")
            @render.text
            def _gb_txt():
                val = getattr(input, f"rule_mem_{rule_name}")()
                try:
                    return f"{float(val or 0) / 1000.0:.1f} GB"
                except (TypeError, ValueError):
                    return "-"
        _make_gb_renderer(_rname)

    # -------------------------------------------------------------------------
    # JOB LAUNCHING & DETACHED PROCESS CONTROL
    # -------------------------------------------------------------------------
    def _trigger_job(dry_run: bool):
        cfg = current_config()
        errors = validate_run_config(cfg)
        if errors:
            ui.notification_show(" | ".join(errors), type="error", duration=7)
            return

        # Persist edited profile if currently editing the active profile
        active_prof = cfg["profile"]
        if (input.prof_edit_name() or "local") == active_prof:
            try:
                write_profile_yaml(get_profile_config_path(active_prof), _collect_profile_from_ui())
            except OSError:
                pass

        out_dir = Path(cfg["output_dir"])
        out_dir.mkdir(parents=True, exist_ok=True)
        _register_allowed_root(str(out_dir))

        args = build_deepvir_command_args(cfg, dry_run=dry_run)
        meta = launch_detached_job(
            args,
            dry_run=dry_run,
            profile=active_prof,
            output_dir=str(out_dir),
            label="Dry-Run Preview" if dry_run else f"Pipeline ({active_prof} | {cfg['platform']})",
        )

        preferred_run_id.set(meta["run_id"])
        jobs_refresh_tick.set(jobs_refresh_tick() + 1)
        ui.update_navs("main_tabs", selected="tab_jobs")
        ui.notification_show(
            f"Detached job started: {meta['run_id']} (PID {meta['pid']}). "
            "You may close this tab or shut down the UI while it runs.",
            type="message",
            duration=6,
        )

    @reactive.effect
    @reactive.event(input.btn_dryrun)
    def _run_dry():
        _trigger_job(dry_run=True)

    @reactive.effect
    @reactive.event(input.btn_run)
    def _run_full():
        _trigger_job(dry_run=False)

    @reactive.effect
    @reactive.event(input.btn_stop_active)
    def _stop_active_jobs():
        running = get_running_jobs()
        if not running:
            ui.notification_show("No active jobs to stop.", type="warning", duration=3)
            return
        msgs = []
        for j in running:
            _, msg = stop_job(j["run_id"])
            msgs.append(msg)
        jobs_refresh_tick.set(jobs_refresh_tick() + 1)
        ui.notification_show(" ".join(msgs), type="warning", duration=5)

    # -------------------------------------------------------------------------
    # TAB 3: DETACHED JOBS & LIVE TAIL CONSOLE
    # -------------------------------------------------------------------------
    @reactive.effect
    @reactive.event(input.btn_refresh_jobs)
    def _manual_refresh_jobs():
        jobs_refresh_tick.set(jobs_refresh_tick() + 1)

    @reactive.effect
    def _sync_jobs_dropdown():
        jobs = all_jobs()
        choices: dict[str, str] = {}
        for j in jobs:
            st = str(j.get("status", "unknown")).upper()
            rid = j["run_id"]
            lbl = j.get("label", "")
            pid = j.get("pid", "-")
            choices[rid] = f"[{st}] {rid} | {lbl} (PID {pid})"
        pref = preferred_run_id()
        sig = tuple(choices.items())
        # Only push select updates when choices changed or a newly launched job must be selected
        if not pref and sig == last_job_choices_sig():
            return
        last_job_choices_sig.set(sig)
        with reactive.isolate():
            current_sel = input.selected_run_id()
        if pref and pref in choices:
            selected = pref
            preferred_run_id.set("")
        elif current_sel in choices:
            selected = current_sel
        else:
            selected = next(iter(choices), None)
        ui.update_select("selected_run_id", choices=choices, selected=selected)

    @reactive.calc
    def active_selected_job() -> dict[str, Any] | None:
        jobs = all_jobs()
        rid = input.selected_run_id()
        if not rid:
            return jobs[0] if jobs else None
        return get_job(rid)

    @reactive.calc
    def active_log_tail() -> dict[str, Any]:
        meta = active_selected_job()
        if not meta:
            return {
                "text": "No runs recorded yet. Configure and launch a job in Tab 1.",
                "lines": [],
                "stage": "Idle",
                "total_size_human": "0 B",
                "line_count": 0,
                "updated_at": "-",
                "truncated": False,
            }
        try:
            max_lines = int(input.log_tail_lines() or 500)
        except (TypeError, ValueError):
            max_lines = 500
        # Read enough bytes to comfortably cover up to 2000 lines (~512 KB cap)
        max_bytes = max(262144, max_lines * 300)
        return tail_job_log(meta.get("log_file", ""), max_bytes=max_bytes, max_lines=max_lines)

    @render.ui
    def selected_job_meta_ui():
        meta = active_selected_job()
        if not meta:
            return ui.div("No job selected.", class_="dv-muted")
        st = str(meta.get("status", "unknown")).upper()
        badge_cls = "dv-badge-running" if st in ("RUNNING", "STARTING") else ("dv-badge-ready" if st == "FINISHED" else "dv-badge-error")
        return ui.div(
            ui.div(ui.span(st, class_=f"dv-badge {badge_cls}"), style="margin-bottom:8px;"),
            ui.div(ui.strong("Run ID: "), meta.get("run_id", "-"), class_="dv-muted"),
            ui.div(ui.strong("PID: "), str(meta.get("pid", "-")), " | ", ui.strong("Profile: "), meta.get("profile", "-"), class_="dv-muted"),
            ui.div(ui.strong("Started: "), meta.get("started_at", "-"), class_="dv-muted"),
            ui.div(ui.strong("Finished: "), meta.get("finished_at") or "In progress", class_="dv-muted"),
            ui.div(ui.strong("Exit Code: "), str(meta.get("exit_code")) if meta.get("exit_code") is not None else "-", class_="dv-muted"),
            ui.div(ui.strong("Command:"), class_="dv-muted", style="margin-top:6px;"),
            ui.div(meta.get("command", ""), class_="dv-cmd-preview", style="margin-top:4px;"),
            class_="dv-subcard",
        )

    @render.ui
    def console_stage_badges():
        tail = active_log_tail()
        return ui.div(
            ui.span(f"Stage: {tail['stage']}", class_="dv-badge dv-badge-info"),
            ui.span(f"{tail.get('line_count', 0)} lines | {tail['total_size_human']} | {tail.get('updated_at', '-')}", class_="dv-badge dv-badge-ready"),
            style="display:flex; gap:8px; align-items:center;",
        )

    @render.ui
    def console_tail_ui():
        tail = active_log_tail()
        header_note = (
            f'<div style="color:#94a3b8; margin-bottom:6px;">--- Showing last {tail.get("line_count", 0)} lines (full log available via Download Full Log) ---</div>'
            if tail.get("truncated")
            else ""
        )
        body = _colorize_log_lines(tail.get("lines") or [tail.get("text", "")])
        return ui.HTML(f'{header_note}{body}')

    @reactive.effect
    @reactive.event(input.btn_stop_selected)
    def _stop_selected():
        rid = input.selected_run_id()
        if not rid:
            return
        ok, msg = stop_job(rid)
        jobs_refresh_tick.set(jobs_refresh_tick() + 1)
        ui.notification_show(msg, type="warning" if ok else "error", duration=4)

    @reactive.effect
    @reactive.event(input.btn_delete_selected)
    def _delete_selected():
        rid = input.selected_run_id()
        if not rid:
            return
        ok, msg = delete_job_record(rid)
        jobs_refresh_tick.set(jobs_refresh_tick() + 1)
        ui.notification_show(msg, type="message" if ok else "error", duration=4)

    @render.download(
        filename=lambda: f"{(input.selected_run_id() or 'deepvir')}_execution.log"
    )
    def btn_download_log():
        meta = active_selected_job()
        if meta and Path(meta.get("log_file", "")).is_file():
            with open(meta["log_file"], "rb") as f:
                while True:
                    chunk = f.read(65536)
                    if not chunk:
                        break
                    yield chunk
        else:
            yield b"No log file available.\n"

    # -------------------------------------------------------------------------
    # TAB 4: RESULTS EXPLORER, NATIVE HTML VIEWER & DARK MATTER EXTRACTOR
    # -------------------------------------------------------------------------
    @reactive.effect
    @reactive.event(input.btn_refresh_results)
    def _refresh_results():
        results_refresh_tick.set(results_refresh_tick() + 1)

    @reactive.calc
    def scanned_results() -> list[dict[str, Any]]:
        _ = results_refresh_tick()
        out_dir = input.output_dir() or str(PROJECT_DIR / "results")
        _register_allowed_root(out_dir)
        return scan_results_files(
            out_dir,
            filter_key=input.results_filter() or "all",
            search_term=input.results_search() or "",
        )

    @reactive.effect
    def _update_results_list():
        items = scanned_results()
        choices = {
            it["path"]: f"{it['display']}  ({it['size_human']})"
            for it in items
        }
        cur = input.selected_result_file()
        sel = cur if cur in choices else (next(iter(choices), None))
        ui.update_select("selected_result_file", choices=choices, selected=sel)

    @render.text
    def results_count_lbl():
        return f"{len(scanned_results())} inspectable file(s)"

    @reactive.effect
    @reactive.event(input.selected_result_file)
    def _on_select_result_file():
        viewer_mode.set("file")

    @render.text
    def viewer_title_lbl():
        if viewer_mode() == "dm_preview":
            return "Dark Matter (RdRp & RVDB) Linked Hits & FASTA Preview"
        fp = input.selected_result_file()
        return Path(fp).name if fp else "Select a file from the left to inspect"

    @render.ui
    def viewer_actions_ui():
        if viewer_mode() == "dm_preview":
            return ui.span("Interactive Hit-to-FASTA View", class_="dv-badge dv-badge-info")
        fp = input.selected_result_file()
        if not fp or not Path(fp).is_file():
            return ui.span("")
        url = f"/deepvir-file?path={quote(fp)}"
        return ui.div(
            ui.tags.a("Open in New Tab", href=url, target="_blank", class_="btn btn-dv-secondary btn-dv-sm"),
            ui.tags.a("Download", href=url, download=Path(fp).name, class_="btn btn-dv-primary btn-dv-sm"),
            style="display:flex; gap:8px;",
        )

    @render.ui
    def result_viewer_ui():
        if viewer_mode() == "dm_preview":
            return ui.HTML(dm_preview_html() or "<p class='dv-muted'>No Dark Matter preview generated yet.</p>")

        fp_str = input.selected_result_file()
        if not fp_str:
            return ui.div("Select an HTML report, TSV table, FASTA, or log file on the left.", class_="dv-muted")

        fp = Path(fp_str)
        if not fp.is_file():
            return ui.div(f"File not found: {fp_str}", class_="dv-alert-warn")

        suf = fp.suffix.lower()
        if suf in (".html", ".htm"):
            url = f"/deepvir-file?path={quote(str(fp))}"
            return ui.tags.iframe(
                src=url,
                style="width:100%; height:680px; border:1px solid #334155; border-radius:8px; background:#ffffff;",
            )

        # Bounded read (max 150 KB) to prevent browser/server RAM spikes
        max_bytes = 153600
        try:
            total_sz = fp.stat().st_size
            truncated = total_sz > max_bytes
            with open(fp, "rb") as f:
                raw = f.read(max_bytes)
            text = raw.decode("utf-8", errors="replace")
        except OSError as exc:
            return ui.div(f"Could not read file: {exc}", class_="dv-alert-warn")

        if suf in (".tsv", ".csv"):
            sep = "\t" if suf == ".tsv" else ","
            lines = [ln for ln in text.splitlines() if ln.strip()]
            if lines:
                hdr = lines[0].split(sep)
                rows = [ln.split(sep) for ln in lines[1:301]]
                th_html = "".join(f"<th>{html.escape(c)}</th>" for c in hdr)
                tr_html = "".join(
                    "<tr>" + "".join(f"<td>{html.escape(c)}</td>" for c in r) + "</tr>"
                    for r in rows
                )
                note = (
                    f"<div class='dv-muted' style='margin-bottom:6px;'>Showing first {len(rows)} row(s) of {format_size(total_sz)} (use Download for full file).</div>"
                    if truncated or len(lines) > 301
                    else ""
                )
                return ui.HTML(f"{note}<div class='dv-table-wrap'><table class='dv-table'><thead><tr>{th_html}</tr></thead><tbody>{tr_html}</tbody></table></div>")

        note = (
            f"<div class='dv-muted' style='margin-bottom:6px;'>Showing first {format_size(max_bytes)} of {format_size(total_sz)} (use Download for full file).</div>"
            if truncated
            else ""
        )
        if suf in (".fasta", ".fa", ".fas", ".fna", ".faa"):
            colored = []
            for ln in text.splitlines():
                esc = html.escape(ln)
                if ln.startswith(">"):
                    colored.append(f'<span class="log-ok">{esc}</span>')
                else:
                    colored.append(esc)
            return ui.HTML(f"{note}<div class='dv-console' style='max-height:660px;'>{chr(10).join(colored)}</div>")

        return ui.HTML(f"{note}<div class='dv-console' style='max-height:660px;'>{_colorize_log_lines(text.splitlines())}</div>")

    # Dark Matter Preview & Extract
    def _build_dm_preview_html(minscore: float, max_evalue: float, rvdb_cat: str) -> str:
        out_dir = input.output_dir() or str(PROJECT_DIR / "results")
        contexts = discover_darkmatter_contexts(out_dir)
        if not contexts:
            return "<div class='dv-alert-warn'>No Dark Matter (darkmatter_*) or RVDB (rvdb_*) folders found in output directory yet.</div>"

        chunks: list[str] = [
            f"<div class='dv-alert-info'>Active Thresholds: <b>RdRp MinScore &ge; {minscore:g}</b> | <b>RVDB E-value &le; {max_evalue:g}</b> ({html.escape(rvdb_cat)})</div>"
        ]
        for ctx in contexts:
            res = collect_linked_hits_for_context(ctx, minscore, max_evalue, rvdb_cat)
            sample = html.escape(res["sample"])
            tool = html.escape(res["tool"])
            rdrp_hits = res["rdrp_hits"]
            rvdb_hits = res["rvdb_hits"]
            rdrp_contigs = {h["contig_id"] for h in rdrp_hits if h["contig_id"] != "-"}
            rvdb_contigs = {h["contig_id"] for h in rvdb_hits if h["contig_id"] != "-"}
            dual = sorted(rdrp_contigs & rvdb_contigs)

            chunks.append(
                f"<div class='dv-subcard'><div class='dv-sub-title'>Sample: {sample} | Assembler: {tool}</div>"
                f"<div class='dv-muted'>RdRp Hits: <b>{len(rdrp_hits)}/{res['total_rdrp_raw']}</b> ORFs ({len(rdrp_contigs)} contigs) | "
                f"RVDB Hits: <b>{len(rvdb_hits)}/{res['total_rvdb_raw']}</b> ORFs ({len(rvdb_contigs)} contigs)</div>"
            )
            if dual:
                chunks.append(
                    f"<div style='color:#4ade80; font-weight:700; margin-top:6px;'>Dual-Validated Contigs (RdRp + RVDB): {html.escape(', '.join(dual))}</div>"
                )
            if rdrp_hits:
                rows_html = "".join(
                    f"<tr><td>{html.escape(h['orf_id'])}</td><td>{html.escape(h['contig_id'])}</td>"
                    f"<td><b>{h['rdrp_score']:.1f}</b></td><td>{html.escape(str(h['gdd']))}</td>"
                    f"<td>{html.escape(str(h['group']))}</td></tr>"
                    for h in rdrp_hits[:100]
                )
                chunks.append(
                    "<div class='dv-table-wrap' style='margin-top:8px; max-height:260px;'><table class='dv-table'>"
                    "<thead><tr><th>ORF Label</th><th>Contig ID</th><th>RdRp Score</th><th>GDD Motif</th><th>Group</th></tr></thead>"
                    f"<tbody>{rows_html}</tbody></table></div>"
                )
            if rvdb_hits:
                vrows_html = "".join(
                    f"<tr><td>{html.escape(h['orf_id'])}</td><td>{html.escape(h['contig_id'])}</td>"
                    f"<td>{html.escape(h['category'])}</td><td>{html.escape(h['evalue_str'])}</td>"
                    f"<td>{html.escape(h['scientific_name'])}</td></tr>"
                    for h in rvdb_hits[:100]
                )
                chunks.append(
                    "<div class='dv-table-wrap' style='margin-top:8px; max-height:260px;'><table class='dv-table'>"
                    "<thead><tr><th>ORF ID</th><th>Contig ID</th><th>Category</th><th>E-value</th><th>Scientific Name</th></tr></thead>"
                    f"<tbody>{vrows_html}</tbody></table></div>"
                )
            chunks.append("</div>")
        return "".join(chunks)

    @reactive.effect
    @reactive.event(input.btn_dm_preview)
    def _on_dm_preview():
        try:
            ms = float(input.dm_res_minscore() or 75)
        except (TypeError, ValueError):
            ms = 75.0
        try:
            ev = float(input.dm_res_evalue() or 1e-5)
        except (TypeError, ValueError):
            ev = 1e-5
        dm_preview_html.set(_build_dm_preview_html(ms, ev, input.dm_res_cat() or "All Viral Hits"))
        viewer_mode.set("dm_preview")

    @reactive.effect
    @reactive.event(input.btn_dm_extract)
    def _on_dm_extract():
        try:
            ms = float(input.dm_res_minscore() or 75)
        except (TypeError, ValueError):
            ms = 75.0
        try:
            ev = float(input.dm_res_evalue() or 1e-5)
        except (TypeError, ValueError):
            ev = 1e-5
        cat = input.dm_res_cat() or "All Viral Hits"
        out_dir = input.output_dir() or str(PROJECT_DIR / "results")
        res = extract_and_save_linked_fastas(out_dir, ms, ev, cat)
        results_refresh_tick.set(results_refresh_tick() + 1)
        dm_preview_html.set(_build_dm_preview_html(ms, ev, cat))
        viewer_mode.set("dm_preview")
        if res["saved_files"]:
            ui.notification_show(
                f"Extracted {res['total_orfs']} ORF(s) and {res['total_contigs']} Contig(s) into {len(res['saved_files'])} FASTA file(s).",
                type="message",
                duration=6,
            )
        else:
            ui.notification_show("No Dark Matter / RVDB directories found to extract.", type="warning", duration=4)


# =============================================================================
# ASGI APPLICATION EXPORT (SHINY + SAFE FILE ROUTE)
# =============================================================================
_static_assets = {"/logos": str(LOGO_DIR)} if LOGO_DIR.is_dir() else {}
shiny_app = App(app_ui, server, static_assets=_static_assets)

app = Starlette(
    routes=[
        Route("/deepvir-file", serve_deepvir_file, methods=["GET"]),
        Mount("/", app=shiny_app),
    ]
)
