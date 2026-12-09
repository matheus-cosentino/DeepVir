#!/usr/bin/env python3
"""
DeepVir Detached Job Manager
=============================================================================
Spawns, inspects, tails, and stops fully detached `DeepVir.py` jobs stored under
`logs/runs/<run_id>/`. Because no stdout pipes are held open by the web UI and
each job runs in its own OS session (`start_new_session=True`), the user can
close the browser tab or shut down the Shiny server completely while Snakemake
continues running undisturbed in the background.
=============================================================================
"""

from __future__ import annotations

import json
import os
import platform
import shutil
import signal
import subprocess
import sys
import uuid
from datetime import datetime
from pathlib import Path
from typing import Any

from pipeline.web.backend import (
    LOGS_DIR,
    PROJECT_DIR,
    RUNS_DIR,
    format_size,
    parse_stage_from_lines,
    strip_ansi,
)

JOB_RUNNER_SCRIPT = Path(__file__).resolve().parent / "job_runner.py"


def _now_iso() -> str:
    return datetime.now().isoformat(timespec="seconds")


def is_pid_alive(pid: int | None) -> bool:
    """Checks whether an OS process with the given PID is still alive."""
    if not pid or pid <= 0:
        return False
    if platform.system() == "Windows":
        try:
            out = subprocess.check_output(
                ["tasklist", "/FI", f"PID eq {pid}", "/NH"],
                stderr=subprocess.DEVNULL,
                text=True,
            )
            return str(pid) in out and "No tasks are running" not in out
        except Exception:
            return False
    else:
        try:
            os.kill(pid, 0)
            # Guard against zombie processes on Linux/WSL
            stat_path = Path(f"/proc/{pid}/stat")
            if stat_path.is_file():
                stat_txt = stat_path.read_text(encoding="utf-8", errors="ignore")
                # Format: pid (comm) state ...
                rparen = stat_txt.rfind(")")
                if rparen != -1:
                    state = stat_txt[rparen + 2 : rparen + 3]
                    if state == "Z":
                        return False
            return True
        except ProcessLookupError:
            return False
        except PermissionError:
            return True
        except OSError:
            return False


def launch_detached_job(
    deepvir_args: list[str],
    *,
    dry_run: bool = False,
    profile: str = "local",
    output_dir: str = "",
    label: str = "",
) -> dict[str, Any]:
    """
    Launches a fully detached DeepVir run that survives browser disconnection
    and Shiny server shutdown.
    """
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    ts = datetime.now().strftime("%Y%m%d_%H%M%S")
    short_id = uuid.uuid4().hex[:6]
    mode_tag = "dryrun" if dry_run else "run"
    run_id = f"{ts}_{mode_tag}_{short_id}"

    run_dir = RUNS_DIR / run_id
    run_dir.mkdir(parents=True, exist_ok=True)
    status_path = run_dir / "status.json"
    log_path = run_dir / "execution.log"

    cli_args = deepvir_args[1:] if deepvir_args and deepvir_args[0].endswith("DeepVir.py") else list(deepvir_args)
    display_cmd = f"python3 DeepVir.py {' '.join(cli_args)}"

    meta: dict[str, Any] = {
        "run_id": run_id,
        "label": label or ("Dry-Run Preview" if dry_run else f"Pipeline ({profile})"),
        "dry_run": dry_run,
        "profile": profile,
        "output_dir": output_dir or str(PROJECT_DIR / "results"),
        "command": display_cmd,
        "args": cli_args,
        "log_file": str(log_path.resolve()),
        "status_file": str(status_path.resolve()),
        "status": "starting",
        "pid": None,
        "pgid": None,
        "started_at": _now_iso(),
        "finished_at": None,
        "exit_code": None,
    }
    status_path.write_text(json.dumps(meta, indent=2), encoding="utf-8", newline="\n")

    cmd = [sys.executable, "-u", str(JOB_RUNNER_SCRIPT), "--status-file", str(status_path), "--"] + cli_args

    popen_kwargs: dict[str, Any] = {
        "cwd": str(PROJECT_DIR),
        "stdin": subprocess.DEVNULL,
        "close_fds": True,
    }
    if platform.system() == "Windows":
        creationflags = (
            getattr(subprocess, "DETACHED_PROCESS", 0x00000008)
            | getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0x00000200)
            | getattr(subprocess, "CREATE_NO_WINDOW", 0x08000000)
        )
        popen_kwargs["creationflags"] = creationflags
    else:
        popen_kwargs["start_new_session"] = True

    with open(log_path, "ab") as log_f:
        popen_kwargs["stdout"] = log_f
        popen_kwargs["stderr"] = subprocess.STDOUT
        proc = subprocess.Popen(cmd, **popen_kwargs)

    meta["pid"] = proc.pid
    meta["pgid"] = proc.pid
    meta["status"] = "running"
    try:
        status_path.write_text(json.dumps(meta, indent=2), encoding="utf-8", newline="\n")
    except OSError:
        pass

    return meta


def _reconcile_job_status(meta: dict[str, Any], status_path: Path) -> dict[str, Any]:
    """
    Ensures status.json accurately reflects OS reality (e.g. if a process died
    due to OOM/SIGKILL without running its finally block).
    """
    status = meta.get("status", "unknown")
    pid = meta.get("pid")
    if status in ("running", "starting") and pid:
        if not is_pid_alive(int(pid)):
            # Re-read once in case job_runner just finished writing status.json
            try:
                fresh = json.loads(status_path.read_text(encoding="utf-8"))
                if fresh.get("status") not in ("running", "starting"):
                    meta = fresh
                else:
                    meta["status"] = "interrupted"
                    meta["finished_at"] = meta.get("finished_at") or _now_iso()
                    status_path.write_text(json.dumps(meta, indent=2), encoding="utf-8", newline="\n")
            except Exception:
                meta["status"] = "interrupted"
    return meta


def list_jobs(limit: int = 40) -> list[dict[str, Any]]:
    """Lists all recorded detached runs sorted newest-first."""
    if not RUNS_DIR.is_dir():
        return []

    jobs: list[dict[str, Any]] = []
    for entry in sorted(RUNS_DIR.iterdir(), reverse=True):
        if not entry.is_dir():
            continue
        status_path = entry / "status.json"
        if not status_path.is_file():
            continue
        try:
            meta = json.loads(status_path.read_text(encoding="utf-8"))
        except Exception:
            continue
        meta = _reconcile_job_status(meta, status_path)
        log_path = Path(meta.get("log_file", str(entry / "execution.log")))
        meta["log_size_human"] = format_size(log_path.stat().st_size) if log_path.is_file() else "0 B"
        jobs.append(meta)
        if len(jobs) >= limit:
            break
    return jobs


def get_job(run_id: str) -> dict[str, Any] | None:
    if not run_id:
        return None
    status_path = RUNS_DIR / run_id / "status.json"
    if not status_path.is_file():
        return None
    try:
        meta = json.loads(status_path.read_text(encoding="utf-8"))
    except Exception:
        return None
    return _reconcile_job_status(meta, status_path)


def get_running_jobs() -> list[dict[str, Any]]:
    return [j for j in list_jobs(limit=50) if j.get("status") in ("running", "starting")]


def stop_job(run_id: str) -> tuple[bool, str]:
    """Terminates a running detached job (and its entire process group on POSIX)."""
    meta = get_job(run_id)
    if not meta:
        return False, f"Job '{run_id}' not found."

    pid = meta.get("pid")
    pgid = meta.get("pgid") or pid
    if not pid or not is_pid_alive(int(pid)):
        return False, f"Job '{run_id}' is no longer running."

    try:
        if platform.system() == "Windows":
            subprocess.run(["taskkill", "/F", "/T", "/PID", str(pid)], check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        else:
            try:
                os.killpg(int(pgid), signal.SIGTERM)
            except ProcessLookupError:
                os.kill(int(pid), signal.SIGTERM)

        status_path = Path(meta["status_file"])
        meta["status"] = "aborted"
        meta["finished_at"] = _now_iso()
        status_path.write_text(json.dumps(meta, indent=2), encoding="utf-8", newline="\n")
        return True, f"Termination signal sent to job '{run_id}' (PID {pid})."
    except Exception as exc:
        return False, f"Failed to stop job '{run_id}': {exc}"


def delete_job_record(run_id: str) -> tuple[bool, str]:
    """Removes a finished/failed/aborted job directory from logs/runs/."""
    meta = get_job(run_id)
    if not meta:
        return False, "Job record not found."
    if meta.get("status") in ("running", "starting"):
        return False, "Cannot delete a running job. Stop it first."
    run_dir = RUNS_DIR / run_id
    if run_dir.is_dir():
        shutil.rmtree(run_dir, ignore_errors=True)
    return True, f"Deleted run record '{run_id}'."


def tail_job_log(
    log_file_str: str, max_bytes: int = 262144, max_lines: int = 350
) -> dict[str, Any]:
    """
    Reads only the tail of a potentially huge log file so memory stays bounded
    (< 512 KB) regardless of how long a Snakemake pipeline runs.
    """
    lp = Path(log_file_str) if log_file_str else None
    if not lp or not lp.is_file():
        return {
            "text": "(Waiting for log output...)",
            "lines": [],
            "stage": "Initializing",
            "total_size_human": "0 B",
            "line_count": 0,
            "updated_at": "-",
            "truncated": False,
        }

    try:
        st = lp.stat()
        total_size = st.st_size
        updated_at = datetime.fromtimestamp(st.st_mtime).strftime("%H:%M:%S")
        truncated = total_size > max_bytes
        with open(lp, "rb") as f:
            if truncated:
                f.seek(total_size - max_bytes)
            raw_bytes = f.read()
        decoded = raw_bytes.decode("utf-8", errors="replace")
        clean = strip_ansi(decoded)
        all_lines = clean.splitlines()
        if truncated and len(all_lines) > 1:
            # Drop potentially partial first line after byte seek
            all_lines = all_lines[1:]
        tail_lines = all_lines[-max_lines:]
        stage = parse_stage_from_lines(tail_lines)
        return {
            "text": "\n".join(tail_lines),
            "lines": tail_lines,
            "stage": stage,
            "total_size_human": format_size(total_size),
            "line_count": len(tail_lines),
            "updated_at": updated_at,
            "truncated": truncated or len(all_lines) > max_lines,
        }
    except OSError as exc:
        return {
            "text": f"[ERROR reading log file: {exc}]",
            "lines": [],
            "stage": "Read Error",
            "total_size_human": "0 B",
            "line_count": 0,
            "updated_at": "-",
            "truncated": False,
        }
