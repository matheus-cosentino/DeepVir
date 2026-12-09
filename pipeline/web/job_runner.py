#!/usr/bin/env python3
"""
DeepVir Detached Job Runner
=============================================================================
Lightweight, zero-UI wrapper executed in its own OS session (`start_new_session`).
Runs `DeepVir.py` in-process (avoiding an extra Python interpreter), writes live
stdout/stderr directly to `logs/runs/<run_id>/execution.log`, handles SIGTERM
gracefully, and updates `status.json` upon completion—even if the Shiny web
server and browser have been completely closed.
=============================================================================
"""

from __future__ import annotations

import json
import os
import signal
import sys
import traceback
from datetime import datetime
from pathlib import Path

WEB_DIR = Path(__file__).resolve().parent
PROJECT_DIR = WEB_DIR.parent.parent


def _now_iso() -> str:
    return datetime.now().isoformat(timespec="seconds")


def _write_status(status_path: Path, updates: dict) -> None:
    data = {}
    if status_path.is_file():
        try:
            data = json.loads(status_path.read_text(encoding="utf-8"))
        except Exception:
            data = {}
    data.update(updates)
    tmp_path = status_path.with_suffix(".json.tmp")
    tmp_path.write_text(json.dumps(data, indent=2), encoding="utf-8", newline="\n")
    tmp_path.replace(status_path)


def main() -> int:
    if len(sys.argv) < 3 or sys.argv[1] != "--status-file":
        print("Usage: job_runner.py --status-file <status.json> [-- <DeepVir.py args...>]", file=sys.stderr)
        return 2

    status_path = Path(sys.argv[2]).resolve()
    rest = sys.argv[3:]
    if rest and rest[0] == "--":
        rest = rest[1:]

    pid = os.getpid()
    pgid = os.getpgrp() if hasattr(os, "getpgrp") else pid

    _write_status(
        status_path,
        {
            "pid": pid,
            "pgid": pgid,
            "status": "running",
            "started_at": _now_iso(),
            "finished_at": None,
            "exit_code": None,
        },
    )

    aborted = {"flag": False}

    def _handle_terminate(signum, _frame):
        aborted["flag"] = True
        print(f"\n[WARNING] Received signal {signum}. Aborting DeepVir job (PID {pid})...", flush=True)
        _write_status(
            status_path,
            {
                "status": "aborted",
                "finished_at": _now_iso(),
                "exit_code": 128 + signum,
            },
        )
        # Forward signal to child process group on POSIX
        if hasattr(os, "killpg"):
            try:
                signal.signal(signum, signal.SIG_IGN)
                os.killpg(pgid, signum)
            except OSError:
                pass
        sys.exit(128 + signum)

    signal.signal(signal.SIGTERM, _handle_terminate)
    if hasattr(signal, "SIGINT"):
        signal.signal(signal.SIGINT, _handle_terminate)

    if str(PROJECT_DIR) not in sys.path:
        sys.path.insert(0, str(PROJECT_DIR))

    exit_code = 1
    try:
        os.chdir(str(PROJECT_DIR))
        import DeepVir  # noqa: E402

        # Strip leading "DeepVir.py" if passed
        cli_args = rest[1:] if rest and rest[0].endswith("DeepVir.py") else rest
        sys.argv = [str(PROJECT_DIR / "DeepVir.py")] + cli_args

        print("=" * 72, flush=True)
        print(f" DeepVir 2.0 Detached Job Runner | PID: {pid} | Started: {_now_iso()}", flush=True)
        print(f" Command: python3 DeepVir.py {' '.join(cli_args)}", flush=True)
        print("=" * 72, flush=True)

        rc = DeepVir.main()
        exit_code = int(rc) if isinstance(rc, int) else 0
    except SystemExit as exc:
        code = exc.code
        exit_code = int(code) if isinstance(code, int) else (0 if code is None else 1)
    except Exception:
        traceback.print_exc()
        exit_code = 1
    finally:
        if not aborted["flag"]:
            final_status = "finished" if exit_code == 0 else "failed"
            print("\n" + "=" * 72, flush=True)
            if exit_code == 0:
                print(f" [OK] Detached DeepVir job finished with SUCCESS at {_now_iso()}", flush=True)
            else:
                print(f" [ERROR] Detached DeepVir job exited with code {exit_code} at {_now_iso()}", flush=True)
            print("=" * 72, flush=True)
            _write_status(
                status_path,
                {
                    "status": final_status,
                    "finished_at": _now_iso(),
                    "exit_code": exit_code,
                },
            )

    return exit_code


if __name__ == "__main__":
    sys.exit(main())
