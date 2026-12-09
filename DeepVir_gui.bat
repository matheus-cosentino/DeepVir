@echo off
TITLE DeepVir 2.0 - Shiny Web Dashboard (Windows + WSL)
cd /d "%~dp0"

REM Launch DeepVir Shiny Web UI directly inside WSL (zero WSLg / X11 overhead).
REM DeepVir.py prints the URL and automatically opens it in your native Windows browser
REM once the server is listening.
echo ============================================================================
echo  DeepVir 2.0 - Shiny for Python Web Dashboard (WSL -^> Windows Browser)
echo  Tip: After launching a job, you can close the browser or click
echo       "Shutdown UI (Keep Jobs)" and Snakemake keeps running in WSL!
echo ============================================================================

wsl bash -c "for c in \"$HOME/mambaforge/etc/profile.d/conda.sh\" \"$HOME/miniforge3/etc/profile.d/conda.sh\" \"$HOME/miniconda3/etc/profile.d/conda.sh\" \"$HOME/anaconda3/etc/profile.d/conda.sh\" \"/usr/local/bioinfo/Miniforge3-24.9.2-0/etc/profile.d/conda.sh\"; do [ -f \"$c\" ] && . \"$c\" && break; done; conda activate DeepVir 2>/dev/null || true; if ! python3 -c 'import shiny, uvicorn' 2>/dev/null; then echo '[INFO] Installing shiny + uvicorn (one-time setup)...'; conda install -y -c conda-forge shiny uvicorn || python3 -m pip install shiny uvicorn; fi; python3 DeepVir.py --web --host 127.0.0.1 --port 8765 %*"
pause
