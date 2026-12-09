#!/bin/bash
#########################################################################
# DeepVir_gui.sh - DeepVir 2.0 Web UI Launcher (Shiny for Python)       #
# Zero X11/WSLg overhead — prints a URL and supports detached jobs      #
#########################################################################

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

# 1. Source Conda if available on Linux / WSL / macOS / HPC
for _conda_sh in \
    "$HOME/miniforge3/etc/profile.d/conda.sh" \
    "$HOME/mambaforge/etc/profile.d/conda.sh" \
    "$HOME/miniconda3/etc/profile.d/conda.sh" \
    "$HOME/anaconda3/etc/profile.d/conda.sh" \
    "/usr/local/bioinfo/Miniforge3-24.9.2-0/etc/profile.d/conda.sh"; do
    if [ -f "$_conda_sh" ]; then
        . "$_conda_sh"
        conda activate DeepVir 2>/dev/null || true
        break
    fi
done

# 2. Ensure Shiny for Python & Uvicorn are available (auto-install once if missing)
if command -v python3 &>/dev/null; then
    if ! python3 -c "import shiny, uvicorn" 2>/dev/null; then
        echo "[INFO] Installing Shiny for Python (shiny + uvicorn) in current environment..."
        if command -v conda &>/dev/null && [ -n "$CONDA_PREFIX" ]; then
            conda install -y -c conda-forge shiny uvicorn || python3 -m pip install shiny uvicorn
        else
            python3 -m pip install shiny uvicorn
        fi
    fi
    exec python3 "$SCRIPT_DIR/DeepVir.py" --web "$@"
elif command -v python &>/dev/null; then
    exec python "$SCRIPT_DIR/DeepVir.py" --web "$@"
else
    echo "[ERROR] Python 3 was not found in PATH!"
    exit 1
fi
