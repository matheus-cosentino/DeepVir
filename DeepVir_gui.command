#!/bin/bash
#########################################################################
# DeepVir_gui.command - 1-Click Web UI Launcher for macOS (Finder)      #
# Launches DeepVir Shiny for Python Web Dashboard (zero desktop bloat)  #
#########################################################################

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

# 1. Source Conda if available on macOS (Intel or Apple Silicon)
for _conda_sh in \
    "$HOME/miniforge3/etc/profile.d/conda.sh" \
    "$HOME/mambaforge/etc/profile.d/conda.sh" \
    "$HOME/miniconda3/etc/profile.d/conda.sh" \
    "$HOME/anaconda3/etc/profile.d/conda.sh" \
    "/opt/homebrew/Caskroom/miniforge/base/etc/profile.d/conda.sh" \
    "/opt/homebrew/anaconda3/etc/profile.d/conda.sh" \
    "/usr/local/Caskroom/miniforge/base/etc/profile.d/conda.sh"; do
    if [ -f "$_conda_sh" ]; then
        . "$_conda_sh"
        conda activate DeepVir 2>/dev/null || true
        break
    fi
done

# 2. Ensure Homebrew paths are in PATH on macOS
export PATH="/opt/homebrew/bin:/usr/local/bin:$PATH"

# 3. Launch DeepVir Shiny Web UI
if command -v python3 &>/dev/null; then
    if ! python3 -c "import shiny, uvicorn" 2>/dev/null; then
        echo "[INFO] Installing Shiny for Python (shiny + uvicorn)..."
        conda install -y -c conda-forge shiny uvicorn 2>/dev/null || python3 -m pip install shiny uvicorn
    fi
    exec python3 "$SCRIPT_DIR/DeepVir.py" --web "$@"
elif command -v python &>/dev/null; then
    exec python "$SCRIPT_DIR/DeepVir.py" --web "$@"
else
    echo "[ERROR] Python 3 was not found on this Mac. Please install Miniforge or Python 3."
    read -r -p "Press Enter to exit..."
    exit 1
fi
