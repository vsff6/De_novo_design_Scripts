set -eo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="${SCRIPT_DIR}"
MINIFORGE_PREFIX="${HOME}/miniforge3"

echo "=== 01b_create_foundry_env.sh ==="
echo "Project root: ${PROJECT_ROOT}"
echo ""


if ! command -v nvidia-smi >/dev/null 2>&1; then
    echo "ERROR: nvidia-smi not found. NVIDIA drivers must be installed first."
    exit 1
fi

nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
echo ""

source "${MINIFORGE_PREFIX}/etc/profile.d/conda.sh"


if conda env list | awk '{print $1}' | grep -qx "foundry"; then
    echo "foundry env already exists — removing for clean rebuild."
    conda env remove -n foundry -y
fi

echo "Creating foundry env (Python 3.12)..."
conda create -n foundry python=3.12 -y

set +u
conda activate foundry
set -u

echo "Python: $(python --version)"
echo ""


echo "Installing PyTorch 2.3.0 + CUDA 12.1..."
pip install torch==2.3.0 torchvision==0.18.0 torchaudio==2.3.0 \
    --index-url https://download.pytorch.org/whl/cu121

echo "--- GPU check ---"
python - <<'PY'
import torch
print("torch.cuda.is_available():", torch.cuda.is_available())
if torch.cuda.is_available():
    print("GPU:", torch.cuda.get_device_name(0))
    print("CUDA runtime:", torch.version.cuda)
    total = torch.cuda.get_device_properties(0).total_memory
    print(f"VRAM: {total/1e9:.1f} GB total")
else:
    print("ERROR: GPU not detected. Do not continue.")
PY

echo ""
echo "Installing rc-foundry..."
pip install "rc-foundry[all]"

echo ""
echo "--- foundry version ---"
python -c "import foundry; print('foundry:', foundry.__version__)"


echo ""
echo "Downloading base model weights (~2-5 GB, may take a while)..."
echo "Weights will be stored at: ~/.foundry/checkpoints/"
foundry install base-models

echo ""
echo "Installed weights:"
ls -lh ~/.foundry/checkpoints/ 2>/dev/null || echo "  (directory not found — verify above)"


echo ""
echo "--- VRAM smoke test ---"
export PYTORCH_CUDA_ALLOC_CONF=max_split_size_mb:256,expandable_segments:True
python - <<'PY'
import torch
if torch.cuda.is_available():
    t = torch.zeros(1000, 1000, device='cuda')
    free, total = torch.cuda.mem_get_info()
    print(f"Free VRAM: {free/1e9:.2f} GB / {total/1e9:.2f} GB")
    del t
    print("Smoke test passed.")
PY

set +u
conda deactivate
set -u

echo ""
echo "=== 01b_create_foundry_env.sh complete ==="
echo ""
echo "Env:   foundry (Python 3.12)"
echo "Tools: rc-foundry (RFdiffusion3, RosettaFold3, LigandMPNN)"
echo ""
echo "Next steps:"
echo "  bash 03_run_rfd3_cortisol.sh"
echo "  bash 04_run_rfd3_testosterone.sh"
