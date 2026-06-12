set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MINIFORGE_PREFIX="${HOME}/miniforge3"

echo "=== Checking system prerequisites ==="
echo "Project root: ${PROJECT_ROOT}"
echo "Kernel: $(uname -r)"

if ! command -v nvidia-smi >/dev/null 2>&1; then
    echo "ERROR: nvidia-smi not found."
    exit 1
fi
nvidia-smi

if command -v nvcc >/dev/null 2>&1; then
    echo "CUDA toolkit: $(nvcc --version | grep -oP 'release \K[0-9.]+' || true)"
else
    echo "NOTICE: nvcc not in PATH."
fi

echo
echo "=== Initialising Miniforge ==="

if [ ! -d "${MINIFORGE_PREFIX}" ]; then
    INSTALLER="Miniforge3-Linux-x86_64.sh"
    wget -q "https://github.com/conda-forge/miniforge/releases/latest/download/${INSTALLER}"
    bash "${INSTALLER}" -b -p "${MINIFORGE_PREFIX}"
    rm -f "${INSTALLER}"
fi

source "${MINIFORGE_PREFIX}/etc/profile.d/conda.sh"
echo "Conda: $(conda --version)"

echo
echo "=== Building environment: protein_design ==="

if conda env list | awk '{print $1}' | grep -qx "protein_design"; then
    conda env remove -n protein_design -y
fi

conda create -n protein_design python=3.10 -y

set +u
conda activate protein_design
set -u

pip install torch==2.2.0 torchvision==0.17.0 torchaudio==2.2.0 \
    --index-url https://download.pytorch.org/whl/cu121

python - <<'PY'
import torch
print("torch.cuda.is_available():", torch.cuda.is_available())
if torch.cuda.is_available():
    print("GPU:", torch.cuda.get_device_name(0))
    print("CUDA runtime:", torch.version.cuda)
PY

pip install boltz
conda install -c conda-forge rdkit pymol-open-source -y
pip install biopython matplotlib pandas "numpy<2"

cd "${PROJECT_ROOT}"
if [ ! -d "ProteinMPNN" ]; then
    git clone https://github.com/dauparas/ProteinMPNN.git
fi
cd ProteinMPNN
if [ -f requirements.txt ]; then
    pip install -r requirements.txt
fi
cd "${PROJECT_ROOT}"

set +u
conda deactivate
set -u

echo
echo "=== Building environment: rfdiff ==="

cd "${PROJECT_ROOT}"
if [ ! -d "RFdiffusion" ]; then
    git clone https://github.com/RosettaCommons/RFdiffusion.git
fi
cd RFdiffusion

if conda env list | awk '{print $1}' | grep -qx "rfdiff"; then
    conda env remove -n rfdiff -y
fi

conda env create -f env/SE3nv.yml -n rfdiff

set +u
export MKL_INTERFACE_LAYER="${MKL_INTERFACE_LAYER:-}"
conda activate rfdiff
set -u

pip uninstall -y torch torchvision torchaudio || true
pip install torch==1.9.1+cu111 torchvision==0.10.1+cu111 torchaudio==0.9.1 \
  -f https://download.pytorch.org/whl/torch_stable.html

python - <<'PY'
import torch
print("torch:", torch.__version__)
print("cuda:", torch.version.cuda)
print("available:", torch.cuda.is_available())
if torch.cuda.is_available():
    print("gpu:", torch.cuda.get_device_name(0))
PY

python - <<'PY'
import dgl
print("DGL:", dgl.__version__)
PY

mkdir -p models

curl -L \
  -o models/Base_ckpt.pt \
  https://huggingface.co/GlandVergil/RFdiffusion/resolve/main/models/Base_ckpt.pt

curl -L \
  -o models/ActiveSite_ckpt.pt \
  https://huggingface.co/GlandVergil/RFdiffusion/resolve/main/models/ActiveSite_ckpt.pt

ls -lh models
stat -c "%n %s bytes" models/*.pt

cd "${PROJECT_ROOT}"

set +u
conda deactivate
set -u

cat <<'EOF'

=== 01_create_envs.sh complete ===

Check:
  conda env list
  conda activate protein_design
  python -c "import torch, rdkit; print(torch.cuda.is_available()); print('rdkit ok')"

  conda activate rfdiff
  python -c "import torch; print(torch.__version__, torch.version.cuda, torch.cuda.is_available())"

Next:
  conda activate protein_design
  python 02_prepare_ligands.py
EOF