set -eo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RFDIFFAA_DIR="${SCRIPT_DIR}/rf_diffusion_all_atom"

echo "=== 14_setup_rfdiffaa.sh ==="


if [ -d "${RFDIFFAA_DIR}" ]; then
    echo "rf_diffusion_all_atom already cloned."
else
    echo "Cloning rf_diffusion_all_atom..."
    git clone https://github.com/baker-laboratory/rf_diffusion_all_atom.git "${RFDIFFAA_DIR}"
fi

source "${HOME}/miniforge3/etc/profile.d/conda.sh"

if conda env list | grep -q "^rfdiffaa "; then
    echo "Conda env 'rfdiffaa' already exists."
else
    echo "Creating conda env 'rfdiffaa' (Python 3.9)..."
    conda create -n rfdiffaa python=3.9 -y
fi

conda activate rfdiffaa

echo "Installing dependencies..."
pip install torch==2.1.2 torchvision --index-url https://download.pytorch.org/whl/cu118
pip install dgl -f https://data.dgl.ai/wheels/cu118/repo.html
pip install e3nn==0.5.1
pip install hydra-core omegaconf biotite einops
if [ -f "${RFDIFFAA_DIR}/requirements.txt" ]; then
    pip install -r "${RFDIFFAA_DIR}/requirements.txt" || true
else
    echo "No requirements.txt found in repo — skipping."
fi

WEIGHTS_DIR="${RFDIFFAA_DIR}/models"
mkdir -p "${WEIGHTS_DIR}"

WEIGHTS_FILE="${WEIGHTS_DIR}/RFdiffusionAA_paper_weights.pt"
if [ -f "${WEIGHTS_FILE}" ]; then
    echo "Weights already downloaded."
else
    echo "Downloading RFdiffusionAA weights (~1.1 GB)..."
    wget -q --show-progress \
        "http://files.ipd.uw.edu/pub/rf_diffusion_all_atom/weights/RFdiffusionAA_paper_weights.pt" \
        -O "${WEIGHTS_FILE}"
fi

echo ""
echo "=== 14_setup_rfdiffaa.sh complete ==="
echo "Weights: ${WEIGHTS_FILE}"
echo "Next:    bash 15_run_rfdiffaa_cortisol.sh"
