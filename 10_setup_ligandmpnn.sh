set -eo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LIGANDMPNN_DIR="${SCRIPT_DIR}/LigandMPNN"

echo "=== 10_setup_ligandmpnn.sh ==="

if [ -d "${LIGANDMPNN_DIR}" ]; then
    echo "LigandMPNN already cloned at ${LIGANDMPNN_DIR}"
else
    echo "Cloning LigandMPNN..."
    git clone https://github.com/dauparas/LigandMPNN.git "${LIGANDMPNN_DIR}"
fi

source "${HOME}/miniforge3/etc/profile.d/conda.sh"
conda activate protein_design

echo "Installing LigandMPNN dependencies..."
pip install biopython prody ml-collections

echo ""
echo "Downloading model weights (~500 MB)..."
cd "${LIGANDMPNN_DIR}"
bash get_model_params.sh "./model_params"

echo ""
echo "=== 10_setup_ligandmpnn.sh complete ==="
echo "Weights at: ${LIGANDMPNN_DIR}/model_params/"
echo "Next step:  bash 11_run_ligandmpnn.sh"
