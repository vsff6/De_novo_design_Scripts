set -eo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="${SCRIPT_DIR}"

RFDIFF_DIR="${PROJECT_ROOT}/RFdiffusion"
SCAFFOLD_DIR="${RFDIFF_DIR}/scaffolds"
LIGAND_PDB_ABS="${PROJECT_ROOT}/ligandos/testosterona.pdb"

#
SIZE_BASIC="90-110"    
SIZE_ACTIVE="100-120" 
                       
NUM_DESIGNS_BASIC=10
NUM_DESIGNS_ACTIVE=15


echo "=== 04_run_rfdiff_testosterone.sh ==="
echo "Project root: ${PROJECT_ROOT}"
echo ""

if [ ! -d "${RFDIFF_DIR}" ]; then
    echo "ERROR: RFdiffusion directory not found at ${RFDIFF_DIR}"
    echo "Run 01_create_envs.sh first."
    exit 1
fi

if [ ! -f "${RFDIFF_DIR}/models/Base_ckpt.pt" ]; then
    echo "ERROR: Base_ckpt.pt not found. Run 01_create_envs.sh to download model weights."
    exit 1
fi

if [ ! -f "${RFDIFF_DIR}/models/ActiveSite_ckpt.pt" ]; then
    echo "ERROR: ActiveSite_ckpt.pt not found. Run 01_create_envs.sh."
    exit 1
fi

mkdir -p "${SCAFFOLD_DIR}"

source "${HOME}/miniforge3/etc/profile.d/conda.sh"
conda activate rfdiff

echo "Conda env:   $(echo "${CONDA_DEFAULT_ENV:-NOT SET}")"
echo "PyTorch GPU: $(python -c 'import torch; print(torch.cuda.get_device_name(0) if torch.cuda.is_available() else "NOT DETECTED — CHECK INSTALL")')"
echo ""

cd "${RFDIFF_DIR}"
export PYTHONPATH="${RFDIFF_DIR}${PYTHONPATH:+:${PYTHONPATH}}"

echo "--- Step 1: Basic scaffold generation ---"
echo "    Size: ${SIZE_BASIC} aa | Designs: ${NUM_DESIGNS_BASIC} | Model: Base"

python scripts/run_inference.py \
    inference.output_prefix=./scaffolds/testosterone_helix \
    inference.model_directory_path=./models \
    "contigmap.contigs=[${SIZE_BASIC}]" \
    inference.num_designs=${NUM_DESIGNS_BASIC} \
    denoiser.noise_scale_ca=0 \
    denoiser.noise_scale_frame=0

echo "Basic testosterone scaffolds:"
ls -1 scaffolds/testosterone_helix_*.pdb 2>/dev/null \
    || echo "  WARNING: No scaffolds found. Check RFdiffusion output above."


echo ""
echo "--- Step 2: ActiveSite scaffolds SKIPPED ---"
echo "    ActiveSite_ckpt.pt cannot scaffold around a raw ligand PDB."
echo "    Proceeding with basic scaffolds (testosterone_helix_*.pdb) to LigandMPNN."
echo ""


cd "${PROJECT_ROOT}"

echo ""
echo "=== 04_run_rfdiff_testosterone.sh complete ==="
echo "Basic scaffolds:  ${SCAFFOLD_DIR}/testosterone_helix_*.pdb"
echo "Active scaffolds: ${SCAFFOLD_DIR}/testosterone_active_*.pdb"
echo ""
echo "REMINDER: The active-site scaffolds above use inferred (hypothetical) hotspots."
echo "Verify specificity against cortisol using 09_cross_prediction_tests.sh before"
echo "drawing any conclusions about selectivity."
echo ""
echo "Next step: bash 05_run_proteinmpnn.sh"
