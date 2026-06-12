set -eo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="${SCRIPT_DIR}"

RFDIFF_DIR="${PROJECT_ROOT}/RFdiffusion"
SCAFFOLD_DIR="${RFDIFF_DIR}/scaffolds"
LIGAND_PDB_ABS="${PROJECT_ROOT}/ligandos/cortisol.pdb"


SIZE_BASIC="90-110"
SIZE_ACTIVE="100-120"


NUM_DESIGNS_BASIC=10
NUM_DESIGNS_ACTIVE=15

echo "=== 03_run_rfdiff_cortisol.sh ==="
echo "Project root: ${PROJECT_ROOT}"
echo ""

if [ ! -d "${RFDIFF_DIR}" ]; then
    echo "ERROR: RFdiffusion directory not found at ${RFDIFF_DIR}"
    echo "Run 01_create_envs.sh first to clone the repository."
    exit 1
fi

if [ ! -f "${RFDIFF_DIR}/models/Base_ckpt.pt" ]; then
    echo "ERROR: Base_ckpt.pt not found in ${RFDIFF_DIR}/models/"
    echo "Run 01_create_envs.sh first to download model weights."
    exit 1
fi

if [ ! -f "${RFDIFF_DIR}/models/ActiveSite_ckpt.pt" ]; then
    echo "ERROR: ActiveSite_ckpt.pt not found in ${RFDIFF_DIR}/models/"
    echo "Run 01_create_envs.sh to download it."
    exit 1
fi

mkdir -p "${SCAFFOLD_DIR}"


source "${HOME}/miniforge3/etc/profile.d/conda.sh"
conda activate rfdiff

echo "Conda env:  $(echo "${CONDA_DEFAULT_ENV:-NOT SET}")"
echo "PyTorch GPU: $(python -c 'import torch; print(torch.cuda.get_device_name(0) if torch.cuda.is_available() else "NOT DETECTED — CHECK INSTALL")')"
echo ""

cd "${RFDIFF_DIR}"

export PYTHONPATH="${RFDIFF_DIR}${PYTHONPATH:+:${PYTHONPATH}}"


echo "--- Step 1: Basic scaffold generation ---"
echo "    Size: ${SIZE_BASIC} aa | Designs: ${NUM_DESIGNS_BASIC} | Model: Base"

python scripts/run_inference.py \
    inference.output_prefix=./scaffolds/cortisol_helix \
    inference.model_directory_path=./models \
    "contigmap.contigs=[${SIZE_BASIC}]" \
    inference.num_designs=${NUM_DESIGNS_BASIC} \
    denoiser.noise_scale_ca=0 \
    denoiser.noise_scale_frame=0

echo "Basic scaffolds:"
ls -1 scaffolds/cortisol_helix_*.pdb 2>/dev/null \
    || echo "  WARNING: No scaffolds found. Check RFdiffusion output above for errors."


if [ ! -f "${LIGAND_PDB_ABS}" ]; then
    echo "ERROR: cortisol.pdb not found at:"
    echo "  ${LIGAND_PDB_ABS}"
    echo "Run: conda activate protein_design && python ${PROJECT_ROOT}/02_prepare_ligands.py"
    exit 1
fi


echo ""
echo "--- Steps 2a/2b: ActiveSite scaffolds SKIPPED ---"
echo "    ActiveSite_ckpt.pt cannot scaffold around a raw ligand PDB."
echo "    See comment in script for alternatives."
echo "    Proceeding with basic scaffolds (cortisol_helix_*.pdb) to LigandMPNN."
echo ""

cd "${PROJECT_ROOT}"

echo ""
echo "=== 03_run_rfdiff_cortisol.sh complete ==="
echo "Basic scaffolds:       ${SCAFFOLD_DIR}/cortisol_helix_*.pdb"
echo "Active-site C17:       ${SCAFFOLD_DIR}/cortisol_active_c17_*.pdb"
echo "Active-site C21:       ${SCAFFOLD_DIR}/cortisol_active_c21_*.pdb"
echo ""
echo "Inspect scaffolds in PyMOL before continuing."
echo "The C21 variant is expected to yield better cortisol/testosterone discrimination."
echo "Next step: bash 04_run_rfdiff_testosterone.sh"
