#!/usr/bin/env bash
# 12_run_boltz_lmpnn.sh
# Runs Boltz-2 on LigandMPNN round sequences only.
# Reads from yaml_inputs/lmpnn/ and writes to results/lmpnn/
# Completely separate from the round 1 (ProteinMPNN) results.
#
# Run with: bash 12_run_boltz_lmpnn.sh

set -eo pipefail

source "${HOME}/miniforge3/etc/profile.d/conda.sh"
conda activate protein_design

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BATCH="${1:-lmpnn}"
YAML_DIR="${SCRIPT_DIR}/yaml_inputs/${BATCH}"
RESULTS_DIR="${SCRIPT_DIR}/results/${BATCH}"

mkdir -p "${RESULTS_DIR}"

export PYTORCH_CUDA_ALLOC_CONF=max_split_size_mb:256,expandable_segments:True

RECYCLING_STEPS=3
DIFFUSION_SAMPLES=5

echo "=== 12_run_boltz_lmpnn.sh ==="
echo "YAML inputs: ${YAML_DIR}/"
echo "Results:     ${RESULTS_DIR}/"
echo ""

python -c "
import torch
if not torch.cuda.is_available():
    raise SystemExit('ERROR: CUDA not available')
print('GPU:', torch.cuda.get_device_name(0))
"

YAML_FILES=("${YAML_DIR}"/*.yaml)
if [ ! -f "${YAML_FILES[0]}" ]; then
    echo "ERROR: No YAML files found in ${YAML_DIR}/"
    echo "Run bash 11_run_ligandmpnn.sh first."
    exit 1
fi

echo "Found ${#YAML_FILES[@]} YAML files."
echo ""

COUNT=0
for YAML_FILE in "${YAML_DIR}"/*.yaml; do
    [ -f "$YAML_FILE" ] || continue
    BASENAME=$(basename "$YAML_FILE" .yaml)
    OUT_DIR="${RESULTS_DIR}/${BASENAME}"
    echo "  Predicting: ${BASENAME}"

    boltz predict "$YAML_FILE" \
        --out_dir "$OUT_DIR" \
        --recycling_steps ${RECYCLING_STEPS} \
        --diffusion_samples ${DIFFUSION_SAMPLES} \
        --use_msa_server \
        --accelerator gpu \
        --devices 1 \
        --no_kernels

    echo "    Done → ${OUT_DIR}"
    COUNT=$((COUNT + 1))
done

echo ""
echo "=== 12_run_boltz_lmpnn.sh complete ==="
echo "Predictions: ${COUNT}"
echo "Results in:  ${RESULTS_DIR}/"
echo ""
echo "Next: python 08_filter_results.py --results_dir results/lmpnn"
