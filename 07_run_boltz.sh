set -eo pipefail

source "${HOME}/miniforge3/etc/profile.d/conda.sh"
conda activate protein_design

YAML_DIR="./yaml_inputs"
RESULTS_DIR="./results_ligandmpnn"

mkdir -p "${RESULTS_DIR}"


export PYTORCH_CUDA_ALLOC_CONF=max_split_size_mb:256,expandable_segments:True
echo "PYTORCH_CUDA_ALLOC_CONF=${PYTORCH_CUDA_ALLOC_CONF}"

echo "=== 07_run_boltz.sh ==="
echo "YAML inputs:  ${YAML_DIR}/"
echo "Results:      ${RESULTS_DIR}/"
echo ""


python -c "
import torch
if not torch.cuda.is_available():
    print('ERROR: CUDA not available. Check driver and PyTorch installation.')
    raise SystemExit(1)
print('GPU:', torch.cuda.get_device_name(0))
total = torch.cuda.get_device_properties(0).total_memory / 1e9
print(f'VRAM (total): {total:.1f} GB  |  Usable: ~10.5 GB (1.5 GB driver overhead)')
"


RECYCLING_STEPS=3
DIFFUSION_SAMPLES=5

MSA_FLAG="--use_msa_server"

echo "--- Batch: Cortisol predictions ---"
CORTISOL_COUNT=0
for YAML_FILE in "${YAML_DIR}"/cortisol_*.yaml "${YAML_DIR}"/*_cortisol.yaml; do
    [ -f "$YAML_FILE" ] || continue
    BASENAME=$(basename "$YAML_FILE" .yaml)
    OUT_DIR="${RESULTS_DIR}/${BASENAME}"
    echo "  Predicting: ${BASENAME}"

    boltz predict "$YAML_FILE" \
        --out_dir "$OUT_DIR" \
        --recycling_steps ${RECYCLING_STEPS} \
        --diffusion_samples ${DIFFUSION_SAMPLES} \
        ${MSA_FLAG} \
        --accelerator gpu \
        --devices 1

    echo "    Done → ${OUT_DIR}"
    CORTISOL_COUNT=$((CORTISOL_COUNT + 1))
done
echo "  Cortisol predictions completed: ${CORTISOL_COUNT}"

echo ""
echo "--- Batch: Testosterone predictions ---"
TESTO_COUNT=0
for YAML_FILE in "${YAML_DIR}"/testosterone_*.yaml "${YAML_DIR}"/*_testosterona.yaml; do
    [ -f "$YAML_FILE" ] || continue
    BASENAME=$(basename "$YAML_FILE" .yaml)
    OUT_DIR="${RESULTS_DIR}/${BASENAME}"
    echo "  Predicting: ${BASENAME}"

    boltz predict "$YAML_FILE" \
        --out_dir "$OUT_DIR" \
        --recycling_steps ${RECYCLING_STEPS} \
        --diffusion_samples ${DIFFUSION_SAMPLES} \
        ${MSA_FLAG} \
        --accelerator gpu \
        --devices 1

    echo "    Done → ${OUT_DIR}"
    TESTO_COUNT=$((TESTO_COUNT + 1))
done
echo "  Testosterone predictions completed: ${TESTO_COUNT}"

echo ""
echo "--- Batch: LigandMPNN Round 2 predictions ---"
LMPNN_COUNT=0
for YAML_FILE in "${YAML_DIR}"/lmpnn_*.yaml; do
    [ -f "$YAML_FILE" ] || continue
    BASENAME=$(basename "$YAML_FILE" .yaml)
    OUT_DIR="${RESULTS_DIR}/${BASENAME}"
    echo "  Predicting: ${BASENAME}"

    boltz predict "$YAML_FILE" \
        --out_dir "$OUT_DIR" \
        --recycling_steps ${RECYCLING_STEPS} \
        --diffusion_samples ${DIFFUSION_SAMPLES} \
        ${MSA_FLAG} \
        --accelerator gpu \
        --devices 1 \
        --no_kernels

    echo "    Done → ${OUT_DIR}"
    LMPNN_COUNT=$((LMPNN_COUNT + 1))
done
echo "  LigandMPNN predictions completed: ${LMPNN_COUNT}"

cat <<'EOF'

=== OOM FALLBACK (if needed) ===
If you get: RuntimeError: CUDA out of memory

Option 1 — reduce recycling steps to 1 (still valid, lower quality):
  boltz predict input.yaml \
      --out_dir results/retry \
      --recycling_steps 1 \
      --diffusion_samples 3 \
      --use_msa_server \
      --accelerator gpu --devices 1

Option 2 — tighten allocator:
  export PYTORCH_CUDA_ALLOC_CONF=max_split_size_mb:128,expandable_segments:True

Option 3 — close other GPU applications (check usage first):
  nvidia-smi

Option 4 — clear CUDA cache manually before each run:
  python -c "import torch; torch.cuda.empty_cache()"

EOF

echo ""
echo "=== 07_run_boltz.sh complete ==="
echo "Results in: ${RESULTS_DIR}/"
echo ""
echo "Monitor VRAM in real-time (new terminal): watch -n 2 nvidia-smi"
echo ""
echo "Next step: python 08_filter_results.py"
