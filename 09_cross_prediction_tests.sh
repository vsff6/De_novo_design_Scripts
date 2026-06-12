set -eo pipefail

source "${HOME}/miniforge3/etc/profile.d/conda.sh"
conda activate protein_design

CROSS_YAML_DIR="./yaml_inputs/cross"
CROSS_RESULTS_DIR="./results_ligandmpnn/cross_predictions"

mkdir -p "${CROSS_RESULTS_DIR}/cortisol_vs_testosterone"
mkdir -p "${CROSS_RESULTS_DIR}/testosterone_vs_cortisol"

export PYTORCH_CUDA_ALLOC_CONF=max_split_size_mb:256,expandable_segments:True

echo "=== 09_cross_prediction_tests.sh ==="
echo "YAML cross-inputs: ${CROSS_YAML_DIR}/"
echo "Results:           ${CROSS_RESULTS_DIR}/"
echo ""
echo "Specificity criterion (explicitly stated in document section 9.3):"
echo "  ipTM < 0.3 when tested with wrong ligand → sensor is SPECIFIC"
echo "  ipTM ≥ 0.3 when tested with wrong ligand → sensor is NOT specific"
echo ""

echo "--- Test 1: Cortisol-designed sensors challenged with testosterone ---"
echo "    Expected: ipTM < 0.3 for specific sensors"
echo ""

CORT_COUNT=0
for YAML_FILE in "${CROSS_YAML_DIR}"/cross_cortisol_*_vs_testosterona.yaml; do
    [ -f "$YAML_FILE" ] || { echo "  No cortisol-vs-testosterone cross YAMLs found."; break; }
    BASENAME=$(basename "$YAML_FILE" .yaml)
    OUT_DIR="${CROSS_RESULTS_DIR}/cortisol_vs_testosterone/${BASENAME}"
    echo "  Running: ${BASENAME}"

    boltz predict "$YAML_FILE" \
        --out_dir "$OUT_DIR" \
        --recycling_steps 3 \
        --diffusion_samples 5 \
        --use_msa_server \
        --accelerator gpu \
        --devices 1 \
        --no_kernels

    echo "    Done → ${OUT_DIR}"
    CORT_COUNT=$((CORT_COUNT + 1))
done
[ "$CORT_COUNT" -eq 0 ] && echo "  (No cross YAML files found for cortisol vs testosterone)"
echo "  Completed: ${CORT_COUNT} cross-predictions (cortisol → testosterone)"

echo ""
echo "--- Test 2: Testosterone-designed sensors challenged with cortisol ---"
echo "    INFERRED: Not explicitly stated in document, but follows from section 9.3 logic."
echo "    Expected: ipTM < 0.3 for specific testosterone sensors when challenged with cortisol"
echo ""

TESTO_COUNT=0
for YAML_FILE in "${CROSS_YAML_DIR}"/cross_testosterone_*_vs_cortisol.yaml; do
    [ -f "$YAML_FILE" ] || { echo "  No testosterone-vs-cortisol cross YAMLs found."; break; }
    BASENAME=$(basename "$YAML_FILE" .yaml)
    OUT_DIR="${CROSS_RESULTS_DIR}/testosterone_vs_cortisol/${BASENAME}"
    echo "  Running: ${BASENAME}"

    boltz predict "$YAML_FILE" \
        --out_dir "$OUT_DIR" \
        --recycling_steps 3 \
        --diffusion_samples 5 \
        --use_msa_server \
        --accelerator gpu \
        --devices 1 \
        --no_kernels

    echo "    Done → ${OUT_DIR}"
    TESTO_COUNT=$((TESTO_COUNT + 1))
done
[ "$TESTO_COUNT" -eq 0 ] && echo "  (No cross YAML files found for testosterone vs cortisol)"
echo "  Completed: ${TESTO_COUNT} cross-predictions (testosterone → cortisol)"

echo ""
echo "--- Specificity report ---"
echo "Parsing ipTM from cross-prediction summaries..."

python3 - <<'PYEOF'
import json, glob, os

CROSS_DIR = "./results/cross_predictions"
# Threshold from document section 9.3: ipTM < 0.3 = specific
SPECIFIC_THRESHOLD = 0.3

results = []
for summary in glob.glob(f"{CROSS_DIR}/**/confidence_*.json", recursive=True):
    try:
        with open(summary) as f:
            data = json.load(f)
        iptm = data.get("iptm", None)
        if iptm is None:
            continue
        path_lower = summary.lower()
        if "cortisol_vs_testosterone" in path_lower:
            test_label = "cortisol sensor vs testosterone"
        elif "testosterone_vs_cortisol" in path_lower:
            test_label = "testosterone sensor vs cortisol"
        else:
            test_label = "unknown"
        name = os.path.basename(os.path.dirname(os.path.dirname(summary)))
        specific = iptm < SPECIFIC_THRESHOLD
        results.append((iptm, name, test_label, specific))
        print(f"  {'SPECIFIC ✓' if specific else 'NOT specific ✗':14}  ipTM={iptm:.3f}  {name[:50]}  [{test_label}]")
    except Exception as e:
        print(f"  Error reading {summary}: {e}")

if not results:
    print("  No cross-prediction summaries found yet.")
else:
    n_specific = sum(1 for r in results if r[3])
    print(f"\n  {n_specific}/{len(results)} sensors passed specificity test (ipTM < {SPECIFIC_THRESHOLD})")
    print(f"  Interpretation: ipTM < {SPECIFIC_THRESHOLD} with wrong ligand = sensor is specific")
PYEOF

echo ""
echo "=== 09_cross_prediction_tests.sh complete ==="
echo "Cross-prediction results: ${CROSS_RESULTS_DIR}/"
echo ""
echo "Next: run python 08_filter_results.py again to include cross-prediction data,"
echo "      then inspect top candidates in PyMOL."
