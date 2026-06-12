set -eo pipefail

source "${HOME}/miniforge3/etc/profile.d/conda.sh"
conda activate rfdiffaa

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RFDIFFAA_DIR="${SCRIPT_DIR}/rf_diffusion_all_atom"
WEIGHTS="${RFDIFFAA_DIR}/models/RFDiffusionAA_paper_weights.pt"

INPUT_PDB="${SCRIPT_DIR}/ligandmpnn_output/helix8/work/helix8.pdb"
OUTPUT_DIR="${SCRIPT_DIR}/RFdiffusionAA/scaffolds/cortisol"
mkdir -p "${OUTPUT_DIR}"

export PYTORCH_CUDA_ALLOC_CONF=max_split_size_mb:256,expandable_segments:True
export PYTHONPATH="${SCRIPT_DIR}/RoseTTAFold-All-Atom:${PYTHONPATH}"

echo "=== 15_run_rfdiffaa_cortisol.sh ==="
echo "Input:   ${INPUT_PDB}"
echo "Output:  ${OUTPUT_DIR}"
echo ""

[ -f "${WEIGHTS}" ]   || { echo "ERROR: weights missing: ${WEIGHTS}"; exit 1; }
[ -f "${INPUT_PDB}" ] || { echo "ERROR: ${INPUT_PDB} not found — run bash 11_run_ligandmpnn.sh first"; exit 1; }


echo "--- Step 1: Identifying pocket and hotspot residues ---"

python3 - <<'PYEOF'
pdb_path = "ligandmpnn_output/helix8/work/helix8.pdb"

protein_atoms = []
ligand_atoms  = []

with open(pdb_path) as f:
    for line in f:
        rec = line[:6].strip()
        if rec == "ATOM":
            resi = int(line[22:26].strip())
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            protein_atoms.append((resi, x, y, z))
        elif rec == "HETATM":
            name = line[12:16].strip()
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            ligand_atoms.append((name, x, y, z))

pocket_resi = set()
for pr, px, py, pz in protein_atoms:
    for _, lx, ly, lz in ligand_atoms:
        d = ((px-lx)**2 + (py-ly)**2 + (pz-lz)**2)**0.5
        if d < 6.0:
            pocket_resi.add(pr)
            break

all_resi      = sorted(set(r for r, *_ in protein_atoms))
pocket_sorted = sorted(pocket_resi)

o_atoms = [(n, x, y, z) for n, x, y, z in ligand_atoms if n.startswith("O")]
hotspot_resi = set()
for _, ox, oy, oz in o_atoms:
    min_d, min_r = 999, None
    for pr, px, py, pz in protein_atoms:
        d = ((px-ox)**2 + (py-oy)**2 + (pz-oz)**2)**0.5
        if d < min_d:
            min_d, min_r = d, pr
    if min_r and min_d < 8.0:
        hotspot_resi.add(min_r)

hotspot_sorted = sorted(hotspot_resi)

print(f"Total protein residues : {len(all_resi)}")
print(f"Pocket residues (≤6 Å) : {len(pocket_sorted)} → {pocket_sorted}")
print(f"Hotspot residues (O←8Å): {hotspot_sorted}")

with open("/tmp/rfdiffaa_params.sh", "w") as f:
    hotspot_str = ",".join(f"A{r}" for r in hotspot_sorted)
    f.write(f'HOTSPOT_RESI="{hotspot_str}"\n')
    f.write(f'N_PROTEIN={len(all_resi)}\n')
PYEOF

source /tmp/rfdiffaa_params.sh
echo "Hotspot residues for RFdiffAA: ${HOTSPOT_RESI}"
echo ""


echo "--- Step 2: RFdiffusionAA partial diffusion ---"
echo "    partial_T=100 | hotspots: ${HOTSPOT_RESI} | chain B (cortisol) fixed"
echo ""

# Weights must be accessible by bare filename from the working directory
ln -sf "${WEIGHTS}" "${RFDIFFAA_DIR}/RFDiffusionAA_paper_weights.pt"

cd "${RFDIFFAA_DIR}"

python run_inference.py \
    inference.input_pdb="${INPUT_PDB}" \
    inference.output_prefix="${OUTPUT_DIR}/rfdiffaa_cortisol" \
    inference.num_designs=20 \
    "contigmap.contigs=[A1-${N_PROTEIN}]" \
    "+ppi.hotspot_res=[${HOTSPOT_RESI}]" \
    diffuser.partial_T=100 \
    inference.deterministic=False \
    inference.ligand=LIG

cd "${SCRIPT_DIR}"


echo ""
SCAFFOLDS=("${OUTPUT_DIR}"/rfdiffaa_cortisol_*.pdb)
echo "=== 15_run_rfdiffaa_cortisol.sh complete ==="
echo "Scaffolds generated: ${#SCAFFOLDS[@]}"
echo "Location: ${OUTPUT_DIR}/"
echo ""
echo "Next — for each scaffold run:"
echo "  bash 11_run_ligandmpnn.sh ${OUTPUT_DIR}/rfdiffaa_cortisol_0.pdb rfdiffaa_0"
echo "  bash 12_run_boltz_lmpnn.sh"
echo "  python 13_filter_lmpnn_results.py"
echo ""
echo "Goal: Δ(cognate - cross) ≥ 0.15"
