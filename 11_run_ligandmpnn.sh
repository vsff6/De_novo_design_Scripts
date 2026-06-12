set -eo pipefail

source "${HOME}/miniforge3/etc/profile.d/conda.sh"
conda activate protein_design

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LIGANDMPNN_DIR="${SCRIPT_DIR}/LigandMPNN"


if [ -n "$1" ]; then
    INPUT_CIF="$1"
else
    INPUT_CIF="${SCRIPT_DIR}/results/ProteinMPNN/cortisol_helix_8_cortisol/boltz_results_cortisol_helix_8_cortisol/predictions/cortisol_helix_8_cortisol/cortisol_helix_8_cortisol_model_1_pocket.cif"
fi

LABEL="${2:-lmpnn}"

WORK_DIR="${SCRIPT_DIR}/ligandmpnn_output/${LABEL}/work"
SEQ_OUT="${SCRIPT_DIR}/ligandmpnn_output/${LABEL}"
BATCH="${3:-lmpnn}"
YAML_OUT="${SCRIPT_DIR}/yaml_inputs/${BATCH}"

mkdir -p "${WORK_DIR}" "${YAML_OUT}"

export PYTORCH_CUDA_ALLOC_CONF=max_split_size_mb:256,expandable_segments:True

echo "=== 11_run_ligandmpnn.sh ==="
echo "Input CIF:   ${INPUT_CIF}"
echo "Label:       ${LABEL}"
echo "YAML output: ${YAML_OUT}/"
echo ""

if [ ! -f "${INPUT_CIF}" ]; then
    echo "ERROR: CIF not found: ${INPUT_CIF}"
    echo "Usage: bash 11_run_ligandmpnn.sh <path_to.cif> [label]"
    exit 1
fi

echo "--- Step 1: CIF → PDB conversion ---"
INPUT_PDB="${WORK_DIR}/${LABEL}.pdb"

python3 - <<PYEOF
import gemmi

st = gemmi.read_structure("${INPUT_CIF}")
st.write_pdb("${INPUT_PDB}")
print(f"Converted: ${INPUT_PDB}")
for model in st:
    for chain in model:
        residues = list(chain)
        print(f"  Chain {chain.name}: {len(residues)} residue(s) — first: {residues[0].name if residues else 'none'}")
PYEOF

echo ""

echo "--- Step 2: LigandMPNN sequence design (label=${LABEL}) ---"

python "${LIGANDMPNN_DIR}/run.py" \
    --model_type "ligand_mpnn" \
    --checkpoint_ligand_mpnn "${LIGANDMPNN_DIR}/model_params/ligandmpnn_v_32_010_25.pt" \
    --pdb_path "${INPUT_PDB}" \
    --out_folder "${SEQ_OUT}" \
    --chains_to_design "A" \
    --temperature 0.1 \
    --number_of_batches 20

echo ""

echo "--- Step 3: Build Boltz-2 YAML inputs → ${YAML_OUT}/ ---"

SMILES_CORTISOL='OC(=O)[C@@]1(O)CC[C@H]2[C@@H]1[C@H](O)C[C@@]3(C)[C@@H]2CC[C@@H]3C(=O)CO'
SMILES_TESTO='C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=CC(=O)CC[C@H]34'

python3 - <<PYEOF
import os, glob

label = "${LABEL}"
seq_out = "${SEQ_OUT}"
yaml_out = "${YAML_OUT}"

# Detect cognate ligand from label or CIF path
cif_path = "${INPUT_CIF}".lower()
if "testosterone" in cif_path or "testosterona" in label.lower():
    cognate = "testosterona"
    cross   = "cortisol"
else:
    cognate = "cortisol"
    cross   = "testosterona"

smiles = {
    "cortisol":    "${SMILES_CORTISOL}",
    "testosterona": "${SMILES_TESTO}",
}

fasta_files = glob.glob(f"{seq_out}/seqs/*.fa") + glob.glob(f"{seq_out}/seqs/*.fasta")
if not fasta_files:
    print(f"WARNING: No FASTA found in {seq_out}/seqs/")
    raise SystemExit(0)

sequences = []
for fa in sorted(fasta_files):
    with open(fa) as f:
        seq = ""
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if seq:
                    sequences.append(seq)
                seq = ""
            else:
                seq += line
        if seq:
            sequences.append(seq)

print(f"Found {len(sequences)} sequences | cognate={cognate} | cross={cross}")

for i, seq in enumerate(sequences):
    if len(seq) < 50:
        continue
    for role, ligand_key in [("cognate", cognate), ("cross", cross)]:
        fname = os.path.join(yaml_out, f"{label}_{role}_{i:02d}.yaml")
        content = f"""version: 1
sequences:
  - protein:
      id: A
      sequence: {seq}
  - ligand:
      id: B
      smiles: "{smiles[ligand_key]}"
# LigandMPNN round — label={label}, seq={i}, ligand={ligand_key} ({role})
"""
        with open(fname, "w") as f:
            f.write(content)
        print(f"  {fname}")

print(f"\nDone. Run: bash 12_run_boltz_lmpnn.sh")
PYEOF

echo ""
echo "=== 11_run_ligandmpnn.sh complete ==="
echo "YAMLs: ${YAML_OUT}/"
echo "Next:  bash 12_run_boltz_lmpnn.sh"
