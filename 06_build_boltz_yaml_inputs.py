import os
import csv


SMILES = {
    "cortisol": "OC(=O)[C@@]1(O)CC[C@H]2[C@@H]1[C@H](O)C[C@@]3(C)[C@@H]2CC[C@@H]3C(=O)CO",
    "testosterona": "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=CC(=O)CC[C@H]34",
}

INPUT_TSV = "./selected_sequences/best_sequences.tsv"
YAML_DIR  = "./yaml_inputs"


def detect_ligand(scaffold_id: str) -> str:
    sid_lower = scaffold_id.lower()
    if "testosterone" in sid_lower:
        return "testosterona"
    elif "cortisol" in sid_lower:
        return "cortisol"
    else:
        print(f"  WARNING: Cannot determine ligand for scaffold '{scaffold_id}'. Defaulting to cortisol.")
        return "cortisol"

os.makedirs(YAML_DIR, exist_ok=True)

print("=== 06_build_boltz_yaml_inputs.py ===")

if not os.path.exists(INPUT_TSV):
    print(f"ERROR: {INPUT_TSV} not found.")
    print("Run 05_run_proteinmpnn.sh first to generate selected_sequences/best_sequences.tsv")
    raise SystemExit(1)

generated = []
skipped   = []

with open(INPUT_TSV, newline="") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    for row in reader:
        scaffold_id  = row["scaffold_id"].strip()
        sequence     = row["sequence"].strip()
        mpnn_score   = float(row["proteinmpnn_score"])
        seq_len      = int(row["sequence_length"])

        if seq_len < 80:
            print(f"  SKIP {scaffold_id}: sequence too short ({seq_len} aa < 80 aa minimum)")
            skipped.append(scaffold_id)
            continue
        if mpnn_score >= 0.95:
            print(f"  SKIP {scaffold_id}: ProteinMPNN score {mpnn_score:.3f} ≥ 0.95 (adjusted threshold)")
            skipped.append(scaffold_id)
            continue

        ligand_key  = detect_ligand(scaffold_id)
        ligand_smiles = SMILES[ligand_key]

        yaml_content = f"""version: 1
sequences:
  - protein:
      id: A
      sequence: {sequence}
  - ligand:
      id: B
      smiles: "{ligand_smiles}"
# Scaffold source: {scaffold_id}
# Ligand: {ligand_key}
# ProteinMPNN score: {mpnn_score:.4f}
# Sequence length: {seq_len} aa
"""

        yaml_filename = f"{scaffold_id}_{ligand_key}.yaml"
        yaml_path     = os.path.join(YAML_DIR, yaml_filename)

        with open(yaml_path, "w") as yf:
            yf.write(yaml_content)

        print(f"  Written: {yaml_path} (score={mpnn_score:.3f}, len={seq_len}aa, ligand={ligand_key})")
        generated.append(yaml_path)

print()
print(f"YAMLs generated: {len(generated)}")
print(f"Skipped:         {len(skipped)}")
print(f"Output dir:      {YAML_DIR}/")
print()

CROSS_DIR = os.path.join(YAML_DIR, "cross")
os.makedirs(CROSS_DIR, exist_ok=True)

with open(INPUT_TSV, newline="") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    for row in reader:
        scaffold_id = row["scaffold_id"].strip()
        sequence    = row["sequence"].strip()
        mpnn_score  = float(row["proteinmpnn_score"])
        seq_len     = int(row["sequence_length"])

        if seq_len < 80 or mpnn_score >= 0.95:
            continue

        ligand_key = detect_ligand(scaffold_id)

        cross_ligand = "testosterona" if ligand_key == "cortisol" else "cortisol"
        cross_smiles = SMILES[cross_ligand]

        yaml_content = f"""version: 1
sequences:
  - protein:
      id: A
      sequence: {sequence}
  - ligand:
      id: B
      smiles: "{cross_smiles}"
# CROSS-PREDICTION TEST (section 9.3)
# Protein designed for: {ligand_key}
# Tested with:          {cross_ligand}
# Expected result:      ipTM should drop below 0.3 if the sensor is specific.
# Scaffold source: {scaffold_id}
# ProteinMPNN score: {mpnn_score:.4f}
"""

        cross_filename = f"cross_{scaffold_id}_vs_{cross_ligand}.yaml"
        cross_path     = os.path.join(CROSS_DIR, cross_filename)
        with open(cross_path, "w") as yf:
            yf.write(yaml_content)

print(f"Cross-prediction YAMLs written to: {CROSS_DIR}/")
print()
print("=== 06_build_boltz_yaml_inputs.py complete ===")
print("Next step: bash 07_run_boltz.sh")
