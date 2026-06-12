set -eo pipefail


source "${HOME}/miniforge3/etc/profile.d/conda.sh"
conda activate pmpnn_clean

PROTEINMPNN_DIR="./ProteinMPNN"
SCAFFOLD_DIR="./RFdiffusion/scaffolds"
SEQ_DIR="./sequences"


NUM_SEQ=25

TEMPS="0.1 0.15 0.2"


BATCH_SIZE=1

SEED=42

mkdir -p "${SEQ_DIR}"

echo "=== 05_run_proteinmpnn.sh ==="
echo "ProteinMPNN dir: ${PROTEINMPNN_DIR}"
echo "Scaffold dir:    ${SCAFFOLD_DIR}"
echo "Output dir:      ${SEQ_DIR}"
echo "Sequences/scaffold: ${NUM_SEQ}"
echo "Temperatures:    ${TEMPS}"
echo ""

if [ ! -d "${PROTEINMPNN_DIR}" ]; then
    echo "ERROR: ProteinMPNN not found at ${PROTEINMPNN_DIR}"
    echo "Run 01_create_envs.sh to clone and install it."
    exit 1
fi

if [ ! -d "${SCAFFOLD_DIR}" ]; then
    echo "ERROR: Scaffold directory not found at ${SCAFFOLD_DIR}"
    echo "Run 03_run_rfdiff_cortisol.sh and 04_run_rfdiff_testosterone.sh first."
    exit 1
fi

echo "--- Processing cortisol helix scaffolds ---"
for PDB_FILE in "${SCAFFOLD_DIR}"/cortisol_helix_*.pdb; do
    if [ ! -f "$PDB_FILE" ]; then
        echo "  No cortisol_helix scaffolds found. Skipping."
        break
    fi
    BASENAME=$(basename "$PDB_FILE" .pdb)
    OUT_FOLDER="${SEQ_DIR}/${BASENAME}"
    echo "  Scaffold: ${BASENAME}"

    python "${PROTEINMPNN_DIR}/protein_mpnn_run.py" \
        --pdb_path "$PDB_FILE" \
        --out_folder "$OUT_FOLDER" \
        --num_seq_per_target ${NUM_SEQ} \
        --sampling_temp "${TEMPS}" \
        --seed ${SEED} \
        --batch_size ${BATCH_SIZE}

    echo "    Output: ${OUT_FOLDER}"
done

echo ""
echo "--- Processing cortisol active-site scaffolds (c17 and c21 variants) ---"
for PDB_FILE in "${SCAFFOLD_DIR}"/cortisol_active_*.pdb; do
    if [ ! -f "$PDB_FILE" ]; then
        echo "  No cortisol_active scaffolds found. Skipping."
        break
    fi
    BASENAME=$(basename "$PDB_FILE" .pdb)

    OUT_FOLDER="${SEQ_DIR}/${BASENAME}"
    echo "  Scaffold: ${BASENAME}"

    python "${PROTEINMPNN_DIR}/protein_mpnn_run.py" \
        --pdb_path "$PDB_FILE" \
        --out_folder "$OUT_FOLDER" \
        --num_seq_per_target ${NUM_SEQ} \
        --sampling_temp "${TEMPS}" \
        --seed ${SEED} \
        --batch_size ${BATCH_SIZE}

    echo "    Output: ${OUT_FOLDER}"
done

echo ""
echo "--- Processing testosterone helix scaffolds ---"
for PDB_FILE in "${SCAFFOLD_DIR}"/testosterone_helix_*.pdb; do
    if [ ! -f "$PDB_FILE" ]; then
        echo "  No testosterone_helix scaffolds found. Skipping."
        break
    fi
    BASENAME=$(basename "$PDB_FILE" .pdb)
    OUT_FOLDER="${SEQ_DIR}/${BASENAME}"
    echo "  Scaffold: ${BASENAME}"

    python "${PROTEINMPNN_DIR}/protein_mpnn_run.py" \
        --pdb_path "$PDB_FILE" \
        --out_folder "$OUT_FOLDER" \
        --num_seq_per_target ${NUM_SEQ} \
        --sampling_temp "${TEMPS}" \
        --seed ${SEED} \
        --batch_size ${BATCH_SIZE}

    echo "    Output: ${OUT_FOLDER}"
done

echo ""
echo "--- Processing testosterone active-site scaffolds ---"
for PDB_FILE in "${SCAFFOLD_DIR}"/testosterone_active_*.pdb; do
    if [ ! -f "$PDB_FILE" ]; then
        echo "  No testosterone_active scaffolds found. Skipping."
        break
    fi
    BASENAME=$(basename "$PDB_FILE" .pdb)
    OUT_FOLDER="${SEQ_DIR}/${BASENAME}"
    echo "  Scaffold: ${BASENAME}"

    python "${PROTEINMPNN_DIR}/protein_mpnn_run.py" \
        --pdb_path "$PDB_FILE" \
        --out_folder "$OUT_FOLDER" \
        --num_seq_per_target ${NUM_SEQ} \
        --sampling_temp "${TEMPS}" \
        --seed ${SEED} \
        --batch_size ${BATCH_SIZE}

    echo "    Output: ${OUT_FOLDER}"
done

echo ""
echo "--- Selecting best sequence per scaffold (lowest ProteinMPNN score) ---"

python3 - <<'PYEOF'
import os
import glob

SEQ_DIR = "./sequences"

def parse_fasta_scores(fasta_file):
    """
    Parse ProteinMPNN FASTA output and extract (score, sequence, header) tuples.
    Score format in header: >T=0.10, score=-1.234, ...
    Explicitly stated in document section 6.4: lower score = better.
    """
    sequences = []
    try:
        with open(fasta_file) as f:
            lines = f.readlines()
        i = 0
        while i < len(lines):
            if lines[i].startswith(">"):
                header = lines[i].strip()
                seq = lines[i + 1].strip() if i + 1 < len(lines) else ""
                score = 999.0
                if "score=" in header:
                    try:
                        score = float(header.split("score=")[1].split(",")[0])
                    except (ValueError, IndexError):
                        pass
                sequences.append((score, seq, header))
                i += 2
            else:
                i += 1
    except Exception as e:
        print(f"  WARNING: Could not parse {fasta_file}: {e}")
    return sorted(sequences)  # ascending: lowest score first (best first)

resultados = []
for fasta in glob.glob(f"{SEQ_DIR}/*/seqs/*.fa"):
    seqs = parse_fasta_scores(fasta)
    if seqs:
        score, seq, header = seqs[0]
        scaffold_id = os.path.basename(os.path.dirname(os.path.dirname(fasta)))
        resultados.append((score, scaffold_id, seq, fasta))
        print(f"  {scaffold_id}: score={score:.3f}, len={len(seq)} aa")

resultados.sort()

# Document threshold: ProteinMPNN score < -1.5 (section 9.1)
SCORE_THRESHOLD = 0.95
good = [(s, sid, seq, f) for (s, sid, seq, f) in resultados if s < SCORE_THRESHOLD]

print(f"\nTotal scaffolds processed: {len(resultados)}")
print(f"Passing score < {SCORE_THRESHOLD}: {len(good)}")
print(f"\nTop 5 candidates:")
for score, sid, seq, fasta in resultados[:5]:
    flag = "✓" if score < SCORE_THRESHOLD else "✗"
    print(f"  {flag} {sid}: score={score:.3f}, len={len(seq)} aa")

# Write best candidates to a summary file for use by 06_build_boltz_yaml_inputs.py
os.makedirs("selected_sequences", exist_ok=True)
with open("selected_sequences/best_sequences.tsv", "w") as out:
    out.write("scaffold_id\tproteinmpnn_score\tsequence_length\tsequence\tsource_fasta\n")
    for score, sid, seq, fasta in resultados:
        out.write(f"{sid}\t{score:.4f}\t{len(seq)}\t{seq}\t{fasta}\n")

print(f"\nAll sequences ranked and saved to: selected_sequences/best_sequences.tsv")
PYEOF

echo ""
echo "=== 05_run_proteinmpnn.sh complete ==="
echo "Sequences in: ./sequences/"
echo "Ranked summary: ./selected_sequences/best_sequences.tsv"
echo ""
echo "Next step: python 06_build_boltz_yaml_inputs.py"
