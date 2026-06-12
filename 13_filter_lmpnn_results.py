import json
import glob
import os
import csv
from pathlib import Path
from collections import defaultdict

import sys; BATCH = sys.argv[1] if len(sys.argv) > 1 else "lmpnn"
RESULTS_DIR = f"./results/{BATCH}"
OUTPUT_CSV  = f"./filtered_{BATCH}_candidates.csv"

IPTM_THRESHOLD       = 0.6
PLDDT_THRESHOLD      = 70.0
SPECIFICITY_DELTA    = 0.15   

print("=== 13_filter_lmpnn_results.py ===")
print(f"Scanning: {RESULTS_DIR}/")
print()

if not os.path.isdir(RESULTS_DIR):
    print(f"ERROR: {RESULTS_DIR} not found. Run bash 12_run_boltz_lmpnn.sh first.")
    raise SystemExit(1)

confidence_files = list(glob.glob(f"{RESULTS_DIR}/**/confidence_*.json", recursive=True))

if not confidence_files:
    print("No confidence JSON files found.")
    raise SystemExit(0)

print(f"Found {len(confidence_files)} confidence files.")
print()

records = []

for fpath in sorted(confidence_files):
    with open(fpath) as f:
        data = json.load(f)

    path_lower = fpath.lower()

    # Determine role (cognate / cross)
    is_cross = "cross" in path_lower
    role = "cross" if is_cross else "cognate"

    # Determine ligand from path
    if "testosterona" in path_lower or "testosterone" in path_lower:
        ligand = "testosterona"
    elif "cortisol" in path_lower:
        ligand = "cortisol"
    else:
        # Infer from role and folder name: cross → non-cognate ligand
        ligand = "unknown"

    # Sequence ID: directory name under results/lmpnn/
    parts = Path(fpath).parts
    lmpnn_idx = next((i for i, p in enumerate(parts) if p == BATCH), None)
    seq_dir = parts[lmpnn_idx + 1] if lmpnn_idx is not None else "unknown"

    # Model index from filename
    fname = Path(fpath).stem
    model_idx = fname.split("_model_")[-1] if "_model_" in fname else "0"

    # Extract sequence label (e.g. helix8_cognate_cortisol_03 → helix8_03)
    seq_parts = seq_dir.split("_")
    try:
        num = seq_parts[-1]
        scaffold = seq_parts[0]
        seq_label = f"{scaffold}_{num}"
    except Exception:
        seq_label = seq_dir

    iptm         = data.get("iptm", 0.0)
    plddt        = data.get("complex_plddt", 0.0) * 100
    confidence   = data.get("confidence_score", 0.0)
    ligand_iptm  = data.get("ligand_iptm", 0.0)

    records.append({
        "seq_dir":      seq_dir,
        "seq_label":    seq_label,
        "role":         role,
        "ligand":       ligand,
        "model":        model_idx,
        "iptm":         iptm,
        "ligand_iptm":  ligand_iptm,
        "plddt":        plddt,
        "confidence":   confidence,
        "path":         fpath,
    })


best = defaultdict(lambda: {"cognate": None, "cross": None})

for r in records:
    key = r["seq_label"]
    role = r["role"]
    current = best[key][role]
    if current is None or r["confidence"] > current["confidence"]:
        best[key][role] = r

comparisons = []
for seq_label, roles in sorted(best.items()):
    cog  = roles["cognate"]
    cros = roles["cross"]

    if cog is None and cros is None:
        continue

    cog_iptm  = cog["iptm"]  if cog  else None
    cros_iptm = cros["iptm"] if cros else None
    delta     = (cog_iptm - cros_iptm) if (cog_iptm and cros_iptm) else None

    passes_quality     = cog_iptm > IPTM_THRESHOLD and cog["plddt"] > PLDDT_THRESHOLD if cog else False
    passes_specificity = delta >= SPECIFICITY_DELTA if delta is not None else False
    accepted           = passes_quality and passes_specificity

    comparisons.append({
        "seq_label":        seq_label,
        "cognate_ligand":   cog["ligand"]  if cog  else "—",
        "cognate_iptm":     cog_iptm,
        "cognate_plddt":    cog["plddt"]   if cog  else None,
        "cognate_conf":     cog["confidence"] if cog else None,
        "cross_ligand":     cros["ligand"] if cros else "—",
        "cross_iptm":       cros_iptm,
        "delta":            delta,
        "passes_quality":   passes_quality,
        "passes_specificity": passes_specificity,
        "accepted":         accepted,
    })

comparisons.sort(key=lambda x: (not x["accepted"], -(x["delta"] or 0)))

print(f"{'Sequence':<28} {'Cog.ligand':<12} {'ipTM↑':>6} {'pLDDT':>6} {'Cross ipTM↓':>12} {'Δ':>6} {'OK':>4}")
print("-" * 85)

for c in comparisons:
    cog_s  = f"{c['cognate_iptm']:.3f}"  if c["cognate_iptm"]  is not None else "  —  "
    cros_s = f"{c['cross_iptm']:.3f}"    if c["cross_iptm"]    is not None else "  —  "
    pld_s  = f"{c['cognate_plddt']:.1f}" if c["cognate_plddt"] is not None else "  —  "
    dlt_s  = f"{c['delta']:.3f}"         if c["delta"]         is not None else "  —  "
    flag   = "✓" if c["accepted"] else "✗"
    print(f"  {flag} {c['seq_label']:<26} {c['cognate_ligand']:<12} {cog_s:>6} {pld_s:>6} {cros_s:>12} {dlt_s:>6}")

print()
accepted_list = [c for c in comparisons if c["accepted"]]
print(f"Total sequences compared:  {len(comparisons)}")
print(f"Pass quality (ipTM>{IPTM_THRESHOLD}, pLDDT>{PLDDT_THRESHOLD}): {sum(1 for c in comparisons if c['passes_quality'])}")
print(f"Pass specificity (Δ≥{SPECIFICITY_DELTA}):   {sum(1 for c in comparisons if c['passes_specificity'])}")
print(f"Accepted (both):           {len(accepted_list)}")

if accepted_list:
    print()
    print("--- Top accepted (quality + selective) ---")
    for c in accepted_list[:5]:
        print(f"  {c['seq_label']}: cognate ipTM={c['cognate_iptm']:.3f}, cross ipTM={c['cross_iptm']:.3f}, Δ={c['delta']:.3f}")

fieldnames = ["seq_label", "cognate_ligand", "cognate_iptm", "cognate_plddt",
              "cognate_conf", "cross_ligand", "cross_iptm", "delta",
              "passes_quality", "passes_specificity", "accepted"]

with open(OUTPUT_CSV, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(comparisons)

print(f"\nCSV written: {OUTPUT_CSV}")
print()
print("=== 13_filter_lmpnn_results.py complete ===")
print("Δ = cognate_iptm − cross_iptm")
print("Goal: Δ ≥ 0.15 AND cognate ipTM > 0.6 AND pLDDT > 70")
