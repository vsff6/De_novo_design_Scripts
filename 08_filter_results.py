import json
import glob
import os
import csv
from pathlib import Path

RESULTS_DIR = "./results_ligandmpnn"
OUTPUT_CSV  = "./filtered_candidates.csv"
OUTPUT_JSON = "./filtered_candidates.json"


IPTM_THRESHOLD  = 0.6   # ipTM > 0.6
PLDDT_THRESHOLD = 70.0  # pLDDT > 70


def parse_summary(summary_path: str) -> dict | None:
    """
    Parse a Boltz-2 summary JSON file.
    Keys used: iptm, ptm, plddt, ranking_score
    Source: document section 8.3 (avaliar_resultados.py script)
    AMBIGUITY: The document shows the summary file as 'input_N_model_N_summary.json'
    and also uses '*summary.json' glob. Both patterns are tried below.
    """
    try:
        with open(summary_path) as f:
            data = json.load(f)
        return {
            "iptm":          data.get("iptm", 0.0),
            "ptm":           data.get("ptm", 0.0),
            "plddt":         data.get("complex_plddt", 0.0) * 100,
            "iplddt":        data.get("complex_iplddt", 0.0) * 100,
            "ranking_score": data.get("confidence_score", 0.0),
            "ligand_iptm":   data.get("ligand_iptm", 0.0),
        }
    except json.JSONDecodeError as e:
        print(f"  WARNING: Malformed JSON in {summary_path}: {e}")
        return None
    except FileNotFoundError:
        print(f"  WARNING: File not found: {summary_path}")
        return None
    except Exception as e:
        print(f"  WARNING: Error reading {summary_path}: {e}")
        return None


print("=== 08_filter_results.py ===")
print(f"Scanning: {RESULTS_DIR}/")
print(f"Thresholds: ipTM > {IPTM_THRESHOLD}, pLDDT > {PLDDT_THRESHOLD}")
print()

if not os.path.isdir(RESULTS_DIR):
    print(f"ERROR: Results directory '{RESULTS_DIR}' not found.")
    print("Run 07_run_boltz.sh first.")
    raise SystemExit(1)

all_results = []


summary_files = list(glob.glob(
    f"{RESULTS_DIR}/**/confidence_*.json",
    recursive=True
))

if not summary_files:

    summary_files = list(glob.glob(
        f"{RESULTS_DIR}/**/*summary*.json",
        recursive=True
    ))

if not summary_files:
    print(f"WARNING: No summary JSON files found under {RESULTS_DIR}/")
    print("Check that Boltz-2 completed successfully.")
    raise SystemExit(0)

print(f"Found {len(summary_files)} summary file(s).")
print()

for summary_path in sorted(summary_files):
    rel_path = os.path.relpath(summary_path, RESULTS_DIR)
    parts    = Path(summary_path).parts
    candidate_id = parts[len(Path(RESULTS_DIR).parts)] if len(parts) > len(Path(RESULTS_DIR).parts) else rel_path

    metrics = parse_summary(summary_path)
    if metrics is None:
        continue

    path_lower = summary_path.lower()
    if "testosterone" in path_lower or "testosterona" in path_lower:
        ligand = "testosterone"
    elif "cortisol" in path_lower:
        ligand = "cortisol"
    else:
        ligand = "unknown"

    is_cross = "cross" in path_lower

    record = {
        "candidate_id":   candidate_id,
        "ligand":         ligand,
        "is_cross_test":  is_cross,
        "iptm":           metrics["iptm"],
        "ligand_iptm":    metrics["ligand_iptm"],
        "ptm":            metrics["ptm"],
        "plddt":          metrics["plddt"],
        "iplddt":         metrics["iplddt"],
        "ranking_score":  metrics["ranking_score"],
        "summary_path":   summary_path,
        "passes_iptm":    metrics["iptm"] > IPTM_THRESHOLD,
        "passes_plddt":   metrics["plddt"] > PLDDT_THRESHOLD,
        "accepted":       (metrics["iptm"] > IPTM_THRESHOLD and
                          metrics["plddt"] > PLDDT_THRESHOLD),
    }
    all_results.append(record)

all_results.sort(key=lambda x: x["ranking_score"], reverse=True)

accepted  = [r for r in all_results if r["accepted"] and not r["is_cross_test"]]
rejected  = [r for r in all_results if not r["accepted"] and not r["is_cross_test"]]
cross     = [r for r in all_results if r["is_cross_test"]]

print(f"{'Candidate':<45} {'Ligand':<12} {'ipTM':>6} {'pLDDT':>7} {'Score':>7} {'Pass':>5}")
print("-" * 90)
for r in all_results:
    if r["is_cross_test"]:
        continue
    flag = "✓" if r["accepted"] else "✗"
    print(f"  {flag} {r['candidate_id']:<43} {r['ligand']:<12} "
          f"{r['iptm']:>6.3f} {r['plddt']:>7.1f} {r['ranking_score']:>7.3f}")

print()
print(f"Total predictions: {len(all_results) - len(cross)}")
print(f"Accepted (ipTM > {IPTM_THRESHOLD} AND pLDDT > {PLDDT_THRESHOLD}): {len(accepted)}")
print(f"Rejected: {len(rejected)}")


SPECIFICITY_THRESHOLD = 0.3  
if cross:
    print()
    print("--- Cross-prediction specificity tests ---")
    print(f"Expected: ipTM < {SPECIFICITY_THRESHOLD} → sensor is specific to its design ligand")
    print(f"{'Candidate':<50} {'Tested with':<14} {'ipTM':>6} {'Specific?':>10}")
    print("-" * 85)
    for r in sorted(cross, key=lambda x: x["ranking_score"], reverse=True):
        specific = "YES ✓" if r["iptm"] < SPECIFICITY_THRESHOLD else "NO ✗"
        print(f"  {r['candidate_id']:<48} {r['ligand']:<14} {r['iptm']:>6.3f} {specific:>10}")

fieldnames = ["candidate_id", "ligand", "is_cross_test", "iptm", "ligand_iptm",
              "ptm", "plddt", "iplddt", "ranking_score", "passes_iptm", "passes_plddt",
              "accepted", "summary_path"]

with open(OUTPUT_CSV, "w", newline="") as csvfile:
    writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(all_results)
print(f"\nCSV written: {OUTPUT_CSV}")

with open(OUTPUT_JSON, "w") as jf:
    json.dump(all_results, jf, indent=2)
print(f"JSON written: {OUTPUT_JSON}")

print()
print("=== 08_filter_results.py complete ===")
print(f"Top accepted candidates: {len(accepted)}")
for r in accepted[:5]:
    print(f"  {r['candidate_id']}: ipTM={r['iptm']:.3f}, pLDDT={r['plddt']:.1f}")
print()
print("Next step: bash 09_cross_prediction_tests.sh")
