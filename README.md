# De Novo Protein Design: Cortisol and Testosterone Binding Sensors

This repository contains the computational pipeline used to design de novo protein binders
selective for cortisol and testosterone. The goal was to generate helical protein scaffolds
that bind each steroid specifically, with low cross-reactivity between the two ligands,
running entirely on a consumer GPU (NVIDIA RTX 4070, 12 GB VRAM).

The work is part of a broader effort to build biosensors for steroid hormones from scratch
without relying on naturally occurring binding proteins. Round 1 of this pipeline produced
high-confidence binders, though specificity between the two steroids remains an open
problem and is the subject of ongoing iteration.

---

## Project structure

```
00_inputs/
    ligands/            SDF and PDB files for cortisol and testosterone
    constraints/        Reserved for RFdiffusion constraint files (future use)

01_create_envs.sh           Sets up protein_design and rfdiff conda environments
01b_create_foundry_env.sh   Sets up the foundry environment for RFdiffusion3 (rc-foundry)
02_prepare_ligands.py       Downloads verified 3D conformers from PubChem; SMILES fallback
03_run_rfdiff_cortisol.sh   Generates protein backbone scaffolds for cortisol binding
04_run_rfdiff_testosterone.sh   Same, for testosterone
05_run_proteinmpnn.sh       Runs ProteinMPNN over all scaffolds; ranks sequences by score
06_build_boltz_yaml_inputs.py   Builds Boltz-2 YAML inputs; generates cross-prediction YAMLs
07_run_boltz.sh             Runs Boltz-2 structure prediction for all candidates
08_filter_results.py        Parses Boltz-2 JSON summaries; applies ipTM and pLDDT thresholds
09_cross_prediction_tests.sh    Runs specificity tests (each sensor challenged with wrong ligand)
10_setup_ligandmpnn.sh      Clones LigandMPNN and downloads model weights
11_run_ligandmpnn.sh        Runs LigandMPNN on a chosen Boltz-2 structure for sequence redesign
12_run_boltz_lmpnn.sh       Re-runs Boltz-2 on LigandMPNN round sequences
13_filter_lmpnn_results.py  Compares cognate vs cross-prediction ipTM; computes specificity delta
14_setup_rfdiffaa.sh        Installs RFdiffusion All-Atom and downloads weights
15_run_rfdiffaa_cortisol.sh Partial diffusion with RFdiffusionAA to reshape binding pocket
generate_report.py          Writes a .docx round report (python-docx)
```

---

## Pipeline overview

The pipeline runs in four main stages. Each script is self-contained and prints pre-flight
checks, progress, and the next recommended step at the end.

### Stage 1: Environment setup

Scripts `01_create_envs.sh` and `01b_create_foundry_env.sh` build the required conda
environments. Three separate environments are needed because RFdiffusion (PyTorch 1.9 +
CUDA 11.1), Boltz-2/ProteinMPNN (PyTorch 2.2 + CUDA 12.1), and RFdiffusion3 (Python 3.12)
have incompatible dependency trees and cannot share a single environment.

- `protein_design`: Boltz-2, ProteinMPNN, RDKit, LigandMPNN
- `rfdiff`: RFdiffusion with SE3nv dependencies (PyTorch 1.9)
- `foundry` (optional): rc-foundry / RFdiffusion3 for future rounds
- `rfdiffaa` (optional): RFdiffusion All-Atom for direct ligand-conditioned backbone design

### Stage 2: Scaffold and sequence generation

`02_prepare_ligands.py` downloads verified 3D conformers from PubChem (CID 5754 for
cortisol, CID 6013 for testosterone) and writes SDF and PDB files. If PubChem is
unreachable the script falls back to corrected SMILES and generates a conformer with
RDKit ETKDGv3 + MMFF94 optimisation. The SDF files in `00_inputs/ligands/` were produced
by this script.

`03_run_rfdiff_cortisol.sh` and `04_run_rfdiff_testosterone.sh` call RFdiffusion's
`run_inference.py` to generate 90-120 amino acid helical backbones. Two size ranges are
used (90-110 and 100-120 aa), reflecting the steroid-binding range stated in the design
guide. The RFdiffusion ActiveSite checkpoint was explored but does not accept raw HETATM
ligand files -- it requires protein backbone motifs as input -- so it was skipped in
favour of the approach described in stage 4.

`05_run_proteinmpnn.sh` runs ProteinMPNN across all generated scaffolds at three sampling
temperatures (0.1, 0.15, 0.2) to produce 25 candidate sequences per scaffold. Sequences
are ranked by ProteinMPNN log-likelihood score and written to a TSV file for the next stage.

### Stage 3: Structure prediction and filtering

`06_build_boltz_yaml_inputs.py` reads the ranked sequence TSV and writes one Boltz-2
YAML per candidate (protein chain A + ligand SMILES chain B). It also generates a
`yaml_inputs/cross/` directory with reversed-ligand YAMLs for the specificity test.

`07_run_boltz.sh` runs Boltz-2 structure prediction on all YAML inputs. The parameters
were tuned for the RTX 4070: `--recycling_steps 3` (default 10 causes OOM),
`--diffusion_samples 5` (default 25), and
`PYTORCH_CUDA_ALLOC_CONF=max_split_size_mb:256,expandable_segments:True` to prevent
CUDA memory fragmentation. The script exports this variable before any PyTorch call.

`08_filter_results.py` scans Boltz-2 output directories, parses `confidence_*.json`
files, and applies the primary thresholds: ipTM > 0.6 and complex pLDDT > 70. Results
are written to `filtered_candidates.csv` and `.json`. The script handles both current
and older Boltz-2 output naming conventions.

`09_cross_prediction_tests.sh` runs Boltz-2 on the cross-prediction YAMLs built in
step 6. A sensor is considered specific if its ipTM drops below 0.3 when challenged with
the non-target ligand.

**Round 1 result**: 13 candidates across both ligands passed the quality threshold
(ipTM > 0.6, pLDDT > 70), but none passed the specificity test. All showed high ipTM
with both cortisol and testosterone (0.52-0.88 range). This is expected: the two steroids
share the same four-ring scaffold and the round 1 scaffolds had no explicit constraints
to engage the discriminating functional groups (cortisol's C11-hydroxyl and C20-C21 side
chain; testosterone's isolated C17-hydroxyl).

### Stage 4: Pocket refinement (LigandMPNN + RFdiffusionAA)

The second round uses the best Boltz-2 structure as a starting point and redesigns the
sequence around the ligand coordinates directly.

`10_setup_ligandmpnn.sh` clones LigandMPNN and downloads weights. `11_run_ligandmpnn.sh`
takes a Boltz-2 CIF file, converts it to PDB with gemmi, and runs LigandMPNN to generate
sequences conditioned on the ligand's 3D position rather than just backbone geometry. Both
cognate and cross-prediction YAMLs are built automatically. `12_run_boltz_lmpnn.sh` runs
Boltz-2 on these new sequences. `13_filter_lmpnn_results.py` compares cognate vs cross
ipTM per sequence and computes a specificity delta; the target is delta >= 0.15.

`14_setup_rfdiffaa.sh` and `15_run_rfdiffaa_cortisol.sh` set up and run RFdiffusion
All-Atom, which accepts HETATM ligand coordinates directly and runs partial diffusion
(partial_T=100, 100 out of 200 steps) to reshape the pocket region while preserving the
global helix topology. Hotspot residues are identified automatically from proximity to
cortisol oxygen atoms. RFdiffusionAA is the correct tool for ligand-conditioned backbone
redesign; the base RFdiffusion checkpoint cannot handle this.

---

## How to run

All scripts assume Linux/WSL with Miniforge installed and an NVIDIA GPU with CUDA
drivers >= 525. Run from the project root directory.

```bash
# 1. Set up environments (run once)
bash 01_create_envs.sh

# 2. Prepare ligands
conda activate protein_design
python 02_prepare_ligands.py

# 3. Generate scaffolds
conda activate rfdiff
bash 03_run_rfdiff_cortisol.sh
bash 04_run_rfdiff_testosterone.sh

# 4. Sequence design
conda activate pmpnn_clean
bash 05_run_proteinmpnn.sh

# 5. Build Boltz-2 inputs and run predictions
conda activate protein_design
python 06_build_boltz_yaml_inputs.py
bash 07_run_boltz.sh

# 6. Filter and evaluate
python 08_filter_results.py
bash 09_cross_prediction_tests.sh

# 7. LigandMPNN round (pass the best Boltz-2 CIF from step 6)
bash 10_setup_ligandmpnn.sh
bash 11_run_ligandmpnn.sh results/cortisol_helix_8_cortisol/.../*.cif helix8
bash 12_run_boltz_lmpnn.sh
python 13_filter_lmpnn_results.py

# 8. RFdiffusionAA pocket refinement (optional, requires separate env)
bash 14_setup_rfdiffaa.sh
conda activate rfdiffaa
bash 15_run_rfdiffaa_cortisol.sh
```

---

## Dependencies and tools

| Tool | Version | Purpose |
|---|---|---|
| Boltz-2 | latest via pip | Structure prediction with ligand |
| RFdiffusion | github.com/RosettaCommons/RFdiffusion | Backbone scaffold generation |
| RFdiffusion All-Atom | github.com/baker-laboratory/rf_diffusion_all_atom | Ligand-conditioned backbone redesign |
| ProteinMPNN | github.com/dauparas/ProteinMPNN | Sequence design from backbone |
| LigandMPNN | github.com/dauparas/LigandMPNN | Sequence design conditioned on ligand |
| RDKit | via conda-forge | Ligand preparation and conformer generation |
| gemmi | via pip | CIF to PDB conversion |

GPU memory budget (RTX 4070, 12 GB): Boltz-2 at recycling_steps=3 and diffusion_samples=5
uses approximately 9-10 GB. Running at the default settings causes OOM.

---

## Known issues and design notes

**Hotspot atom labelling in RFdiffusion ActiveSite**: the design guide contains two
conflicting statements about which cortisol oxygen to use as the third hotspot (C17-OH
vs C21-OH). The scripts document this inconsistency, run both variants where relevant,
and explain the chemical rationale for preferring C21-OH (absent in testosterone, making
it a better specificity handle).

**RFdiffusion ActiveSite cannot scaffold around free ligands**: the ActiveSite checkpoint
was trained on protein motifs (ATOM records). HETATM ligand atoms are invisible to the
contig parser. This is documented in scripts 03 and 04, with RFdiffusionAA as the correct
alternative.

**Round 1 specificity failure**: all sensors bind both steroids. The core ring system is
too similar for undirected helix scaffolds to discriminate. Pocket-directed redesign via
LigandMPNN and RFdiffusionAA is the planned remedy for round 2.
