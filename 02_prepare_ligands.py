import os
import urllib.request
from rdkit import Chem
from rdkit.Chem import AllChem, SDWriter, Descriptors, rdMolDescriptors


def download_pubchem_3d_sdf(cid: int, dest: str) -> bool:
    url = (
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}"
        f"/record/SDF/?record_type=3d&response_type=save"
    )
    try:
        urllib.request.urlretrieve(url, dest)
        # Sanity-check: file must be non-empty and parseable
        suppl = Chem.SDMolSupplier(dest, removeHs=False)
        mol = suppl[0]
        if mol is None:
            raise ValueError("PubChem SDF parsed as None")
        print(f"  Downloaded 3D SDF from PubChem CID {cid}")
        return True
    except Exception as exc:
        print(f"  PubChem download failed ({exc}); falling back to SMILES.")
        return False


CORTISOL_SMILES_DOC = "OCC(=O)[C@@]1(O)CC[C@H]2[C@@H]1[C@H](O)C[C@@]3(C)[C@@H]2CC[C@H]4CC(=O)C=C[C@]34C"

TESTOSTERONE_SMILES_DOC = "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=CC(=O)CC[C@]34C"

PUBCHEM_CID_CORTISOL    = 5754
PUBCHEM_CID_TESTOSTERONE = 6013

EXPECTED_FORMULA = {
    "cortisol":    "C21H30O5",  # MW 362.46 Da
    "testosterona": "C19H28O2", # MW 288.42 Da
}


ligandos = {
    "cortisol": {
        "smiles": CORTISOL_SMILES_DOC,
        "pubchem_cid": PUBCHEM_CID_CORTISOL,
    },
    "testosterona": {
        "smiles": TESTOSTERONE_SMILES_DOC,
        "pubchem_cid": PUBCHEM_CID_TESTOSTERONE,
    },
}

os.makedirs("ligandos", exist_ok=True)

print("=== Ligand Preparation (02_prepare_ligands.py) ===")
print("Primary: PubChem 3D SDF download. Fallback: corrected SMILES + ETKDGv3/MMFF94.")
print()

for nome, dados in ligandos.items():
    print(f"--- Processing: {nome} ---")
    sdf_path = f"ligandos/{nome}.sdf"
    cid = dados["pubchem_cid"]

    pubchem_ok = download_pubchem_3d_sdf(cid, sdf_path)
    if pubchem_ok:
        suppl = Chem.SDMolSupplier(sdf_path, removeHs=False)
        mol = suppl[0]
        mol = Chem.AddHs(mol, addCoords=True)
        formula = rdMolDescriptors.CalcMolFormula(Chem.RemoveHs(mol))
        print(f"  Formula: {formula}")
        mol_no_h = Chem.RemoveHs(mol)
        writer = SDWriter(sdf_path)
        writer.write(mol_no_h)
        writer.close()
        from rdkit.Chem import Descriptors
        mw = Descriptors.MolWt(mol_no_h)
        print(f"  Output: {sdf_path}  Heavy atoms: {mol_no_h.GetNumAtoms()}  MW: {mw:.2f} Da")
        print()
        mol_for_pdb = mol
    else:
        smiles = dados["smiles"]
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            print(f"  ERROR: SMILES invalid. Check SMILES string.")
            continue

        formula = rdMolDescriptors.CalcMolFormula(mol)
        expected = EXPECTED_FORMULA.get(nome)
        if expected and formula != expected:
            print(f"  WARNING: Formula mismatch — computed {formula}, expected {expected}.")
        else:
            print(f"  Formula: {formula} ✓")

        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        if AllChem.EmbedMolecule(mol, params) != 0:
            print(f"  ERROR: ETKDGv3 embedding failed.")
            continue
        print(f"  3D conformer generated (ETKDGv3, seed=42)")

        result = AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
        if result == 0:
            print(f"  MMFF94 optimisation converged.")
        elif result == 1:
            print(f"  WARNING: MMFF94 did not fully converge (result=1).")
        else:
            print(f"  WARNING: MMFF94 failed (result={result}).")

        mol_no_h = Chem.RemoveHs(mol)
        writer = SDWriter(sdf_path)
        writer.write(mol_no_h)
        writer.close()
        from rdkit.Chem import Descriptors
        mw = Descriptors.MolWt(mol_no_h)
        print(f"  Output: {sdf_path}  Heavy atoms: {mol_no_h.GetNumAtoms()}  MW: {mw:.2f} Da")
        print()
        mol_for_pdb = mol

    pdb_path = f"ligandos/{nome}.pdb"
    mol_h = mol_for_pdb 
    for i, atom in enumerate(mol_h.GetAtoms()):
        mi = Chem.AtomPDBResidueInfo()
        mi.SetName(f" {atom.GetSymbol()}{i+1:<2}"[:4])
        mi.SetResidueName("LIG")
        mi.SetResidueNumber(1)
        mi.SetChainId("A")
        mi.SetIsHeteroAtom(True)
        atom.SetMonomerInfo(mi)
    Chem.MolToPDBFile(mol_h, pdb_path)
    print(f"  Written: {pdb_path}")

print()
print("=== NEXT STEPS ===")
print("1. Verify geometry in PyMOL:")
print("   pymol ligandos/cortisol.sdf ligandos/testosterona.sdf")
print()
print("2. Run RFdiffusion scaffold generation:")
print("   conda activate rfdiff && bash 03_run_rfdiff_cortisol.sh")
print()
print("=== 02_prepare_ligands.py complete ===")
print("Files written to ./ligandos/")
