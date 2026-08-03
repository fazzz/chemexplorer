from rdkit import Chem

from chemexplorer.core.molecule import Molecule, MoleculeSet
from chemexplorer.standardize import standardize_mol, standardize_mset


def mol_from(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return mol


def canonical(smiles: str) -> str:
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


# ---------------------------------------------------------------------------
# standardize_mol
# ---------------------------------------------------------------------------


def test_desalting_removes_counterion():
    result = standardize_mol(mol_from("CC(=O)[O-].[Na+]"))
    assert Chem.MolToSmiles(result) == canonical("CC(=O)O")


def test_uncharge_neutralizes_carboxylate():
    result = standardize_mol(mol_from("CC(=O)[O-]"))
    assert Chem.MolToSmiles(result) == canonical("CC(=O)O")


def test_uncharge_leaves_permanent_charge_alone():
    # nitro group: a legitimate charge-separated functional group,
    # not something Uncharger should touch
    result = standardize_mol(mol_from("c1ccccc1[N+](=O)[O-]"))
    assert "-" in Chem.MolToSmiles(result)  # still charged


def test_no_desalt_keeps_fragments():
    result = standardize_mol(mol_from("CC(=O)[O-].[Na+]"), desalt=False)
    # sodium fragment should still be present somewhere
    assert "Na" in Chem.MolToSmiles(result)


def test_no_uncharge_keeps_charge():
    result = standardize_mol(mol_from("CC(=O)[O-].[Na+]"), uncharge=False)
    assert "-" in Chem.MolToSmiles(result)


def test_tautomer_canonicalization_runs():
    # just check it doesn't error and returns a valid molecule;
    # "the" canonical tautomer isn't asserted here since that's RDKit's
    # own heuristic scoring, not something this module invents
    result = standardize_mol(mol_from("CC(=O)CC(=O)C"), canonical_tautomer=True)
    assert result is not None
    assert result.GetNumAtoms() > 0


def test_tautomer_off_by_default():
    # sanity: default call shouldn't error either
    result = standardize_mol(mol_from("CC(=O)CC(=O)C"))
    assert result is not None


# ---------------------------------------------------------------------------
# standardize_mset
# ---------------------------------------------------------------------------


def test_standardize_mset_updates_mol_in_place():
    m = Molecule(mol=mol_from("CC(=O)[O-].[Na+]"))
    mset = MoleculeSet([m])
    n_changed = standardize_mset(mset)
    assert n_changed == 1
    assert mset[0].smiles == canonical("CC(=O)O")


def test_standardize_mset_records_original_smiles():
    m = Molecule(mol=mol_from("CC(=O)[O-].[Na+]"))
    original = m.smiles
    mset = MoleculeSet([m])
    standardize_mset(mset)
    assert mset[0].metadata["original_smiles"] == original


def test_standardize_mset_tags_changed_and_unchanged():
    changed = Molecule(mol=mol_from("CC(=O)[O-].[Na+]"))
    unchanged = Molecule(mol=mol_from("CCO"))
    mset = MoleculeSet([changed, unchanged])
    standardize_mset(mset)

    assert mset[0].tags["standardized"] == "true"
    assert mset[0].tags["structure_changed"] == "true"
    assert mset[1].tags["standardized"] == "true"
    assert mset[1].tags["structure_changed"] == "false"


def test_standardize_mset_second_call_does_not_overwrite_original_smiles():
    m = Molecule(mol=mol_from("CC(=O)[O-].[Na+]"))
    mset = MoleculeSet([m])
    standardize_mset(mset)
    first_original = mset[0].metadata["original_smiles"]
    standardize_mset(mset)  # already standardized; should be a no-op structurally
    assert mset[0].metadata["original_smiles"] == first_original


def test_standardize_mset_returns_count_of_changed_only():
    a = Molecule(mol=mol_from("CC(=O)[O-].[Na+]"))  # will change
    b = Molecule(mol=mol_from("CCO"))  # already standard, won't change
    mset = MoleculeSet([a, b])
    n_changed = standardize_mset(mset)
    assert n_changed == 1
