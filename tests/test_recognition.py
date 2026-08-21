from rdkit import Chem

from chemexplorer.core.molecule import Molecule, MoleculeSet
from chemexplorer.recognition import annotate, recognize

# PubChem canonical isomeric SMILES for well-known reference compounds.
L_ALANINE = "C[C@@H](C(=O)O)N"          # CID 5950, alpha, primary amine, S-CIP -> L
D_ALANINE = "C[C@H](C(=O)O)N"           # CID 71080, alpha, primary amine, R-CIP -> D
GLYCINE = "C(C(=O)O)N"                  # CID 750, alpha, achiral
L_PHENYLALANINE = "C1=CC=C(C=C1)C[C@@H](C(=O)O)N"  # CID 6140, aromatic side chain
L_CYSTEINE = "C([C@@H](C(=O)O)N)S"      # CID 5862, R-CIP but biologically L (sulfur flip)
L_ASPARTIC_ACID = "C([C@@H](C(=O)O)N)C(=O)O"  # CID 5960, extra side-chain COOH -> acidic
L_LYSINE = "C(CCN)C[C@@H](C(=O)O)N"     # CID 5962, extra side-chain amine -> basic
N_METHYL_L_ALANINE = "C[C@@H](C(=O)O)NC"  # sarcosine-like N-methylation on alanine backbone
BETA_ALANINE = "C(CN)C(=O)O"            # CID 239, beta-amino acid, achiral
GABA = "NCCCC(=O)O"                     # CID 119, gamma-aminobutyric acid
L_PROLINE = "C1C[C@H](NC1)C(=O)O"       # CID 145742, ring bonds back to backbone N -> bridged
ACC = "NC1(C(=O)O)CC1"                  # 1-aminocyclopropanecarboxylic acid, ring fused at Ca
AIB = "CC(C)(N)C(=O)O"                  # alpha-aminoisobutyric acid, two methyls on Ca, no H


def mol_from(smiles: str) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return mol


# ---------------------------------------------------------------------------
# Backbone detection
# ---------------------------------------------------------------------------


def test_alpha_backbone_detected():
    tags = recognize(mol_from(L_ALANINE))
    assert tags["backbone"] == "alpha"


def test_beta_backbone_detected():
    tags = recognize(mol_from(BETA_ALANINE))
    assert tags["backbone"] == "beta"


def test_gamma_backbone_detected():
    tags = recognize(mol_from(GABA))
    assert tags["backbone"] == "gamma"


def test_no_backbone_for_non_amino_acid():
    tags = recognize(mol_from("CCO"))  # ethanol
    assert tags["backbone"] == "none"
    assert tags["chirality"] == "undefined"
    assert tags["nitrogen"] == "none"


# ---------------------------------------------------------------------------
# Chirality / D-L
# ---------------------------------------------------------------------------


def test_l_alanine_is_L_and_S():
    tags = recognize(mol_from(L_ALANINE))
    assert tags["cip"] == "S"
    assert tags["chirality"] == "L"


def test_d_alanine_is_D_and_R():
    tags = recognize(mol_from(D_ALANINE))
    assert tags["cip"] == "R"
    assert tags["chirality"] == "D"


def test_glycine_is_achiral():
    tags = recognize(mol_from(GLYCINE))
    assert tags["cip"] == "undefined"
    assert tags["chirality"] == "undefined"


def test_l_cysteine_cip_is_R_but_dl_is_L():
    # Classic exception: sulfur's CIP priority flips R/S relative to the
    # amine/carboxyl-only case, but cysteine is still biologically L.
    tags = recognize(mol_from(L_CYSTEINE))
    assert tags["cip"] == "R"
    assert tags["chirality"] == "L"


# ---------------------------------------------------------------------------
# Nitrogen modification
# ---------------------------------------------------------------------------


def test_primary_amine():
    tags = recognize(mol_from(L_ALANINE))
    assert tags["nitrogen"] == "primary"
    assert tags["n_methyl"] == "false"


def test_n_methyl_detected():
    tags = recognize(mol_from(N_METHYL_L_ALANINE))
    assert tags["nitrogen"] == "n_methyl"
    assert tags["n_methyl"] == "true"


# ---------------------------------------------------------------------------
# Side chain flags
# ---------------------------------------------------------------------------


def test_phenylalanine_side_chain_aromatic():
    tags = recognize(mol_from(L_PHENYLALANINE))
    assert tags["side_chain_aromatic"] == "true"
    assert tags["side_chain_ring"] == "true"


def test_alanine_side_chain_not_aromatic():
    tags = recognize(mol_from(L_ALANINE))
    assert tags["side_chain_aromatic"] == "false"


def test_aspartic_acid_is_acidic():
    tags = recognize(mol_from(L_ASPARTIC_ACID))
    assert tags["side_chain_acidic"] == "true"


def test_alanine_is_not_acidic():
    tags = recognize(mol_from(L_ALANINE))
    assert tags["side_chain_acidic"] == "false"


def test_lysine_is_basic():
    tags = recognize(mol_from(L_LYSINE))
    assert tags["side_chain_basic"] == "true"


def test_alanine_is_not_basic():
    tags = recognize(mol_from(L_ALANINE))
    assert tags["side_chain_basic"] == "false"


def test_cysteine_side_chain_sulfur():
    tags = recognize(mol_from(L_CYSTEINE))
    assert tags["side_chain_sulfur"] == "true"


def test_halogenated_side_chain():
    # 4-chloro-L-phenylalanine-like molecule
    tags = recognize(mol_from("C1=CC(=CC=C1C[C@@H](C(=O)O)N)Cl"))
    assert tags["side_chain_halogenated"] == "true"


# ---------------------------------------------------------------------------
# Functional groups
# ---------------------------------------------------------------------------


def test_amide_detected():
    # N-acetylglycine: has an amide bond
    tags = recognize(mol_from("CC(=O)NCC(=O)O"))
    assert tags["has_amide"] == "true"


def test_no_amide_in_plain_amino_acid():
    tags = recognize(mol_from(L_ALANINE))
    assert tags["has_amide"] == "false"


def test_ester_detected():
    tags = recognize(mol_from("CCOC(=O)C"))  # ethyl acetate
    assert tags["has_ester"] == "true"


def test_carbamate_detected():
    # methyl N-methylcarbamate
    tags = recognize(mol_from("CNC(=O)OC"))
    assert tags["has_carbamate"] == "true"


def test_urea_detected():
    tags = recognize(mol_from("NC(=O)N"))  # urea itself
    assert tags["has_urea"] == "true"


def test_sulfonamide_detected():
    tags = recognize(mol_from("CS(=O)(=O)N"))
    assert tags["has_sulfonamide"] == "true"


# ---------------------------------------------------------------------------
# annotate() over a MoleculeSet
# ---------------------------------------------------------------------------


def test_annotate_populates_moleculeset_tags():
    mset = MoleculeSet([
        Molecule(mol=mol_from(L_ALANINE), name="L-alanine"),
        Molecule(mol=mol_from(D_ALANINE), name="D-alanine"),
    ])
    annotate(mset)
    chirality = {m.name: m.tags["chirality"] for m in mset}
    assert chirality == {"L-alanine": "L", "D-alanine": "D"}


def test_annotate_no_overwrite_keeps_existing_value():
    m = Molecule(mol=mol_from(L_ALANINE))
    m.tags["chirality"] = "manually_set"
    mset = MoleculeSet([m])
    annotate(mset, overwrite=False)
    assert mset[0].tags["chirality"] == "manually_set"


# ---------------------------------------------------------------------------
# Alpha-carbon substitution count
# ---------------------------------------------------------------------------


def test_glycine_is_unsubstituted():
    tags = recognize(mol_from(GLYCINE))
    assert tags["alpha_substitution"] == "0"


def test_alanine_is_monosubstituted():
    tags = recognize(mol_from(L_ALANINE))
    assert tags["alpha_substitution"] == "1"


def test_aib_is_disubstituted():
    tags = recognize(mol_from(AIB))
    assert tags["alpha_substitution"] == "2"


def test_acc_spiro_ring_is_disubstituted():
    # a ring fused directly at Ca uses both remaining valences, same as
    # two separate substituents would
    tags = recognize(mol_from(ACC))
    assert tags["alpha_substitution"] == "2"


def test_no_backbone_alpha_substitution_is_none():
    tags = recognize(mol_from("CCO"))
    assert tags["alpha_substitution"] == "none"


# ---------------------------------------------------------------------------
# Side-chain topology
# ---------------------------------------------------------------------------


def test_glycine_topology_is_none():
    tags = recognize(mol_from(GLYCINE))
    assert tags["side_chain_topology"] == "none"


def test_alanine_topology_is_open_chain():
    tags = recognize(mol_from(L_ALANINE))
    assert tags["side_chain_topology"] == "open_chain"


def test_phenylalanine_topology_is_self_contained_ring():
    tags = recognize(mol_from(L_PHENYLALANINE))
    assert tags["side_chain_topology"] == "self_contained_ring"


def test_proline_topology_is_bridged():
    # proline's ring bonds back to the backbone nitrogen, not just Ca
    tags = recognize(mol_from(L_PROLINE))
    assert tags["side_chain_topology"] == "bridged"


def test_acc_spiro_ring_is_self_contained():
    # ring fused AT Ca only touches the backbone at Ca itself, unlike
    # proline's ring which also touches the backbone nitrogen
    tags = recognize(mol_from(ACC))
    assert tags["side_chain_topology"] == "self_contained_ring"


def test_aib_two_open_chain_substituents_is_open_chain():
    tags = recognize(mol_from(AIB))
    assert tags["side_chain_topology"] == "open_chain"


def test_no_backbone_topology_is_none():
    tags = recognize(mol_from("CCO"))
    assert tags["side_chain_topology"] == "none"


# ---------------------------------------------------------------------------
# n_substituted convenience tag
# ---------------------------------------------------------------------------


def test_primary_amine_not_n_substituted():
    tags = recognize(mol_from(L_ALANINE))
    assert tags["n_substituted"] == "false"


def test_n_methyl_is_n_substituted():
    tags = recognize(mol_from(N_METHYL_L_ALANINE))
    assert tags["n_substituted"] == "true"


def test_proline_secondary_amine_is_n_substituted():
    # proline's backbone nitrogen is part of the ring (secondary amine)
    tags = recognize(mol_from(L_PROLINE))
    assert tags["nitrogen"] == "secondary"
    assert tags["n_substituted"] == "true"
