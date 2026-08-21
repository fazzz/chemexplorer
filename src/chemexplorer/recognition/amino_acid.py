"""Non-natural amino acid recognition & tagging (spec section 7).

Given a molecule, :func:`recognize` returns a dict of string-valued
tags describing its amino-acid-like structure: backbone length
(alpha/beta/gamma), stereochemistry (CIP + a D/L heuristic), nitrogen
substitution pattern, alpha-carbon substitution count and side-chain
topology, side-chain character, and presence of common functional
groups. :func:`annotate` runs this over a whole MoleculeSet and stores
the results in each ``Molecule.tags``, so they become filterable via
``chem filter --tag "..."`` (spec section 6).

All tag values are strings (including booleans, stored as
``"true"``/``"false"``) so they compare cleanly with
``search.filter.by_tag``'s exact-match semantics.

Scope and known limitations (this is a heuristic recognizer, not a
full stereochemistry engine):

- Backbone detection matches the *first* linear N-...-C(=O)OH chain
  found by each pattern (alpha tried first, then beta, then gamma).
  Branched, cyclic, or multi-carboxyl/multi-amine backbones may not
  be classified as expected.
- The D/L heuristic maps CIP 'S' -> L and 'R' -> D at the carbon
  adjacent to the carboxyl group, which holds for every proteinogenic
  amino acid except cysteine (whose side-chain sulfur reverses CIP
  priority); that one case is special-cased. Non-standard side chains
  with their own priority-order surprises are not otherwise handled —
  treat 'D'/'L' as a best-effort read, and 'cip' (the raw R/S/undefined
  call) as the ground truth.
- Side-chain classification (aromatic/acidic/basic/sulfur/halogen/ring)
  is computed over the *whole molecule*, not a precisely delineated
  side-chain fragment, since isolating "the side chain" generically
  is itself an open problem. In practice this rarely matters: the
  backbone contributes none of these features to a simple amino acid.
- Functional-group flags (amide/ester/carbamate/urea/sulfonamide) are
  also whole-molecule; a molecule with a protecting group (e.g. an
  Fmoc carbamate) will correctly show `has_carbamate=true`.
- `alpha_substitution` counts non-H substituents on the alpha carbon
  (0/1/2), derived from its hydrogen count — robust even for a ring
  fused directly at Ca (e.g. 1-aminocyclopropanecarboxylic acid),
  which correctly counts as 2. `side_chain_topology` classifies what's
  attached: `'open_chain'`, `'self_contained_ring'` (a ring that only
  touches the backbone at Ca, e.g. phenylalanine or a Ca-fused ring),
  or `'bridged'` (the side chain reconnects to a *different* backbone
  atom, e.g. proline's ring also bonding to the backbone nitrogen —
  callers generally want to treat this as its own category rather
  than force it into open/self-contained). With two substituents
  (`alpha_substitution == 2`), each is classified independently and
  the more complex result wins (bridged > ring > open chain).
"""

from __future__ import annotations

from rdkit import Chem
from rdkit.Chem.rdchem import Mol

from chemexplorer.core.molecule import MoleculeSet

# ---------------------------------------------------------------------------
# Backbone patterns: N - (chain of CX4) - C(=O)[OH/O-]
# Match atom order always ends ..., Ccarboxyl, =O, O(H/-); the carbon
# right before Ccarboxyl is "the alpha carbon" in the traditional sense
# (adjacent to the carboxyl group) regardless of backbone length.
# ---------------------------------------------------------------------------

_BACKBONE_SMARTS = {
    "alpha": "[NX3][CX4][CX3](=[OX1])[OX2H1,OX1-]",
    "beta": "[NX3][CX4][CX4][CX3](=[OX1])[OX2H1,OX1-]",
    "gamma": "[NX3][CX4][CX4][CX4][CX3](=[OX1])[OX2H1,OX1-]",
}
_BACKBONE_PATTERNS = {
    name: Chem.MolFromSmarts(smarts) for name, smarts in _BACKBONE_SMARTS.items()
}

_FUNCTIONAL_GROUP_SMARTS = {
    "has_amide": "[NX3][CX3](=[OX1])[#6]",
    "has_ester": "[#6][CX3](=[OX1])[OX2H0][#6]",
    "has_carbamate": "[NX3][CX3](=[OX1])[OX2][#6]",
    "has_urea": "[NX3][CX3](=[OX1])[NX3]",
    "has_sulfonamide": "[NX3][SX4](=[OX1])(=[OX1])",
}
_FUNCTIONAL_GROUP_PATTERNS = {
    name: Chem.MolFromSmarts(smarts) for name, smarts in _FUNCTIONAL_GROUP_SMARTS.items()
}

_AROMATIC_PATTERN = Chem.MolFromSmarts("a")
_HALOGEN_PATTERN = Chem.MolFromSmarts("[#9,#17,#35,#53]")
_SULFUR_PATTERN = Chem.MolFromSmarts("[#16]")
_CARBOXYLIC_ACID_PATTERN = Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1,OX1-]")
_SULFONIC_ACID_PATTERN = Chem.MolFromSmarts("[SX4](=[OX1])(=[OX1])[OX2H1,OX1-]")
_PHOSPHATE_PATTERN = Chem.MolFromSmarts("[PX4](=[OX1])([OX2H1,OX1-])[OX2H1,OX1-]")
_BASIC_N_PATTERN = Chem.MolFromSmarts(
    "[NX3;!$(N-C=[O,S]);!$(N-S(=O)=O);!$(N=*)]"  # amine N, not amide/sulfonamide/imine N
)
_GUANIDINE_PATTERN = Chem.MolFromSmarts("[NX3][CX3](=[NX2])[NX3]")
_IMIDAZOLE_PATTERN = Chem.MolFromSmarts("c1cnc[nH]1")


def _find_backbone(mol: Mol) -> dict[str, object] | None:
    """Find the first matching amino-acid backbone, trying alpha, then
    beta, then gamma. Returns a dict with 'type', 'n_idx', 'alpha_c_idx',
    'carboxyl_c_idx', 'backbone_atoms' (all backbone atom indices, for
    excluding them when walking into the side chain), or None if no
    backbone is found.
    """
    for backbone_type, pattern in _BACKBONE_PATTERNS.items():
        match = mol.GetSubstructMatch(pattern)
        if match:
            return {
                "type": backbone_type,
                "n_idx": match[0],
                "alpha_c_idx": match[-4],
                "carboxyl_c_idx": match[-3],
                "backbone_atoms": set(match),
            }
    return None


def _classify_nitrogen(mol: Mol, n_idx: int) -> dict[str, str]:
    """Classify the backbone amine nitrogen's substitution pattern."""
    n_atom = mol.GetAtomWithIdx(n_idx)
    heavy_neighbors = [nbr for nbr in n_atom.GetNeighbors() if nbr.GetAtomicNum() > 1]

    is_n_methyl = False
    for nbr in heavy_neighbors:
        if (
            nbr.GetAtomicNum() == 6
            and nbr.GetDegree() == 1
            and nbr.GetTotalNumHs() == 3
        ):
            is_n_methyl = True

    if len(heavy_neighbors) <= 1:
        nitrogen_type = "primary"
    elif len(heavy_neighbors) == 2:
        nitrogen_type = "n_methyl" if is_n_methyl else "secondary"
    else:
        nitrogen_type = "n,n_substitution"

    return {
        "nitrogen": nitrogen_type,
        "n_methyl": str(is_n_methyl).lower(),
        "n_substituted": str(nitrogen_type != "primary").lower(),
    }


def _side_chain_root_atoms(mol: Mol, alpha_c_idx: int, backbone_atoms: set[int]):
    """Heavy-atom neighbors of the alpha carbon that aren't part of the
    backbone match — i.e. where the side chain branches off.
    """
    alpha_atom = mol.GetAtomWithIdx(alpha_c_idx)
    return [
        nbr for nbr in alpha_atom.GetNeighbors()
        if nbr.GetIdx() not in backbone_atoms and nbr.GetAtomicNum() > 1
    ]


def _side_chain_has_priority_flip(mol: Mol, alpha_c_idx: int, backbone_atoms: set[int]) -> bool:
    """Heuristic for the classic cysteine-style CIP priority flip: is
    there an atom heavier than oxygen (e.g. S) within the first two
    bonds of the side chain? That's enough to plausibly outrank the
    carboxyl group's (O, O, O) second sphere in the real CIP digraph,
    which is what actually flips R/S for cysteine despite it being
    biologically 'L' like the other proteinogenic amino acids.

    This is an approximation (real CIP priority depends on the full
    digraph, not just atomic number within 2 bonds) but correctly
    handles cysteine and similar cases; see module docstring.
    """
    visited = {alpha_c_idx} | backbone_atoms
    frontier = _side_chain_root_atoms(mol, alpha_c_idx, backbone_atoms)
    for _ in range(2):
        next_frontier = []
        for atom in frontier:
            if atom.GetIdx() in visited:
                continue
            visited.add(atom.GetIdx())
            if atom.GetAtomicNum() > 8:  # heavier than oxygen
                return True
            next_frontier.extend(
                nbr for nbr in atom.GetNeighbors()
                if nbr.GetIdx() not in visited and nbr.GetAtomicNum() > 1
            )
        frontier = next_frontier
    return False


def _classify_chirality(
    mol: Mol, alpha_c_idx: int, backbone_atoms: set[int]
) -> dict[str, str]:
    """Determine CIP (R/S/undefined) and a D/L heuristic at the alpha carbon.

    D/L mapping: CIP 'S' -> L, 'R' -> D, with the classic cysteine-style
    exception flipped when the side chain carries a priority-flipping
    heavy atom close to the alpha carbon (see
    :func:`_side_chain_has_priority_flip`).
    """
    centers = dict(
        Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    )
    cip = centers.get(alpha_c_idx)
    if cip not in ("R", "S"):
        return {"cip": "undefined", "chirality": "undefined"}

    dl_map = {"S": "L", "R": "D"}
    if _side_chain_has_priority_flip(mol, alpha_c_idx, backbone_atoms):
        dl_map = {"S": "D", "R": "L"}  # cysteine-style priority flip

    return {"cip": cip, "chirality": dl_map[cip]}


def _alpha_substitution_count(mol: Mol, alpha_c_idx: int) -> int:
    """Number of non-hydrogen substituents on the alpha carbon beyond
    its two backbone bonds (to N and to the carboxyl carbon): 0 for a
    glycine-type alpha carbon (no side chain, 2 H's), 1 for a normal
    amino acid (one side chain, 1 H), 2 for an Aib-type alpha carbon
    (fully substituted, no H — whether via two separate substituents
    or a ring closing both remaining valences).
    """
    alpha_atom = mol.GetAtomWithIdx(alpha_c_idx)
    return max(0, min(2, 2 - alpha_atom.GetTotalNumHs()))


def _alpha_side_chain_components(
    mol: Mol, alpha_c_idx: int, backbone_atoms: set[int]
) -> list[set[int]]:
    """Connected components of non-backbone, non-H atoms attached to the
    alpha carbon — each substituent group hanging off Ca. A ring fused
    directly at the alpha carbon (e.g. 1-aminocyclopropanecarboxylic
    acid) naturally merges into one component, since both ring atoms
    are reachable from each other without passing back through a
    backbone atom.
    """
    roots = _side_chain_root_atoms(mol, alpha_c_idx, backbone_atoms)
    components: list[set[int]] = []
    seen: set[int] = set()
    for root in roots:
        if root.GetIdx() in seen:
            continue
        component: set[int] = set()
        frontier = [root.GetIdx()]
        while frontier:
            idx = frontier.pop()
            if idx in component or idx in backbone_atoms:
                continue
            component.add(idx)
            for nbr in mol.GetAtomWithIdx(idx).GetNeighbors():
                if nbr.GetAtomicNum() > 1 and nbr.GetIdx() not in component:
                    frontier.append(nbr.GetIdx())
        seen |= component
        components.append(component)
    return components


def _component_touches_other_backbone(
    mol: Mol, component: set[int], alpha_c_idx: int, backbone_atoms: set[int]
) -> bool:
    """Does any atom in this side-chain component bond directly to a
    backbone atom other than the alpha carbon itself? (E.g. proline:
    the ring's far carbon bonds back to the backbone nitrogen.)
    """
    for idx in component:
        for nbr in mol.GetAtomWithIdx(idx).GetNeighbors():
            if nbr.GetIdx() in backbone_atoms and nbr.GetIdx() != alpha_c_idx:
                return True
    return False


def _component_has_ring(mol: Mol, component: set[int], alpha_c_idx: int) -> bool:
    """Does this side-chain component contain a complete ring? The
    alpha carbon itself is allowed as an honorary member, so a ring
    fused directly at Ca (spiro at the attachment point) still counts
    as self-contained rather than needing the ring to exclude Ca.
    """
    allowed = component | {alpha_c_idx}
    ring_info = mol.GetRingInfo()
    return any(set(ring_atoms).issubset(allowed) for ring_atoms in ring_info.AtomRings())


def _classify_side_chain_topology(mol: Mol, alpha_c_idx: int, backbone_atoms: set[int]) -> str:
    """Classify the alpha carbon's side chain(s) as:

    - ``'none'`` — no side chain (glycine-type).
    - ``'open_chain'`` — acyclic side chain(s).
    - ``'self_contained_ring'`` — side chain contains a ring that only
      touches the backbone at the alpha carbon (e.g. phenylalanine's
      phenyl ring, or a ring fused directly at Ca).
    - ``'bridged'`` — the side chain reconnects to a *different*
      backbone atom (e.g. proline, where the ring also bonds to the
      backbone nitrogen), forming a ring across the backbone itself.
      Callers generally want to treat/report this as its own excluded
      category rather than force it into open/self-contained.

    With two separate substituents (Aib-type, alpha_substitution == 2),
    each is checked independently; the "worst" classification wins
    (bridged > self-contained ring > open chain).
    """
    components = _alpha_side_chain_components(mol, alpha_c_idx, backbone_atoms)
    if not components:
        return "none"

    any_bridged = False
    any_ring = False
    for component in components:
        if _component_touches_other_backbone(mol, component, alpha_c_idx, backbone_atoms):
            any_bridged = True
        elif _component_has_ring(mol, component, alpha_c_idx):
            any_ring = True

    if any_bridged:
        return "bridged"
    if any_ring:
        return "self_contained_ring"
    return "open_chain"


def _side_chain_flags(mol: Mol, backbone: dict[str, object] | None) -> dict[str, str]:
    """Whole-molecule structural flags (see module docstring for scope)."""
    n_carboxylic = len(mol.GetSubstructMatches(_CARBOXYLIC_ACID_PATTERN))
    backbone_has_carboxyl = backbone is not None
    extra_carboxylic = n_carboxylic > (1 if backbone_has_carboxyl else 0)
    has_sulfonic = mol.HasSubstructMatch(_SULFONIC_ACID_PATTERN)
    has_phosphate = mol.HasSubstructMatch(_PHOSPHATE_PATTERN)
    acidic = extra_carboxylic or has_sulfonic or has_phosphate

    basic_n_matches = {m[0] for m in mol.GetSubstructMatches(_BASIC_N_PATTERN)}
    if backbone is not None:
        basic_n_matches.discard(backbone["n_idx"])
    basic = (
        bool(basic_n_matches)
        or mol.HasSubstructMatch(_GUANIDINE_PATTERN)
        or mol.HasSubstructMatch(_IMIDAZOLE_PATTERN)
    )

    return {
        "side_chain_aromatic": str(mol.HasSubstructMatch(_AROMATIC_PATTERN)).lower(),
        "side_chain_acidic": str(acidic).lower(),
        "side_chain_basic": str(basic).lower(),
        "side_chain_sulfur": str(mol.HasSubstructMatch(_SULFUR_PATTERN)).lower(),
        "side_chain_halogenated": str(mol.HasSubstructMatch(_HALOGEN_PATTERN)).lower(),
        "side_chain_ring": str(mol.GetRingInfo().NumRings() > 0).lower(),
    }


def _functional_group_flags(mol: Mol) -> dict[str, str]:
    return {
        name: str(mol.HasSubstructMatch(pattern)).lower()
        for name, pattern in _FUNCTIONAL_GROUP_PATTERNS.items()
    }


def recognize(mol: Mol) -> dict[str, str]:
    """Compute the full set of amino-acid recognition tags for ``mol``."""
    backbone = _find_backbone(mol)

    tags: dict[str, str] = {"backbone": backbone["type"] if backbone else "none"}

    if backbone is not None:
        tags.update(_classify_nitrogen(mol, backbone["n_idx"]))
        tags.update(_classify_chirality(mol, backbone["alpha_c_idx"], backbone["backbone_atoms"]))
        tags["alpha_substitution"] = str(
            _alpha_substitution_count(mol, backbone["alpha_c_idx"])
        )
        tags["side_chain_topology"] = _classify_side_chain_topology(
            mol, backbone["alpha_c_idx"], backbone["backbone_atoms"]
        )
    else:
        tags.update({
            "nitrogen": "none", "n_methyl": "false", "n_substituted": "false",
            "cip": "undefined", "chirality": "undefined",
            "alpha_substitution": "none", "side_chain_topology": "none",
        })

    tags.update(_side_chain_flags(mol, backbone))
    tags.update(_functional_group_flags(mol))
    return tags


def annotate(mset: MoleculeSet, *, overwrite: bool = True) -> None:
    """Run :func:`recognize` over every molecule in ``mset`` in place,
    storing results in each ``Molecule.tags``.
    """
    for m in mset:
        computed = recognize(m.mol)
        if overwrite:
            m.tags.update(computed)
        else:
            for k, v in computed.items():
                m.tags.setdefault(k, v)
