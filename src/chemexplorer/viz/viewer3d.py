"""External 3D viewer integration (spec section 9, 3D Visualization).

Launches an external program (VMD by default; also PyMOL, ChimeraX,
Avogadro) on a molecule structure, for the tasks the spec calls out:
D/L confirmation, stereochemistry / conformation checks, and peptide
/ amino-acid structure review.

RDKit doesn't provide a 3D viewer itself, so this module's job is
narrow:

1. Make sure the molecule has real 3D coordinates — embed one via
   ETKDG (plus a quick MMFF94 optimization) if it doesn't already
   have one. Molecules built from SMILES only ever have flat 2D
   depiction coordinates, not real conformers, so this step matters
   for anything coming out of a ChemExplorer project.
2. Write that out to a scratch SDF file.
3. Launch the chosen external program on it as a detached background
   process, so ``chem view`` returns immediately instead of blocking
   on a GUI window.

None of the supported viewers ship with ChemExplorer or RDKit — they
must already be installed and on PATH. This module only checks for
that and raises a clear error if the executable isn't found; it
doesn't install anything.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.rdchem import Mol

VIEWERS = ["vmd", "pymol", "chimerax", "avogadro"]

# Candidate executable names to look for on PATH, in priority order:
# installations vary by platform/package (e.g. ChimeraX ships as
# 'chimerax' via Linux package managers but 'ChimeraX' via the macOS/
# Windows installer; similarly Avogadro 2 vs the older Avogadro 1).
_EXECUTABLE_CANDIDATES = {
    "vmd": ["vmd"],
    "pymol": ["pymol"],
    "chimerax": ["chimerax", "ChimeraX"],
    "avogadro": ["avogadro2", "avogadro"],
}


class ViewerError(Exception):
    """Raised when the requested viewer isn't installed/found, or 3D embedding fails."""


def _find_executable(viewer: str) -> str:
    viewer = viewer.strip().lower()
    if viewer not in _EXECUTABLE_CANDIDATES:
        raise ViewerError(f"Unknown viewer '{viewer}'. Choose from {VIEWERS}.")
    for candidate in _EXECUTABLE_CANDIDATES[viewer]:
        found = shutil.which(candidate)
        if found:
            return found
    raise ViewerError(
        f"Could not find '{viewer}' on PATH (tried {_EXECUTABLE_CANDIDATES[viewer]}). "
        f"Install it and make sure it's on PATH, or choose a different --viewer."
    )


def ensure_3d(mol: Mol, *, optimize: bool = True, random_seed: int = 42) -> Mol:
    """Return a molecule with a real 3D conformer: the input unchanged
    if it already has one, otherwise a new copy (with explicit
    hydrogens added) embedded via ETKDG and, unless ``optimize`` is
    False, refined with a quick MMFF94 minimization.
    """
    if mol.GetNumConformers() > 0 and mol.GetConformer().Is3D():
        return mol

    mol3d = Chem.AddHs(Chem.Mol(mol))
    params = AllChem.ETKDGv3()
    params.randomSeed = random_seed
    embed_result = AllChem.EmbedMolecule(mol3d, params)
    if embed_result == -1:
        raise ViewerError(
            "3D embedding failed for this molecule (RDKit ETKDG found no valid conformer)."
        )
    if optimize:
        try:
            AllChem.MMFFOptimizeMolecule(mol3d)
        except Exception:
            pass  # MMFF parameters unavailable for some atom types; keep the embedded geometry
    return mol3d


def launch_viewer(
    mol: Mol,
    *,
    viewer: str = "vmd",
    name: str | None = None,
    optimize: bool = True,
) -> Path:
    """Embed 3D coordinates if needed, write a scratch SDF file, and
    launch ``viewer`` on it as a detached background process.

    Returns the scratch file's path. The file is deliberately left on
    disk (not cleaned up here) since the viewer process needs it to
    still exist after this function returns.
    """
    executable = _find_executable(viewer)
    mol3d = ensure_3d(mol, optimize=optimize)

    label = (name or "molecule").replace(" ", "_")
    fd, tmp_path_str = tempfile.mkstemp(prefix=f"chemexplorer_{label}_", suffix=".sdf")
    os.close(fd)
    tmp_path = Path(tmp_path_str)

    mol3d.SetProp("_Name", name or "molecule")
    writer = Chem.SDWriter(str(tmp_path))
    writer.write(mol3d)
    writer.close()

    _launch_detached(executable, tmp_path)
    return tmp_path


def launch_viewer_on_file(path: str | Path, *, viewer: str = "vmd") -> None:
    """Launch ``viewer`` directly on an existing structure file (the
    spec's own CLI example: ``chem view molecule.sdf --viewer vmd``),
    with no 3D-embedding step — the file is assumed to already be
    ready to view.
    """
    path = Path(path)
    if not path.exists():
        raise ViewerError(f"File not found: {path}")
    executable = _find_executable(viewer)
    _launch_detached(executable, path)


def _launch_detached(executable: str, path: Path) -> None:
    subprocess.Popen(
        [executable, str(path)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        start_new_session=True,
    )
