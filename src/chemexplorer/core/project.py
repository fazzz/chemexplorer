"""Project (session) persistence for the ChemExplorer CLI.

The CLI is designed as a pipeline of independent commands run as
separate processes (``chem import ...`` then later ``chem descriptor``,
``chem filter ...``, etc. — see spec section 16). For that to work,
the current :class:`~chemexplorer.core.molecule.MoleculeSet` and a
log of what produced it have to survive between invocations.

This module implements that as a hidden ``.chemexplorer/`` directory
in the current working directory:

- ``.chemexplorer/molecules.sdf`` — the current molecule set, with
  descriptors/tags/metadata round-tripped as SDF properties.
- ``.chemexplorer/log.json`` — an ordered list of commands that have
  been run against this project, for reproducibility (spec section
  15: input file, descriptor/fingerprint/cluster/UMAP/plot settings).

This is intentionally simple (SDF + JSON) rather than a real database;
``descriptors/database.py`` (a future module) can replace the storage
backend without changing the CLI-facing API in this module.
"""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from chemexplorer.core.io import ChemExplorerIOError, read_molecules, write_sdf
from chemexplorer.core.molecule import Molecule, MoleculeSet

PROJECT_DIRNAME = ".chemexplorer"
MOLECULES_FILENAME = "molecules.sdf"
LOG_FILENAME = "log.json"


class NoActiveProject(Exception):
    """Raised when a command needs an active project and none exists."""


class Project:
    """Handle to a ChemExplorer project rooted at ``root``."""

    def __init__(self, root: str | Path = ".") -> None:
        self.root = Path(root).resolve()
        self.dir = self.root / PROJECT_DIRNAME

    @property
    def molecules_path(self) -> Path:
        return self.dir / MOLECULES_FILENAME

    @property
    def log_path(self) -> Path:
        return self.dir / LOG_FILENAME

    def exists(self) -> bool:
        return self.molecules_path.exists()

    def init(self) -> None:
        self.dir.mkdir(parents=True, exist_ok=True)
        if not self.log_path.exists():
            self.log_path.write_text("[]")

    def load(self) -> MoleculeSet:
        if not self.exists():
            raise NoActiveProject(
                f"No ChemExplorer project found under {self.root}. "
                "Run 'chem import <file>' first."
            )
        return _read_sdf_full(self.molecules_path)

    def save(self, mset: MoleculeSet) -> None:
        self.init()
        write_sdf(mset, self.molecules_path)

    def log_command(self, command: str, params: dict[str, Any]) -> None:
        self.init()
        entries = json.loads(self.log_path.read_text())
        entries.append(
            {
                "command": command,
                "params": params,
                "timestamp": datetime.now(timezone.utc).isoformat(),
            }
        )
        self.log_path.write_text(json.dumps(entries, indent=2))

    def log(self) -> list[dict[str, Any]]:
        if not self.log_path.exists():
            return []
        return json.loads(self.log_path.read_text())


def _read_sdf_full(path: Path) -> MoleculeSet:
    """Read a project SDF, restoring id/descriptors/tags/metadata.

    Relies on the ``descriptor::``/``tag::`` property-name prefixes
    that :func:`chemexplorer.core.io.write_sdf` applies, so each
    Molecule's descriptors/tags/metadata come back in the right dict
    (not all flattened into metadata).
    """
    try:
        mset = read_molecules(path, fmt="sdf")
    except ChemExplorerIOError as exc:
        raise NoActiveProject(str(exc)) from exc
    return mset
