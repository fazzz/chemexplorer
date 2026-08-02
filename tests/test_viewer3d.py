from unittest.mock import MagicMock

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemexplorer.viz import ViewerError, ensure_3d, launch_viewer, launch_viewer_on_file
from chemexplorer.viz.viewer3d import _find_executable


# ---------------------------------------------------------------------------
# ensure_3d
# ---------------------------------------------------------------------------


def test_ensure_3d_embeds_conformer_for_flat_molecule():
    mol = Chem.MolFromSmiles("CC(N)C(=O)O")  # only 2D/no conformer from SMILES
    mol3d = ensure_3d(mol)
    assert mol3d.GetNumConformers() > 0
    assert mol3d.GetConformer().Is3D()


def test_ensure_3d_leaves_existing_3d_conformer_alone():
    mol = Chem.MolFromSmiles("CCO")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=1)
    assert mol.GetConformer().Is3D()
    result = ensure_3d(mol)
    assert result is mol  # returned unchanged, no re-embedding


def test_ensure_3d_no_optimize_still_embeds():
    mol = Chem.MolFromSmiles("CCO")
    mol3d = ensure_3d(mol, optimize=False)
    assert mol3d.GetNumConformers() > 0
    assert mol3d.GetConformer().Is3D()


# ---------------------------------------------------------------------------
# Executable resolution
# ---------------------------------------------------------------------------


def test_unknown_viewer_raises():
    with pytest.raises(ViewerError):
        _find_executable("not_a_real_viewer")


def test_missing_executable_raises(monkeypatch):
    monkeypatch.setattr("shutil.which", lambda name: None)
    with pytest.raises(ViewerError):
        _find_executable("vmd")


def test_found_executable_returns_path(monkeypatch):
    monkeypatch.setattr("shutil.which", lambda name: f"/usr/bin/{name}")
    path = _find_executable("vmd")
    assert path == "/usr/bin/vmd"


# ---------------------------------------------------------------------------
# launch_viewer_on_file
# ---------------------------------------------------------------------------


def test_launch_viewer_on_file_missing_file_raises(monkeypatch, tmp_path):
    monkeypatch.setattr("shutil.which", lambda name: f"/usr/bin/{name}")
    with pytest.raises(ViewerError):
        launch_viewer_on_file(tmp_path / "does_not_exist.sdf", viewer="vmd")


def test_launch_viewer_on_file_calls_popen(monkeypatch, tmp_path):
    monkeypatch.setattr("shutil.which", lambda name: f"/usr/bin/{name}")
    mock_popen = MagicMock()
    monkeypatch.setattr("subprocess.Popen", mock_popen)

    existing = tmp_path / "structure.sdf"
    existing.write_text("dummy")
    launch_viewer_on_file(existing, viewer="pymol")

    mock_popen.assert_called_once()
    args = mock_popen.call_args[0][0]
    assert args == ["/usr/bin/pymol", str(existing)]


# ---------------------------------------------------------------------------
# launch_viewer (project molecule path: embeds 3D + writes scratch SDF)
# ---------------------------------------------------------------------------


def test_launch_viewer_writes_3d_scratch_file_and_calls_popen(monkeypatch):
    monkeypatch.setattr("shutil.which", lambda name: f"/usr/bin/{name}")
    mock_popen = MagicMock()
    monkeypatch.setattr("subprocess.Popen", mock_popen)

    mol = Chem.MolFromSmiles("CC(N)C(=O)O")
    tmp_path = launch_viewer(mol, viewer="vmd", name="alanine")

    try:
        assert tmp_path.exists()
        content = tmp_path.read_text()
        assert "alanine" in content
        # re-read it back and confirm it really has 3D coordinates
        reloaded = next(iter(Chem.SDMolSupplier(str(tmp_path))))
        assert reloaded is not None
        assert reloaded.GetConformer().Is3D()

        mock_popen.assert_called_once()
        args = mock_popen.call_args[0][0]
        assert args[0] == "/usr/bin/vmd"
        assert args[1] == str(tmp_path)
    finally:
        tmp_path.unlink(missing_ok=True)


def test_launch_viewer_missing_executable_raises(monkeypatch):
    monkeypatch.setattr("shutil.which", lambda name: None)
    mol = Chem.MolFromSmiles("CCO")
    with pytest.raises(ViewerError):
        launch_viewer(mol, viewer="vmd")
