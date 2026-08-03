import pytest

from chemexplorer.workflow import ReplayError, build_steps


def test_build_steps_import():
    entries = [{"command": "import", "params": {
        "input_files": ["lib.smi"], "format": None, "append": False,
        "smiles_column": "smiles", "name_column": "name", "id_column": None, "recursive": False,
    }}]
    steps = build_steps(entries)
    assert steps[0].argv == [
        "import", "lib.smi", "--smiles-column", "smiles", "--name-column", "name", "--replace",
    ]


def test_build_steps_import_multiple_paths_and_recursive():
    entries = [{"command": "import", "params": {
        "input_files": ["a.smi", "structures_dir"], "format": None, "append": False,
        "smiles_column": "smiles", "name_column": "name", "id_column": None, "recursive": True,
    }}]
    argv = build_steps(entries)[0].argv
    assert argv[:3] == ["import", "a.smi", "structures_dir"]
    assert "--recursive" in argv


def test_build_steps_import_backward_compat_single_input_file():
    # older logs used a singular 'input_file' key before multi-path import existed
    entries = [{"command": "import", "params": {
        "input_file": "lib.smi", "format": None, "append": False,
        "smiles_column": "smiles", "name_column": "name", "id_column": None,
    }}]
    argv = build_steps(entries)[0].argv
    assert argv[:2] == ["import", "lib.smi"]


def test_build_steps_import_append_and_format():
    entries = [{"command": "import", "params": {
        "input_files": ["more.csv"], "format": "csv", "append": True,
        "smiles_column": "smi", "name_column": "nm", "id_column": "id", "recursive": False,
    }}]
    steps = build_steps(entries)
    argv = steps[0].argv
    assert "--append" in argv
    assert "--replace" not in argv
    assert "--format" in argv and "csv" in argv
    assert "--id-column" in argv and "id" in argv


def test_build_steps_export():
    entries = [{"command": "export", "params": {"output_file": "out.csv", "format": "csv"}}]
    steps = build_steps(entries)
    assert steps[0].argv == ["export", "out.csv", "--format", "csv"]


def test_build_steps_standardize_defaults():
    entries = [{"command": "standardize", "params": {
        "no_desalt": False, "no_normalize": False, "no_reionize": False,
        "no_uncharge": False, "tautomer": False,
    }}]
    steps = build_steps(entries)
    assert steps[0].argv == ["standardize"]


def test_build_steps_standardize_all_flags():
    entries = [{"command": "standardize", "params": {
        "no_desalt": True, "no_normalize": True, "no_reionize": True,
        "no_uncharge": True, "tautomer": True,
    }}]
    argv = build_steps(entries)[0].argv
    assert set(argv) == {
        "standardize", "--no-desalt", "--no-normalize", "--no-reionize",
        "--no-uncharge", "--tautomer",
    }


def test_build_steps_descriptor_core():
    entries = [{"command": "descriptor", "params": {"only": None, "core": True, "no_overwrite": False}}]
    steps = build_steps(entries)
    assert steps[0].argv == ["descriptor", "--core"]


def test_build_steps_descriptor_only():
    entries = [{"command": "descriptor", "params": {"only": "MW,LogP", "core": False, "no_overwrite": True}}]
    steps = build_steps(entries)
    argv = steps[0].argv
    assert "--only" in argv and "MW,LogP" in argv
    assert "--no-overwrite" in argv


def test_build_steps_fingerprint():
    entries = [{"command": "fingerprint", "params": {
        "type": "morgan", "radius": 2, "n_bits": 2048, "key": "Morgan_r2_2048",
    }}]
    steps = build_steps(entries)
    assert steps[0].argv == [
        "fingerprint", "--type", "morgan", "--radius", "2", "--bits", "2048",
        "--key", "Morgan_r2_2048",
    ]


def test_build_steps_filter_with_multi_options():
    entries = [{"command": "filter", "params": {
        "ids": [], "name": None, "smiles": None,
        "smarts": ["c1ccccc1"], "descriptor": ["MW<500", "LogP<5"],
        "tag": ["chirality=L"], "metadata": [],
        "similar_to": None, "fp_key": None, "threshold": 0.7, "metric": "tanimoto",
    }}]
    steps = build_steps(entries)
    argv = steps[0].argv
    assert argv.count("--smarts") == 1
    assert argv.count("--descriptor") == 2
    assert "chirality=L" in argv


def test_build_steps_filter_similarity():
    entries = [{"command": "filter", "params": {
        "ids": [], "name": None, "smiles": None, "smarts": [], "descriptor": [],
        "tag": [], "metadata": [], "similar_to": "CCO", "fp_key": "Morgan_r2_2048",
        "threshold": 0.8, "metric": "dice",
    }}]
    steps = build_steps(entries)
    argv = steps[0].argv
    assert "--similar-to" in argv and "CCO" in argv
    assert "--fp-key" in argv and "Morgan_r2_2048" in argv
    assert "--metric" in argv and "dice" in argv


def test_build_steps_cluster_n_clusters_vs_cutoff():
    entries_cutoff = [{"command": "cluster", "params": {
        "method": "butina", "fp_key": "Morgan_r2_2048", "cutoff": 0.4, "n_clusters": None,
        "linkage": "average", "min_cluster_size": 5, "metric": "tanimoto",
    }}]
    argv = build_steps(entries_cutoff)[0].argv
    assert "--cutoff" in argv and "0.4" in argv
    assert "--n-clusters" not in argv

    entries_nclusters = [{"command": "cluster", "params": {
        "method": "hierarchical", "fp_key": "Morgan_r2_2048", "cutoff": 0.4, "n_clusters": 3,
        "linkage": "average", "min_cluster_size": 5, "metric": "tanimoto",
    }}]
    argv2 = build_steps(entries_nclusters)[0].argv
    assert "--n-clusters" in argv2 and "3" in argv2


def test_build_steps_diversity_maxmin():
    entries = [{"command": "diversity", "params": {
        "method": "maxmin", "fp_key": "Morgan_r2_2048", "n_picks": 50, "radius": None,
        "metric": "tanimoto", "seed": 42,
    }}]
    argv = build_steps(entries)[0].argv
    assert argv[:2] == ["diversity", "--method"]
    assert "--n" in argv and "50" in argv
    assert "--radius" not in argv


def test_build_steps_diversity_sphere_exclusion():
    entries = [{"command": "diversity", "params": {
        "method": "sphere-exclusion", "fp_key": "Morgan_r2_2048", "n_picks": None, "radius": 0.4,
        "metric": "dice", "seed": 42,
    }}]
    argv = build_steps(entries)[0].argv
    assert "--radius" in argv and "0.4" in argv
    assert "--n" not in argv
    assert "--metric" in argv and "dice" in argv


def test_build_steps_embed():
    entries = [{"command": "embed", "params": {
        "method": "pca", "fp_key": "Morgan_r2_2048", "descriptors": None,
        "perplexity": 30.0, "n_neighbors": 15, "min_dist": 0.1,
        "random_state": 42, "output": "space.csv",
    }}]
    steps = build_steps(entries)
    argv = steps[0].argv
    assert "--fp-key" in argv and "Morgan_r2_2048" in argv
    assert "--output" in argv and "space.csv" in argv


def test_build_steps_plot():
    entries = [{"command": "plot", "params": {
        "output_file": "space.png", "label": "name", "show_representatives": False,
        "representative_style": "leader",
        "image_size": 120, "width": 10.0, "height": 8.0, "dpi": 150, "title": "My plot",
        "data_output": "space_data.csv",
    }}]
    steps = build_steps(entries)
    argv = steps[0].argv
    assert argv[:2] == ["plot", "space.png"]
    assert "--no-representatives" in argv
    assert "--representative-style" in argv and "leader" in argv
    assert "--title" in argv and "My plot" in argv
    assert "--data-output" in argv and "space_data.csv" in argv


def test_build_steps_draw_single():
    entries = [{"command": "draw single", "params": {
        "ref": "benzene", "output_file": "mol.png", "size": 400,
    }}]
    steps = build_steps(entries)
    assert steps[0].argv == ["draw", "single", "benzene", "mol.png", "--size", "400"]


def test_build_steps_draw_grid():
    entries = [{"command": "draw grid", "params": {
        "ids": "id1,id2", "legend": "name", "cols": 4, "cell_size": 200,
        "max_mols": 100, "output_file": "grid.png",
    }}]
    steps = build_steps(entries)
    argv = steps[0].argv
    assert argv[:2] == ["draw", "grid"]
    assert "--ids" in argv and "id1,id2" in argv


def test_build_steps_draw_representatives():
    entries = [{"command": "draw representatives", "params": {
        "legend": "cluster_id", "cols": 4, "cell_size": 200, "output_file": "reps.png",
    }}]
    steps = build_steps(entries)
    assert steps[0].argv[:2] == ["draw", "representatives"]


def test_build_steps_scaffold():
    entries = [{"command": "scaffold", "params": {"generic": False}}]
    steps = build_steps(entries)
    assert steps[0].argv == ["scaffold"]

    entries_generic = [{"command": "scaffold", "params": {"generic": True}}]
    steps_generic = build_steps(entries_generic)
    assert steps_generic[0].argv == ["scaffold", "--generic"]


def test_build_steps_draw_scaffolds():
    entries = [{"command": "draw scaffolds", "params": {
        "generic": True, "top_n": 10, "cols": 5, "cell_size": 150, "output_file": "scaffolds.png",
    }}]
    argv = build_steps(entries)[0].argv
    assert argv[:3] == ["draw", "scaffolds", "scaffolds.png"]
    assert "--top" in argv and "10" in argv
    assert "--generic" in argv


def test_build_steps_unknown_command_raises():
    entries = [{"command": "not_a_real_command", "params": {}}]
    with pytest.raises(ReplayError):
        build_steps(entries)


def test_build_steps_preserves_order():
    entries = [
        {"command": "import", "params": {
            "input_file": "a.smi", "format": None, "append": False,
            "smiles_column": "smiles", "name_column": "name", "id_column": None,
        }},
        {"command": "descriptor", "params": {"only": None, "core": True, "no_overwrite": False}},
        {"command": "export", "params": {"output_file": "out.csv", "format": "csv"}},
    ]
    steps = build_steps(entries)
    assert [s.command for s in steps] == ["import", "descriptor", "export"]
