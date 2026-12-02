"""Tests for pharmacophore.cliffs (Cliffs), SAR upgrades, and PLI clash detection."""

from pathlib import Path
import sys
import types

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem

from pharmacophore import Cliffs, PLI, SAR
from pharmacophore.cliffs import decode_grid_compact, encode_grid_compact, grid_to_opendx

DATA_DIR = Path(__file__).resolve().parents[1] / "tutorials" / "data"


def _make_aligned_series() -> tuple[pd.DataFrame, list[Chem.Mol]]:
    """Build a small 4-compound aligned phenethylamine cliff series."""
    records = [
        ("NB_2OH_3OMe", "COc1cc(CCNCc2cccc(OC)c2O)c(OC)cc1Br", 0.1995, 9.70),
        ("NB_3OMe", "COc1cccc(CNCCc2cc(OC)c(Br)cc2OC)c1", 0.4365, 9.36),
        ("NB_23diOMe", "COc1cc(CCNCc2cccc(OC)c2OC)c(OC)cc1Br", 3.09, 8.51),
        ("NB_26diOMe", "COc1cc(CCNCc2c(OC)cccc2OC)c(OC)cc1Br", 316.23, 6.50),
    ]
    df = pd.DataFrame(records, columns=["chembl_id", "smiles", "activity", "pKi"])
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    mols = []
    for name, smi, _, _ in records:
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        AllChem.EmbedMolecule(m, params)
        AllChem.MMFFOptimizeMolecule(m)
        m.SetProp("_Name", name)
        mols.append(m)
    return df, mols


def _make_pocket_aligned_series() -> tuple[pd.DataFrame, list[Chem.Mol]]:
    """Embed 4 phenethylamine analogs constrained onto mescaline (A1AFW.sdf) inside 9AS5_nolig.pdb."""
    df, _ = _make_aligned_series()
    template = next(m for m in Chem.SDMolSupplier(str(DATA_DIR / "pdb_structure" / "A1AFW.sdf"), removeHs=False) if m is not None)
    core = Chem.MolFromSmarts("c1ccc(CCN)cc1")
    core_match = template.GetSubstructMatch(core)
    assert core_match, "Template mescaline core not matched"
    # Extract phenethylamine core submol with 3D coordinates from A1AFW
    rw = Chem.RWMol(template)
    keep = set(core_match)
    for idx in sorted(range(template.GetNumAtoms()), reverse=True):
        if idx not in keep:
            rw.RemoveAtom(idx)
    core_3d = rw.GetMol()
    Chem.SanitizeMol(core_3d)

    mols = []
    for _, row in df.iterrows():
        m = Chem.AddHs(Chem.MolFromSmiles(row["smiles"]))
        AllChem.ConstrainedEmbed(m, core_3d, randomseed=42)
        m.SetProp("_Name", row["chembl_id"])
        mols.append(m)
    return df, mols


def test_sar_sali_ordering_and_extended_units(tmp_path):
    # Lower potency first, higher potency second -> mol_1 must be higher potency
    df = pd.DataFrame(
        {
            "chembl_id": ["Weak", "Strong", "Mid"],
            "smiles": [
                "COc1cc(CCNCc2c(OC)cccc2OC)c(OC)cc1Br",
                "COc1cc(CCNCc2cccc(OC)c2O)c(OC)cc1Br",
                "COc1cc(CCNCc2cccc(OC)c2OC)c(OC)cc1Br",
            ],
            "activity": [316.23, 0.1995, 3.09],
        }
    )
    sar = SAR(df.copy(), units="nM")
    sali = sar.get_sali()
    assert not sali.empty
    assert {"pIC50_1", "pIC50_2"}.issubset(sali.columns)
    assert (sali["pIC50_1"] >= sali["pIC50_2"]).all()
    assert sali["SALI"].is_monotonic_decreasing
    assert list(sali.index) == list(range(len(sali)))
    strong_weak = sali[(sali["mol_1"] == "Strong") & (sali["mol_2"] == "Weak")]
    assert len(strong_weak) == 1

    # Custom assay='ki' produces pKi_1 / pKi_2 and flows straight into cliff_wheel()
    sali_ki = sar.get_sali(assay="ki")
    assert {"pKi_1", "pKi_2"}.issubset(sali_ki.columns)
    assert (sali_ki["pKi_1"] >= sali_ki["pKi_2"]).all()
    fig_ki_cached = sar.cliff_wheel(mol="Strong", top_n=2, show=False)
    assert any(r"\mathbfit{K}_{\mathbfit{i}}" in t.get_text() for t in fig_ki_cached.axes[0].texts)
    plt.close(fig_ki_cached)

    # Passing explicit sali_df (with pIC50_1/pIC50_2) renders pIC50 directly without recomputing
    wheel_png = tmp_path / "wheel.png"
    fig = sar.cliff_wheel(mol="Strong", sali_df=sali, top_n=2, savefig=wheel_png, show=False)
    assert fig.axes[0].get_title() == "Activity Cliff"
    center_texts = [t.get_text() for t in fig.axes[0].texts]
    assert any("pIC" in txt and "50" in txt for txt in center_texts)
    assert any("Δ = Change in" in txt and "S = Similarity Score" in txt for txt in center_texts)
    plt.close(fig)
    assert wheel_png.is_file() and wheel_png.stat().st_size > 1000

    wheel_svg = tmp_path / "wheel.svg"
    fig_svg = sar.cliff_wheel(mol="Strong", sali_df=sali, top_n=2, savefig=wheel_svg, show=False)
    plt.close(fig_svg)
    assert wheel_svg.is_file() and "<svg" in wheel_svg.read_text()

    # Extended units: pKi and %
    df_pki = pd.DataFrame(
        {
            "chembl_id": ["Weak", "Strong"],
            "smiles": ["CCO", "CCCO"],
            "pKi": [6.5, 9.7],
        }
    )
    sar_pki = SAR(df_pki.copy(), act_col="pKi", units="pKi")
    assert np.allclose(sar_pki.data["pIC50"].to_numpy(), [6.5, 9.7])

    df_pct = pd.DataFrame(
        {
            "name": ["Low", "High"],
            "smiles": ["CCO", "CCCO"],
            "inh": [0, 95],
        }
    )
    sar_pct = SAR(df_pct.copy(), act_col="inh", units="%")
    assert np.allclose(sar_pct.data["pIC50"].to_numpy(), [0.0, 95.0])

    # Auto-detect stylized pKi from units='pKi' when cliff_wheel() calls get_sali() lazily
    fig_pki = sar_pki.cliff_wheel(mol="Strong", top_n=1, show=False)
    assert any(r"\mathbfit{K}_{\mathbfit{i}}" in t.get_text() for t in fig_pki.axes[0].texts)
    plt.close(fig_pki)

    fig_custom = sar.cliff_wheel(
        mol="Strong",
        top_n=2,
        title="5-HT2A Cliffs",
        gain_color="#14B8A6",
        loss_color="#EA580C",
        show=False,
    )
    assert fig_custom.axes[0].get_title() == "5-HT2A Cliffs"
    plt.close(fig_custom)

    fig_notitle = sar.cliff_wheel(mol="Strong", top_n=2, title=None, show=False)
    assert fig_notitle.axes[0].get_title() == ""
    plt.close(fig_notitle)


def test_grid_codec_and_opendx_roundtrip():
    rng = np.random.default_rng(7)
    arr = rng.uniform(0.0, 1.5, size=(7, 8, 9))
    enc = encode_grid_compact(arr)
    dec = decode_grid_compact(enc)
    assert dec.shape == arr.shape
    assert np.max(np.abs(dec - arr)) < 1e-4

    dx = grid_to_opendx(arr, np.array([-1.0, 2.0, 3.0]), 0.5, label="ElecPos")
    assert "object 1 class gridpositions counts 7 8 9" in dx
    assert "items 504 data follows" in dx


def test_cliffs_fields_disparity_novelty_and_modes(tmp_path):
    df, mols = _make_aligned_series()
    cliffs = Cliffs(df, mols=mols, align="mcs", spacing=0.9)

    disp = cliffs.disparity_matrix(similarity="hybrid")
    assert len(disp) == 6
    assert (disp["activity_1"] >= disp["activity_2"]).all()
    assert disp["disparity"].is_monotonic_decreasing

    fields_consensus = cliffs.calc_fields(mode="consensus")
    for key in ("ElecPos", "ElecNeg", "HydroFav", "StericUnfav", "ActivePos", "ActiveNeg", "ActiveHydrophobic", "ExploredShape"):
        assert key in fields_consensus
        assert fields_consensus[key].shape == cliffs.grid_shape
        assert float(fields_consensus[key].max()) > 0.0
    # Signed net accumulation guarantees zero overlap between opposing fields
    assert float(((fields_consensus["ElecPos"] > 0.0) & (fields_consensus["ElecNeg"] > 0.0)).sum()) == 0.0
    assert float(((fields_consensus["HydroFav"] > 0.0) & (fields_consensus["StericUnfav"] > 0.0)).sum()) == 0.0

    # Dynamic per-molecule sizing: extreme cliff compound vs intermediate compound
    fields_extreme = cliffs.calc_fields(focus="NB_26diOMe", mode="molecule")
    fields_mid = cliffs.calc_fields(focus="NB_23diOMe", mode="molecule")
    assert float(fields_extreme["StericUnfav"].sum()) != float(fields_mid["StericUnfav"].sum())

    nov = cliffs.novelty_scores()
    assert len(nov) == 4
    assert (nov["overall_novelty"] >= 0.0).all()
    assert not hasattr(cliffs, "cliff_wheel")

    # Marimo HTML builder
    html = cliffs._build_marimo_html(
        init_idx=0,
        init_mode="consensus",
        init_layers=["ElecPos", "ElecNeg", "HydroFav", "StericUnfav"],
        init_isolevel=0.35,
        init_opacity=0.6,
        window=(600, 480),
        prefix="test",
        hex_map={"ElecPos": "#1D4ED8", "ElecNeg": "#C81E1E", "HydroFav": "#009E73", "StericUnfav": "#F5D033",
                 "ActivePos": "#1D4ED8", "ActiveNeg": "#C81E1E", "ActiveHydrophobic": "#009E73",
                 "ExploredShape": "#D1D1D1", "ExploredHydrophobic": "#009E73"},
        field_kwargs={},
    )
    assert "addVolumetricData" in html
    assert "3Dmol-min.js" in html
    assert '<option value="consensus">Consensus</option>' in html
    assert "Active Fields" in html
    assert "Active Consensus" not in html
    assert "Series Consensus" not in html
    assert "smoothness: 1" in html
    assert "smoothness: 4" not in html
    import inspect
    assert inspect.signature(Cliffs.view_cliffs).parameters["mode"].default == "consensus"
    assert inspect.signature(Cliffs.calc_fields).parameters["mode"].default == "consensus"
    assert inspect.signature(Cliffs.pocket_summary).parameters["mode"].default == "consensus"
    assert "include_active" in inspect.signature(Cliffs.output_cliffs).parameters
    assert "include_consensus" not in inspect.signature(Cliffs.output_cliffs).parameters


def test_cliffs_pymol_pml_export_and_embedded_decoder(tmp_path):
    df, mols = _make_aligned_series()
    cliffs = Cliffs(df, mols=mols, align="mcs", spacing=1.0)

    pml_path = tmp_path / "consensus_fields.pml"
    out = cliffs.output_cliffs(
        savepath=pml_path,
        include_active=True,
        include_explored=True,
        embed_ligand=True,
        export_dx=True,
    )
    assert out == str(pml_path)
    assert pml_path.is_file()
    assert (tmp_path / "consensus_fields_ElecPos.dx").is_file()

    # Execute the embedded python...python end block with a mock pymol module
    text = pml_path.read_text()
    start = text.index("\npython\n") + len("\npython\n")
    end = text.index("\npython end\n")
    py_block = text[start:end]

    loaded_maps: list[tuple[str, str]] = []
    created_surfs: list[tuple[str, str, float]] = []
    created_meshes: list[tuple[str, str, float]] = []
    created_groups: list[tuple[str, str]] = []
    disabled_objs: list[str] = []
    loaded_mols: list[str] = []

    mock_cmd = types.SimpleNamespace(
        load=lambda path, name, format=None, quiet=1: loaded_maps.append((name, Path(path).read_text()[:60])),
        isosurface=lambda surf, mname, lvl: created_surfs.append((surf, mname, lvl)),
        isomesh=lambda mesh, mname, lvl: created_meshes.append((mesh, mname, lvl)),
        set_color=lambda name, rgb: None,
        color=lambda cname, obj: None,
        set=lambda key, val, obj=None: None,
        disable=lambda name: disabled_objs.append(name),
        group=lambda gname, members: created_groups.append((gname, members)),
        read_molstr=lambda mstr, name: loaded_mols.append(name),
        show=lambda rep, obj: None,
        hide=lambda rep, sel: None,
    )
    mock_util = types.SimpleNamespace(cbag=lambda obj: None)
    mock_pymol = types.ModuleType("pymol")
    mock_pymol.cmd = mock_cmd
    mock_pymol.util = mock_util

    prev_pymol = sys.modules.get("pymol")
    sys.modules["pymol"] = mock_pymol
    try:
        exec(compile(py_block, str(pml_path), "exec"), {})
    finally:
        if prev_pymol is None:
            sys.modules.pop("pymol", None)
        else:
            sys.modules["pymol"] = prev_pymol

    assert len(loaded_maps) >= 4
    assert all("object 1 class gridpositions counts" in hdr for _, hdr in loaded_maps)
    assert len(created_surfs) == len(loaded_maps)
    assert any("CliffFields" in g for g, _ in created_groups)
    assert "Consensus_ActiveFields" in disabled_objs
    assert "Consensus_RegionsExplored" in disabled_objs
    assert loaded_mols == ["Consensus_ligand"]

    # Mesh style export check
    mesh_pml = tmp_path / "mesh_fields.pml"
    cliffs.output_cliffs(savepath=mesh_pml, style="mesh")
    assert "_cmd.isomesh(" in mesh_pml.read_text()

    # Multi-molecule batch export into a directory
    batch_dir = tmp_path / "batch_pml"
    paths = cliffs.output_cliffs(savepath=batch_dir, mol=["NB_2OH_3OMe", "NB_26diOMe"])
    assert isinstance(paths, list) and len(paths) == 2
    assert all(Path(p).is_file() for p in paths)


def test_cliffs_protein_pocket_integration_and_pli_clashes(tmp_path):
    df, mols = _make_pocket_aligned_series()
    pdb_path = str(DATA_DIR / "pdb_structure" / "9AS5_nolig.pdb")

    # Verify PLI Clash support in to_df()
    pli = PLI(pdb_path, mols, add_hs=False)
    df_pli = pli.to_df(interactions=["HBDonor", "HBAcceptor", "Hydrophobic", "Clash"], drop_empty=False)
    assert len(df_pli) == len(mols)
    assert any(c.startswith("Clash_") for c in df_pli.columns)

    # Verify standalone Cliffs with protein_path (separate from SAR)
    assert not hasattr(SAR, "to_cliffs")
    cliffs = Cliffs(df.copy(), mols=mols, units="nM", protein_path=pdb_path, spacing=1.0)
    ps = cliffs.pocket_summary()
    assert not ps.empty
    assert {"residue", "dominant_field", "elec_pos_score", "elec_neg_score", "hydro_fav_score", "steric_unfav_score", "cliff_score"}.issubset(
        ps.columns
    )

    # Default export leaves session background & protein styles untouched (fields only)
    fields_only_pml = tmp_path / "fields_only.pml"
    cliffs.output_cliffs(savepath=fields_only_pml, mol="NB_26diOMe")
    fields_only_text = fields_only_pml.read_text()
    assert "bg_color" not in fields_only_text
    assert "cartoon_transparency" not in fields_only_text
    assert "polymer.protein" not in fields_only_text

    # Explicit pocket_repr='lines' still adds optional pocket selection
    pml_out = tmp_path / "pocket_fields.pml"
    cliffs.output_cliffs(savepath=pml_out, mol="NB_26diOMe", pocket_repr="lines")
    content = pml_out.read_text()
    assert "polymer.protein and" in content
    assert "cliff_pocket" in content

    # Marimo HTML includes Protein toggle when protein_path is provided
    html_prot = cliffs._build_marimo_html(
        init_idx=0,
        init_mode="consensus",
        init_layers=["ElecPos", "ElecNeg", "HydroFav", "StericUnfav"],
        init_isolevel=0.50,
        init_opacity=0.60,
        window=(600, 480),
        prefix="prot",
        hex_map={"ElecPos": "#1D4ED8", "ElecNeg": "#C81E1E", "HydroFav": "#009E73", "StericUnfav": "#F5D033"},
        field_kwargs={},
    )
    assert 'id="cbProt"' in html_prot


def test_cliffs_mol_matching_canonical_smiles_before_row_order():
    import warnings

    df, mols = _make_aligned_series()

    # 1. Shuffled 3D mols with unrelated _Name headers must align by canonical SMILES (not row order)
    shuffled_idx = [3, 1, 0, 2]
    shuffled_mols = []
    for k, i in enumerate(shuffled_idx):
        mc = Chem.Mol(mols[i])
        mc.SetProp("_Name", f"dock_pose_{k}")
        shuffled_mols.append(mc)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        cliffs = Cliffs(df.copy(), mols=shuffled_mols, align="mcs", spacing=1.0)
    assert not [w for w in caught if issubclass(w.category, RuntimeWarning)]
    for row_smi, matched_mol in zip(df["smiles"].tolist(), cliffs.mols):
        expected_can = Chem.MolToSmiles(Chem.MolFromSmiles(row_smi), canonical=True)
        got_can = Chem.MolToSmiles(Chem.RemoveHs(Chem.Mol(matched_mol)), canonical=True)
        assert got_can == expected_can

    # 2. Shuffled chiral 3D mols vs flat (non-isomeric) CSV SMILES must match via non-isomeric fallback
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    chiral_records = [
        ("Mol_A", "CC(O)c1ccccc1", "C[C@H](O)c1ccccc1", 10.0),
        ("Mol_B", "CC(O)c1ccc(F)cc1", "C[C@@H](O)c1ccc(F)cc1", 100.0),
    ]
    df_flat = pd.DataFrame(
        [(nm, flat_s, act) for nm, flat_s, _, act in chiral_records],
        columns=["name", "smiles", "activity"],
    )
    chiral_mols = []
    for k, (_, _, iso_s, _) in enumerate(reversed(chiral_records)):
        m = Chem.AddHs(Chem.MolFromSmiles(iso_s))
        AllChem.EmbedMolecule(m, params)
        m.SetProp("_Name", f"pose_{k}")
        chiral_mols.append(m)

    with warnings.catch_warnings(record=True) as caught_flat:
        warnings.simplefilter("always")
        cliffs_flat = Cliffs(df_flat, mols=chiral_mols, align="o3a", spacing=1.0)
    assert not [w for w in caught_flat if issubclass(w.category, RuntimeWarning)]
    for row_smi, matched_mol in zip(df_flat["smiles"].tolist(), cliffs_flat.mols):
        expected_flat = Chem.MolToSmiles(Chem.MolFromSmiles(row_smi), canonical=True, isomericSmiles=False)
        got_flat = Chem.MolToSmiles(Chem.RemoveHs(Chem.Mol(matched_mol)), canonical=True, isomericSmiles=False)
        assert got_flat == expected_flat

    # 3. Unmatched _Name + unmatched SMILES with same count warns before falling back to row order
    df_bad_smi = df_flat.copy()
    df_bad_smi["smiles"] = ["CCO", "CCCO"]
    with warnings.catch_warnings(record=True) as caught_warn:
        warnings.simplefilter("always")
        Cliffs(df_bad_smi, mols=chiral_mols, align="o3a", spacing=1.0)
    assert any(
        issubclass(w.category, RuntimeWarning) and "row-order matching" in str(w.message)
        for w in caught_warn
    )
