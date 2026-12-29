"""Public-API end-to-end workflow tests pairing with tests/test_installation.py."""

from pathlib import Path
import sys
import types

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from pharmacophore import Cliffs, Draw, PLI, Pharmacophore, SAR, View
from pharmacophore.pharmacophore import fix_bond_order

DATA_DIR = Path(__file__).resolve().parents[1] / "tutorials" / "data"
PDB_9AS5 = DATA_DIR / "pdb_structure" / "9AS5_nolig.pdb"
A1AFW_SDF = DATA_DIR / "pdb_structure" / "A1AFW.sdf"
AC_SDF = DATA_DIR / "vc-data" / "ac_docked.sdf"
AC_CSV = DATA_DIR / "vc-data" / "ac_sample.csv"

# Four docked 5-HT2A ligands spanning potent (pKi 9.7) to weak (pKi 6.5) cliffs.
SUBSET_INDICES = [0, 1, 18, 19]


def _embed_3d(smiles: str, seed: int = 42, name: str | None = None) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    assert AllChem.EmbedMolecule(mol, params) == 0
    mol = Chem.RemoveHs(mol)
    if name is not None:
        mol.SetProp("_Name", name)
    return mol


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


@pytest.fixture
def fake_marimo(monkeypatch: pytest.MonkeyPatch) -> list[dict]:
    """Local Marimo shim capturing mo.iframe(html, height) payloads."""
    captured: list[dict] = []
    mod = types.ModuleType("marimo")

    def _iframe(html: str, height=None) -> dict:
        payload = {"html": html, "height": height}
        captured.append(payload)
        return payload

    mod.iframe = _iframe
    monkeypatch.setitem(sys.modules, "marimo", mod)
    return captured


@pytest.fixture(scope="module")
def docked_subset() -> tuple[pd.DataFrame, list[Chem.Mol]]:
    df = pd.read_csv(AC_CSV).iloc[SUBSET_INDICES].reset_index(drop=True)
    all_mols = Pharmacophore().read_sdf(AC_SDF)
    return df, [all_mols[i] for i in SUBSET_INDICES]


@pytest.fixture(scope="module")
def pli_series(docked_subset: tuple[pd.DataFrame, list[Chem.Mol]]) -> PLI:
    return PLI(str(PDB_9AS5), docked_subset[1])


@pytest.fixture(scope="module")
def cliffs_series(docked_subset: tuple[pd.DataFrame, list[Chem.Mol]]) -> Cliffs:
    df, mols = docked_subset
    return Cliffs(df, mols=mols, protein_path=PDB_9AS5, align="mcs", spacing=1.0, type="marimo")


def test_pharmacophore_workflow_and_helpers(tmp_path: Path):
    pharm = Pharmacophore()
    docked_mols = pharm.read_sdf(AC_SDF)
    assert len(docked_mols) == 20
    assert all(m.GetNumConformers() > 0 for m in docked_mols)

    rdkit_feats = pharm.calc_pharm(docked_mols[0], features="rdkit")
    default_feats = pharm.calc_pharm(docked_mols[0], features="default")
    assert rdkit_feats and all(len(entry) == 5 for entry in rdkit_feats)
    assert default_feats and all(len(entry) == 5 for entry in default_feats)

    before = len(pharm.features_list)
    updated = pharm.add_feats(docked_mols[0], substruct="c1ccccc1", type="Aromatic")
    assert len(updated) > before

    # Strip bond orders on a 3D molecule and restore them while preserving coordinates.
    template_smi = "Oc1ccccc1"
    mol_3d = _embed_3d(template_smi)
    orig_coords = np.asarray(mol_3d.GetConformer().GetPositions(), dtype=float).copy()
    stripped = Chem.RWMol(mol_3d)
    for atom in stripped.GetAtoms():
        atom.SetIsAromatic(False)
    for bond in stripped.GetBonds():
        bond.SetBondType(Chem.BondType.SINGLE)
        bond.SetIsAromatic(False)

    fixed_sdf = tmp_path / "fixed.sdf"
    fixed = fix_bond_order(stripped.GetMol(), template_smi, savepath=fixed_sdf)
    assert any(bond.GetIsAromatic() for bond in fixed.GetBonds())
    assert np.allclose(fixed.GetConformer().GetPositions(), orig_coords)
    assert fixed_sdf.is_file() and fixed_sdf.stat().st_size > 0


def test_pymol_exports(
    tmp_path: Path,
    docked_subset: tuple[pd.DataFrame, list[Chem.Mol]],
    pli_series: PLI,
    cliffs_series: Cliffs,
):
    df, mols = docked_subset

    pharm = Pharmacophore()
    feats = pharm.calc_pharm(mols[0])
    pharm_txt = Path(pharm.output_features(feats, savepath=tmp_path / "pharm.pml")).read_text()
    assert "pseudoatom " in pharm_txt and "set_color " in pharm_txt and "show spheres" in pharm_txt

    sar = SAR(df, name_col="chembl_id")
    sar.highlight_cliffs()
    sar_txt = Path(sar.output_cliffs(mols[0], savepath=tmp_path / "sar_cliffs.pml")).read_text()
    assert "pseudoatom " in sar_txt and "hide nonbonded" in sar_txt

    pli_txt = Path(
        pli_series.output_pli(tmp_path / "pli.pml", mol=0, include_pharmacophore=True)
    ).read_text()
    assert "distance " in pli_txt and "pseudoatom " in pli_txt

    cliffs_txt = Path(
        cliffs_series.output_cliffs(tmp_path / "cliffs.pml", style="hybrid")
    ).read_text()
    assert "isosurface" in cliffs_txt and "isomesh" in cliffs_txt
    assert any(layer in cliffs_txt for layer in ("ElecPos", "ElecNeg", "HydroFav", "StericUnfav"))


def test_pli_multiligand_and_pharmacophore_indices(pli_series: PLI):
    df = pli_series.to_df()
    assert len(df) == len(SUBSET_INDICES)
    assert list(df.columns[:2]) == ["name", "smiles"] and df.shape[1] > 2
    assert not pli_series.pocket_summary().empty

    assert pli_series.draw(mol=0, style="structures", dpi=100, show=False) is not None
    assert pli_series.draw(mol=0, style="circles", dpi=100, show=False) is not None
    assert pli_series.draw(mol=0, style="teardrops", dpi=100, show=False) is not None
    assert pli_series.plot_barcode(dpi=100, show=False) is not None

    # Verify _to_pharmacophore() indices map to heavy atoms on a protonated ligand.
    pli_a1 = PLI(str(PDB_9AS5), str(A1AFW_SDF))
    assert pli_a1.ligand.GetNumAtoms() > pli_a1.ligand.GetNumHeavyAtoms()
    feats = pli_a1._to_pharmacophore()
    assert feats
    n_atoms = pli_a1.ligand.GetNumAtoms()
    assert all(
        atom_indices
        and all(0 <= i < n_atoms and pli_a1.ligand.GetAtomWithIdx(i).GetAtomicNum() > 1 for i in atom_indices)
        for _, atom_indices, *_ in feats
    )


def test_pli_draw_pose_workflow(tmp_path: Path, pli_series: PLI):
    # Single-ligand pose (by index and by name) renders cleanly and omits "(ref)".
    fig_one = pli_series.draw_pose(mols=0, dpi=100, show=False)
    assert fig_one is not None and len(fig_one.axes) == 1
    leg_one = fig_one.axes[0].get_legend()
    assert leg_one is not None
    one_labels = [t.get_text() for t in leg_one.get_texts()]
    assert pli_series.mol_names[0] in one_labels
    assert not any(lbl.endswith("(ref)") for lbl in one_labels)
    assert pli_series.draw_pose(mols=pli_series.mol_names[0], dpi=100, show=False) is not None

    # Multi-ligand pose overlay with pocket cartoon, custom colors, savefig, and PyMOL .pml export.
    out_png = tmp_path / "pose_overlay.png"
    out_pml = tmp_path / "pose_overlay.pml"
    fig = pli_series.draw_pose(
        mols=[0, 1, 2],
        ref=1,
        x_rot=35.0,
        y_rot=25.0,
        cartoon=True,
        cartoon_trans=0.8,
        ligand_colors=["#FF0000", "#00FF00", "#0000FF"],
        dpi=100,
        show=False,
        savefig=str(out_png),
        pml_output=out_pml,
    )
    assert fig is not None and len(fig.axes) == 1
    assert out_png.is_file() and out_png.stat().st_size > 0
    assert out_pml.is_file() and out_pml.stat().st_size > 0

    leg = fig.axes[0].get_legend()
    assert leg is not None
    assert any(t.get_text().endswith("(ref)") for t in leg.get_texts())
    # ref=1 (second item in mols) receives the second color (#00FF00) and appears first in legend.
    assert np.allclose(leg.get_lines()[0].get_color(), (0.0, 1.0, 0.0), atol=1e-3)

    pml_text = out_pml.read_text()
    assert "util.cnc" in pml_text and "distance " in pml_text and "set_view (" in pml_text
    assert "_pocket_cartoon" in pml_text and "set cartoon_transparency, 0.80," in pml_text


def test_cliffs_protein_pocket_workflow(cliffs_series: Cliffs):
    expected = {"ElecPos", "ElecNeg", "HydroFav", "StericUnfav", "ActiveHydrophobic", "ExploredShape"}
    consensus = cliffs_series.calc_fields(mode="consensus")
    per_mol = cliffs_series.calc_fields(mode="molecule", focus=0)
    assert expected.issubset(consensus.keys()) and expected.issubset(per_mol.keys())
    assert consensus["ElecPos"].shape == per_mol["ElecPos"].shape
    assert all(np.all(np.isfinite(arr)) for arr in consensus.values())
    assert max(float(consensus[k].max()) for k in ("ElecPos", "ElecNeg", "HydroFav", "StericUnfav")) > 0.5

    disp = cliffs_series.disparity_matrix()
    pocket = cliffs_series.pocket_summary()
    nov = cliffs_series.novelty_scores()
    assert len(disp) == 6
    assert not pocket.empty and "cliff_score" in pocket.columns
    assert len(nov) == len(SUBSET_INDICES)


def test_marimo_3d_viewers(
    fake_marimo: list[dict],
    docked_subset: tuple[pd.DataFrame, list[Chem.Mol]],
    pli_series: PLI,
    cliffs_series: Cliffs,
):
    df, mols = docked_subset
    sar = SAR(df, name_col="chembl_id", type="marimo")
    sar.highlight_cliffs()

    results = [
        View(type="marimo").view(mols[0]),
        sar.view_cliffs(mols, protein_path=str(PDB_9AS5)),
        pli_series.view(type="marimo"),
        cliffs_series.view_cliffs(mode="consensus"),
    ]
    assert len(fake_marimo) == 4 and results == fake_marimo
    for payload in fake_marimo:
        html = payload["html"]
        assert isinstance(html, str) and "3Dmol-min.js" in html and "createViewer" in html


def test_safety_invariants():
    raw_df = pd.DataFrame(
        {
            "name": ["a", "b", "c"],
            "smiles": ["Oc1ccccc1", "Nc1ccccc1", "Cc1ccccc1"],
            "activity": [1.0, 10.0, 100.0],
        }
    )
    snapshot = raw_df.copy(deep=True)

    sar_um = SAR(raw_df, units="uM")
    sar_um.calc_LiPE()
    sar_um.get_sali()
    assert raw_df.equals(snapshot)
    assert np.allclose(sar_um.data["pIC50"], [6.0, 5.0, 4.0])

    sar_pki = SAR(raw_df.assign(activity=[9.0, 7.5, 6.0]), units="pKi")
    assert np.allclose(sar_pki.data["pIC50"], [9.0, 7.5, 6.0])

    sar_pct = SAR(raw_df.assign(activity=[95.0, 55.0, 12.0]), units="%")
    assert "pIC50" not in sar_pct.data.columns and not sar_pct.get_sali().empty

    # Draw helpers must preserve 3D conformers on the caller's input molecule.
    mol_3d = _embed_3d("c1ccc2c(c1)[nH]cc2CCN", name="tryptamine")
    orig_coords = np.asarray(mol_3d.GetConformer().GetPositions(), dtype=float).copy()
    drawer = Draw()
    assert drawer.draw_pharm(mol_3d, show=False) is not None
    assert drawer.atom_number(mol_3d) is not None
    assert mol_3d.GetNumConformers() == 1 and mol_3d.GetConformer().Is3D()
    assert np.allclose(mol_3d.GetConformer().GetPositions(), orig_coords)


def test_invalid_inputs_raise_value_error(pli_series: PLI):
    mols = [_embed_3d("Oc1ccccc1", name="a"), _embed_3d("Nc1ccccc1", name="b")]
    for bad_act in (float("nan"), -5.0):
        bad_df = pd.DataFrame(
            {"name": ["a", "b"], "smiles": ["Oc1ccccc1", "Nc1ccccc1"], "activity": [10.0, bad_act]}
        )
        with pytest.raises(ValueError):
            SAR(bad_df, units="nM")
        with pytest.raises(ValueError):
            Cliffs(bad_df, mols=mols, units="nM", spacing=1.0)

    pharm = Pharmacophore()
    with pytest.raises(ValueError):
        pharm.calc_pharm(Chem.MolFromSmiles("Oc1ccccc1"))
    with pytest.raises(ValueError):
        pharm.calc_pharm(mols[0], features={"Bad": ["[invalid_smarts"]})
    with pytest.raises(ValueError):
        pharm.add_feats(mols[0], substruct="[invalid_smarts", type="Donor")

    with pytest.raises(ValueError):
        pli_series.draw(mol=0, style="invalid_style", show=False)
    with pytest.raises(ValueError):
        pli_series.draw_pose(mols=[], show=False)
    with pytest.raises(KeyError):
        pli_series.draw_pose(mols="unknown_ligand_name", show=False)
    with pytest.raises(ValueError):
        pli_series.draw_pose(mols=[0, 1], ref=2, show=False)
    with pytest.raises(ValueError):
        pli_series.draw_pose(mols=[0, 1], ligand_colors=["red"], show=False)
    with pytest.raises(ValueError):
        pli_series.draw_pose(mols=0, cartoon=True, cartoon_trans=1.5, show=False)
    with pytest.raises(ValueError):
        pli_series.draw_pose(mols=0, pml_output="   ", show=False)
    with pytest.raises(TypeError):
        pli_series.draw_pose(mols=0, cartoon="yes", show=False)
