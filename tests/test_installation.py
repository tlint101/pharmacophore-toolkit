from pathlib import Path
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem

from pharmacophore import Cliffs, Draw, PLI, Pharmacophore, SAR, View

DATA_DIR = Path(__file__).resolve().parents[1] / "tutorials" / "data"

MOLECULES = {
    "serotonin": "C1=CC2=C(C=C1O)C(=CN2)CCN",
    "psilocin": "CN(C)CCc1c[nH]c2cccc(O)c12",
    "mescaline": "O(c1cc(cc(OC)c1OC)CCN)C",
}


def _embed_molecules() -> tuple[list[str], list[Chem.Mol]]:
    names = list(MOLECULES.keys())
    mols = [Chem.AddHs(Chem.MolFromSmiles(smi)) for smi in MOLECULES.values()]
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    for mol in mols:
        AllChem.EmbedMolecule(mol, params)
    return names, [Chem.RemoveHs(mol) for mol in mols]


def test_pharmacophore():
    names, mols = _embed_molecules()
    pharm = Pharmacophore()
    df = pharm.to_df(mols, names)
    assert not df.empty
    assert list(df.columns) == names


def test_draw():
    _, mols = _embed_molecules()
    drawer = Draw()
    drawer.draw_pharm(mols[0])
    numbered = drawer.atom_number(Chem.Mol(mols[0]))
    sim_map = drawer.similarity_maps(mols[0], mols[1])
    viewer = View(type="jupyter")
    plt.close("all")
    assert numbered is not None
    assert sim_map is not None
    assert viewer.type == "jupyter"


def test_sar():
    df = pd.DataFrame(
        {
            "name": list(MOLECULES.keys()),
            "smiles": list(MOLECULES.values()),
            "activity": [12.0, 25.0, 180.0],
        }
    )
    sar = SAR(df)
    sar.calc_LiPE()
    sali_df = sar.get_sali()
    img = sar.highlight_cliffs()
    fig_wheel = sar.cliff_wheel(mol=0, show=False)
    plt.close("all")
    assert {"pIC50", "LiPE"}.issubset(sar.data.columns)
    assert not sali_df.empty
    assert sar.atom_difference is not None
    assert img is not None
    assert fig_wheel is not None


def test_pli():
    pli = PLI(str(DATA_DIR / "pdb_structure" / "7WC5_nolig.pdb"), str(DATA_DIR / "pdb_structure" / "91Q.sdf"))
    df = pli.to_df()
    df_bin = pli.to_df(count=False)
    fig_2d = pli.draw(show=False)
    fig_2d_circ = pli.draw(style="circles", show=False)
    fig_bar = pli.plot_barcode(show=False)
    plt.close("all")
    assert not df.empty
    assert list(df.columns[:2]) == ["name", "smiles"]
    assert set(df_bin.iloc[:, 2:].to_numpy().ravel().tolist()).issubset({0, 1})
    assert fig_2d is not None
    assert fig_2d_circ is not None
    assert fig_bar is not None


def test_cliffs():
    names, mols = _embed_molecules()
    df = pd.DataFrame(
        {
            "name": names,
            "smiles": list(MOLECULES.values()),
            "activity": [12.0, 25.0, 180.0],
        }
    )
    cliffs = Cliffs(df, mols=mols, align="o3a", spacing=1.0)
    fields = cliffs.calc_fields(mode="consensus")
    disp = cliffs.disparity_matrix()
    nov = cliffs.novelty_scores()
    assert {"ElecPos", "ElecNeg", "HydroFav", "StericUnfav", "ActiveHydrophobic", "ExploredShape"}.issubset(fields.keys())
    assert not disp.empty
    assert len(nov) == 3


if __name__ == "__main__":
    test_pharmacophore()
    test_draw()
    test_sar()
    test_pli()
    test_cliffs()
    print("All installation smoke tests passed.")
