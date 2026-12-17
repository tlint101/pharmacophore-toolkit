"""
Chemistry definitions, lookup tables, and color palettes for pharmacophore-toolkit.
"""

import os

import matplotlib.colors as mcolors
from rdkit.Chem import AllChem, RDConfig

__all__ = [
    # Pharmacophore features & palettes
    "feature_factory",
    "FEATURES",
    "INTERACTIVE_COLORS",
    "FEATURE_COLORS",
    # Protein & PLI chemistry tables
    "AMINO_ACID_ALIASES",
    "RESIDUE_PROPERTY_GROUPS",
    "STANDARD_AMINO_ACIDS",
    "HYDROPHOBIC_RESIDUES",
    "WATER_RESIDUES",
    "METAL_RESIDUES",
    "METAL_ATOMIC_NUMS",
    "BACKBONE_ATOMS",
    "PROTEIN_AROMATIC_RING_ATOMS",
    "PROTEIN_AROMATIC_RESIDUES",
    "PROTEIN_POS_ATOMS",
    "PROTEIN_NEG_ATOMS",
    # PLI geometry defaults & interaction ordering
    "DEFAULT_HBOND_H_DIST",
    "DEFAULT_HBOND_ACCEPTOR_ANGLE",
    "DEFAULT_HBOND_HEAVY_ANGLE",
    "DEFAULT_PLI_CUTOFFS",
    "PROLIG_INTERACTION_ORDER",
    "PROLIG_DEFAULT_INTERACTIONS",
    # PLI & PyMOL color palettes
    "PLI_COLORS",
    "PLI_RESIDUE_COLORS",
    "PLI_CIRCLE_COLORS",
    "PML_COLORS",
    "PROLIG_COLORS",
    # 3D activity-cliff field palettes
    "FIELD_HEX_COLORS",
    "FIELD_COLORS",
]


def _rgb(spec: str) -> tuple[float, float, float]:
    """Convert a CSS color name or hex string into a normalized (r, g, b) float tuple."""
    return mcolors.to_rgb(spec)


def _rgb_palette(mapping: dict[str, str]) -> dict[str, tuple[float, float, float]]:
    """Convert a ``{key: color_spec}`` dict into normalized RGB float tuples."""
    return {k: _rgb(v) for k, v in mapping.items()}


# =============================================================================
# Pharmacophore Features & Palettes
# =============================================================================

#: RDKit ``BaseFeatures.fdef`` chemical feature factory used when ``features='rdkit'``.
feature_factory = AllChem.BuildFeatureFactory(os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef"))

#: Default SMARTS definitions for the four in-house pharmacophore feature families.
FEATURES = {
    "Donor": [
        "[#7!H0&!$(N-[SX4](=O)(=O)[CX4](F)(F)F)]",  # nitrogen in rings or amines
        "[#8!H0&!$([OH][C,S,P]=O)]",                 # oxygen atom bonded to hydrogen
        "[#16!H0]",                                 # sulfur atom
    ],
    "Acceptor": [
        "[#7&!$([nX3])&!$([NX3]-*=[!#6])&!$([NX3]-[a])&!$([NX4])&!$([#7+])&!$(N=C([C,N])N)]",  # amines / non-aromatic ring N
        "[$([O])&!$([OX2]([#6])C=O)&!$(*(~a)~a)]",                                             # hydroxyl or ether
    ],
    "Aromatic": [
        "a1aaaaa1",                           # six-membered aromatic ring
        "a1aaaa1",                            # five-membered aromatic ring
        "[#6]:1:[#6]:[#6]:[#6]:[#7]:1",       # fused pyrrole ring
        "[#6]:1:[#6]:[#6]:[#6]:[#6]:[#7]:1",  # fused pyridine ring
    ],
    "Hydrophobe": [
        "a1aaaaa1",                           # six-membered aromatic ring
        "a1aaaa1",                            # five-membered aromatic ring
        "[#6]~1~[#6]~[#6]~[#6]~[#6]~[#6]~1",  # six-membered carbon ring
        "[#6]~1~[#6]~[#6]~[#6]~[#6]~1",       # five-membered carbon ring
        # methyl, methylene, methine, halogens
        "[$([CH3X4,CH2X3,CH1X2,F,Cl,Br,I])&!$(**[CH3X4,CH2X3,CH1X2,F,Cl,Br,I])]",
        # terminal methyl, methylene, methine clusters
        "[$(*([CH3X4,CH2X3,CH1X2,F,Cl,Br,I])[CH3X4,CH2X3,CH1X2,F,Cl,Br,I])&!$(*([CH3X4,CH2X3,CH1X2,F,Cl,Br,I])([CH3X4,CH2X3,CH1X2,F,Cl,Br,I])[CH3X4,CH2X3,CH1X2,F,Cl,Br,I])]([CH3X4,CH2X3,CH1X2,F,Cl,Br,I])[CH3X4,CH2X3,CH1X2,F,Cl,Br,I]",
        "[CH3]",                              # terminal methyl group
        "[CH2X3;!R]",                         # terminal methylene group not in a ring
    ],
}

#: CSS color names per pharmacophore family for interactive 3D rendering (py3Dmol).
INTERACTIVE_COLORS = {
    "Donor": "royalblue",
    "Acceptor": "orangered",
    "Aromatic": "goldenrod",
    "Hydrophobe": "seagreen",
    "LumpedHydrophobe": "seagreen",
    "PosIonizable": "deepskyblue",
    "NegIonizable": "mediumorchid",
    "ZnBinder": "slategray",
}

#: Normalized RGB tuples per pharmacophore family for 2D depictions and PyMOL (derived from ``INTERACTIVE_COLORS``).
FEATURE_COLORS = _rgb_palette(INTERACTIVE_COLORS)


# =============================================================================
# Protein & PLI Chemistry Tables
# =============================================================================

#: Protonation / force-field residue name aliases mapped to canonical 3-letter amino acid codes.
AMINO_ACID_ALIASES = {
    "HID": "HIS", "HIE": "HIS", "HIP": "HIS",
    "HSD": "HIS", "HSE": "HIS", "HSP": "HIS",
    "CYX": "CYS", "CYM": "CYS",
    "ASH": "ASP", "GLH": "GLU", "LYN": "LYS", "MSE": "MET",
}

#: Canonical 3-letter amino acid physicochemical groups for ``PLI.draw(style='circles')``.
RESIDUE_PROPERTY_GROUPS = {
    "ALA": "Hydrophobic", "VAL": "Hydrophobic", "LEU": "Hydrophobic",
    "ILE": "Hydrophobic", "MET": "Hydrophobic", "PHE": "Hydrophobic",
    "TRP": "Hydrophobic", "PRO": "Hydrophobic", "TYR": "Hydrophobic",
    "CYS": "Hydrophobic",
    "SER": "Polar",       "THR": "Polar",       "ASN": "Polar",
    "GLN": "Polar",       "HIS": "Polar",
    "LYS": "Charged_Pos", "ARG": "Charged_Pos",
    "ASP": "Charged_Neg", "GLU": "Charged_Neg",
    "GLY": "Glycine",
}

#: Standard amino acid 3-letter codes, including ``SEC``, ``PYL``, and protonation aliases.
STANDARD_AMINO_ACIDS = frozenset(RESIDUE_PROPERTY_GROUPS) | {"SEC", "PYL"} | frozenset(AMINO_ACID_ALIASES)

#: Canonical hydrophobic amino acid 3-letter codes (derived from ``RESIDUE_PROPERTY_GROUPS``).
HYDROPHOBIC_RESIDUES = frozenset(
    res for res, grp in RESIDUE_PROPERTY_GROUPS.items() if grp == "Hydrophobic"
)

#: Recognized PDB water residue names.
WATER_RESIDUES = frozenset({"HOH", "WAT", "SOL", "DOD", "H2O"})

#: Recognized PDB metal ion residue names.
METAL_RESIDUES = frozenset({"MG", "ZN", "MN", "FE", "CA", "CU", "CO", "NI", "NA", "K", "CD", "HG"})

#: Atomic numbers of recognized metal ions.
METAL_ATOMIC_NUMS = frozenset({11, 12, 19, 20, 25, 26, 27, 28, 29, 30, 48, 80})

#: Standard protein backbone PDB atom names.
BACKBONE_ATOMS = frozenset({"N", "CA", "C", "O", "OXT"})

#: Standard PDB aromatic ring atom names per aromatic residue (fallback when ring perception is partial).
PROTEIN_AROMATIC_RING_ATOMS = {
    "PHE": (("CG", "CD1", "CD2", "CE1", "CE2", "CZ"),),
    "TYR": (("CG", "CD1", "CD2", "CE1", "CE2", "CZ"),),
    "HIS": (("CG", "ND1", "CE1", "NE2", "CD2"),),
    "TRP": (
        ("CG", "CD1", "NE1", "CE2", "CD2"),
        ("CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3"),
    ),
}

#: Canonical aromatic protein residue codes (derived from ``PROTEIN_AROMATIC_RING_ATOMS``).
PROTEIN_AROMATIC_RESIDUES = frozenset(PROTEIN_AROMATIC_RING_ATOMS)

#: Positively charged protein side-chain PDB atom names.
PROTEIN_POS_ATOMS = {
    "LYS": frozenset({"NZ"}),
    "ARG": frozenset({"CZ", "NE", "NH1", "NH2"}),
}

#: Negatively charged protein side-chain PDB atom names.
PROTEIN_NEG_ATOMS = {
    "ASP": frozenset({"OD1", "OD2"}),
    "GLU": frozenset({"OE1", "OE2"}),
}


# =============================================================================
# PLI Detection Defaults & Interaction Ordering
# =============================================================================

#: Default maximum H...Acceptor distance in Ångströms for 3D H-bond detection.
DEFAULT_HBOND_H_DIST = 2.8

#: Default minimum H...Acceptor–Base (or Donor...Acceptor–Base) angle in degrees for 3D H-bond detection.
DEFAULT_HBOND_ACCEPTOR_ANGLE = 90.0

#: Default minimum Antecedent–Donor...Acceptor angle in degrees for unprotonated heavy-atom 3D H-bond fallback detection.
DEFAULT_HBOND_HEAVY_ANGLE = 90.0

#: Canonical default geometric cutoff parameters (Å and degrees) shared across all ``PLI`` detection engines.
DEFAULT_PLI_CUTOFFS: dict[str, float] = {
    "hbond_dist": 3.5,
    "hbond_angle": 120.0,
    "xbond_dist": 3.5,
    "xbond_donor_angle": 120.0,
    "xbond_acceptor_angle": 90.0,
    "hydrophobic_dist": 4.0,
    "ionic_dist": 5.0,
    "pi_stacking_dist": 5.5,
    "pi_face_dist": 4.4,
    "pi_face_angle": 30.0,
    "pi_edge_angle": 60.0,
    "cation_pi_dist": 6.0,
    "cation_pi_angle": 30.0,
    "metal_dist": 2.8,
    "vdw_tolerance": 0.0,
    "clash_dist": 2.2,
}

#: Canonical ordering of interaction types reported by ``PLI.to_df()`` and ``PLI.plot_barcode()``.
PROLIG_INTERACTION_ORDER = (
    "HBDonor", "HBAcceptor",
    "XBDonor", "XBAcceptor",
    "PiStacking", "FaceToFace", "EdgeToFace",
    "CationPi", "PiCation",
    "Cationic", "Anionic",
    "MetalDonor", "MetalAcceptor",
    "Hydrophobic", "VdWContact", "Clash",
)

#: Default interaction types enabled in ``PLI.to_df()`` and ``PLI.plot_barcode()``.
PROLIG_DEFAULT_INTERACTIONS = (
    "HBDonor", "HBAcceptor", "PiStacking", "Hydrophobic", "VdWContact",
)


# =============================================================================
# PLI & PyMOL Color Palettes
# =============================================================================

#: Default RGB color palette for ``PLI.draw(style='structures')``.
PLI_COLORS = _rgb_palette({
    "HBond": "forestgreen",          # unified default
    "HBond_Donor": "royalblue",      # when split_hbonds=True
    "HBond_Acceptor": "orangered",   # when split_hbonds=True
    "Hydrophobic": "#64748B",        # slate gray
    "Pi_Stacking": "goldenrod",
    "Cation_Pi": "goldenrod",
    "Ionic": "mediumorchid",
    "Metal": "slategray",
    "Clash": "crimson",
})

#: ``(fill_rgb, border_rgb)`` color pairs per residue property class for ``PLI.draw(style='circles')``.
PLI_RESIDUE_COLORS = {
    k: (_rgb(fill), _rgb(border))
    for k, (fill, border) in {
        "Hydrophobic": ("#D8F3DC", "#40916C"),
        "Polar":       ("#CFF5FE", "#0891B2"),
        "Charged_Pos": ("#E0E7FF", "#4338CA"),
        "Charged_Neg": ("#FFE4E6", "#E11D48"),
        "Glycine":     ("#F1F5F9", "#64748B"),
        "Water":       ("#ECFEFF", "#0E7490"),
        "Metal":       ("#FEF3C7", "#B45309"),
    }.items()
}

#: Default connector and hydrophobic spline RGB palette for ``PLI.draw(style='circles')``.
PLI_CIRCLE_COLORS = _rgb_palette({
    "HBond": "#C026D3",           # magenta-violet
    "HBond_Donor": "#2563EB",     # royal blue
    "HBond_Acceptor": "#EA580C",  # orange-red
    "Hydrophobic": "#40916C",     # forest green
    "Pi_Stacking": "#DAA520",     # goldenrod
    "Cation_Pi": "#B45309",       # dark amber
    "Ionic": "#9333EA",           # deep orchid
    "Metal": "slategray",         # metal coordination
    "Clash": "#DC143C",           # crimson
})

#: Default RGB color palette for PyMOL ``.pml`` protein–ligand interaction scripts.
PML_COLORS = {
    **PLI_COLORS,
    "HBond": _rgb("#00FF00"),        # PyMOL native green
    "Hydrophobic": _rgb("seagreen"),
}

#: Default RGB color palette for ``PLI.plot_barcode()`` interaction categories.
PROLIG_COLORS = _rgb_palette({
    "HBDonor": "#4169E1",       # royalblue
    "HBAcceptor": "#FF4500",    # orangered
    "XBDonor": "#0D9488",       # teal
    "XBAcceptor": "#06B6D4",    # cyan
    "PiStacking": "#DAA520",    # goldenrod
    "FaceToFace": "#DAA520",    # goldenrod
    "EdgeToFace": "#B45309",    # dark amber
    "CationPi": "#D97706",      # amber
    "PiCation": "#F59E0B",      # gold-orange
    "Cationic": "#00BFFF",      # deepskyblue
    "Anionic": "#BA55D3",       # mediumorchid
    "MetalDonor": "#4682B4",    # steelblue
    "MetalAcceptor": "#6366F1", # indigo
    "Hydrophobic": "#64748B",   # slate gray
    "VdWContact": "#CBD5E1",    # light cool gray
    "Clash": "#DC143C",         # crimson
})


# =============================================================================
# 3D Volumetric Activity-Cliff Field Palettes
# =============================================================================

#: Hex color strings for 3D volumetric activity-cliff field layers.
FIELD_HEX_COLORS = {
    "ElecPos": "#1D4ED8",             # royal blue
    "ElecNeg": "#C81E1E",             # crimson
    "HydroFav": "#009E73",            # emerald-teal
    "StericUnfav": "#F5D033",         # warm gold
    "ActivePos": "#1D4ED8",
    "ActiveNeg": "#C81E1E",
    "ActiveHydrophobic": "#009E73",
    "ExploredShape": "#D1D1D1",       # light gray
    "ExploredHydrophobic": "#009E73",
    "ExploredPos": "#1D4ED8",
    "ExploredNeg": "#C81E1E",
}

#: Normalized RGB tuples for 3D volumetric activity-cliff field layers (derived from ``FIELD_HEX_COLORS``).
FIELD_COLORS = _rgb_palette(FIELD_HEX_COLORS)
