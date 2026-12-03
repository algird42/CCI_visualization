"""Shared cell-type vocabulary for every dataset in the project (15 types + Unassigned).

The vocabulary is coarse on purpose: CCI circles stay readable, and types exist in every dataset,
including the 282-gene 10x Xenium panel. The fine original label is always kept next to it
(``celltype_fine``), so nothing is lost.
"""
from __future__ import annotations

import re

import pandas as pd

VOCAB = [
    "KC_basal",        # basal and cycling keratinocytes
    "KC_suprabasal",   # spinous, granular, inflammatory upper KC
    "KC_appendage",    # hair follicle, sebaceous gland, sweat gland epithelium
    "Melanocyte",
    "Fibroblast",
    "Endothelial",     # blood and lymphatic vessels
    "Pericyte_SMC",    # pericytes, vascular and other smooth muscle
    "Schwann_neural",
    "T_cell",          # CD4, CD8, Treg, TRM, gamma-delta
    "ILC_NK",
    "B_plasma",
    "DC",              # cDC1, cDC2, migratory DC, pDC, MoDC
    "LC",              # Langerhans cells
    "Mono_Mac",
    "Mast_cell",
    "Other",           # adipocytes, neutrophils, eosinophils, cartilage, Merkel cells ...
]
UNASSIGNED = "Unassigned"

COLORS = {
    "KC_basal": "#1f6f8b", "KC_suprabasal": "#5fa8c9", "KC_appendage": "#a6cee3",
    "Melanocyte": "#6a3d9a", "Fibroblast": "#b8860b", "Endothelial": "#d95f02",
    "Pericyte_SMC": "#f4a261", "Schwann_neural": "#8c6d31", "T_cell": "#c0392b",
    "ILC_NK": "#e78ac3", "B_plasma": "#7f3c8d", "DC": "#2ca02c", "LC": "#98df8a",
    "Mono_Mac": "#17becf", "Mast_cell": "#bcbd22", "Other": "#9e9e9e", "Unassigned": "#d9d9d9",
}

# Ordered (pattern, type) rules for Haniffa lvl5 labels; first match wins. Case-sensitive on purpose.
_HANIFFA_RULES: list[tuple[str, str]] = [
    (r"^KC_HF|^KC_Sebocyte|^Sweat gland", "KC_appendage"),
    (r"^KC1|^KCinflamm_basal$|^KC1-2_cycling$", "KC_basal"),
    (r"^KC[2-5]|^KCinflamm_int|^KC2/3_cycling$", "KC_suprabasal"),
    (r"^Melanocyte$", "Melanocyte"),
    (r"^F\d|^F2/3", "Fibroblast"),
    (r"^VE|^LE$", "Endothelial"),
    (r"^Pericyte|^Smooth muscle$", "Pericyte_SMC"),
    (r"Schwann|Mechanoreceptor", "Schwann_neural"),
    (r"^ILC|^NK$", "ILC_NK"),
    (r"^T$|^Th|^Tc|^Treg|^TRM|^Tnaive|^T_|^TR1$", "T_cell"),
    (r"^Bcell$|^Plasma cell$", "B_plasma"),
    (r"^LC$", "LC"),
    (r"DC", "DC"),
    (r"^Mac|^Monocyte$", "Mono_Mac"),
    (r"^Mast cell$", "Mast_cell"),
    (r"^Adipocyte$|^Neutrophil$|^Eosinophil$|^Cartilage$|^Merkel cell$|^Satellite cell$|^Skeletal muscle$",
     "Other"),
    (r"^beacon_ffpe$", UNASSIGNED),  # healthy FFPE sections left unannotated by the authors
]


def map_haniffa(lvl5: pd.Series, niche: pd.Series | None = None) -> pd.Series:
    """Map Haniffa ``lvl5_annotation`` to VOCAB. Generic ``KC`` is split by niche when given."""
    labels = lvl5.astype(str)
    lut = {lab: _match(lab) for lab in labels.unique()}
    out = labels.map(lut)
    generic = labels == "KC"
    if niche is not None:
        basal = niche.astype(str).str.contains("basal")
        out[generic & basal] = "KC_basal"
        out[generic & ~basal] = "KC_suprabasal"
    else:
        out[generic] = "KC_suprabasal"
    return pd.Categorical(out, categories=VOCAB + [UNASSIGNED])


def _match(label: str) -> str:
    if label == "KC":
        return "KC_suprabasal"
    for pat, typ in _HANIFFA_RULES:
        if re.search(pat, label):
            return typ
    return UNASSIGNED


def mapping_table(labels) -> pd.DataFrame:
    """Fine label -> shared type, for review (written to docs/celltype_mapping.tsv)."""
    labels = sorted(set(map(str, labels)))
    return pd.DataFrame({"fine_label": labels, "celltype": [_match(x) for x in labels]})
