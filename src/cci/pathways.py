"""Coarse signalling-pathway label for a ligand, for colouring and filtering arcs in the CCI circle.

Rule-based on gene families (first match wins). Covers the axes the demo is about (IL-17, IL-23,
IL-4/IL-13, IL-22, TNF, interferons, TGF-beta, chemokines) and groups the rest into broad classes.
"""
import re

_RULES = [
    (r"^IL17", "IL-17"),
    (r"IL23A|^IL12B_IL23A$", "IL-23"),
    (r"^IL4$|^IL13$|^IL5$|^IL31$|^TSLP$|^IL33$", "Type 2 (IL-4/13, IL-31, TSLP, IL-33)"),
    (r"^IL22$|^IL20$|^IL24$|^IL19$|^IL26$", "IL-22 / IL-20 family"),
    (r"^IL36|^IL1[ABRN]|^IL1$|^IL18$", "IL-1 family"),
    (r"^TNF$|^LTA$|^LTB$|^TNFSF", "TNF"),
    (r"^IFN", "Interferon"),
    (r"^IL12|^IL2$|^IL7$|^IL15$|^IL21$|^IL10$|^IL6$|^OSM$|^LIF$|^IL27|^IL3$|^CSF", "Other cytokines"),
    (r"^CCL|^CXCL|^XCL|^CX3CL", "Chemokines"),
    (r"^TGFB|^BMP|^GDF|^INHB|^AMH", "TGF-beta / BMP"),
    (r"^WNT|^RSPO|^NOG$", "WNT"),
    (r"^DLL|^JAG", "NOTCH"),
    (r"^EGF$|^TGFA$|^AREG$|^EREG$|^HBEGF$|^BTC$|^EPGN$|^NRG", "EGF / ERBB"),
    (r"^FGF|^PDGF|^VEGF|^ANGPT|^HGF$|^IGF|^KITLG$|^NGF$|^BDNF$|^PGF$", "Growth factors"),
    (r"^COL|^LAM|^FN1$|^TNC$|^THBS|^SPP1$|^VTN$|^HSPG2$|^NID|^FBN|^VCAN$", "Extracellular matrix"),
    (r"^CD|^HLA-|^ICAM|^VCAM|^SELE|^SELP|^SELL|^PECAM|^CDH|^NECTIN|^JAM|^CEACAM", "Adhesion / immune contact"),
    (r"^SEMA|^EFN|^NTN|^SLIT|^PLXN", "Guidance cues"),
    (r"^DEFB|^S100|^LCN2$|^CAMP$", "Antimicrobial / alarmins"),
]
_RX = [(re.compile(p), name) for p, name in _RULES]

PATHWAYS = [name for _, name in _RULES] + ["Other"]


def pathway(ligand: str) -> str:
    first = ligand.split("_")[0]
    for rx, name in _RX:
        if rx.search(ligand) or rx.search(first):
            return name
    return "Other"
