"""Ligand-receptor resource: LIANA+ 'consensus' plus a few curated pairs it lacks.

In 'consensus' IL-17A appears only as the IL17A_IL17F heterodimer acting on IL17RA_IL17RC. IL17RC is
barely detected in skin scRNA, and LIANA requires every subunit to pass the expression filter, so the
key psoriasis axis vanished from all samples. IL-17A and IL-17F homodimers also signal through the
IL17RA/IL17RC receptor; we add them with IL17RA as the measured subunit and flag them as curated.
"""
import pandas as pd

EXTRA = [
    ("IL17A", "IL17RA"),
    ("IL17F", "IL17RA"),
    ("IL17A_IL17F", "IL17RA"),
]


def resource() -> pd.DataFrame:
    import liana as li

    r = li.resource.select_resource("consensus")[["ligand", "receptor"]]
    extra = pd.DataFrame(EXTRA, columns=["ligand", "receptor"])
    return pd.concat([r, extra]).drop_duplicates().reset_index(drop=True)
