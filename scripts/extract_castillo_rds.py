"""Extract only the Visium (ST) RDS objects from Zenodo 7562864 GITHUB-DATA.zip (30 GB) via HTTP range requests."""
import sys, zipfile, shutil, fsspec
from pathlib import Path
URL = "https://zenodo.org/records/7562864/files/GITHUB-DATA.zip?download=1"
OUT = Path(__file__).resolve().parents[1] / "data/raw/castillo2023_psoriasis_visium/zenodo_7562864"
WANT = ["ALL_SPATIAL_SAMPLES(HM_BATCH_CORRECTED).RDS", "All_Samples_list.RDS", "HEALTHY_SKIN_SAMPLES_ST.RDS",
        "healthy_skin.st.ted.RDS", "ps_lesional_skin.st_mild.ted.RDS", "ps_lesional_skin.st_severe.ted.RDS",
        "ps_non_lesional.st_severe.ted.RDS", "ps_non_lesional_skin.st_mild.ted.RDS"]
OUT.mkdir(parents=True, exist_ok=True)
with fsspec.open(URL, "rb", block_size=8 * 2**20) as fh, zipfile.ZipFile(fh) as z:
    infos = [i for i in z.infolist() if not Path(i.filename).name.startswith("._")]
    (OUT / "zip_listing.tsv").write_text("".join(f"{i.filename}\t{i.file_size}\n" for i in infos))
    for i in infos:
        name = Path(i.filename).name
        if name in WANT and not (OUT / name).exists():
            print("extract", i.filename, i.file_size / 1e6, "MB", flush=True)
            tmp = OUT / (name + ".part")
            with z.open(i) as src, open(tmp, "wb") as dst: shutil.copyfileobj(src, dst, 8 * 2**20)
            tmp.rename(OUT / name)
print("done")
