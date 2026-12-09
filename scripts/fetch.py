"""Resumable download of all required files (survives dropped connections and restarts).

Each file is downloaded to <name>.part, resumed with Range requests, and renamed only
after its size is checked. Finished files are checked by size and skipped.
Exit 0 when everything is downloaded; 1 if something failed (the fetch_all.sh wrapper retries).
Run: python3 scripts/fetch.py
"""
import os, sys, time, urllib.request, urllib.error
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW, MAN = ROOT / "data/raw", ROOT / "data/manifests"
X10 = "https://cf.10xgenomics.com/samples/xenium/1.6.0/Xenium_V1_hSkin_Melanoma_Base_FFPE/Xenium_V1_hSkin_Melanoma_Base_FFPE"


def manifest(name):
    for line in (MAN / f"haniffa_{name}.tsv").read_text().splitlines():
        u, d, s = line.split("\t")
        yield u.replace(" ", "%20"), Path(d), int(s)


def jobs():
    # order = priority: Xenium 5k summary -> scRNA -> 10x preview -> GSE162183 -> per-section Xenium
    yield from manifest("combined")
    yield from manifest("scrna")
    d = RAW / "xenium_10x_hskin_melanoma"
    yield X10 + "_outs.zip", d / "Xenium_V1_hSkin_Melanoma_Base_FFPE_outs.zip", 6249559913
    yield ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162183/suppl/GSE162183_Raw_gene_counts_matrix.tab.gz",
           RAW / "GSE162183_psoriasis_scrna/GSE162183_Raw_gene_counts_matrix.tab.gz", 80418115)
    yield ("https://zenodo.org/api/records/7813973/files/IkjotSidhu/Spatial-HP-Skin-v1.0.0.zip/content",
           RAW / "castillo2023_psoriasis_visium/Spatial-HP-Skin-v1.0.0.zip", 46140165)
    yield from manifest("xenium")


def fetch(url, dest, size):
    if size is not None and dest.exists() and dest.stat().st_size == size:
        return True
    part = dest.with_name(dest.name + ".part")
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():  # finished file with no known size, or one left incomplete by the old script
        if size is None and not part.exists():
            return True
        dest.replace(part)
    for attempt in range(6):
        have = part.stat().st_size if part.exists() else 0
        if size is not None and have == size:
            part.replace(dest); return True
        if size is not None and have > size:
            part.unlink(); have = 0
        req = urllib.request.Request(url, headers={"Range": f"bytes={have}-", "User-Agent": "curl/8"})
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                if r.status == 200 and have:  # server does not support Range -> start over
                    have = 0; mode = "wb"
                else:
                    mode = "ab"
                total = size
                cr = r.headers.get("Content-Range")
                if total is None:
                    total = int(cr.rsplit("/", 1)[1]) if cr else have + int(r.headers.get("Content-Length", -1))
                with open(part, mode) as f:
                    while chunk := r.read(1 << 20):
                        f.write(chunk)
            if part.stat().st_size == total:
                part.replace(dest); return True
        except urllib.error.HTTPError as e:
            if e.code == 416 and size is None and have:  # already complete
                part.replace(dest); return True
            if e.code in (403, 404):
                print(f"HTTP {e.code} {url}", flush=True); return False
        except Exception as e:
            print(f"retry {attempt} {type(e).__name__}: {dest.name}", flush=True)
        time.sleep(min(5 * 2 ** attempt, 120))
    return False


def main():
    js = list(jobs())
    with ThreadPoolExecutor(6) as ex:
        ok = list(ex.map(lambda j: fetch(*j), js))
    bad = [str(j[1]) for j, o in zip(js, ok) if not o]
    print(time.strftime("%F %T"), f"done {len(js) - len(bad)}/{len(js)}", flush=True)
    for b in bad[:20]:
        print("MISSING", b, flush=True)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
