"""Build url<TAB>dest lists for Haniffa spatial skin atlas objects (public GCS + Sanger S3)."""
import json, re, subprocess, sys, urllib.parse
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/haniffa2026_spatial_skin_atlas"
def curl(u): return subprocess.run(["curl", "-s", "--retry", "5", u], capture_output=True, text=True).stdout
def gcs(prefix):
    tok, out = "", []
    while True:
        u = (f"https://storage.googleapis.com/storage/v1/b/haniffalab/o?prefix={urllib.parse.quote(prefix)}"
             f"&fields=nextPageToken,items(name,size)&maxResults=1000" + (f"&pageToken={tok}" if tok else ""))
        d = json.loads(curl(u)); out += [(i["name"], int(i["size"])) for i in d.get("items", [])]
        tok = d.get("nextPageToken")
        if not tok: return out
def s3(prefix, base="https://haniffa.cog.sanger.ac.uk"):
    out, marker = [], ""
    while True:
        q = {"prefix": prefix, "max-keys": "1000"} | ({"marker": marker} if marker else {})
        x = curl(base + "/?" + urllib.parse.urlencode(q))
        keys = re.findall(r"<Key>(.*?)</Key>.*?<Size>(\d+)</Size>", x, re.S)
        out += [(k, int(s)) for k, s in keys]
        if "<IsTruncated>true" in x and keys: marker = keys[-1][0]
        else: return out
which = sys.argv[1:] or ["combined", "scrna", "xenium"]
for key, zname in [("combined", "adata_combined_inc_relapse_webportal.zarr"), ("scrna", "adata_scrna_webportal.zarr")]:
    if key not in which: continue
    objs = gcs(f"adult-skin/zarr/{zname}/")
    with open(ROOT / f"data/manifests/haniffa_{key}.tsv", "w") as f:
        for n, s in objs:
            if n.endswith("/") or s == 0 and not n.endswith("zarr.json"): continue
            f.write(f"https://storage.googleapis.com/haniffalab/{n}\t{RAW}/{key}/{n.split('adult-skin/zarr/')[1]}\t{s}\n")
    print(key, len(objs), sum(s for _, s in objs) / 1e9, "GB")
if "xenium" in which:
    top = curl("https://haniffa.cog.sanger.ac.uk/?prefix=adult-skin/xenium/&delimiter=/")
    zs = [p for p in re.findall(r"<Prefix>(adult-skin/xenium/[^<]+)</Prefix>", top) if p.endswith(("-anndata.zarr/", "-label.zarr/"))]
    tot = 0
    with open(ROOT / "data/manifests/haniffa_xenium.tsv", "w") as f:
        for p in zs:
            for n, s in s3(p):
                tot += s; f.write(f"https://haniffa.cog.sanger.ac.uk/{n}\t{RAW}/xenium/{n.split('adult-skin/xenium/')[1]}\t{s}\n")
    print("xenium", len(zs), "zarrs", tot / 1e9, "GB")
