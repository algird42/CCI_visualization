"""Recreate the 34 fixed windows from the atlas, plus the six Studio receptor overlays."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[2]
atlas = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT
sys.path[:0] = [str(atlas / 'src'), str(atlas / 'scripts')]
import export_studio_tissue as est

web = ROOT / 'web/studio/data'
receptors = ['IL17RA', 'IL22RA1', 'TNFRSF1A']


def extract(sample, origin, sizes, ref=None):
    a = est.load_haniffa_xenium(sample)
    g = np.where(a.obs.celltype_fine == 'Neutrophil', 'Neutrophil',
                 est.cci_group(a.obs.celltype, a.obs.celltype_fine).astype(str))
    xy = np.asarray(a.obsm['spatial'], float) - origin
    for size in sizes:
        mask = ((xy >= 0) & (xy < size)).all(1)
        if ref and mask.sum() != len(ref['cells']):
            continue
        coords, labels = est.orient(xy[mask], g[mask])
        groups = sorted(set(labels))
        cells = [[round(float(x), 1), round(float(y), 1), groups.index(t)]
                 for (x, y), t in zip(coords, labels)]
        if not ref or (groups == ref['groups'] and cells == ref['cells']):
            break
    else:
        raise ValueError(f'Window mismatch for {sample}')
    X = sp.csr_matrix(a.X[mask]).astype(np.float32)
    def positive(gene):
        return np.flatnonzero(X[:, a.var_names.get_loc(gene)].toarray().ravel() > 0).tolist()
    hits = {k: positive(k) for k in receptors if k in a.var_names}
    expr = {}
    for gene in est.LIGANDS:
        v = X[:, a.var_names.get_loc(gene)].toarray().ravel()
        expr[gene] = [[int(i), int(v[i])] for i in np.flatnonzero(v)]
    if ref:
        assert expr == ref['expr']
    return dict(cells=cells, groups=groups, expr=expr, width=1000, height=560, receptors=hits), X, [
        a.obs_names[mask].tolist(), a.var_names.tolist()]


manifest = pd.read_table(ROOT / 'reports/hybrid/manifest.tsv')
manifest.to_csv('manifest.tsv', sep='\t', index=False)
for h in manifest.itertuples():
    d = Path(h.sid)
    d.mkdir(exist_ok=True)
    rec, X, ids = extract(h.sample, [h.x0, h.y0], [[h.w, h.h]])
    assert len(rec['cells']) == h.n
    if (d / 'window.json').exists():
        old = json.loads((d / 'window.json').read_text())
        assert all(rec[k] == old[k] for k in ['groups', 'cells', 'expr'])
        assert ids == json.loads((d / 'ids.json').read_text())
        assert (X != sp.load_npz(d / 'X.npz')).nnz == 0
    (d / 'input.json').write_text(json.dumps(rec))
    if not (d / 'window.json').exists():
        (d / 'window.json').write_text(json.dumps(rec))
        (d / 'ids.json').write_text(json.dumps(ids))
        sp.save_npz(d / 'X.npz', X)
    print(h.sid, flush=True)

for meta in json.loads((web / 'sections.json').read_text()):
    file = web / (meta['id'] + '.json')
    r = json.loads(file.read_text())
    rec, _, _ = extract(r['sample_id'], r['window_origin_um'], [[1000, 560], [560, 1000]], r)
    r['receptors'] = rec['receptors']
    file.write_text(json.dumps(r, separators=(',', ':')))
