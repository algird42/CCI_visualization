"""Recompute whole-section hybrid occupancies for the existing GraphSAGE graphs."""
import json
import os
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT/'src'), str(ROOT/'scripts')]
import cci.io as io
import build_graph_data as graph
import build_response_features as field

io.PROCESSED = Path(os.environ.get('CCI_PROCESSED', ROOT/'data/processed'))
GRAPHS = io.PROCESSED/'graphs'
CACHE = ROOT/'data/processed/therapy_cv'
U = json.loads((GRAPHS/'genes.json').read_text())['U']
RECEPTORS = dict(IL17='IL17RA', IL22='IL22RA1', TNF='TNFRSF1A')


def availability(xy, ty, hit):
    weights = np.ones(len(ty))
    for layer in ('KCb', 'KCs'):
        idx = np.flatnonzero(ty == layer)
        if not len(idx):
            continue
        h = hit[idx]
        p = (h.sum() + .5) / (len(idx) + 1)
        edges = cKDTree(xy[idx]).query_pairs(np.nextafter(30., 0.), output_type='ndarray')
        src, dst = np.r_[edges[:, 0], edges[:, 1]], np.r_[edges[:, 1], edges[:, 0]]
        n = np.bincount(dst, minlength=len(idx))
        k = np.bincount(dst, weights=h[src], minlength=len(idx))
        weights[idx] = np.where(h, 1., (k + 8*p)/(n + 8))
    return weights


def prepare(item):
    sample, filename = item
    target = CACHE/filename
    if target.exists():
        return filename
    z = np.load(GRAPHS/filename)
    a = io.load_haniffa_xenium(sample)
    xy = np.asarray(a.obsm['spatial'], float)
    xy = xy - xy.min(0) + 2*field.GH
    np.testing.assert_array_equal(xy.astype('f'), z['xy'])
    ty = np.array(field.TYPES)[z['type']]
    np.testing.assert_array_equal(np.flatnonzero(np.isin(ty, ['KCb','KCs'])), z['kc'])
    def counts(g):
        return a.X[:, a.var_names.get_loc(g)].toarray().ravel().astype('f')
    weights = {k: availability(xy, ty, counts(g)>0) for k,g in RECEPTORS.items()}
    nx, ny = (xy.max(0)/field.GH).astype(int) + 3
    x, y = np.rint(xy/field.GH).astype(int).T
    vox = y*nx + x
    lap = field.lap(nx, ny)
    def solve(f, activation, w=1.):
        s = np.zeros(len(ty))
        cnt = sum(counts(g) for g in f['genes'])
        for t, mult in f['src'].items():
            mask = ty == t
            v = mult * (f.get('base', field.BASE) + cnt[mask])
            if f.get('gate') and t in field.TGATE:
                v = v * (.2 + .8*activation[mask])
            s[mask] = v
        if not s.any():
            return s
        src = np.bincount(vox, weights=s, minlength=nx*ny)
        uptake = np.bincount(vox, weights=field.UPT*np.isin(ty,f['rcv'])*w, minlength=nx*ny)
        return field.solve(lap, src, uptake, field.LAM)[vox] * w / (U*f.get('kh',3))
    upstream = solve(graph.FL[0], None)
    lesion = sample.startswith('Lesional') or 'Lesional Baseline' in sample
    out = {}
    for scale in ([1., .1, .3] if lesion else [1.]):
        act = field.sig(4*(field.occ(upstream*scale)-.4))
        for mode in ('type','hybrid'):
            if scale == 1 and mode == 'type' and not lesion:
                continue
            values = []
            for f in graph.FL[1:]:
                k = f['id']
                if scale == 1 and not lesion and k not in weights:
                    values.append(z['occ'][:,graph.FIELDS.index(k)].astype('f'))
                    continue
                w = weights.get(k,1.) if mode == 'hybrid' else 1.
                v = solve(f,act,w)
                values.append(field.occ(v*(.3 if scale == .3 else 1.)))
            values = np.column_stack(values)
            if scale == 1 and mode == 'type':
                np.testing.assert_allclose(values, z['occ'], atol=.0005)
            out[mode+str(scale)] = values.astype('f')
    np.savez_compressed(target, **out)
    return filename


if __name__ == '__main__':
    CACHE.mkdir(parents=True, exist_ok=True)
    index = pd.read_table(GRAPHS/'index.tsv')
    with Pool(int(os.environ.get('FIELD_JOBS', '3'))) as workers:
        for i, name in enumerate(workers.imap_unordered(prepare, zip(index.sample_id,index.file))):
            print(i+1, name, flush=True)
