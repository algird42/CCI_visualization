"""One fixed-geometry CellAgentChat 0.2.0 step per axis, from prepared Xenium windows."""
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from abm import CellModel, _torch_pairwise_distances
from model_setup import load_db
from preprocessor import setup_adata

AXES = {'IL17': ('IL17RA', ['IL17A', 'IL17F']), 'IL22': ('IL22RA1', ['IL22']),
        'TNF': ('TNFRSF1A', ['TNF'])}


def run(folder):
    r = json.loads((folder / 'window.json').read_text())
    ids, genes = json.loads((folder / 'ids.json').read_text())
    x = sp.load_npz(folder / 'X.npz').astype('float32')
    x = x.multiply(1e4 / np.maximum(1, x.sum(1))).tocsr()
    x.data = np.log1p(x.data)
    labels = [r['groups'][i].replace('_', '-') for _, _, i in r['cells']]
    a = ad.AnnData(x, obs=pd.DataFrame({'ct': labels}, index=ids), var=pd.DataFrame(index=genes))
    a.obsm['spatial'] = np.array(r['cells'])[:, :2]
    a = setup_adata(a, coordinates_key='spatial', batch_label=None, cell_type_label='ct')
    ligands, receptors, _ = load_db(a)
    # A single positive receptor multiplier cancels in Spearman ranks and fractional drops.
    rates = dict.fromkeys(receptors, 1.)
    used = {k: v for k, v in ligands.items() if any(k in z for _, z in AXES.values())}
    model = CellModel(len(ids), a, used, {g: [] for g in receptors}, rates,
                      max_steps=1, delta=1, tau=2, dist=True)
    agents = list(model.schedule.agents)
    assert [c.id for c in agents] == list(range(len(ids)))
    distances = _torch_pairwise_distances(model._distance_coords, device='cpu')
    distances.fill_diagonal_(1)
    lo = distances[distances > 0].min()
    dist = ((distances - lo) / (distances.max() - lo) * 100).numpy()
    groups = {k: np.array([c.id for c in v]) for k, v in model.clusters.items()}
    out = {}
    for axis, (rec, lig) in AXES.items():
        assert all(k in receptors[rec] for k in lig)
        model.rec_uni = {g: lig if g == rec else [] for g in receptors}
        # Only these receivers can contribute. Retain every sender and all receptor normalizers.
        active = [c for c in agents if c.expression[rec] > 0]
        model.distances = {c: {k: dist[c.id, idx].tolist() for k, idx in groups.items()} for c in active}
        allowed = ['T-TRM', 'T-other', 'Treg'] + (['DC', 'LC', 'Mono-Mac'] if axis == 'TNF' else ['ILC-NK'])
        for mode in ['base', 'matched', 'noTRM', 'block']:
            model.rates = rates.copy()
            model.rec_block = rec if mode == 'block' else False
            model._rate_override_applied = False
            model.ligs = model.calc_ligands()
            for group, values in model.ligs.items():
                if (mode == 'noTRM' and group == 'T-TRM') or (mode == 'matched' and group not in allowed):
                    for gene in lig:
                        values[gene] = [0.] * len(values[gene])
            model.modify_db()
            model.output, model.output2, model.rec_score = {}, {}, []
            scores = np.zeros(len(ids))
            for cell in active:
                cell.num_r = 0
                cell.step()
                scores[cell.id] = cell.num_r
            assert np.isfinite(scores).all() and (mode != 'block' or not scores.any())
            out[axis + '_' + mode] = scores
    np.savez(folder / 'agent.npz', **out)


for sid in pd.read_table('manifest.tsv').sid:
    print(sid, flush=True)
    run(Path(sid))
