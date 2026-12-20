"""Paired, within-window comparison. Cells are not independent replicates."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

OUT = Path(__file__).resolve().parents[2] / 'reports/hybrid'
AXES = {'IL17': 'IL17RA', 'IL22': 'IL22RA1', 'TNF': 'TNFRSF1A'}


def rho(x, y):
    if len(x) < 3 or not np.ptp(x) or not np.ptp(y):
        return np.nan
    return spearmanr(x, y).statistic


def reduction(x, y):
    return 100 * (1 - y.sum() / x.sum()) if x.sum() else np.nan


def measure(h):
    d = Path(h.sid)
    r = json.loads((d / 'input.json').read_text())
    models = json.loads((d / 'models.json').read_text())
    agent = np.load(d / 'agent.npz')
    x, y, t = np.array(r['cells']).T
    group = np.array(r['groups'])[t.astype(int)]
    kc = np.isin(group, ['KC_basal', 'KC_suprabasal'])
    assert kc.sum() == h.kc
    for axis, gene in AXES.items():
        pos = np.isin(np.arange(len(kc)), r['receptors'][gene])
        v, w = agent[axis + '_base'], agent[axis + '_matched']
        assert not v[~pos].any()
        for region, mask in [('window', kc), ('circle', kc & (np.hypot(x-700, y-252) <= 150)),
                             ('basal', group == 'KC_basal'), ('suprabasal', group == 'KC_suprabasal')]:
            q = mask & pos
            row = dict(sid=h.sid, donor=h.donor, state=h.state, primary=h.primary,
                       replicate=h.replicate, region=region, axis=axis, n=mask.sum(), rec_pos=q.sum(),
                       agent_drop=reduction(v[mask], agent[axis+'_noTRM'][mask]))
            for mode, data in models.items():
                z = data[axis]
                s = np.asarray(z['signal'])
                assert np.isfinite(s).all()
                row[mode+'_clipped'] = rho(np.maximum(0, s[mask]), v[mask])
                row[mode+'_all'] = rho(s[mask], v[mask])
                row[mode+'_pos'] = rho(s[q], v[q])
                row[mode+'_matched'] = rho(s[q], w[q])
                if 'muted' in z:
                    row[mode+'_drop'] = reduction(s[mask], np.asarray(z['muted'])[mask])
                if 'delta' in z and mask.any():
                    row[mode+'_program_delta'] = np.asarray(z['delta'], float)[mask].mean()
            yield row


manifest = pd.read_table('manifest.tsv')
results = pd.DataFrame([row for h in manifest.itertuples() for row in measure(h)])
assert len(results) == 34*3*4
results.to_csv(OUT/'paired.tsv', sep='\t', index=False, float_format='%.9g', na_rep='NA')
windows = results.query("region=='window'")
summary = []
for state in ['lesional', 'nonlesional', 'treated']:
    for axis in AXES:
        z = windows[(windows.state == state) & (windows.axis == axis)]
        for metric in ['all', 'pos', 'matched']:
            a, b = 'type_'+metric, 'hybrid_'+metric
            main = z[z.primary].set_index('donor').dropna(subset=[a,b])
            assert main.index.is_unique
            diff = main[b] - main[a]
            rep = z[z.replicate].dropna(subset=[a,b])
            loo = [diff.drop(i).median() for i in diff.index] if len(diff)>1 else []
            summary.append(dict(state=state, axis=axis, metric=metric, donors=len(diff),
                                original=main[a].median(), hybrid=main[b].median(),
                                prior=main['prior_'+metric].median(), rna=main['rna_'+metric].median(),
                                median_change=diff.median(), improved=(diff>0).sum(),
                                loo_min=min(loo,default=np.nan), loo_max=max(loo,default=np.nan),
                                repeat_windows=len(rep), repeat_improved=(rep[b]>rep[a]).sum()))
summary = pd.DataFrame(summary)
summary.to_csv(OUT/'summary.tsv', sep='\t', index=False, float_format='%.7g', na_rep='NA')
print(summary.round(4).to_string(index=False))
