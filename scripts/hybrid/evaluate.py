"""Out-of-fold program predictions on the paired biopsies. No treatment fitting."""
import json
import numpy as np
import pandas as pd
import torch

from retrain import ROOT, OUT, CACHE, INDEX, GROUPS, SPLITS, g, graph, design, forward

WEB = ROOT/'web/studio/data'
MODES = ('type','hybrid')
SCENARIOS = {'IL17':'IL17', 'TNF':'TNF', 'IL4R':'IL13', 'IFNG':'IFNG'}
PRIMARY = {'psoriasis':'IL17','AD':'IL4R'}
PROGRAMS = list(g.PROGRAMS)


def program(y):
    return np.column_stack(list(g.program_scores(y).values()))


def paired_sections():
    # Match the original comparison, ignoring 3D series, relapses and day 14.
    phases = {}
    for donor, rows in INDEX.groupby('donor'):
        names = rows.sample_id.str
        before = rows.index[names.startswith('Lesional') | names.contains('Lesional Baseline')]
        after = rows.index[names.startswith('Week 8') | names.endswith('Week 12')]
        if len(before) and len(after):
            assert rows.disease.nunique() == 1
            phases.update(dict.fromkeys(before,'baseline'))
            phases.update(dict.fromkeys(after,'treated'))
    return phases


def load_net(mode, tag, train_ids):
    net = g.SAGE(g.NT+g.NF)
    with np.load(CACHE/f'{mode}-0-{tag}.npz') as ck:
        np.testing.assert_array_equal(ck['train_ids'], train_ids)
        net.load_state_dict({k:torch.from_numpy(ck[k]) for k in net.state_dict()})
        return net.eval(), ck['mu'], ck['sd'], ck['caps']


def scenarios(mode, fields):
    baseline = fields[mode+'1.0']
    yield 'baseline', baseline
    for name, field in SCENARIOS.items():
        i = g.FIELDS.index(field)
        o = baseline.copy()
        # If o=x/(1+x), scaling x by a gives a*o/(1-o+a*o).
        o[:,i] = .1*o[:,i]/(1-.9*o[:,i])
        yield name, o
    yield 'IL23', fields[mode+'0.1']
    yield 'broad', fields[mode+'0.3']


@torch.no_grad()
def evaluate():
    phases = paired_sections()
    folds = np.full(len(INDEX), -1)
    records, metrics = [], []
    for fold, (tr,te) in enumerate(SPLITS):
        assert not set(GROUPS.iloc[tr]) & set(GROUPS.iloc[te])
        folds[te] = fold
        nets = {m:load_net(m,fold,tr) for m in MODES}
        nets["transfer"] = nets["type"]  # Original weights and caps, hybrid fields.
        for j in (1,2):
            np.testing.assert_array_equal(nets['type'][j],nets['hybrid'][j])
        _, mu, sd, _ = nets['type']
        for i in te:
            r = INDEX.iloc[i]
            with np.load(g.D/r.file) as z, np.load(CACHE/r.file) as f:
                geom = graph(z)
                y = program((z['Y'].astype('f') - mu)/sd)
                meta = dict(fold=fold, donor=r.donor, disease=r.disease, section=int(i),
                            phase=phases.get(i,'other'), n_kc=len(y))
                for mode, (net,_,_,caps) in nets.items():
                    def predict(o):
                        data = design(z, np.minimum(o,caps), geom)
                        return program(forward(net, data).numpy())
                    occ = z['occ'] if mode=='type' else f['hybrid1.0'].astype('float16')
                    pred = predict(occ)
                    for k,p in enumerate(PROGRAMS):
                        metrics.append(dict(**meta, mode=mode, program=p,
                            observed=y[:,k].mean(), predicted=pred[:,k].mean(),
                            within_r=g.pear(y[:,k],pred[:,k]),
                            mse=np.mean((y[:,k]-pred[:,k])**2)))
                    if i not in phases:
                        continue
                    if phases[i]=='baseline':
                        means = {name:predict(o).mean(0) for name,o in scenarios("type" if mode == "type" else "hybrid",f)}
                    else:
                        means = {'treated':pred.mean(0)}
                    for name,v in means.items():
                        for k,p in enumerate(PROGRAMS):
                            records.append(dict(**meta,mode=mode,scenario=name,program=p,
                                                observed=float(y[:,k].mean()),predicted=float(v[k])))
        print('evaluated fold',fold,flush=True)
    assert (folds>=0).all()
    assignments = INDEX[['donor','disease','condition','n_kc']].assign(fold=folds,group=GROUPS)
    assert assignments.groupby('donor').fold.nunique().max()==1
    assignments.to_csv(OUT/'folds.tsv',sep='\t',index_label='section')
    pd.DataFrame(metrics).to_csv(OUT/'sections.tsv',sep='\t',index=False,float_format='%.8g')
    records = pd.DataFrame(records)
    assert records.groupby('donor').fold.nunique().max() == 1
    assert records.groupby('donor').phase.nunique().min() == 2
    return records


def paired(records):
    keys = ['fold','disease','donor','mode','program']
    means = records.groupby(keys+['scenario'])[['observed','predicted']].mean().unstack()
    obs = means.observed.treated - means.observed.baseline
    changes = means.predicted.subtract(means.predicted.baseline,axis=0).rename(
        columns={'baseline':'no_change','treated':'reconstruction'})
    frames = []
    for scenario in changes:
        z = pd.DataFrame({'observed':obs, 'prediction':changes[scenario]}).reset_index()
        z['scenario'] = scenario
        frames.append(z)
    long = pd.concat(frames)
    table = long.pivot(index=['fold','disease','donor','scenario','program','observed'],
                       columns='mode',values='prediction').reset_index()
    assert len(table)==13*8*4 and not table.isna().any().any()
    table['primary'] = table.scenario == table.disease.map(PRIMARY)
    table.to_csv(OUT/'predictions.tsv',sep='\t',index=False,float_format='%.9g')
    return table


def summarize(table):
    rows = []
    for (disease,scenario), x in table.groupby(['disease','scenario']):
        row = dict(disease=disease,scenario=scenario,n=x.donor.nunique())
        for m in ('type','transfer','hybrid','no_change'):
            v = x[m] if m!='no_change' else 0
            e = v - x.observed
            row[m+'_mae'] = abs(e).mean()
            row[m+'_rmse'] = np.sqrt((e**2).mean())
            row[m+'_direction'] = (np.sign(v)==np.sign(x.observed)).mean()
        diffs = (abs(x.hybrid-x.observed)-abs(x.type-x.observed)).groupby(x.donor).mean()
        row['wins'] = sum(diffs<0)
        row['delta_mae'] = diffs.mean()
        loo = [diffs.drop(d).mean() for d in diffs.index]
        row.update(loo_min=min(loo),loo_max=max(loo))
        rows.append(row)
    summary = pd.DataFrame(rows)
    summary.to_csv(OUT/'summary.tsv',sep='\t',index=False,float_format='%.9g')
    primary = table[table.primary].copy()
    columns = ['disease','donor','program','observed','type','hybrid']
    changes = primary[columns].sort_values(columns[:3])
    assert not changes.duplicated(columns[:3]).any()
    assert changes.groupby(['disease','donor']).size().eq(len(PROGRAMS)).all()
    changes.to_json(WEB/'therapy_changes.json', orient='records', double_precision=15)
    for model in ('type','transfer','hybrid'):
        primary[model+'_mae'] = abs(primary[model] - primary.observed)
    primary['no_change_mae'] = abs(primary.observed)
    errors = primary.groupby(['disease','donor'])[['type_mae','transfer_mae','hybrid_mae','no_change_mae']].mean()
    errors['delta_mae'] = errors.hybrid_mae - errors.type_mae
    errors.to_csv(OUT/'donors.tsv',sep='\t',float_format='%.9g')
    public = []
    for disease, frame in errors.groupby(level=0):
        means = frame.mean().to_dict()
        means.update(disease=disease, n=len(frame), wins=int((frame.delta_mae < 0).sum()))
        public.append(means)
    (WEB/'therapy_cv.json').write_text(json.dumps(public,allow_nan=False))
    print(summary.round(5).to_string(index=False))


def export():
    net, mu, sd, caps = load_net('hybrid','full',np.arange(len(INDEX)))
    old = json.loads((WEB/'gnn_model.json').read_text())
    for key,vals in [('fields',g.FIELDS),('types',g.TYPES),('genes',g.GENES),('programs',g.PROGRAMS)]:
        assert old[key]==vals
    for arr,key in [(mu,'mu'),(sd,'sd')]:
        np.testing.assert_allclose(arr,old[key],atol=1e-5)
    payload = dict(weights={k:v.detach().numpy().round(7).tolist() for k,v in net.state_dict().items()},
                   occ_max=dict(zip(g.FIELDS,caps.tolist())),radius_um=g.RADIUS,hidden=g.HID,
                   mu=mu.tolist(),sd=sd.tolist(),
                   fields=g.FIELDS,types=g.TYPES,genes=g.GENES,programs=g.PROGRAMS,
                   n_sections=len(INDEX),n_kc=int(INDEX.n_kc.sum()),n_donors=INDEX.donor.nunique())
    (WEB/'gnn_hybrid.json').write_text(json.dumps(payload,separators=(',',':'),allow_nan=False))


if __name__ == '__main__':
    OUT.mkdir(exist_ok=True,parents=True)
    summarize(paired(evaluate()))
    export()
