"""Compare simple KC responses and a calibrated recovery term on paired biopsies."""
import json

import numpy as np
import pandas as pd
import torch
from sklearn.linear_model import Ridge
from sklearn.ensemble import RandomForestRegressor
from sklearn.tree import DecisionTreeRegressor

from evaluate import (WEB, OUT, INDEX, SPLITS, CACHE, PROGRAMS, PRIMARY, g, program,
                      load_net, paired_sections, scenarios, graph, design, forward)

PHASE = paired_sections()
MODELS = ['no_change', 'type', 'hybrid', 'ridge', 'tree', 'layer', 'quadratic', 'forest', 'reference', 'partial', 'recovery']


def features(z, occ):
    kc = z['kc']
    return np.column_stack((z['type'][kc] == g.KCS, occ[kc])).astype('f')


def read(i):
    with np.load(g.D/INDEX.file[i]) as z:
        return features(z, z['occ']), z['Y'].astype('f')


def full_net():
    # Use the actual shipped original weights for the interactive calibration.
    old = json.loads((WEB/'gnn_model.json').read_text())
    net = g.SAGE(g.NT+g.NF)
    net.load_state_dict({k:torch.tensor(v) for k,v in old['weights'].items()})
    caps = [old['occ_max'][f] for f in g.FIELDS]
    return net.eval(), np.array(old['mu']), np.array(old['sd']), np.array(caps)


@torch.no_grad()
def run_split(data, train, test, fold):
    full = fold == 'full'
    net, mu, sd, caps = full_net() if full else load_net('type', fold, train)
    def targets(i):
        return np.asfortranarray(program((data[i][1]-mu)/sd))
    x = np.concatenate([data[i][0] for i in train])
    y = np.concatenate([targets(i) for i in train])
    ridge = Ridge(alpha=1., solver='cholesky').fit(x.astype(float), y)
    tree = DecisionTreeRegressor(max_depth=5, min_samples_leaf=500, random_state=0).fit(x,y)
    def quadratic_features(xx):
        # All squared terms and cross-products among the five occupancies.
        i,j = np.triu_indices(xx.shape[1]-1)
        return np.column_stack((xx,xx[:,1+i]*xx[:,1+j]))

    layers = [Ridge(alpha=1., solver='cholesky').fit(x[x[:,0]==k,1:].astype(float),y[x[:,0]==k])
              for k in range(2)]
    quadratic = Ridge(alpha=1., solver='cholesky').fit(quadratic_features(x.astype(float)),y)
    forest = RandomForestRegressor(n_estimators=12,max_depth=4,min_samples_leaf=500,
                                   max_features=3,random_state=0,n_jobs=2).fit(x,y)

    def export_tree(model):
        t = model.tree_
        return dict(left=t.children_left.tolist(),right=t.children_right.tolist(),
                    feature=t.feature.tolist(),threshold=t.threshold.tolist(),
                    value=t.value[:,:,0].tolist())

    def export_linear(model):
        return dict(weights=model.coef_.tolist(),bias=model.intercept_.tolist())

    payload = dict(fields=g.FIELDS, programs=PROGRAMS, caps=caps.tolist(),
                   ridge=export_linear(ridge), tree=export_tree(tree),
                   layer=[export_linear(m) for m in layers], quadratic=export_linear(quadratic),
                   forest=[export_tree(m) for m in forest.estimators_],cohorts={})

    def simple_models(xx):
        local = np.empty((len(xx),len(PROGRAMS)))
        for k,model in enumerate(layers):
            mask = xx[:,0]==k
            if mask.any():
                local[mask] = model.predict(xx[mask,1:])
        return [ridge.predict(xx),tree.predict(xx),local,
                quadratic.predict(quadratic_features(xx.astype(float))),forest.predict(xx)]

    if full:
        # Small deterministic feature probes for browser parity tests.
        probes = np.random.default_rng(0).uniform(0,.15,(12,x.shape[1])).astype('f')
        probes[:,0] = np.arange(len(probes))%2
        payload['checks'] = dict(x=probes.tolist(),y=np.stack(simple_models(probes)).tolist())

    # Recompute training donors' GNN effects with THIS fold's net. Other folds'
    # saved predictions could have seen the evaluation donor.
    records = []
    for i,phase in PHASE.items():
        row = INDEX.iloc[i]
        rec = dict(donor=row.donor, disease=row.disease, phase=phase, measured=targets(i).mean(0))
        if phase == 'baseline':
            with np.load(g.D/row.file) as z, np.load(CACHE/row.file) as f:
                arms = dict(scenarios('type',f))
                geom = graph(z)
                def predict(key):
                    o = np.minimum(arms[key],caps)
                    p = program(forward(net,design(z,o,geom)).numpy())
                    xx = features(z,o)
                    return np.stack([p.mean(0),*[v.mean(0) for v in simple_models(xx)]])
                rec['effects'] = predict(PRIMARY[row.disease])-predict('baseline')
        records.append(rec)
    results = []
    for disease in PRIMARY:
        tr = INDEX.iloc[train]
        tr = tr[tr.disease==disease]
        nl = tr[tr.condition=='nonlesional']
        ref = np.mean([np.mean([targets(i).mean(0) for i in group.index],0)
                       for _,group in nl.groupby('donor')],0)
        pairs = {}
        for donor in sorted({r['donor'] for r in records if r['disease']==disease}):
            rows = [r for r in records if r['donor']==donor]
            before = [r for r in rows if r['phase']=='baseline']
            baseline = np.mean([r['measured'] for r in before],0)
            after = np.mean([r['measured'] for r in rows if r['phase']=='treated'],0)
            effects = np.mean([r['effects'] for r in before],0)
            pairs[donor] = (after-baseline,ref-baseline,effects)
        calibration = sorted(set(tr.donor) & pairs.keys())
        if not calibration:
            assert not (set(INDEX.iloc[test].donor) & pairs.keys())
            continue  # No paired donors of this disease in this training set.
        gaps = np.stack([pairs[d][1] for d in calibration])
        residual = np.stack([pairs[d][0]-pairs[d][2][0] for d in calibration])
        def fraction(target):
            return float(np.clip((gaps*target).sum()/max((gaps**2).sum(),1e-12),0,1))
        alpha = fraction(residual)
        partial = fraction(np.stack([pairs[d][0] for d in calibration]))
        payload['cohorts'][disease] = dict(alpha=alpha,partial=partial,ref=dict(zip(PROGRAMS,ref.tolist())),
                                          n=len(calibration))
        for donor in sorted(set(INDEX.iloc[test].donor) & pairs.keys()):
            assert donor not in calibration and donor not in set(nl.donor)
            actual,gap,(gnn,linear,cart,local,quad,ensemble) = pairs[donor]
            for j,p in enumerate(PROGRAMS):
                results.append(dict(fold=fold,disease=disease,donor=donor,program=p,
                                    observed=actual[j],type=gnn[j],ridge=linear[j],tree=cart[j],
                                    layer=local[j],quadratic=quad[j],forest=ensemble[j],
                                    reference=gap[j],partial=partial*gap[j],recovery=gnn[j]+alpha*gap[j],
                                    alpha=alpha,partial_alpha=partial,n_calibration=len(calibration),no_change=0.))
    print(fold,payload['cohorts'],flush=True)
    return results,payload


def main():
    data = [read(i) for i in INDEX.index]
    rows = []
    for fold,(tr,te) in enumerate(SPLITS):
        if set(te) & PHASE.keys():
            rows.extend(run_split(data,tr,te,fold)[0])
    old = pd.read_table(OUT/'predictions.tsv').query('primary')
    keys = ['fold','disease','donor','program']
    df = pd.DataFrame(rows).merge(old[keys+['observed','type','hybrid']],on=keys,
                                  validate='1:1',suffixes=('','_old'))
    assert len(df)==52 and df.donor.nunique()==13
    for k in ('observed','type'):
        np.testing.assert_allclose(df[k],df.pop(k+'_old'),atol=2e-6)
    assert np.isfinite(df[MODELS]).all().all()
    summary = []
    for disease,group in df.groupby('disease'):
        err = group[MODELS].sub(group.observed,axis=0)
        by_donor = err.abs().groupby(group.donor).mean()
        for model in MODELS:
            summary.append(dict(disease=disease,model=model,n=len(by_donor),
                                mae=by_donor[model].mean(),rmse=np.sqrt((err[model]**2).mean()),
                                wins_vs_gnn=int((by_donor[model]<by_donor.type).sum())))
    _,payload = run_split(data,np.arange(len(data)),np.array([],dtype=int),'full')
    scores = pd.DataFrame(summary)
    print(scores.to_string(index=False))
    df.to_csv(OUT/'response_predictions.tsv',sep='\t',index=False,float_format='%.9g')
    scores.to_csv(OUT/'response_scores.tsv',sep='\t',index=False,float_format='%.9g')
    payload['scores'] = scores.to_dict('records')
    payload['predictions'] = df[['disease','donor','program','observed',*MODELS]].to_dict('records')
    (WEB/'response_models.json').write_text(json.dumps(payload,allow_nan=False,separators=(',',':')))


if __name__ == '__main__':
    main()
