"""Verify graph optimization, fold membership, feature parity and treatment endpoints."""
import json
import subprocess
import numpy as np
import torch

from retrain import ROOT, GROUPS, INDEX, SPLITS, CACHE, g, design, forward, graph
from evaluate import paired_sections, scenarios
from fields import availability

# Include two-hop neighbours, a different layer, a non-KC and an isolated KC.
xy = np.array([[0,0],[12,0],[39,0],[66,0],[160,0],[1,1]],dtype='f')
types = np.array([0,0,2,3,1,1])
occ = np.random.default_rng(42).random((len(xy),5)).astype('f')
kc = np.array([0,1,4,5])
z = dict(xy=xy,type=types,kc=kc)
a = g.SAGE(g.NT+g.NF)
b = g.SAGE(g.NT+g.NF)
b.load_state_dict(a.state_dict())
dst,src = np.where((np.linalg.norm(xy[:,None]-xy[None,:],axis=2)<30)&~np.eye(len(xy),dtype=bool))
s = dict(src=torch.tensor(src),dst=torch.tensor(dst),type=torch.tensor(types),
         deg=torch.tensor(np.maximum(1,np.bincount(dst,minlength=len(xy))),dtype=torch.float32)[:,None],
         kc=torch.tensor(kc),occ=torch.tensor(occ))
expected = a(g.feats(s),s)
actual = forward(b,design(z,occ,graph(z)))
torch.testing.assert_close(actual,expected)
actual.square().mean().backward()
expected.square().mean().backward()
for p,q in zip(a.parameters(),b.parameters()):
    torch.testing.assert_close(p.grad,q.grad)
print('Two-layer forward and gradients match original GraphSAGE.')

hit = np.array([1,0,1,0,0,1],bool)
ty = np.array(g.TYPES)[types]
cells = [dict(x=float(x),y=float(y),type=t) for (x,y),t in zip(xy,ty)]
js = (ROOT/'web/studio/signal-model.js').read_text() + """
const t=JSON.parse(require('fs').readFileSync(0,'utf8'));
console.log(JSON.stringify(Array.from(receptorWeights(t,'hybrid').IL17)));
"""
raw = json.dumps(dict(cells=cells,receptors={'IL17RA':np.flatnonzero(hit).tolist()}))
browser = json.loads(subprocess.check_output(['node','-e',js], input=raw,text=True))
np.testing.assert_allclose(availability(xy,ty,hit), browser,atol=1e-7)
print('Python availability matches browser.')

assert sorted(i for _,te in SPLITS for i in te)==list(range(len(INDEX)))
phases = paired_sections()
for tr,te in SPLITS:
    assert not set(GROUPS.iloc[tr]) & set(GROUPS.iloc[te])
    for m in ['type','hybrid']:
        for i in te:
            if phases.get(i)=='baseline':
                with np.load(CACHE/INDEX.file[i]) as f:
                    arms = dict(scenarios(m,f))
                    for arm, v in arms.items():
                        assert np.isfinite(v).all() and v.shape==arms['baseline'].shape
                    for arm,name in [('IL17','IL17'),('TNF','TNF'),('IL4R','IL13'),('IFNG','IFNG')]:
                        col = g.FIELDS.index(name)
                        assert np.all(arms[arm][:,col]<=arms['baseline'][:,col]+1e-7)
assert INDEX.loc[list(paired_sections())].donor.nunique()==13
print('Donor splits, 13 paired donors and intervention arrays verified.')

# Compare final browser inference with unrounded PyTorch checkpoint, when available.
if (CACHE/'hybrid-0-full.npz').exists() and (ROOT/'web/studio/data/gnn_hybrid.json').exists():
    from evaluate import load_net, program
    net, _, _, caps = load_net('hybrid','full',np.arange(len(INDEX)))
    x = occ / (1 - occ)
    ref = program(forward(net,design(z,np.minimum(occ,caps),graph(z))).detach().numpy())
    js = (ROOT/'web/studio/signal-model.js').read_text() + """
const {cells,inputs,kc}=JSON.parse(require('fs').readFileSync(0,'utf8'));
gnnInit(require('./web/studio/data/gnn_model.json'),require('./web/studio/data/gnn_hybrid.json'));
const fields=Object.fromEntries(GNN.fields.map((name,j)=>[name,inputs.map(row=>row[j])]));
const pred=gnnPredict({cells},fields,cells.map(()=>true),responseNetwork('hybrid'));
console.log(JSON.stringify(kc.map(i=>Object.keys(GNN.programs).map(p=>pred[p][i]))));
"""
    raw = json.dumps(dict(cells=cells,inputs=x.tolist(),kc=kc.tolist()))
    browser = json.loads(subprocess.check_output(['node','-e',js], input=raw,text=True,cwd=ROOT))
    np.testing.assert_allclose(ref,browser,atol=1e-5)
    print('Hybrid browser predictions match full PyTorch checkpoint.')
