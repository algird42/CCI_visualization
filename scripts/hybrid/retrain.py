"""Re-fit the two original GraphSAGE layers with donor-disjoint folds."""
import json
import os
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree
from sklearn.model_selection import GroupKFold
import torch

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT/'scripts'), str(ROOT/'src')]
import train_gnn as g

CACHE = ROOT/'data/processed/therapy_cv'
OUT = ROOT/'reports/therapy_cv'
INDEX = pd.read_table(g.D/'index.tsv')
# Two library names contain two donor IDs. Keep connected IDs together.
GROUPS = INDEX.donor.replace({'BK72':'BK70', 'BK74':'BK73'})
SPLITS = list(GroupKFold(5).split(INDEX, groups=GROUPS))
torch.set_num_threads(int(os.environ.get('SAGE_THREADS', '2')))


class Mean(torch.autograd.Function):
    """Fixed sparse operator. Its gradient is the transposed operator."""
    @staticmethod
    def forward(ctx, h, matrix):
        ctx.matrix = matrix
        return torch.from_numpy(matrix @ h.detach().numpy())

    @staticmethod
    def backward(ctx, grad):
        return torch.from_numpy(ctx.matrix.T @ grad.contiguous().numpy()), None


def graph(z):
    xy, kc = z['xy'], z['kc']
    edges = cKDTree(xy).query_pairs(g.RADIUS, output_type='ndarray')
    i, j = edges.T
    adj = sp.csr_matrix((np.ones(len(i)*2, 'f'), (np.r_[i,j], np.r_[j,i])), shape=(len(xy),)*2)
    adj.data /= np.repeat(np.maximum(np.diff(adj.indptr), 1), np.diff(adj.indptr))
    # Layer two is only read at KCs. Layer one only needs those KCs and their neighbours.
    selected = np.union1d(kc, adj[kc].indices)
    return adj, selected, np.searchsorted(selected, kc), adj[kc][:, selected]


def design(z, occ, geom):
    adj, selected, kc, last = geom
    x = np.concatenate([np.eye(g.NT, dtype='f')[z['type']], occ], axis=1).astype('f')
    first = np.concatenate([x[selected], adj[selected] @ x], axis=1)
    return torch.from_numpy(first), torch.from_numpy(kc), last


def forward(net, design_data):
    x, kc, last = design_data
    w = torch.cat([net.s1.weight, net.n1.weight], 1)
    h = torch.relu(torch.nn.functional.linear(x, w, net.s1.bias))
    hidden = torch.relu(net.s2(h[kc]) + net.n2(Mean.apply(h, last)))
    return net.out(hidden)


def load(mode):
    rows = []
    for r in INDEX.itertuples():
        with np.load(g.D/r.file) as z:
            occ = (z['occ'] if mode == 'type' else
                   np.load(CACHE/r.file)['hybrid1.0'].astype('float16')).astype('f')
            rows.append((design(z,occ,graph(z)), z['Y'].astype('f'), occ))
    return rows


def train(mode, rows, train_ids, tag, seed):
    torch.manual_seed(seed)
    y = np.concatenate([rows[i][1] for i in train_ids])
    mu, sd = y.mean(0), y.std(0) + 1e-6
    del y
    caps = np.quantile(np.concatenate([rows[i][2] for i in train_ids]), .999, axis=0)
    targets = {i:torch.from_numpy((rows[i][1]-mu)/sd) for i in train_ids}
    net = g.SAGE(g.NT+g.NF)
    opt = torch.optim.Adam(net.parameters(), 3e-3, weight_decay=1e-5)
    rng = np.random.default_rng(seed)
    start = time.monotonic()
    for ep in range(g.EPOCHS):
        for i in rng.permutation(train_ids):
            opt.zero_grad(set_to_none=True)
            loss = ((forward(net, rows[i][0])-targets[i])**2).mean()
            loss.backward()
            opt.step()
        for group in opt.param_groups:
            group['lr'] *= .9
        if ep == 0 or (ep+1)%5 == 0:
            print(mode, seed, tag, ep+1, round(time.monotonic()-start,1), flush=True)
    assert torch.isfinite(loss)
    np.savez(CACHE/f'{mode}-{seed}-{tag}.npz', mu=mu, sd=sd, caps=caps, train_ids=train_ids,
             **{k:v.detach().numpy() for k,v in net.state_dict().items()})


if __name__ == '__main__':
    mode = sys.argv[1]
    assert mode in ('type','hybrid')
    seed = int(sys.argv[2]) if len(sys.argv)>2 else 0
    data = load(mode)
    print('Loaded', mode, len(data), flush=True)
    for fold,(train_ids,test_ids) in enumerate(SPLITS):
        assert not set(GROUPS.iloc[train_ids]) & set(GROUPS.iloc[test_ids])
        train(mode, data, train_ids, fold, seed)
    if mode=='hybrid' and seed==0:
        train(mode, data, np.arange(len(data)), 'full', seed)
