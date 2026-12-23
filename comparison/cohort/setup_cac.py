from pathlib import Path
src=Path('../cac.py').read_text()
header,body=src.split('r=json.load',1)
body='r=json.load'+body
body=body.replace('../web/studio/data/PSO-L-CE5.json','window.json').replace("l,b,p=load_db(a); t,u=load_tf_db('human',a,b)","l,b,p=load_db(a)")
body=body[:body.index('print(a.shape')]+"""rates=json.load(open('../../rates.json'))
assert set(rates)==set(b)
"""+body[body.index('axes='):]
body=body.replace('out={}',"""# Cache normalized distances only for cells with a relevant receptor.
from abm import _torch_pairwise_distances
D=_torch_pairwise_distances(m._distance_coords,device='cpu')
D.fill_diagonal_(1)
lo=D[D>0].min()
D=((D-lo)/(D.max()-lo)*100).numpy()
clusters={k:np.array([c.id for c in v]) for k,v in m.clusters.items()}
out={}""")
body=body.replace(' saved=',""" active=[c for c in agents if c.expression[rec]>0]
 m.distances={c:{cl:D[c.id,idx].tolist() for cl,idx in clusters.items()} for c in active}
 saved=""")
body=body.replace('  m.step()',"""  m.ligs=m.calc_ligands()
  m.modify_db()
  m.output={};m.output2={};m.rec_score=[]
  for c in active:c.step()""")
Path('batch.py').write_text(header+'''import os,gc
def run():
'''+''.join(' '+s+'\n' for s in body.splitlines())+'''
for d in sorted(Path('.').glob('s[0-9]*'),key=lambda p:(p.name!='s083',p.name)):
 if not (d/'window.json').exists() or (d/'cac.npz').exists():continue
 print(d)
 os.chdir(d);run();os.chdir('..');gc.collect()
''')
