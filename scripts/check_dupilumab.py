"""Usage: python check_dupilumab.py GSE130588_series_matrix.txt.gz GPL570.annot.gz > dupilumab.json"""
import csv
import gzip
import json
import sys
from collections import defaultdict
from statistics import median

genes = ['SERPINB4', 'ALOX15', 'TNC', 'DPP4', 'SOCS1']
probes = {}
with gzip.open(sys.argv[2], 'rt') as stream:
    for line in stream:
        if line.startswith('!platform_table_begin'):
            break
    for row in csv.DictReader(stream, delimiter='\t'):
        if row.get('Gene symbol') in genes:
            probes[row['ID']] = row['Gene symbol']

meta, values = {}, defaultdict(list)
with gzip.open(sys.argv[1], 'rt') as stream:
    for row in csv.reader(stream, delimiter='\t'):
        if not row:
            continue
        if row[0] == '!Sample_characteristics_ch1':
            key = row[1].split(': ', 1)[0]
            meta[key] = [v.split(': ', 1)[-1] for v in row[1:]]
        elif row[0] == '!Sample_geo_accession':
            accessions = row[1:]
        elif row[0] == 'ID_REF':
            assert row[1:] == accessions
        elif row[0] in probes:
            values[probes[row[0]]].append(list(map(float, row[1:])))

results = {}
for gene in genes:
    assert len(values[gene]) == list(probes.values()).count(gene) > 0
    levels = defaultdict(dict)
    for i, estimates in enumerate(zip(*values[gene], strict=True)):
        if meta['treatment'][i] != 'Dupilumab' or meta['tissue'][i] != 'LS':
            continue
        patient, week = meta['subject id'][i], meta['time'][i]
        assert week not in levels[patient]
        levels[patient][week] = median(estimates)
    changes = [v['Week16']-v['Week0'] for v in levels.values() if 'Week16' in v and 'Week0' in v]
    results[gene] = dict(n=len(changes), delta=median(changes), down=sum(d<0 for d in changes),
                         up=sum(d>0 for d in changes), probes=[p for p,g in probes.items() if g==gene])
print(json.dumps(results, indent=2))
