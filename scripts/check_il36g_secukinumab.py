"""Read the GSE137218 series matrix (.txt.gz); emit paired lesional changes."""
import csv
import gzip
import re
import sys
from statistics import median

# Clariom D cluster mapped by Thermo Fisher assay Hs00219742_m1
with gzip.open(sys.argv[1], "rt") as matrix:
    for row in csv.reader(matrix, delimiter="\t"):
        if not row:
            continue
        if row[0] == "!Sample_title":
            titles = row[1:]
        if row[0] == "TC0200008945.hg.1":
            levels = row[1:]
            break
    else:
        raise ValueError("IL36G transcript cluster missing")

patients = {}
for title, level in zip(titles, levels, strict=True):
    match = re.fullmatch(r"Biopsy patient\s*(\d+) lesional skin day (\d+)", title, re.I)
    if not match:
        if "nonlesional" not in title.lower():
            raise ValueError(title)
        continue
    patient, day = map(int, match.groups())
    series = patients.setdefault(patient, {})
    if day in series:
        raise ValueError(title)
    series[day] = float(level)
print("day\tpairs\tdecreased\tmedian_paired_difference")
for day in (4, 14, 42, 84):
    changes = [s[day]-s[0] for s in patients.values() if 0 in s and day in s]
    print(day,len(changes),sum(d<0 for d in changes),round(median(changes),4),sep="\t")
