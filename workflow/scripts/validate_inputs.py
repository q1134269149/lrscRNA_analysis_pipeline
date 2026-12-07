"""Validate sample/config paths without launching scientific tools."""
import argparse
import gzip
from pathlib import Path
import yaml
from common import samples,validate_config,validate_sashimi
from quantify import annotation

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--config',default='config/config.yaml')
p.add_argument('--check-files',action='store_true')
a=p.parse_args()
c=yaml.safe_load(Path(a.config).read_text(encoding='utf-8')); validate_config(c)
rows=samples(c['samples'])
sc=yaml.safe_load(Path(c['sashimi']['config']).read_text(encoding='utf-8'))
validate_sashimi(sc,rows)
paths=list(c['reference'].values())+[r['fastq'] for r in rows.values()]
if sc['enabled'] and any(g.get('cell_types') for p in sc['plots'].values() for g in p['groups']):
    paths.append(sc['cells_tsv'])
if a.check_files:
    missing=[x for x in paths if not Path(x).exists()]
    if missing: raise SystemExit('Missing inputs:\n'+'\n'.join(missing))
    annotation(c['reference']['gtf'])
    if sc['enabled'] and sc.get('cells_tsv') and sc['cells_tsv'] in paths:
        import csv
        with open(sc['cells_tsv'],encoding='utf-8-sig',newline='') as fh:
            columns=set(csv.DictReader(fh,delimiter='\t').fieldnames or [])
        if not {'sample','barcode','celltype'}.issubset(columns): raise ValueError('sashimi.cells_tsv requires sample,barcode,celltype')
    for name,row in rows.items():
        opener=gzip.open if row['fastq'].endswith('.gz') else open
        with opener(row['fastq'],'rt') as fh: lines=[fh.readline().rstrip() for _ in range(4)]
        if not lines[0].startswith('@') or not lines[2].startswith('+') or len(lines[1])!=len(lines[3]): raise ValueError('Invalid FASTQ: '+name)
print(f'Validated {len(rows)} sample rows'+(' and input files.' if a.check_files else '; use --check-files after supplying data.'))
