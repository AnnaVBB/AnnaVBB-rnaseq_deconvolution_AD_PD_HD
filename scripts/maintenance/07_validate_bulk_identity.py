#!/usr/bin/env python3
"""Cross-check 05 identity outputs; does not read/modify RDS objects."""
from pathlib import Path
import csv
import sys
ROOT=Path('results/phase02/bulk_preparation_id_review')
M=ROOT/'05_sample_identity_map.tsv'
S=ROOT/'05_shared_HD_PD_controls.tsv'
STATUS=ROOT/'05_status.tsv'
for f in (M,S,STATUS):
    if not f.is_file(): sys.exit(f'MISSING: {f} (run 05 in isolated staging first)')

def read(path):
    with path.open(newline='') as f: return list(csv.DictReader(f, delimiter='\t'))
rows=read(M); shared=read(S); status=read(STATUS)
hd=[r for r in rows if r['dataset']=='GSE64810']
pd=[r for r in rows if r['dataset']=='GSE68719']
if (len(hd),len(pd),len(shared))!=(69,73,44):
    sys.exit('FAIL: expected 69 HD, 73 PD and 44 shared controls')
for ds, rs in [('HD',hd),('PD',pd)]:
    ids=[r['sample_id'] for r in rs]
    if len(ids)!=len(set(ids)) or any(r['sample_id']!=r['study_sample_id'] for r in rs):
        sys.exit(f'FAIL: {ds} canonical IDs are not unique study IDs')
HD={r['sample_id']:r for r in hd if r['group']=='Control'}
PD={r['sample_id']:r for r in pd if r['group']=='Control'}
if len(set(HD)&set(PD))!=44: sys.exit('FAIL: not 44 shared control identities')
if any(r['PD_original_gsm']!=r['HD_geo_accession'] for r in shared):
    sys.exit('FAIL: PD original_gsm != HD GSM')
failed=[r for r in status if r.get('status')=='FAIL']
if failed: sys.exit('FAIL: 05_status.tsv includes FAIL')
print('PASS: 69 HD, 73 PD, 44 shared controls; matching source GEO aliases; no 05 FAIL')
