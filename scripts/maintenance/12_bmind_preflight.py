#!/usr/bin/env python3
"""Read-only inventory of historical bMIND pilot outputs; never executes MCMC."""
import csv
from pathlib import Path

ROOT = Path('results/deconvolution/bMIND_pilot')
OUT = Path('results/phase02/bMIND_pilot')
OUT.mkdir(parents=True, exist_ok=True)
stages = ('12', '12b', '12c', '12d', '12e', '12f')
expected = {
    '12': ('12_fraction_readiness.tsv', '12_status.tsv'),
    '12b': ('12b_diagnostics.tsv', '12b_status.tsv'),
    '12c': ('12c_diagnostics.tsv', '12c_status.tsv'),
    '12d': ('12d_diagnostics.tsv', '12d_status.tsv'),
    '12e': ('12e_diagnostics.tsv', '12e_status.tsv'),
    '12f': ('12f_stratified_panel.tsv', '12f_status.tsv'),
}
rows = []
for stage in stages:
    folder = ROOT / stage
    for fname in expected[stage]:
        candidates = sorted(folder.rglob(fname)) if folder.exists() else []
        for p in candidates:
            rows.append({'stage':stage, 'file_type':fname, 'path':str(p),
                         'bytes':p.stat().st_size, 'status':'PRESENT' if p.stat().st_size else 'EMPTY'})
        if not candidates:
            rows.append({'stage':stage, 'file_type':fname, 'path':'', 'bytes':0, 'status':'NOT_AVAILABLE'})
manifest=OUT/'12_historical_inventory.tsv'
with manifest.open('w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=['stage','file_type','path','bytes','status'],delimiter='\t');w.writeheader();w.writerows(rows)
print('bMIND inventory:',manifest)
for stage in stages:
    these=[r for r in rows if r['stage']==stage]
    print(stage, 'PRESENT',sum(r['status']=='PRESENT' for r in these),
          'NOT_AVAILABLE',sum(r['status']=='NOT_AVAILABLE' for r in these))
print('NOTE: file presence does not establish convergence, validity of priors or biological CTS-DE.')
