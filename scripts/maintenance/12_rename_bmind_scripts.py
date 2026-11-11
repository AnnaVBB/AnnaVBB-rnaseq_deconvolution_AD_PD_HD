#!/usr/bin/env python3
"""Safely rename 12–12f scientific scripts; no mathematical edits."""
from pathlib import Path
from datetime import datetime
import argparse, tarfile
p=argparse.ArgumentParser();p.add_argument('--apply',action='store_true');args=p.parse_args()
folder=Path('scripts/phase02_deconvolution')
changes={
'12_piloto_bMIND.R':'12_bmind_technical_pilot.R',
'12b_diagnosticar_bMIND.R':'12b_diagnose_bmind_mcmc.R',
'12c_verificar_implementacao_bMIND.R':'12c_verify_bmind_implementation.R',
'12d_sensibilidade_prior_residual.R':'12d_residual_prior_sensitivity.R',
'12e_confirmar_bMIND.R':'12e_confirm_bmind_diagnostics.R',
'12f_painel_estratificado_bMIND.R':'12f_stratified_bmind_panel.R'}
for old,new in changes.items():
    if (folder/old).exists():print('RENAME',old,'->',new)
    elif (folder/new).exists():print('ALREADY',new)
    else:print('MISSING',old)
if not args.apply:
    print('Preview only. Run --apply to rename (no MCMC, no statistical edits).');raise SystemExit(0)
for old,new in changes.items():
    if (folder/old).exists() and (folder/new).exists():raise SystemExit('Both exist: '+old+' / '+new)
root=Path('.');targets=[p for loc in ('scripts','workflow','docs') for p in Path(loc).rglob('*') if p.is_file() and p.suffix in ('.R','.py','.smk','.Rmd','.md','.yaml','.yml','.txt') and p.stat().st_size<2_000_000 and not p.name.startswith('12_rename') ]
for old,new in changes.items():
    if not (folder/old).exists() and not (folder/new).exists():raise SystemExit('Missing script: '+old)
Path('backups').mkdir(exist_ok=True)
backup=Path('backups')/f'bmind_12_before_rename_{datetime.now():%Y%m%d_%H%M%S}.tar.gz'
with tarfile.open(backup,'w:gz') as tar:
    for old,new in changes.items():
        if (folder/old).exists():tar.add(folder/old)
    for file in targets:
        content=file.read_text(encoding='utf-8',errors='replace')
        if any(old in content for old in changes):tar.add(file)
for old,new in changes.items():
    if (folder/old).exists():(folder/old).rename(folder/new)
updates=0
for file in targets:
    if not file.exists():continue
    content=file.read_text(encoding='utf-8',errors='replace'); updated=content
    for old,new in changes.items():updated=updated.replace(old,new)
    if updated!=content:file.write_text(updated,encoding='utf-8');updates+=1
print('PASS: 12–12f names updated; referenced text files:',updates,'; backup:',backup)
