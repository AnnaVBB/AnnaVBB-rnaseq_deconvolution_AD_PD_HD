#!/usr/bin/env python3
"""Review/apply English names for phase02 10–11 scripts, with backups.

Does not edit scientific calculations. To avoid accidental changes, only exact
basename references in project code/docs are replaced. No results touched.
"""
from pathlib import Path
from datetime import datetime
import argparse, tarfile

MAP={
 '10_auditar_metadata_deconvolucao.R':'10_audit_deconvolution_metadata.R',
 '10b_recuperar_covariaveis_GEO_SOFT.R':'10b_recover_geo_soft_covariates.R',
 '10c_cruzar_controles_HD_PD.R':'10c_match_hd_pd_shared_controls.R',
 '10d_preparar_metadados_HD_PD_ROSMAP.R':'10d_prepare_hd_pd_rosmap_metadata.R',
 '10e_preparar_extensoes_e_auditar_desenhos.R':'10e_prepare_extensions_and_audit_designs.R',
 '11_modelos_ajustados_deconvolucao.R':'11_fit_adjusted_deconvolution_models.R',
 '11b_modelos_agrupamentos_celulares.R':'11b_fit_grouped_cell_models.R',
 '11u_PD_contrastes_sem_ajuste.R':'11u_pd_unadjusted_contrasts.R',
}
parser=argparse.ArgumentParser();parser.add_argument('--apply',action='store_true');a=parser.parse_args()
BASE=Path('scripts/phase02_deconvolution')
if not BASE.is_dir(): raise SystemExit('Missing scripts/phase02_deconvolution; run in repo root')
changes=[];renames=[]
for old,new in MAP.items():
    src=BASE/old;dest=BASE/new
    if src.exists() and dest.exists(): raise SystemExit(f'CONFLICT: both {src} and {dest} exist. No changes.')
    if src.exists(): renames.append((src,dest))
    elif not dest.exists(): raise SystemExit(f'MISSING: {src} and {dest}. No changes.')

roots=[Path('scripts'),Path('workflow'),Path('docs')]
paths=[]
for r in roots:
    if r.exists():
        paths.extend(p for p in r.rglob('*') if p.is_file() and p.suffix.lower() in {'.r','.rmd','.smk','.md','.py','.txt','.yaml','.yml','.json'})
paths += [p for p in [Path('README.md'),Path('Snakefile')] if p.exists()]
for p in paths:
    # Never rewrite this installer: changing MAP keys would break idempotence.
    if p.resolve()==Path(__file__).resolve(): continue
    try: txt=p.read_text(encoding='utf-8')
    except UnicodeDecodeError: continue
    revised=txt
    for old,new in MAP.items():revised=revised.replace(old,new)
    if revised!=txt:changes.append((p,txt,revised))
print('PREVIEW — stage 10–11b English renames:')
for src,dst in renames: print(f'  RENAME {src} -> {dst}')
for p,_,_ in changes: print('  UPDATE REFERENCES:',p)
print(f'Changes: {len(renames)} renames; {len(changes)} text files')
if not a.apply:
    print('No files modified. Apply with --apply after visual audit.')
    raise SystemExit(0)
if not renames and not changes:
    print('SKIP: already renamed');raise SystemExit(0)
backupdir=Path('backups');backupdir.mkdir(exist_ok=True)
backup=backupdir/f'phase02_10_11_english_names_{datetime.now():%Y%m%d_%H%M%S}.tar.gz'
with tarfile.open(backup,'w:gz') as t:
    for src,_ in renames:t.add(src,arcname=str(src))
    for p,_,_ in changes:
        if p not in [src for src,_ in renames]:t.add(p,arcname=str(p))
# Update references before moving files. The old files are fully backed up.
for p,_,revised in changes:p.write_text(revised,encoding='utf-8')
for src,dst in renames:src.rename(dst)
print('PASS: names/references updated. Backup:',backup)
