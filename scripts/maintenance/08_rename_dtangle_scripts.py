#!/usr/bin/env python3
"""Dry-run by default. Safely rename only dtangle script filenames to English."""
from __future__ import annotations

import argparse
import datetime as dt
import pathlib
import zipfile

BASE = pathlib.Path('scripts/phase02_deconvolution')
RENAMES = {
    '08b_auditar_marcadores_dtangle.R': '08b_audit_dtangle_markers.R',
    '08c_sensibilidade_referencia_normalizacao_dtangle.R': '08c_dtangle_reference_normalization_sensitivity.R',
    '08d_validacao_sintetica_dtangle.R': '08d_validate_dtangle_synthetic.R',
    '08e_reproduzir_dtangle_orientador.R': '08e_reproduce_advisor_dtangle.R',
    '08f_validacao_sintetica_dtangle_08e.R': '08f_validate_dtangle_08e_synthetic.R',
    '08g_validar_media_pseudobulk_doador_dtangle.R': '08g_validate_donor_mean_pseudobulk_dtangle.R',
    '08h_comparar_marcadores_orientador.R': '08h_compare_advisor_markers.R',
}
EXTS = {'.R','.Rmd','.smk','.md','.txt','.py','.yml','.yaml','.json'}


def references():
    candidates = []
    for root in (pathlib.Path('scripts'), pathlib.Path('workflow'), pathlib.Path('docs')):
        if root.is_dir():
            candidates.extend(p for p in root.rglob('*') if p.is_file() and p.suffix in EXTS)
    if pathlib.Path('README.md').is_file():
        candidates.append(pathlib.Path('README.md'))
    changes = {}
    for p in candidates:
        if p.name == pathlib.Path(__file__).name:
            continue
        try:
            old = p.read_text(encoding='utf-8')
        except UnicodeError:
            continue
        new = old
        for before, after in RENAMES.items():
            new = new.replace(before, after)
        if new != old:
            changes[p] = (old, new)
    return changes


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--apply', action='store_true', help='Backup, rename and update references')
    args = ap.parse_args()
    for old, new in RENAMES.items():
        a, b = BASE / old, BASE / new
        if not a.is_file():
            raise SystemExit(f'Missing original: {a}. Already renamed? Stop and inspect.')
        if b.exists():
            raise SystemExit(f'Target already exists: {b}. Stop to avoid overwrite.')
    refs = references()
    print('Planned filename renames:',len(RENAMES))
    for old, new in RENAMES.items():
        print(' ',old,'=>',new)
    print('Files containing textual references to update:',len(refs))
    for f in sorted(refs):
        print(' ',f)
    if not args.apply:
        print('DRY RUN ONLY. To apply after reviewing, run with --apply.')
        return
    backups = pathlib.Path('backups')
    backups.mkdir(exist_ok=True)
    dest = backups / ('dtangle_english_rename_'+dt.datetime.now().strftime('%Y%m%d_%H%M%S')+'.zip')
    with zipfile.ZipFile(dest,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for old in RENAMES:
            p=BASE / old
            z.write(p,arcname=str(p))
        for p in refs:
            if p not in [BASE / old for old in RENAMES]:
                z.write(p,arcname=str(p))
    print('Backup:',dest)
    for old, new in RENAMES.items():
        (BASE/old).rename(BASE/new)
    for p, (old_text,new_text) in refs.items():
        new_path = BASE / RENAMES[p.name] if p.parent == BASE and p.name in RENAMES else p
        new_path.write_text(new_text,encoding='utf-8')
    print('PASS: English names installed and textual references updated.')


if __name__ == '__main__':
    main()
