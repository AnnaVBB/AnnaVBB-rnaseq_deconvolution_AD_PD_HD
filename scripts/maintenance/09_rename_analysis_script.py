#!/usr/bin/env python3
"""Optional English filename change. Does not run or edit the analysis itself."""
from pathlib import Path
from datetime import datetime
import argparse
import shutil

parser = argparse.ArgumentParser()
parser.add_argument('--apply',action='store_true')
args=parser.parse_args()
old = Path('scripts/phase02_deconvolution/09_compare_deconvolution_methods.R')
new = Path('scripts/phase02_deconvolution/09_compare_deconvolution_methods.R')
if not old.exists():
    if new.exists():
        print('PASS: 09 script already has an English filename')
        raise SystemExit(0)
    raise SystemExit('Missing 09 script in both old and new names')
if new.exists():
    raise SystemExit('Both old and new files exist; resolve duplicates manually')
if not args.apply:
    print('PREVIEW:',old,'->',new)
    print('Only the filename and exact textual references will be updated.')
    raise SystemExit(0)
backup = Path('backups')
backup.mkdir(exist_ok=True)
backup_path = backup / ('09_original_before_rename_' + datetime.now().strftime('%Y%m%d_%H%M%S') + '.R')
shutil.copy2(old,backup_path)
old.rename(new)
for folder in (Path('scripts'),Path('workflow'),Path('reports')):
    if not folder.is_dir():
        continue
    for file in folder.rglob('*'):
        if file.suffix not in ('.R','.Rmd','.smk','.py','.md'):
            continue
        if file == Path(__file__):
            continue
        text = file.read_text(encoding='utf-8',errors='replace')
        if old.name in text:
            file.write_text(text.replace(old.name,new.name),encoding='utf-8')
print('PASS: renamed 09 script and exact references. Backup:',backup_path)
