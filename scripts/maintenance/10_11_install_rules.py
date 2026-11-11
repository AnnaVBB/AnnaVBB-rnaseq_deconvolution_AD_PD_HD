#!/usr/bin/env python3
"""Append stage-10/11 rules to existing workflow; preview by default."""
from pathlib import Path
from datetime import datetime
import argparse, shutil
ap=argparse.ArgumentParser();ap.add_argument('--apply',action='store_true')
a=ap.parse_args()
workflow=Path('workflow/Snakefile_phase02.smk')
fragment=Path('workflow/phase02_10_11_rules.smk')
if not workflow.is_file() or not fragment.is_file():
    raise SystemExit('Missing workflow/phase02_10_11_rules.smk or base Snakefile. Run in repo root.')
old=workflow.read_text(encoding='utf-8'); content=fragment.read_text(encoding='utf-8')
marker='# BEGIN PHASE02 ADJUSTED MODELS 10_11 - APPEND ONCE'
if marker in old: print('SKIP: block already installed; no change'); raise SystemExit(0)
if '# BEGIN PHASE02 METHOD COMPARISON 09 - APPEND ONLY ONCE' not in old:
    raise SystemExit('Stage 09 rules are not installed; refusing to modify older Snakefile')
if not a.apply:
    print('PREVIEW: append audit + 9 figures from historical 11 and 11b outputs; no re-fitting')
    print('Target: snakemake -s workflow/Snakefile_phase02.smk --cores 1 phase02_adjusted_models')
    print('Run with --apply only after review')
    raise SystemExit(0)
backupdir=Path('backups');backupdir.mkdir(exist_ok=True)
backup=backupdir/f'Snakefile_phase02_before_10_11_{datetime.now():%Y%m%d_%H%M%S}.smk'
shutil.copy2(workflow,backup)
workflow.write_text(old.rstrip()+'\n\n'+content+'\n',encoding='utf-8')
print('PASS: Stage 10–11b appended; backup:',backup)
