#!/usr/bin/env python3
"""Preview/apply only 13–14 Snakemake append; preserve existing pipeline."""
from pathlib import Path
from datetime import datetime
import argparse, shutil
p=argparse.ArgumentParser();p.add_argument('--apply',action='store_true');args=p.parse_args()
w=Path('workflow/Snakefile_phase02.smk');frag=Path('workflow/phase02_13_14_rules.smk')
if not w.is_file() or not frag.is_file():raise SystemExit('Run in repository root after extracting package')
a=w.read_text(encoding='utf-8');b=frag.read_text(encoding='utf-8')
marker='# BEGIN PHASE02 INFERENCE 13_14 - APPEND ONCE'
if marker in a:print('SKIP: stage 13–14 rules already installed');raise SystemExit(0)
if '# BEGIN PHASE02 ADJUSTED MODELS 10_11 - APPEND ONCE' not in a:
    raise SystemExit('Missing 10–11 rules: install prior workflow block first')
if not args.apply:
    print('PREVIEW: append audit + 10 figures from frozen 11/11b/14 tables; no statistical rerun')
    print('Use --apply to change workflow/Snakefile_phase02.smk');raise SystemExit(0)
Path('backups').mkdir(exist_ok=True)
backup=Path('backups')/f'Snakefile_phase02_before_13_14_{datetime.now():%Y%m%d_%H%M%S}.smk'
shutil.copy2(w,backup)
w.write_text(a.rstrip()+'\n\n'+b.rstrip()+'\n',encoding='utf-8')
print('PASS: appended inference rules; backup:',backup)
