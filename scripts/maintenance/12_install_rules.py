#!/usr/bin/env python3
from pathlib import Path
from datetime import datetime
import argparse, shutil
parser=argparse.ArgumentParser();parser.add_argument('--apply',action='store_true');args=parser.parse_args()
w=Path('workflow/Snakefile_phase02.smk');frag=Path('workflow/phase02_12_bmind_rules.smk')
if not w.is_file() or not frag.is_file():raise SystemExit('Run at repository root; missing Snakefile or fragment')
a=w.read_text(encoding='utf-8');b=frag.read_text(encoding='utf-8')
marker='# BEGIN PHASE02 BMIND EXPLORATORY 12 - APPEND ONCE'
if marker in a:print('SKIP: already installed');raise SystemExit(0)
if not args.apply:
    print('PREVIEW: append opt-in read-only bMIND inventory/figures; no MCMC')
    print('Target: phase02_bmind_exploratory');raise SystemExit(0)
Path('backups').mkdir(exist_ok=True)
bk=Path('backups')/f'Snakefile_phase02_before_bmind_{datetime.now():%Y%m%d_%H%M%S}.smk'
shutil.copy2(w,bk);w.write_text(a.rstrip()+'\n\n'+b.rstrip()+'\n',encoding='utf-8')
print('PASS: appended bMIND optional target. Backup:',bk)
