#!/usr/bin/env python3
"""Install Snakefile stage 09 without overwriting the existing workflow."""
from pathlib import Path
from datetime import datetime
import argparse
import shutil

parser = argparse.ArgumentParser()
parser.add_argument('--apply', action='store_true', help='Apply after preview')
a = parser.parse_args()
workflow = Path('workflow/Snakefile_phase02.smk')
addition = Path('workflow/phase02_09_rules.smk')
if not workflow.exists() or not addition.exists():
    raise SystemExit('Missing workflow or stage-09 rules. Run in repo root.')
original = workflow.read_text(encoding='utf-8')
new = addition.read_text(encoding='utf-8')
marker = '# BEGIN PHASE02 METHOD COMPARISON 09 - APPEND ONLY ONCE'
if marker in original:
    print('SKIP: stage 09 is already installed; no change')
    raise SystemExit(0)
if not a.apply:
    print('PREVIEW: would add 3 stage-09 rules to', workflow)
    print('Historical 09 TSVs remain inputs; no scientific recalculation.')
    print('Run with --apply to install; a backup is made first.')
    raise SystemExit(0)
backupdir = Path('backups')
backupdir.mkdir(exist_ok=True)
backup = backupdir / ('Snakefile_phase02_before_09_' + datetime.now().strftime('%Y%m%d_%H%M%S') + '.smk')
shutil.copy2(workflow,backup)
workflow.write_text(original.rstrip()+'\n\n'+new+'\n',encoding='utf-8')
print('PASS: appended stage 09. Backup:',backup)
