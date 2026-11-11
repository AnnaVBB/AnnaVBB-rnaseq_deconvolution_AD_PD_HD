#!/usr/bin/env python3
"""Opt-in, idempotent installation of optional bMIND review rules; no analysis run."""
from pathlib import Path
import argparse
import shutil
from datetime import datetime

parser = argparse.ArgumentParser()
parser.add_argument('--apply', action='store_true')
args = parser.parse_args()
workflow = Path('workflow/Snakefile_phase02.smk')
fragment = Path('workflow/phase02_12_bmind_review_rules.smk')
if not workflow.is_file():
    raise SystemExit(f'Snakefile missing: {workflow}')
if not fragment.is_file():
    raise SystemExit(f'Rules missing: {fragment}')
base = workflow.read_text(encoding='utf-8')
if 'rule phase02_bmind_exploratory:' not in base:
    raise SystemExit('Install the previous optional bMIND rules first')
mark = '# BEGIN PHASE02 BMIND DIAGNOSTICS REVIEW V2'
if mark in base:
    print('PASS: bMIND diagnostics rules already present; no changes made')
    raise SystemExit(0)
print('PREVIEW: add optional target phase02_bmind_review (no MCMC)')
if args.apply:
    backup = Path('backups') / f'Snakefile_phase02_before_bmind_diagnostics_{datetime.now():%Y%m%d_%H%M%S}.smk'
    backup.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(workflow, backup)
    workflow.write_text(base.rstrip() + '\n\n' + fragment.read_text(encoding='utf-8') + '\n', encoding='utf-8')
    print(f'PASS: installed bMIND diagnostic review; backup: {backup}')
else:
    print('No files modified; run with --apply to install')
