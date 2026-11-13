#!/usr/bin/env python3
"""Structural (non-executing) preflight of unified TCC workflow."""
import ast
from pathlib import Path
import json
import re
import sys

ROOT=Path.cwd()
REQUIRED=[
    'workflow/Snakefile', 'workflow/Snakefile_phase01.smk',
    'workflow/Snakefile_phase01b.smk','workflow/Snakefile_phase01c.smk',
    'workflow/Snakefile_phase02.smk','workflow/Snakefile_phase02_reference.smk',
    'scripts/maintenance/20_audit_global_workflow.py',
    'scripts/phase02_deconvolution/14_shared_control_aware_inference.R',
    'scripts/phase02_deconvolution/11_fit_adjusted_deconvolution_models.R',
    'scripts/phase02_deconvolution/09_compare_deconvolution_methods.R',
    'scripts/visualization/00_plot_style.R',
    'renv.lock', 'README.md'
]
missing=[x for x in REQUIRED if not (ROOT/x).is_file()]
for x in REQUIRED:
    print(('MISSING' if x in missing else 'PASS'),x)
if missing:
    sys.exit('BLOCKED: missing required files')
main=(ROOT/'workflow/Snakefile').read_text()
for module in ['Snakefile_phase01.smk','Snakefile_phase01b.smk','Snakefile_phase01c.smk','Snakefile_phase02_reference.smk','Snakefile_phase02.smk']:
    assert "snakefile: '"+module+"'" in main, module
assert "rule all:" in main
assert 'configfile: "config/config.yaml"' not in main
p01b=(ROOT/'workflow/Snakefile_phase01b.smk').read_text()
assert 'GSE125583_deseq2_adjusted_results.tsv' in p01b
# Shell format placeholders are resolved by Snakemake, not by module Python globals.
# Keep module-local paths in rule params so `use rule * from module` works.
for phase, audit_rule in [
    ('phase01b', 'audit_phase01b_figures'),
    ('phase01c', 'audit_phase01c_figures'),
]:
    source = (ROOT / f'workflow/Snakefile_{phase}.smk').read_text()
    assert '{BASE}' not in source, f'{phase}: unresolved module variable in shell'
    block = source.split('rule ' + audit_rule + ':', 1)[1].split('\nrule ', 1)[0]
    assert 'root=BASE' in block and '{params.root}' in block, f'{phase}: missing rule parameter for root'
    print('PASS module audit root:', phase)
for p in (ROOT/'scripts/maintenance').glob('20_*.py'):
    ast.parse(p.read_text(), filename=str(p))
r=json.loads((ROOT/'renv.lock').read_text())
missing_packages=[p for p in ['DESeq2','MuSiC','BisqueRNA','dtangle','MIND'] if p not in r.get('Packages',{})]
if missing_packages:
    print('WARNING: renv.lock missing packages:',', '.join(missing_packages))
print('PASS: static preflight; Snakemake dry-run and R execution remain necessary')
