#!/usr/bin/env python3
"""Static checks only; does not execute R or edit project files."""
from pathlib import Path
import re
import sys

BASE = Path('scripts/phase01b_GSE125583')
EXPECT = {
    '00_audit_GSE125583.R': 'audit',
    '01_prepare_metadata_GSE125583.R': 'metadata',
    '02_prepare_counts_GSE125583.R': 'counts',
    '03_harmonize_genes_GSE125583.R': 'harmonization',
    '04_qc_counts_GSE125583.R': 'qc',
    '05_deseq2_GSE125583.R': 'deseq2',
    '06_pathway_enrichment_GSE125583.R': 'enrichment',
    '07_compare_AD_datasets.R': 'comparison_AD',
}
miss = 0
for name, leaf in EXPECT.items():
    p=BASE/name
    if not p.is_file():
        print('FAIL: missing script',p);miss+=1; continue
    s=p.read_text(encoding='utf-8')
    expected = f'"results", "phase01", "GSE125583"'
    # f.p expressions are multiline in most scripts
    okay = expected in s and re.search(r'output_dir\s*<-\s*file\.path\(\s*"results"\s*,\s*"phase01"\s*,\s*"GSE125583"\s*,\s*"'+leaf+r'"',s) is not None
    if name.startswith('07_'):
        okay = okay and ('"results", "phase01", "core"' in s)
    if name.startswith(('04_','05_','06_','07_')):
        okay = okay and 'tcc_ggsave(' in s and "00_plot_style.R" in s
    print(('PASS' if okay else 'FAIL')+' | '+name+' | output: '+leaf)
    miss+=not okay
wf=Path('workflow/Snakefile_phase01b.smk')
if not wf.is_file():
    print('FAIL: missing workflow/Snakefile_phase01b.smk');miss+=1
else:
    script=wf.read_text()
    good=('rule phase01b_core:' in script and 'phase01b_figures_audit.tsv' in script and '08_integrate_AD_HD_PD_GSE125583.R' not in '\n'.join(line for line in script.splitlines() if line.strip().startswith('script =')))
    print(('PASS' if good else 'FAIL')+' | workflow/Snakefile_phase01b.smk')
    miss+=not good
print('PASS: 01b path and script checks' if not miss else f'FAIL: {miss} checks')
sys.exit(1 if miss else 0)
