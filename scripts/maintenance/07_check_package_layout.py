#!/usr/bin/env python3
"""Verify that updated code is installed at expected paths (no R execution)."""
from pathlib import Path
p05=Path('scripts/phase02_deconvolution/05_prepare_bulk_deconvolution.R')
p07=Path('scripts/phase02_deconvolution/07_run_BisqueRNA.R')
r=Path('scripts/visualization/07_regenerate_bisque_figures.R')
w=Path('workflow/Snakefile_phase02.smk')
for x in (p05,p07,r,w):
    if not x.exists(): raise SystemExit(f'MISSING {x}')
s05=p05.read_text()
s07=p07.read_text()
sr=r.read_text()
sw=w.read_text()
checks={
    '05 canonical keys': 'analytic_ids <- study_ids' in s05,
    '05 44 control check': '05_shared_HD_PD_controls.tsv' in s05 and '44L' in s05,
    '05 independent staging': 'TCC_PHASE02_BULK_RESULT_ROOT' in s05,
    '07 correct AD roles': 'cohort_role=c("validation", "principal", "principal", "principal")' in s07,
    '07 refit protection': 'BISQUE_ALLOW_REFIT' in s07 and 'BisqueRNA_refit_review' in s07,
    '07 renderer 600 dpi': 'dpi=600' in sr and 'tcc_ggsave' in sr,
    '07 no solver rerun': 'ReferenceBasedDecomposition(' not in sr,
    'Snakefile Bisque target': 'rule phase02_bisque:' in sw,
    'Snakefile identity staging target': 'rule phase02_bulk_identity:' in sw,
    'Snakefile requires numerical parity': '05_matrix_parity.tsv' in sw,
    'Snakefile MuSiC target preserved': 'rule phase02_music:' in sw,
}
for k,v in checks.items(): print(('PASS' if v else 'FAIL'),k)
if not all(checks.values()): raise SystemExit('INSTALL/STATIC CHECK FAILED')
print('PASS: expected files installed and main safety guardrails present.')
