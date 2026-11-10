#!/usr/bin/env python3
"""Static path and file-name verification for the Phase 01c delivery."""
from pathlib import Path
import sys
base=Path('scripts/phase01c_ROSMAP')
expected={
 '00_audit.R':'audit',
 '01_prepare_metadata.R':'metadata',
 '02_prepare_counts.R':'counts',
 '03_harmonize_genes.R':'harmonization',
 '04_qc_counts.R':'qc',
 '05_deseq2.R':'deseq2',
 '06_pathway_enrichment.R':'enrichment',
 '07_compare_AD_candidates.R':'comparison_GSE125583',
}
failures=0
for name,section in expected.items():
 p=base/name
 if not p.exists():
  print('FAIL missing:',p); failures+=1; continue
 t=p.read_text()
 if '"candidate_ROSMAP"' in t or 'results/candidate_ROSMAP' in t:
  print('FAIL legacy path:',p); failures+=1; continue
 if '"phase01"' not in t or '"ROSMAP"' not in t:
  print('FAIL new root:',p); failures+=1; continue
 if name in ['04_qc_counts.R','05_deseq2.R','06_pathway_enrichment.R','07_compare_AD_candidates.R']:
  if 'source("scripts/visualization/00_plot_style.R")' not in t or 'tcc_ggsave(' not in t:
   print('FAIL visual module/export:',p); failures+=1; continue
 print('PASS:', p, 'area:',section)
for x in ['workflow/Snakefile_phase01c.smk',
          'scripts/visualization/00_plot_style.R',
          'scripts/visualization/99_validate_phase01c_outputs.py']:
 if not Path(x).exists(): print('FAIL missing:',x); failures+=1
print('PASS: estrutura e caminhos estaticos OK' if not failures else f'FAIL: {failures} erros')
sys.exit(bool(failures))
