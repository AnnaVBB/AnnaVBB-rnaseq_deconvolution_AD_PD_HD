#!/usr/bin/env python3
"""Non-destructive preflight. Run from the repository root."""
from pathlib import Path
import re, sys
root = Path.cwd()
phase = root / "scripts" / "phase01"
workflow = root / "workflow" / "Snakefile_phase01.smk"
expected = {
    "00_audit_raw_data.R": "audit",
    "01_prepare_metadata.R": "metadata",
    "02_prepare_counts.R": "counts",
    "03_harmonize_genes.R": "harmonization",
    "04_qc_counts.R": "qc",
    "05_deseq2.R": "deseq2",
    "06_pathway_enrichment.R": "enrichment",
    "07_cross_disease_integration.R": "integration",
}
issues=[]
print(f"Repo atual: {root.resolve()}")
for filename,sub in expected.items():
    f=phase/filename
    if not f.is_file():
        print(f"FALHA: {f} ausente")
        issues.append(str(f)); continue
    content=f.read_text(encoding='utf8')
    found=re.findall(r'(?m)^output_dir\s*<-\s*[\"\']([^\"\']+)[\"\']',content)
    desired=f"results/phase01/core/{sub}"
    good=found==[desired]
    print(f"{'PASS' if good else 'FALHA'} | {filename}: {found} | esperado {desired}")
    if not good: issues.append(filename+' output_dir')
    # All hard-coded results paths in this isolated Phase 01 should be scoped.
    other=set(re.findall(r'results/(?!phase01/core/)[A-Za-z0-9_./-]+', content))
    if other:
        print(f"AVISO: caminhos legados em {filename}: {sorted(other)[:8]}")
        issues.append(filename+' old result paths')
if not workflow.is_file():
    print('FALHA: workflow/Snakefile_phase01.smk ausente'); issues.append('Snakefile')
else:
    t=workflow.read_text(encoding='utf8')
    for needle in ('results/phase01/core/audit/00_gene_universe_audit.tsv',
                   'scripts/phase01/01_prepare_metadata.R',
                   'results/phase01/core/visualization/phase01_png_audit.tsv'):
        if needle not in t and needle != 'scripts/phase01/01_prepare_metadata.R':
            print('FALHA: Snakefile sem '+needle); issues.append('Snakefile: '+needle)
    # For script name, Snakefile uses BASE f-string.
    if '01_prepare_metadata.R' not in t:
        print('FALHA: Snakefile sem 01_prepare_metadata.R'); issues.append('Snakefile metadata')
print('WARN: o renv pode reportar out-of-sync independentemente deste teste.')
if issues:
    print('\nFALHOU:',len(issues),'problema(s)'); sys.exit(1)
print('\nPASS: estrutura dos 8 scripts e Snakefile consistente (sem executar o R).')
