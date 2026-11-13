#!/usr/bin/env python3
"""Verificacao estatica dos tres Rmd, estilo, renderer e regras Snakemake.
Nao executa R, nao altera tabelas nem presume que as saidas historicas existem.
"""
from pathlib import Path
import re, sys
ROOT=Path(__file__).resolve().parents[2]
checks=[]
def check(label, ok,detail=''):
    checks.append((label,bool(ok)))
    print(('PASS' if ok else 'FAIL')+': '+label+((' — '+detail) if detail else ''))

rmds={
'01_phase01_complete.Rmd':'results/phase01/core/integration/gene_integration.tsv',
'02_ad_cohort_evaluation.Rmd':'results/phase01/ROSMAP/comparison_GSE125583/AD_candidate_predefined_criteria_summary.tsv',
'03_cellular_deconvolution.Rmd':'results/deconvolution/Integrated_Comparison/14_joint/14_joint_inference_with_classification.tsv'
}
for name,key in rmds.items():
    p=ROOT/'scripts/reports'/name
    check('Rmd '+name,p.is_file() and p.stat().st_size>6000)
    if not p.is_file():continue
    s=p.read_text()
    count=s.count('```')
    check('chunks balance '+name,count%2==0 and s.count('```{r')>=10,
          f'{s.count("```{r")} blocos R')
    check('CSS/YAML '+name,'css: assets/tcc-report.css' in s and 'self_contained: true' in s)
    check('source critical '+name,key in s)
    check('orientation '+name,all(x in s for x in ('Interpreta','Limita')) or 'Interpretação' in s)

css=(ROOT/'scripts/reports/assets/tcc-report.css')
check('stylesheet',css.is_file() and css.stat().st_size>1400)
if css.is_file():
    cs=css.read_text().lower()
    for key,hexcol in (('AD','#7B2CBF'),('PD','#E75480'),('HD','#277DA1')):
        check(f'color {key}',hexcol.lower() in cs)
for x in ('scripts/reports/00_report_helpers.R','scripts/reports/render_tcc_reports.R',
          'workflow/Snakefile_reports.smk','workflow/Snakefile'):
    check('file '+x,(ROOT/x).is_file())
s=(ROOT/'workflow/Snakefile').read_text()
check('reports import','Snakefile_reports.smk' in s and 'use rule * from tcc_reports_mod as rpt_*' in s)
check('reports target',re.search(r'^rule reports:\s*$',s,re.M) is not None)
check('all includes three',all(x in s[:s.index('rule phase01:')] for x in (
    '01_phase01_complete.html','02_ad_cohort_evaluation.html','03_cellular_deconvolution.html')))
smk=(ROOT/'workflow/Snakefile_reports.smk').read_text()
check('read-only wiring','results/deconvolution/' not in smk and 'Rscript {input.runner:q}' in smk)
print(('PASS' if all(ok for _,ok in checks) else 'FAIL')+
      f': {sum(ok for _,ok in checks)}/{len(checks)} static checks')
sys.exit(0 if all(ok for _,ok in checks) else 1)
