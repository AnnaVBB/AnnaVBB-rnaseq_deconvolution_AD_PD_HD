#!/usr/bin/env python3
"""Valida outputs HTML sem executar analises cientificas."""
from pathlib import Path
import csv,sys,re
root=Path.cwd()
paths=[('phase01','results/reports/01_phase01_complete.html'),
       ('ad_cohort','results/reports/02_ad_cohort_evaluation.html'),
       ('phase02','results/reports/03_cellular_deconvolution.html')]
out=root/'results/reports/21_reports_audit.tsv'
out.parent.mkdir(parents=True,exist_ok=True)
results=[]
for label,s in paths:
    p=root/s
    if not p.is_file():
        results.append(dict(report=label,path=s,bytes=0,missing_data_notices=0,status='FAIL_MISSING'));continue
    size=p.stat().st_size
    # HTML self_contained pode conter imagens em base64, por isso limitar leitura
    # para procura de texto. Abre todo o arquivo para contar avisos de ausencias.
    body=p.read_text(encoding='utf-8',errors='replace')
    n_missing=body.count('Dados não disponíveis nesta execução.')
    status='PASS' if size>10_000 and '<html' in body.lower() and not n_missing else ('PASS_WITH_WARNINGS' if size>10_000 and '<html' in body.lower() else 'FAIL_HTML')
    results.append(dict(report=label,path=s,bytes=size,missing_data_notices=n_missing,status=status))
with out.open('w',encoding='utf-8',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(results[0]),delimiter='\t');writer.writeheader();writer.writerows(results)
for r in results:print(r['status'],r['report'],r['bytes'],'bytes,',r['missing_data_notices'],'missing-data notices')
print('Report audit:',out)
if any(r['status'].startswith('FAIL') for r in results):sys.exit(1)
