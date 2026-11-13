#!/usr/bin/env python3
"""Audit artifacts produced by the unified Snakemake pipeline (read only).

Important: this audits presence and existing export/quality flags, NOT scientific
reproducibility of historical cell fractions or fitted regression models.
"""
import argparse
import csv
import os
from pathlib import Path
import re
import sys

REQUIRED = {
    'phase01_core': 'results/phase01/core/visualization/phase01_png_audit.tsv',
    'phase01b_GSE125583': 'results/phase01/GSE125583/visualization/phase01b_figures_audit.tsv',
    'phase01c_ROSMAP': 'results/phase01/ROSMAP/visualization/phase01c_figures_audit.tsv',
    'mathys_status': 'results/phase02/mathys2019/marker_derivation/04_marker_derivation_status.tsv',
    'bulk_identity': 'results/phase02/bulk_preparation_id_review/05_identity_verification.txt',
    'bulk_matrix_parity': 'results/phase02/bulk_preparation_id_review/05_matrix_parity.tsv',
    'music_figures': 'results/phase02/MuSiC/figures/06_figure_audit.tsv',
    'bisque_figures': 'results/phase02/BisqueRNA/figures/07_figure_audit.tsv',
    'dtangle_figures': 'results/phase02/dtangle/figures/08_figure_audit.tsv',
    'method_figures': 'results/phase02/method_comparison/figures/09_figure_audit.tsv',
    'dtangle_provenance': 'results/phase02/method_comparison/09_dtangle_primary_provenance.tsv',
    'adjusted_figures': 'results/phase02/adjusted_models/figures/10_11_figure_audit.tsv',
    'inference_figures': 'results/phase02/transdiagnostic_inference/figures/13_14_figure_audit.tsv',
}

def read_tsv(path):
    with open(path, 'r', encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))

def check(name, path):
    p=Path(path)
    if not p.is_file() or p.stat().st_size==0:
        return dict(component=name,path=path,records=0,passes=0,failures=1,other=0,status='FAIL',detail='Missing or empty')
    if p.suffix=='.txt':
        contents=p.read_text(encoding='utf-8', errors='replace')
        # Unambiguous positive check of 44 canonical shared controls.
        ok=bool(re.search(r'PASS.*44\s+shared\s+controls', contents, re.IGNORECASE))
        return dict(component=name,path=path,records=1,passes=int(ok),failures=int(not ok),other=0,status='PASS' if ok else 'FAIL',detail='Require documented PASS / 44 shared controls')
    records=read_tsv(path)
    if not records:
        return dict(component=name,path=path,records=0,passes=0,failures=1,other=0,status='FAIL',detail='Empty table')
    fields=list(records[0].keys())
    status_key=next((k for k in fields if k and k.strip().lower() in ('status','result','validation')),None)
    values=[str(r.get(status_key,'')).strip().upper() for r in records] if status_key else []
    n_pass=sum(v=='PASS' for v in values)
    n_bad=sum(v in ('FAIL','ERROR','MISSING','INVALID') for v in values)
    n_other=len(records)-n_pass-n_bad
    if status_key:
        outcome='FAIL' if n_bad else 'PASS' if n_other==0 else 'PARTIAL'
        detail=f'Status column: {status_key}; partial results are not all PASS'
    else:
        outcome='EXISTS_ONLY'
        detail='No status column; content not independently validated'
    if name=='dtangle_provenance':
        if len(records)!=4 or not status_key or n_pass!=4:
            outcome='FAIL'; detail='Expected four datasets with status PASS'
        else:
            try:
                diffs=[float(r['max_abs_diff']) for r in records]
                mismatches=[int(r['n_mismatch']) for r in records]
                if any(d!=0 for d in diffs) or any(n!=0 for n in mismatches):
                    outcome='FAIL'; detail='Nonzero dtangle primary provenance mismatch'
            except (ValueError, KeyError):
                outcome='FAIL'; detail='Could not verify dtangle mismatch fields'
    if name=='bulk_matrix_parity':
        # 24 comparisons: 2 cohorts * (4 matrix subsets) * (3 transformations)
        if len(records)!=24 or not status_key or n_pass!=24:
            outcome='FAIL'; detail='Expected 24 numeric HD/PD comparisons marked PASS'
    return dict(component=name,path=path,records=len(records),passes=n_pass,failures=n_bad,other=n_other,status=outcome,detail=detail)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output-audit',required=True)
    parser.add_argument('--output-summary',required=True)
    args=parser.parse_args()
    results=[check(k,v) for k,v in REQUIRED.items()]
    failed=[r for r in results if r['status']=='FAIL']
    partial=[r for r in results if r['status'] in ('PARTIAL','EXISTS_ONLY')]
    audit=Path(args.output_audit); summary=Path(args.output_summary)
    audit.parent.mkdir(parents=True,exist_ok=True)
    summary.parent.mkdir(parents=True,exist_ok=True)
    # When an audit fails, do NOT write the declared outputs: Snakemake must fail.
    if failed:
        for result in results:
            print(result['component'],result['status'],result['detail'])
        sys.exit(f'ERROR: {len(failed)} critical audit files failed. No success artifacts created.')
    with audit.open('w',newline='',encoding='utf-8') as handle:
        out=csv.DictWriter(handle,fieldnames=list(results[0]),delimiter='\t')
        out.writeheader();out.writerows(results)
    content=['# Technical audit of the unified TCC workflow','',
             f'- Audited artifacts: {len(results)}',
             f'- Critical failures: {len(failed)}',
             f'- Artifacts requiring interpretation/independent validation: {len(partial)}','',
             '**Scope:** validates file existence, status columns when available, 24 HD/PD numeric equivalence comparisons, canonical identity of 44 shared controls and four dtangle 08e provenance checks.','',
             '**Does not prove:** that historical MuSiC2/BisqueRNA/dtangle estimates, adjusted regressions or bMIND MCMC can be regenerated from raw inputs. These remain historical/frozen inputs.','',
             '**Excluded:** FASTQ/Salmon, legacy candidate outputs, script 08 AD-selection integrations, and Rmd/HTML rebuilds until reviewed.','']
    if partial:
        content.append('## Artifacts requiring extra review')
        content.extend(f"- `{r['component']}`: {r['detail']}" for r in partial)
    summary.write_text('\n'.join(content)+'\n',encoding='utf-8')
    print('PASS: technical audit written:',audit,'and',summary)

if __name__=='__main__': main()
