#!/usr/bin/env python3
"""Strict, read-only audit of previously fitted 11/11b models.

Does NOT recalculate models or modify any historical result. Fail closed on
missing/invalid coefficients, incomplete cohorts, duplicate keys, or missing
approved design information. Creates a *new* audit report only.
"""
import csv
import math
from pathlib import Path
import sys

ROOT = Path.cwd()
BASE = ROOT / 'results/deconvolution/Integrated_Comparison'
OUT = ROOT / 'results/phase02/adjusted_models/10_11_preflight.tsv'
SETS = ('GSE125583', 'ROSMAP', 'GSE64810', 'GSE68719')
METHODS = ('MuSiC2', 'BisqueRNA', 'dtangle')
CELLS = ('Ex', 'In', 'Ast', 'Oli', 'Opc', 'Mic', 'End', 'Per')
GROUPS = ('Neuronios', 'Oligodendroglia', 'Vascular')
N_EXPECTED = {'GSE125583':288, 'ROSMAP':144, 'GSE64810':68, 'GSE68719':73}
checks=[]

def check(name, ok, detail=''):
    checks.append((name, 'PASS' if ok else 'FAIL', str(detail)))
    print(('PASS' if ok else 'FAIL') + ' | ' + name + ' | ' + str(detail))

def read_tsv(path, required):
    if not path.is_file() or path.stat().st_size == 0:
        check('exists: '+str(path.relative_to(ROOT)), False, 'missing/empty')
        return []
    with path.open(newline='', encoding='utf-8-sig') as f:
        reader=csv.DictReader(f, delimiter='\t')
        fields=set(reader.fieldnames or [])
        absent=set(required)-fields
        if absent:
            check('columns: '+str(path.relative_to(ROOT)), False, ', '.join(sorted(absent)))
            return []
        rows=list(reader)
    check('exists: '+str(path.relative_to(ROOT)), bool(rows), f'{len(rows)} rows')
    return rows

def numeric(v):
    try:
        f=float(v)
        return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None

def audit_models(filename, expected_cell_types, expect_scale, expected_n, fdr_col):
    path=BASE/filename
    label=filename.replace('/',':')
    required=['dataset','method',expected_cell_types,'scale','n_total','n_used',
              'effect','ci_low','ci_high','robust_se','p_hc3',fdr_col,'status']
    rows=read_tsv(path,required)
    if not rows: return
    check(label+' row count',len(rows)==expected_n, f'{len(rows)} vs {expected_n}')
    keys=[(r['dataset'],r['method'],r['scale'],r[expected_cell_types]) for r in rows]
    check(label+' unique keys',len(keys)==len(set(keys)),f'{len(keys)} keys')
    expected = set(CELLS if expected_cell_types=='cell_type' else GROUPS)
    ds=set(r['dataset'] for r in rows); methods=set(r['method'] for r in rows)
    check(label+' datasets',ds==set(SETS),str(sorted(ds)))
    check(label+' methods',methods==set(METHODS),str(sorted(methods)))
    check(label+' cell/group types',set(r[expected_cell_types] for r in rows)==expected,
          ','.join(sorted(set(r[expected_cell_types] for r in rows))))
    check(label+' scales',set(r['scale'] for r in rows)==set(expect_scale),
          str(sorted(set(r['scale'] for r in rows))))
    expected_per_key = len(expected)*len(expect_scale)
    from collections import Counter
    byds=Counter((r['dataset'],r['method']) for r in rows)
    check(label+' full ds/method grid', all(byds[(d,m)]==expected_per_key for d in SETS for m in METHODS),
          f'{len(byds)} combos; {expected_per_key} outcomes per combo')
    bad_n=[]; bad_pass=[]; bad_skip=[]; bad_interval=[]
    for i,r in enumerate(rows, start=2):
        nn=numeric(r['n_used']); nt=numeric(r['n_total']); ds=r['dataset']
        if ds not in N_EXPECTED or nn!=N_EXPECTED.get(ds) or nt is None or nt < nn:
            bad_n.append(i)
        st=str(r['status']).strip()
        vals=[numeric(r[k]) for k in ['effect','ci_low','ci_high','robust_se','p_hc3',fdr_col]]
        if st=='PASS':
            if any(v is None for v in vals) or vals[3] is None or vals[3]<=0 or not (0 <= vals[4] <= 1) or not (0<=vals[5]<=1):
                bad_pass.append(i)
            elif not (vals[1]-1e-9<=vals[0]<=vals[2]+1e-9):
                bad_interval.append(i)
        elif not (st.startswith('SKIP_')):
            bad_skip.append((i,st))
    check(label+' n_used',not bad_n,'bad rows: '+repr(bad_n[:10]))
    check(label+' finite PASS',not bad_pass,'bad rows: '+repr(bad_pass[:10]))
    check(label+' CI contains effect',not bad_interval,'bad rows: '+repr(bad_interval[:10]))
    check(label+' status controlled',not bad_skip,'unexpected: '+repr(bad_skip[:6]))

plan = read_tsv(ROOT/'data/processed/deconvolution/10_approved_model_plan.tsv',
                ['dataset','approved','numeric_covariates','categorical_covariates',
                 'justification','provenance'])
if plan:
    check('model plan four cohorts',len(plan)==4 and set(r['dataset'] for r in plan)==set(SETS),str(len(plan)))
    check('model plan approved',all(r['approved'].strip().upper()=='YES' for r in plan),
          repr([(r['dataset'],r['approved']) for r in plan]))

for ds in SETS:
    file=BASE/'10_metadata'/f'10_metadata_{ds}_audited.tsv'
    r=read_tsv(file,['sample_id','group'])
    if r:
        ids=[x['sample_id'] for x in r]
        check('10 metadata IDs '+ds,len(ids)==len(set(ids)) and all(ids),str(len(ids)))

provenance=ROOT/'results/phase02/method_comparison/09_dtangle_primary_provenance.tsv'
p=read_tsv(provenance,['dataset','max_abs_diff','n_mismatch','status'])
if p:
    check('09 dtangle 08e provenance',len(p)==4 and set(r['dataset'] for r in p)==set(SETS)
          and all(r['status']=='PASS' and numeric(r['max_abs_diff'])==0 and numeric(r['n_mismatch'])==0 for r in p),str(len(p)))

audit_models('11_adjusted/11_adjusted_pp_HC3.tsv','cell_type',('percentage',),96,'fdr_bh_8types')
audit_models('11_adjusted/11_clr_sensitivity.tsv','cell_type',('clr_1e-4','clr_1e-5'),192,'fdr_bh_8types')
audit_models('11b_grouped/11b_grouped_adjusted_pp_HC3.tsv','group_type',('percentage',),36,'fdr_bh_3groups')
audit_models('11b_grouped/11b_grouped_clr_sensitivity.tsv','group_type',('clr_1e-4','clr_1e-5'),72,'fdr_bh_3groups')
OUT.parent.mkdir(parents=True,exist_ok=True)
with OUT.open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f,delimiter='\t')
    w.writerow(['check','status','detail'])
    w.writerows(checks)
fail=[r for r in checks if r[1]!='PASS']
print(f'RESULT: {len(checks)-len(fail)}/{len(checks)} PASS; {len(fail)} FAIL; audit={OUT}')
if fail:
    print('FAILED checks; DO NOT promote or refit results.',file=sys.stderr)
    sys.exit(1)
