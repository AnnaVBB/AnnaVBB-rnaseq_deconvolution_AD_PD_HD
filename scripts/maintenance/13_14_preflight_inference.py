#!/usr/bin/env python3
"""Read-only audit of frozen transdiagnostic inference, no model refitting."""
from pathlib import Path
import csv, math, sys
from collections import Counter

BASE=Path('results/deconvolution/Integrated_Comparison/14_joint')
OUT=Path('results/phase02/transdiagnostic_inference')
OUT.mkdir(parents=True,exist_ok=True)
checks=[]
def add(name, passed, detail):
    checks.append((name,'PASS' if passed else 'FAIL',str(detail)))
    print(f"{'PASS' if passed else 'FAIL'} | {name} | {detail}")
def rows(name):
    p=BASE/name
    if not p.is_file() or p.stat().st_size==0:
        add('file_'+name,False,'missing/empty: '+str(p))
        return []
    with p.open(newline='',encoding='utf-8-sig') as f:
        dat=list(csv.DictReader(f,delimiter='\t'))
    add('file_'+name,bool(dat),f'{len(dat)} rows')
    return dat

def number(row,k):
    try: return float(row[k])
    except (ValueError,TypeError,KeyError):return float('nan')

j=rows('14_joint_inference_with_classification.tsv')
c=rows('14_HD_PD_shared_control_covariance.tsv')
m=rows('14_model_reproduction_checks.tsv')
d=rows('14_dtangle_primary_and_ROSMAP.tsv')
add('joint_66_unique',len(j)==66 and len({(x.get('scenario'),x.get('method'),x.get('family'),x.get('endpoint')) for x in j})==66,f'{len(j)}/66')
add('joint_ad_roles',all((x.get('AD_dataset')=='GSE125583' if x.get('scenario')=='principal' else x.get('AD_dataset')=='ROSMAP' if x.get('scenario')=='validacao' else False) for x in j),'AD principal GSE125583; validacao ROSMAP')
passed=[x for x in j if x.get('status')=='PASS_GLS_AND_CONJUNCTION']
skipped=[x for x in j if x.get('status')!='PASS_GLS_AND_CONJUNCTION']
add('joint_pass_skip',len(passed)==62 and len(skipped)==4,f'{len(passed)} PASS + {len(skipped)} SKIP')
add('joint_finite',all(math.isfinite(number(x,k)) for x in passed for k in ('gls_effect_pp','gls_se_pp','gls_ci_low_pp','gls_ci_high_pp','p_gls','p_conjunction','fdr_gls','fdr_conjunction','fdr_by_gls','fdr_by_conjunction')) and all(number(x,'gls_ci_low_pp')<=number(x,'gls_effect_pp')<=number(x,'gls_ci_high_pp') and number(x,'gls_se_pp')>0 for x in passed),'62 inferencias estimaveis com IC coerentes')
add('fdr_separate',all(0<=number(x,k)<=1 for x in passed for k in ('fdr_gls','fdr_conjunction','fdr_by_gls','fdr_by_conjunction')),'FDR limitado [0,1]')
add('shared_44',len(c)==62 and all(int(float(x.get('n_shared',-1)))==44 for x in c) and all(number(x,'min_eigenvalue')>0 for x in c),'62 covariancias; 44 controles; autovalores positivos')
add('models_match',len(m)==132 and sum(x.get('status')=='PASS' and x.get('agrees_with_previous','').strip().upper()=='TRUE' for x in m)==124 and sum(x.get('status')=='SKIP_COLLAPSED' for x in m)==8,'124 PASS reproduzidos; 8 colapsados')
add('dtangle_22',len(d)==22 and all(x.get('method')=='dtangle' for x in d),'22 efeitos, incluindo grupos e os dois cenarios')
keys=lambda r:(r.get('scenario'),r.get('method'),r.get('family'),r.get('endpoint'))
jd={keys(x):x for x in j}
add('dtangle_subset_parity',len(d)==22 and all(keys(x) in jd and all(abs(number(x,k)-number(jd[keys(x)],k))<1e-10 for k in ('gls_effect_pp','fdr_gls','fdr_conjunction')) for x in d),'22 linhas identicas ao arquivo completo')
main=[x for x in passed if x['scenario']=='principal' and x['method']=='dtangle']
val=[x for x in passed if x['scenario']=='validacao' and x['method']=='dtangle']
hits={x['endpoint'] for x in main if number(x,'fdr_conjunction')<.05}
add('principal_directional_BH',hits=={'End','Vascular'} and len(val)==11 and not any(number(x,'fdr_conjunction')<.05 for x in val),f'principal={sorted(hits)}; validacao=0')
add('principal_directional_BY',not any(number(x,'fdr_by_conjunction')<.05 for x in main),'zero BY directional hits dtangle')
add('covariance_correlations',all(-1<number(x,'correlation_HD_PD')<1 for x in c),'correlacoes validas')
OUTFILE=OUT/'13_14_preflight.tsv'
with OUTFILE.open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(('check','status','detail'));w.writerows(checks)
print('Audit artifact:',OUTFILE)
if any(x[1]=='FAIL' for x in checks):
    print('FAIL: historical inference requires investigation; no figures produced')
    sys.exit(1)
print('PASS:',len(checks),'scientific/provenance checks; historical TSVs untouched')
