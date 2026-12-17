#!/usr/bin/env python3
"""Compare keyed outputs without promoting them. NA matches NA, not zero."""
import csv, math
from pathlib import Path
BASE=Path('results/deconvolution')
ROOT=Path('results/reproduction_phase02')
NEW=ROOT/BASE
COMMON=['dataset','sample_id','cell_type']
SPECS=[
 ('MuSiC2/06_proportions_long_all.tsv',COMMON+['reference_version','marker_set'],['proportion'],['group']),
 ('BisqueRNA/07_proportions_long_all.tsv',COMMON+['reference_version','marker_set'],['proportion'],['group']),
 ('dtangle/08e_replicacao_orientador/08e_proportions_long_all.tsv',COMMON+['reference_mode'],['proportion'],['group']),
 ('dtangle/08g_media_por_doador/08g_proportions_long_all.tsv',COMMON+['reference_mode'],['proportion'],['group']),
 ('Integrated_Comparison/09/09_proportions_long_harmonized.tsv',COMMON+['method'],['proportion'],['group']),
 ('Integrated_Comparison/11_adjusted/11_adjusted_pp_HC3.tsv',['dataset','method','cell_type','scale'],['effect','robust_se','p_hc3','fdr_bh_8types','ci_low','ci_high','n_used'],['status','covariates']),
 ('Integrated_Comparison/11b_grouped/11b_grouped_adjusted_pp_HC3.tsv',['dataset','method','group_type','scale'],['effect','robust_se','p_hc3','fdr_bh_3groups','ci_low','ci_high','n_used'],['status','covariates']),
 ('Integrated_Comparison/14_joint/14_joint_inference_with_classification.tsv',['scenario','method','family','endpoint'],['gls_effect_pp','gls_se_pp','p_gls','p_conjunction','fdr_gls','fdr_conjunction','corr_HD_PD'],['status','classification','direction'])]

def read(path,keys,cols):
    with path.open(newline='',encoding='utf-8-sig') as f:
        d=csv.DictReader(f,delimiter='\t')
        if not set(keys+cols)<=set(d.fieldnames or []): raise ValueError(f'Missing columns: {path}')
        result={}
        for r in d:
            key=tuple(r[k] for k in keys)
            if key in result or any(not k for k in key): raise ValueError(f'Duplicate or empty key: {path}')
            result[key]=r
        if not result: raise ValueError(f'No rows: {path}')
        return result

def number(s):
    if s.strip().upper() in ('','NA','NAN','NULL'): return None
    x=float(s)
    if not math.isfinite(x): raise ValueError('Unexpected nonfinite value')
    return x


# Tolerancia exclusivamente computacional.
ABS_TOL = 1e-10
ALPHA = 0.05

EXACT_NUMERIC = {"proportion", "n_used"}

EFFECT_FIELDS = {"effect", "gls_effect_pp"}

SIGNIFICANCE_FIELDS = {
    "p_hc3",
    "fdr_bh_8types",
    "fdr_bh_3groups",
    "p_gls",
    "p_conjunction",
    "fdr_gls",
    "fdr_conjunction",
}


out=[]
for rel,keys,numeric,text in SPECS:
    a=read(BASE/rel,keys,numeric+text); b=read(NEW/rel,keys,numeric+text)
    shared=a.keys() & b.keys(); old_only=len(a.keys()-b.keys()); new_only=len(b.keys()-a.keys())
    for col in numeric+text:
        diff=0; missing_mismatch=0; maxdiff=0.; compared=0
        decision_mismatch=0
        for k in shared:
            if col in numeric:
                x,y=number(a[k][col]),number(b[k][col])
                if (x is None)!=(y is None): missing_mismatch+=1
                elif x is not None:
                    compared += 1
                    d = abs(x-y)
                    maxdiff = max(maxdiff, d)
                    diff += d != 0

                    # Nenhuma tolerancia pode esconder
                    # mudancas na direcao dos efeitos.
                    if col in EFFECT_FIELDS:
                        sign_x = (x > 0) - (x < 0)
                        sign_y = (y > 0) - (y < 0)
                        decision_mismatch += sign_x != sign_y

                    # Proteger ambos os criterios usuais:
                    # p/FDR < 0.05 e p/FDR <= 0.05.
                    if col in SIGNIFICANCE_FIELDS:
                        decision_mismatch += (
                            ((x < ALPHA) != (y < ALPHA))
                            or
                            ((x <= ALPHA) != (y <= ALPHA))
                        )
            else:
                compared+=1; diff+=a[k][col]!=b[k][col]
        tolerance = (
            ABS_TOL
            if col in numeric and col not in EXACT_NUMERIC
            else 0.0
        )

        if (
            old_only or new_only or missing_mismatch
            or (col in text and diff)
            or (col == "n_used" and diff)
        ):
            status = "STRUCTURAL_MISMATCH"
        elif not diff:
            status = "EXACT_MATCH"
        elif decision_mismatch:
            status = "REVIEW_DIFFERENCES"
        elif (
            col in numeric
            and col not in EXACT_NUMERIC
            and maxdiff <= tolerance
        ):
            status = "NUMERIC_EQUIVALENCE"
        else:
            status = "REVIEW_DIFFERENCES" 
        out.append(dict(artifact=rel,field=col,old_rows=len(a),new_rows=len(b),old_only=old_only,new_only=new_only,matched_rows=len(shared),compared_nonmissing=compared,different_values=diff,missing_mismatch=missing_mismatch,max_abs_difference=maxdiff if col in numeric and compared else '',absolute_tolerance=tolerance,decision_mismatch=decision_mismatch,status=status))
path=ROOT/'comparison_with_historical.tsv'; path.parent.mkdir(parents=True,exist_ok=True)
with path.open('w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t');w.writeheader();w.writerows(out)
print('Comparison written; REVIEW_DIFFERENCES:',sum(r['status']=='REVIEW_DIFFERENCES' for r in out))
