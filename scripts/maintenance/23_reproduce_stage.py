#!/usr/bin/env python3
"""Execute a named scientific stage in the candidate tree; never promote outputs."""
import argparse, csv, os, subprocess, math
from pathlib import Path

ROOT = Path('results/reproduction_phase02').absolute()
BASE = ROOT/'results/deconvolution'
BULK = ROOT/'data/processed/deconvolution'
IC = BASE/'Integrated_Comparison'
DS = {'ROSMAP':144,'GSE125583':289,'GSE64810':69,'GSE68719':73}
CT = {'Ex','In','Ast','Oli','Opc','Mic','End','Per'}
# directory paths and required files; do not reuse historical estimates.
STAGES = {
 '06': ('06_run_MuSiC2.R',BASE/'MuSiC2',['06_proportions_long_all.tsv','06_run_summary.tsv','06_status.tsv']),
 '07': ('07_run_BisqueRNA.R',BASE/'BisqueRNA',['07_proportions_long_all.tsv','07_run_summary.tsv','07_status.tsv','07_celltype_variability_all.tsv']),
 '08e': ('08e_reproduce_advisor_dtangle.R',BASE/'dtangle/08e_replicacao_orientador',['08e_proportions_long_all.tsv','08e_run_summary.tsv','08e_marker_assignments.tsv','08e_status.tsv']),
 '08g': ('08g_validate_donor_mean_pseudobulk_dtangle.R',BASE/'dtangle/08g_media_por_doador',['08g_proportions_long_all.tsv','08g_run_summary.tsv','08g_marker_assignments.tsv','08g_status.tsv','08g_comparison_with_08e.tsv']),
 '09': ('09_compare_deconvolution_methods.R',IC/'09',['09_proportions_long_harmonized.tsv','09_status.tsv','09_concordancia_metodos.tsv','09_celltype_variability_quality.tsv','09_case_control_exploratory.tsv','09_directional_robustness_descriptive.tsv','09_dtangle_reference_sensitivity.tsv']),
 '10': ('10_audit_deconvolution_metadata.R',IC/'10_metadata',['10_status.tsv']+[f'10_metadata_{ds}_audited.tsv' for ds in DS]),
 '11': ('11_fit_adjusted_deconvolution_models.R',IC/'11_adjusted',['11_adjusted_pp_HC3.tsv','11_clr_sensitivity.tsv','11_status.tsv','11_design_audit.tsv']),
 '11b': ('11b_fit_grouped_cell_models.R',IC/'11b_grouped',['11b_grouped_adjusted_pp_HC3.tsv','11b_grouped_clr_sensitivity.tsv','11b_input_checks.tsv']),
 '13': ('13_descriptive_transdiagnostic_integration.R',IC/'13_transdiagnostico_descritivo',['13_effects_by_cohort_method.tsv','13_direction_by_AD_scenario.tsv','13_status.tsv']),
 '13b': ('13b_adjusted_transdiagnostic_integration.R',IC/'13b_integracao_AD_main_ROSMAP_validacao',['13b_individual_effects.tsv','13b_AD_GSE125583_main_direction.tsv','13b_AD_ROSMAP_validation_direction.tsv','13b_grouped_direction.tsv']),
 '14': ('14_shared_control_aware_inference.R',IC/'14_joint',['14_joint_inference_with_classification.tsv','14_dtangle_primary_and_ROSMAP.tsv','14_HD_PD_shared_control_covariance.tsv','14_model_reproduction_checks.tsv'])
}

def rows(path):
    with path.open(newline='',encoding='utf-8-sig') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def check_props(path,stage):
    data=rows(path)
    if stage in ('06','07'):
        data=[r for r in data if r['reference_version']=='main24' and r['marker_set']=='top300']
        modes=['main24']
    elif stage=='08e': modes=['pooled_counts','mean_nucleus_cpm']
    else: modes=['donor_pseudobulk_mean_cpm']
    for mode in modes:
        for ds,n in DS.items():
            md=rows(BULK/ds/'metadata_deconvolution.tsv')
            groups={r['sample_id']:r['group'] for r in md}
            if len(md)!=n or len(groups)!=n: raise ValueError(f'Metadata {ds}: wrong n/duplicate')
            found={}
            for r in data:
                if r['dataset']!=ds or (stage in ('08e','08g') and r['reference_mode']!=mode): continue
                key=r['sample_id']; cell=r['cell_type']; value=float(r['proportion'])
                if key not in groups or r['group']!=groups[key] or cell not in CT or not math.isfinite(value) or not 0<=value<=1:
                    raise ValueError(f'{stage} {ds}: invalid identity/group/fraction')
                slot=found.setdefault(key,{})
                if cell in slot: raise ValueError('Duplicate cell')
                slot[cell]=value
            if set(found)!=set(groups) or any(set(v)!=CT or abs(sum(v.values())-1)>1e-6 for v in found.values()):
                raise ValueError(f'{stage} {ds} {mode}: incomplete fractions')
    print(f'PASS: {stage} four cohorts, sample identities, eight cell types and sum to one',flush=True)

def main():
    parser=argparse.ArgumentParser(); parser.add_argument('stage',choices=STAGES); a=parser.parse_args()
    script,dest,expected=STAGES[a.stage]
    if not ROOT.is_dir() or not BULK.is_dir(): raise RuntimeError('Candidate inputs not prepared')
    # Snakemake directory outputs are removed before rerun. Refuse manual overwrite.
    if dest.exists(): raise RuntimeError(f'Candidate output already exists: {dest}. Use Snakemake or archive it.')
    if ROOT.is_symlink() or not dest.resolve().is_relative_to(ROOT): raise RuntimeError('Unsafe output path')
    env=dict(os.environ)
    env.update(DECONV_ROOT=str(ROOT),DECONV09_ROOT=str(ROOT),DECONV09_DTANGLE_MAIN_MODE='pooled_counts',DECONV09_BOOT_N='500',DECONV09_COVARS='',
        TCC_REPRO_BULK=str(BULK),TCC_REPRO_OUTPUT=str(dest),TCC_REPRO_STATUS05=str(ROOT/'05_status.tsv'),
        BISQUE_ALLOW_REFIT='1',TCC_BISQUE_BULK_ROOT=str(BULK),TCC_BISQUE_RESULT_ROOT=str(dest),TCC_BISQUE_STATUS05=str(ROOT/'05_status.tsv'),
        TCC_REPRO_MUSIC_LONG=str(BASE/'MuSiC2/06_proportions_long_all.tsv'),
        TCC_REPRO_08C=str(BASE/'dtangle/08c_sensitivity/08c_proportions_long_all.tsv'),
        TCC_REPRO_08E_P=str(BASE/'dtangle/08e_replicacao_orientador/08e_proportions_long_all.tsv'),
        TCC_REPRO_08E_M=str(BASE/'dtangle/08e_replicacao_orientador/08e_marker_assignments.tsv'),
        BISQUE_DATASET='',DTANGLE08E_DATASET='',DTANGLE08E_MODE='',DTANGLE08G_DATASET='',DTANGLE08G_MODE='')
    if a.stage=='10':
        plan=rows(BULK/'10_approved_model_plan.tsv')
        if len(plan)!=4 or {r['dataset'] for r in plan}!=set(DS) or any(r['approved'].strip().upper()!='YES' for r in plan):
            raise RuntimeError('Four approved model plans required; do not auto-approve')
    subprocess.run(['Rscript','scripts/phase02_deconvolution/'+script],env=env,check=True)
    for f in expected:
        path=dest/f
        if not path.is_file() or not path.stat().st_size: raise RuntimeError(f'Missing/empty {path}')
        if f.endswith('_status.tsv') or f in ('11_adjusted_pp_HC3.tsv','11b_grouped_adjusted_pp_HC3.tsv'):
            rr=rows(path)
            if not rr or any(r.get('status','').upper().startswith('FAIL') for r in rr): raise RuntimeError(f'Failure in {path}')
    if a.stage in ('06','07','08e','08g'): check_props(dest/expected[0],a.stage)
    print('PASS: required outputs present:',dest,flush=True)

if __name__=='__main__': main()
