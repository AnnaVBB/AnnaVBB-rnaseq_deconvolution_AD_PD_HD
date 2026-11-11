# BEGIN PHASE02 BMIND DIAGNOSTICS REVIEW V2 - APPEND ONCE
# Optional; read-only audit + refreshed figures; NO MCMC.
rule phase02_bmind_review:
    input:
        'results/phase02/bMIND_pilot/diagnostics/12_mcmc_by_stage_component.tsv',
        'results/phase02/bMIND_pilot/figures/12_figure_audit.tsv'

rule audit_bmind_historical_diagnostics:
    input:
        script='scripts/maintenance/12_audit_bmind_diagnostics.R',
        inventory='results/phase02/bMIND_pilot/12_historical_inventory.tsv'
    output:
        'results/phase02/bMIND_pilot/diagnostics/12_mcmc_by_stage_component.tsv'
    log:
        'logs/phase02/12_bmind_diagnostics_audit.log'
    shell:
        'mkdir -p logs/phase02 && Rscript {input.script} > {log} 2>&1'
# END PHASE02 BMIND DIAGNOSTICS REVIEW V2
