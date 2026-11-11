# BEGIN PHASE02 BMIND EXPLORATORY 12 - APPEND ONCE
# This target NEVER starts a bMIND/MCMC model. Read-only historical figures.
rule phase02_bmind_exploratory:
    input:
        'results/phase02/bMIND_pilot/figures/12_figure_audit.tsv'

rule inventory_bmind_historical:
    input:
        script='scripts/maintenance/12_bmind_preflight.py'
    output:
        'results/phase02/bMIND_pilot/12_historical_inventory.tsv'
    log:
        'logs/phase02/12_bmind_inventory.log'
    shell:
        'mkdir -p logs/phase02 && python3 {input.script} > {log} 2>&1'

rule render_bmind_exploratory_figures:
    input:
        script='scripts/visualization/12_regenerate_bmind_pilot_figures.R',
        inventory='results/phase02/bMIND_pilot/12_historical_inventory.tsv'
    output:
        'results/phase02/bMIND_pilot/figures/12_figure_manifest.tsv'
    log:
        'logs/phase02/12_bmind_figures.log'
    shell:
        'mkdir -p logs/phase02 && Rscript {input.script} > {log} 2>&1'

rule validate_bmind_exploratory_figures:
    input:
        script='scripts/maintenance/12_validate_bmind_figures.py',
        manifest='results/phase02/bMIND_pilot/figures/12_figure_manifest.tsv'
    output:
        'results/phase02/bMIND_pilot/figures/12_figure_audit.tsv'
    log:
        'logs/phase02/12_bmind_figure_audit.log'
    shell:
        'mkdir -p logs/phase02 && python3 {input.script} > {log} 2>&1'
# END PHASE02 BMIND EXPLORATORY 12
