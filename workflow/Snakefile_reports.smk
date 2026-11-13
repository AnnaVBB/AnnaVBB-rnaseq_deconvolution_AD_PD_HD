# 2026-11 — relatorios read-only. Execute a partir da raiz do repositorio.
# Regras sao importadas como modulo em workflow/Snakefile, com prefixo rpt_.
# As saidas cientificas NAO entram em input: elas sao validadas dentro dos Rmd.
# Isso evita que um pedido de `reports` dispare DESeq2/Mathys ou execute MCMC.
# Para atualizar HTMLs apos alterar TSVs congelados use --forcerun no alvo
# de renderizacao, ou execute Rscript scripts/reports/render_tcc_reports.R --one all.
# `all` continua dependendo separadamente da auditoria global cientifica.

REPORT_HELPER = 'scripts/reports/00_report_helpers.R'
REPORT_RUNNER = 'scripts/reports/render_tcc_reports.R'
REPORT_CSS = 'scripts/reports/assets/tcc-report.css'

rule render_phase01:
    input:
        rmd='scripts/reports/01_phase01_complete.Rmd',
        helper=REPORT_HELPER,
        runner=REPORT_RUNNER,
        css=REPORT_CSS
    output:
        'results/reports/01_phase01_complete.html'
    log:
        'logs/reports/01_phase01_complete.log'
    shell:
        'mkdir -p logs/reports results/reports && '
        'Rscript {input.runner:q} --root . --one phase01 --out {output:q} > {log:q} 2>&1 '
        '&& test -s {output:q}'

rule render_cohort_ad:
    input:
        rmd='scripts/reports/02_ad_cohort_evaluation.Rmd',
        helper=REPORT_HELPER,
        runner=REPORT_RUNNER,
        css=REPORT_CSS
    output:
        'results/reports/02_ad_cohort_evaluation.html'
    log:
        'logs/reports/02_ad_cohort_evaluation.log'
    shell:
        'mkdir -p logs/reports results/reports && '
        'Rscript {input.runner:q} --root . --one cohort_ad --out {output:q} > {log:q} 2>&1 '
        '&& test -s {output:q}'

rule render_phase02:
    input:
        rmd='scripts/reports/03_cellular_deconvolution.Rmd',
        helper=REPORT_HELPER,
        runner=REPORT_RUNNER,
        css=REPORT_CSS
    output:
        'results/reports/03_cellular_deconvolution.html'
    log:
        'logs/reports/03_cellular_deconvolution.log'
    shell:
        'mkdir -p logs/reports results/reports && '
        'Rscript {input.runner:q} --root . --one phase02 --out {output:q} > {log:q} 2>&1 '
        '&& test -s {output:q}'
