# Correção pontual da auditoria bMIND (12)

## Problema identificado no código anterior

A tabela histórica `12b_diagnostics.tsv` contém uma coluna `stage` para distinguir cadeias/execuções com cronogramas `short` e `long`. O auditor sobrescrevia esse campo com `12b` e depois procurava duplicatas por `stage/model/gene/component/parameter`. Assim, parâmetros distintos de `short` e `long` pareciam duplicados.

A versão corrigida guarda o campo original em `run_schedule`; preserva a identificação externa da análise em `stage`; e agrupa e verifica a unicidade *dentro de cada cronograma*. Não altera os diagnósticos, filtros de Rhat/ESS, dados originais ou MCMC.

## Instalação (sem unzip)

Na raiz do repositório:

```bash
mkdir -p backups
cp scripts/maintenance/12_audit_bmind_diagnostics.R "backups/12_audit_bmind_diagnostics_$(date +%Y%m%d_%H%M%S).R"
python3 -m zipfile -e TCC_BMIND_AUDITOR_12_FIX_SCHEDULE.zip .
Rscript -e 'invisible(parse(file="scripts/maintenance/12_audit_bmind_diagnostics.R")); cat("Sintaxe OK\n")'
```

## Teste rápido

```bash
Rscript scripts/maintenance/12_audit_bmind_diagnostics.R > logs/phase02/12_bmind_diagnostics_audit.log 2>&1
```

Se passar, retome o alvo:

```bash
snakemake --snakefile workflow/Snakefile_phase02.smk --cores 1 --rerun-incomplete phase02_bmind_review
```

Depois confira `results/phase02/bMIND_pilot/diagnostics/12_diagnostic_review.txt` e `12_mcmc_by_stage_component.tsv`. As linhas 12b/12c devem trazer `run_schedule` explicitamente.

**Importante:** a mensagem fornecida pelo usuário até agora mostra o erro do Snakemake, não o erro original de R. Este pacote corrige um defeito confirmado pela revisão do código, que pode ou não ser o único bloqueio. Se persistir, execute `tail -n 80 logs/phase02/12_bmind_diagnostics_audit.log` e verifique a mensagem final.
