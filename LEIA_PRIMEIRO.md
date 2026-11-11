# Bloco 12–12f: bMIND exploratório

Este pacote **não altera nem executa os seis scripts científicos do bMIND**. Não cria MCMC novos nem usa seus outputs para substituir os modelos HC3/GLS principais.

## Instalação

Na raiz do repositório:

```bash
python3 -m zipfile -e TCC_PHASE02_BMIND_12.zip .
python3 scripts/maintenance/12_install_rules.py
python3 scripts/maintenance/12_install_rules.py --apply
```

## Executar inventário + figuras

```bash
snakemake --snakefile workflow/Snakefile_phase02.smk --cores 1 --dry-run phase02_bmind_exploratory
snakemake --snakefile workflow/Snakefile_phase02.smk --cores 1 --rerun-incomplete --printshellcmds phase02_bmind_exploratory
```

Consulte `results/phase02/bMIND_pilot/12_historical_inventory.tsv`, `results/phase02/bMIND_pilot/figures/12_figure_manifest.tsv` e `results/phase02/bMIND_pilot/figures/12_figure_audit.tsv`.

`SKIP` significa que o arquivo necessário **não estava disponível ou não tinha as colunas esperadas**; não representa sucesso da respectiva análise. **A auditoria não exigirá um número fixo de figuras** porque as execuções históricas e parâmetros foram exploratórios. Não interprete um `PASS` de exportação como prova de convergência MCMC.

## Renomeação em inglês (opcional, após revisão)

```bash
python3 scripts/maintenance/12_rename_bmind_scripts.py
python3 scripts/maintenance/12_rename_bmind_scripts.py --apply
```

O instalador faz backup e procura referências textuais em `scripts/`, `workflow/` e `docs/`. Revise `git diff` depois.

## Cuidados científicos

- A configuração original do piloto 12 usa ROSMAP por padrão; isso **não altera** a decisão de GSE125583 como AD principal na análise composicional.
- Os scripts antigos empregam diferentes ajustes experimentais de prior residual e configurações MCMC; não estão homologados como inferência biológica principal.
- bMIND estima expressão específica por tipo celular condicionada às frações fornecidas; não estima frações de novo.
- É necessário conferir convergência, autocorrelação, ESS, Rhat e adequação de priors para qualquer interpretação do piloto.
- `results/deconvolution/bMIND_pilot/` permanece intacto e histórico; as novas figuras ficam em `results/phase02/bMIND_pilot/figures/`.
- A incorporação do bMIND ao Snakefile é opcional, pelo alvo explícito `phase02_bmind_exploratory`.
