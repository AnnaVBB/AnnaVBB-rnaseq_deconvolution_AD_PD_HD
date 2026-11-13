# Três relatórios analíticos do TCC — instruções e limitações

## Escopo

A versão nova **não reaproveita os HTML antigos**. Três Rmd narrativos leem tabelas e figuras da análise científica já aprovada. Eles não executam DESeq2, dtangle, MuSiC2, BisqueRNA, GLS, HC3 ou MCMC. Trechos bibliográficos continuam dependentes do texto científico do TCC; o relatório não fabrica referências.

| Rmd | HTML final | Centro interpretativo |
|---|---|---|
| `01_phase01_complete.Rmd` | `results/reports/01_phase01_complete.html` | Fase 01 (GSE53697, HD/PD); DE, GSEA, interseções e limitações |
| `02_ad_cohort_evaluation.Rmd` | `results/reports/02_ad_cohort_evaluation.html` | Avaliação de GSE125583 e ROSMAP versus GSE53697, incluindo desempenho da deconvolução e decisão AD |
| `03_cellular_deconvolution.Rmd` | `results/reports/03_cellular_deconvolution.html` | Referência, 3 métodos, validações, estimativas ajustadas, inferência 14, bMIND |

## Estilo

`assets/tcc-report.css` padroniza tipografia, sumário navegável, tabelas, caixas de interpretação, legendas e responsividade. As cores AD `#7B2CBF`, PD `#E75480`, HD `#277DA1` seguem `scripts/visualization/00_plot_style.R`. Outros tipos celulares e métodos utilizam os PNGs produzidos pelos scripts oficiais, sem recolorir figuras antigas na renderização.

## Instalação

Na raiz do repositório:

```bash
mkdir -p backups
cp workflow/Snakefile "backups/Snakefile_before_reports_$(date +%Y%m%d_%H%M%S).smk"
python3 -m zipfile -e TCC_TRES_RELATORIOS_V3.zip .
```

O ZIP contém **somente** os 3 novos Rmd, helpers, CSS, renderizador, Snakemake geral atualizado, Snakefile_reports.smk, 2 validadores, README atualizado e este documento. Os Rmd/HTML anteriores permanecem no repositório.

## Verificações e execução

```bash
python3 scripts/maintenance/21_preflight_reports.py
Rscript -e 'for(p in c("rmarkdown","knitr","htmltools")) if(!requireNamespace(p,quietly=TRUE)) stop("Ausente: ",p); cat("Renderização R disponível\n")'
snakemake --snakefile workflow/Snakefile --cores 1 --dry-run reports
snakemake --snakefile workflow/Snakefile --cores 1 --printshellcmds reports
cat results/reports/21_reports_audit.tsv
```

Se `reports` falhar, examine `logs/reports/{01_phase01_complete,02_ad_cohort_evaluation,03_cellular_deconvolution}.log`. O relatório interrompe quando uma **entrada central** não existe. Tabelas complementares ausentes geram avisos legíveis no HTML, não valores inventados. A auditoria registra `PASS_WITH_WARNINGS` se restarem avisos.

Para atualizar todos os HTMLs após mudanças nos TSVs, sem refazer as análises:

```bash
Rscript scripts/reports/render_tcc_reports.R --one all --root .
python3 scripts/maintenance/21_validate_reports.py
```

**Atenção:** `snakemake ... all` inclui a auditoria geral e pode querer recalcular DESeq2/Mathys devido a entradas atualizadas. Não execute `all` sem conferir previamente `--dry-run all`. `snakemake ... reports` só dispara a renderização e seus arquivos de código.

## Rastreabilidade e interpretação

- A Fase 01 original deve permanecer identificada como **reprodução**, não inferência AD principal do projeto final.
- AD principal **GSE125583** (giro fusiforme) e ROSMAP **validação externa** (DLPFC), documentando o descompasso anatômico com BA10.
- Frações significam contribuição relativa de RNA; não são contagens celulares.
- HD/PD usam 44 controles compartilhados, contabilizados no modelo 14.
- dtangle `08e pooled_counts` principal; `08g donor_pseudobulk_mean_cpm` apenas sensibilidade.
- Efeito médio GLS e teste de conjunção direcional são hipóteses distintas; BH ≠ BY.
- bMIND MCMC é um piloto exploratório; convergência não comprova validade biológica.

## Limitações de validação desta entrega

O pacote foi auditado estaticamente (estrutura, nomes, fontes, cores e regras), mas o ambiente de construção não dispõe de **Rscript** nem **Snakemake**. A execução real de R Markdown, incluindo dependências do Pandoc, renderização de imagens e interpretação final de gráficos, precisa ser validada no servidor do projeto. O relatório 03 inclui tabelas histórica/congêneres, cujos resultados continuam congelados. O `renv.lock` ainda precisa de uma auditoria de bibliotecas científicas, independentemente da disponibilidade de `rmarkdown`/`knitr`.
