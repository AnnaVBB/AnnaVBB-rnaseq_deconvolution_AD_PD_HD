# TCC — Análise integrativa de composição celular em AD, PD e HD

Análise de dados públicos de **bulk RNA-seq** nas doenças de Alzheimer (AD), Parkinson (PD) e Huntington (HD), utilizando como referência de **snRNA-seq** o córtex pré-frontal de Mathys et al. (2019). O projeto compara estimativas de composição celular por **MuSiC/MuSiC2, BisqueRNA e dtangle** e investiga alterações por doença e convergência transdiagnóstica. O **bMIND** foi usado apenas como piloto metodológico exploratório.

> **Escopo efetivamente implementado:** este repositório combina processamento das matrizes públicas, criação de referência e **auditorias de resultados históricos congelados** dos métodos e modelos ajustados. O Snakefile geral ainda **não reexecuta do início os algoritmos de deconvolução nem os modelos inferenciais**. Essa distinção evita apresentar como reprodução integral algo que depende de tabelas intermediárias preservadas.

## Coortes e decisões

| Coorte | Doença | Papel final | Observação |
|---|---|---|---|
| GSE125583 | AD | **principal** | Maior estabilidade dos resultados após ajuste; região fusiforme, diferente da referência BA10 |
| ROSMAP | AD | **validação/sensibilidade** | DLPFC, comparabilidade anatômica maior, mas resultados menos estáveis |
| GSE64810 | HD | principal | Compartilha 44 controles com GSE68719 |
| GSE68719 | PD | principal | 44 controles de origem compartilhada com HD |
| GSE53697 | AD | reprodução histórica da Fase 01 | Não é a coorte AD principal da inferência final |

Na preparação de bulk podem existir **289 amostras GSE125583**, mas análises ajustadas utilizam **288 amostras elegíveis**. Não confundir as duas etapas.

**dtangle:** 08e `pooled_counts` é o método principal de deconvolução; 08g `donor_pseudobulk_mean_cpm` é sensibilidade. O método 09 preserva correspondência numérica com as frações do 08e. A análise final em 14 usa covariância robusta levando em conta os 44 controles compartilhados; os resultados dependem da coorte AD e não devem ser interpretados como prova de validação generalizada.

## Organização

```text
scripts/
  phase01/                 # comparação inicial GSE53697 / HD / PD
  phase01b_GSE125583/     # AD principal e comparação com GSE53697
  phase01c_ROSMAP/        # AD de validação
  phase02_deconvolution/  # preparação, métodos, modelos, inferência e piloto bMIND
  visualization/          # padrão gráfico e renderizadores a partir de TSVs
  maintenance/            # auditorias e verificadores
  reports/                # R Markdown históricos; atualização pendente
workflow/
  Snakefile               # orquestrador GERAL (substitui o antigo)
  Snakefile_phase01.smk
  Snakefile_phase01b.smk
  Snakefile_phase01c.smk
  Snakefile_phase02_reference.smk
  Snakefile_phase02.smk
data/raw/                   # matrizes e metadados disponibilizados pelos estudos
 data/reference/mathys2019/raw/  # dados brutos da referência (local)
 data/reference/mathys2019/phase02_prepared/ # objetos derivados da referência
 data/processed/deconvolution/  # objetos HISTÓRICOS usados nas análises
 results/phase01/           # figuras, QC, DESeq2, enriquecimento e comparações
 results/phase02/           # auditorias e figuras padronizadas
 results/deconvolution/    # tabelas históricas congeladas de 06–14
 logs/                     # logs de execução
```

## Antes de executar

- Execute comandos sempre na **raiz do repositório**.
- Tenha Python 3, Snakemake (6+), R/Rscript e dependências de R instaladas no seu ambiente.
- **Não apague** `data/processed/deconvolution/`, `results/deconvolution/`, `data/reference/mathys2019/` nem os backups. As etapas 06–14 leem resultados históricos desses caminhos.
- `renv.lock` foi preservado, **mas está incompleto** para restaurar todo o ambiente (por exemplo, pacotes DESeq2, MuSiC, BisqueRNA, dtangle e MIND não aparecem no lockfile enviado). Verifique `Rscript -e 'renv::status()'`; não execute `renv::snapshot()` ou `renv::restore()` cegamente.
- Exporte figuras em PNG 600 dpi **e** PDF vetorial. As cores AD=roxo, PD=rosa e HD=azul estão definidas em `scripts/visualization/00_plot_style.R`.

## Execução com o Snakefile geral

```bash
# Verificar estrutura do repositório sem executar R
python3 scripts/maintenance/20_preflight_global.py

# Simular todas as dependências
snakemake --snakefile workflow/Snakefile --cores 1 --dry-run all

# Executar tudo o que o pipeline atualizado é capaz de reproduzir/validar
snakemake --snakefile workflow/Snakefile --cores 1 --rerun-incomplete --printshellcmds all
```

Alvos independentes:

```bash
snakemake -s workflow/Snakefile --cores 1 --dry-run phase01
snakemake -s workflow/Snakefile --cores 1 --dry-run phase01b
snakemake -s workflow/Snakefile --cores 1 --dry-run phase01c
snakemake -s workflow/Snakefile --cores 1 --dry-run phase02_reference
snakemake -s workflow/Snakefile --cores 1 --dry-run phase02_main
# bMIND opcional: APENAS auditorias/figuras, SEM MCMC
snakemake -s workflow/Snakefile --cores 1 --dry-run phase02_bmind
```

Quando um dry-run retornar arquivos ausentes, **não substitua esses arquivos por outros com nomes parecidos**: revise seu caminho e proveniência. Em especial, dados Mathys brutos, registros suplementares e tabelas históricas podem não estar versionados no Git por tamanho/privacidade/permissão.

A execução completa depende de arquivos brutos públicos e de resultados históricos que são entradas externas às regras 06–14. Não considere `all` um pipeline de FASTQ nem uma reprodução independente dos métodos a partir da contagem bruta. Para um teste restrito à Fase 01, execute `phase01`, `phase01b` ou `phase01c`.

## Saídas consolidadas

- `results/workflow/final_pipeline_audit.tsv` — inspeção técnica das principais tabelas e auditorias de figuras.
- `results/workflow/final_pipeline_summary.md` — limites explícitos do que foi verificado.
- `results/phase02/bulk_preparation_id_review/05_matrix_parity.tsv` — 24 comparações HD/PD entre objetos novos e históricos.
- `results/phase02/method_comparison/09_dtangle_primary_provenance.tsv` — identidade das frações do script 09 com 08e.
- `results/phase02/transdiagnostic_inference/figures/` — figuras da inferência 13–14.

Uma linha `PASS` de auditoria de PNG verifica exportação, **não** a qualidade científica. A auditoria global também não certifica que todo resultado histórico pode ser regenerado desde o início.

## O que fica fora do fluxo principal

- FASTQ, Salmon e Snakemake para quantificação de reads (não implementados neste fluxo).
- **bMIND/MCMC**, que permanece exploratório e só é renderizado no alvo opcional `phase02_bmind`.
- `08_integrate_AD_HD_PD_GSE125583.R` e `08_integrate_AD_HD_PD.R` das etapas 01b/01c: ainda contêm referências de caminhos históricos e escolhas de AD que precisam de revisão antes da automação final.
- **Relatórios `.Rmd` e HTML**: serão revisados e unificados em etapa separada, para usar apenas tabelas e figuras de procedência aprovada. Não foram conectados cegamente ao `all`.
- O arquivo `renv.lock`: deve ser reconstruído cuidadosamente após auditoria de bibliotecas e versões, não atualizado automaticamente.

## Reprodutibilidade, figuras e escrita

Todas as figuras científicas devem preservar paletas semânticas (AD roxo; PD rosa; HD azul; cores de tipos celulares próprias), eixos, unidades, legendas, e PDF vetorial para inserção no TCC. Resultados científicos devem ser redigidos com a distinção entre estimativa relativa da contribuição de RNA, expressão gênica específica de tipo celular e número absoluto de células. Para as comparações entre doenças, relatórios devem distinguir efeito médio GLS de evidência de conjunção direcional nas três doenças, e documentar a diferença observada entre GSE125583 e ROSMAP.

A redação final e formatação ABNT serão tratadas depois da auditoria de execução e da revisão dos R Markdown, observando o manual institucional.

## Créditos e dados

Os dados são derivados de estudos públicos (GEO, ROSMAP e Mathys et al. 2019, conforme acesso autorizado). Consulte os arquivos originais dos depositantes e as publicações correspondentes para permissões, identificação dos dados e citações formais. Evite inserir arquivos brutos grandes, identificadores pessoais ou material protegido em Git.

## Relatorios finais (3 capitulos HTML) — novembro de 2026

Os relatorios antigos de `scripts/reports/` sao mantidos por rastreabilidade. A versao analitica nova esta organizada em:

- `scripts/reports/01_phase01_complete.Rmd`: reproducao inicial AD/HD/PD, resultados originais e integracao transcriptomica;
- `scripts/reports/02_ad_cohort_evaluation.Rmd`: GSE53697 vs GSE125583 e ROSMAP; criterios transcriptomicos e desempenho da deconvolucao; decisao AD principal GSE125583, validacao ROSMAP;
- `scripts/reports/03_cellular_deconvolution.Rmd`: referencia Mathys, MuSiC2, BisqueRNA, dtangle, comparacao, ajustes, inferencia 14 e bMIND exploratorio.

A identidade visual HTML comum e `scripts/reports/assets/tcc-report.css`, com as cores utilizadas nos graficos. Os tres relatorios leem tabelas e imagens finais sem reexecutar modelos.

Na raiz do repositorio, validar e renderizar:

```bash
python3 scripts/maintenance/21_preflight_reports.py
snakemake --snakefile workflow/Snakefile --cores 1 --dry-run reports
snakemake --snakefile workflow/Snakefile --cores 1 reports
cat results/reports/21_reports_audit.tsv
```

Saidas: `results/reports/01_phase01_complete.html`, `02_ad_cohort_evaluation.html`, `03_cellular_deconvolution.html`, alem de `21_reports_audit.tsv`. Uma vez gerados, os arquivos HTML sao autocontidos.

Para **atualizar** HTMLs apos mudancas em resultados persistidos, execute `Rscript scripts/reports/render_tcc_reports.R --one all --root .` seguido de `python3 scripts/maintenance/21_validate_reports.py`. Essa operacao nao recalcula estatisticas; sem uma atualizacao explicita, o Snakemake rastreia mudancas nos scripts de relatorio, mas nao timestamps de todos os TSVs historicos. Veja `docs/RELATORIOS_V3.md`.

O `all` inclui os relatorios e a auditoria geral e **pode** solicitar reexecucao das Fases 01/Mathys conforme os timestamps. Antes de executar `all` confira seu `--dry-run`; o alvo `reports` e o recomendado para produzir somente HTMLs. A reproducao desde FASTQ, o bMIND MCMC e os resultados históricos de deconvolucao permanecem fora dessa renderizacao.
