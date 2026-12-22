# Análise integrativa da expressão gênica e da composição celular em Alzheimer, Parkinson e Huntington

Trabalho de Conclusão de Curso (TCC) que integra dados de *bulk RNA-seq* de doenças neurodegenerativas com uma referência de *snRNA-seq* do córtex pré-frontal (Mathys et al., 2019). O estudo compara expressão diferencial, enriquecimento funcional e composição celular inferida por MuSiC/MuSiC2, BisqueRNA e dtangle. bMIND foi avaliado como análise exploratória.

## Dados e desenho do estudo

| Coorte | Doença | Papel |
|---|---|---|
| GSE53697 | Alzheimer (AD) | Núcleo inicial; comparação para seleção da coorte AD |
| GSE125583 | AD | Coorte principal (região fusiforme; 289 amostras preparadas, 288 elegíveis no modelo ajustado) |
| ROSMAP | AD | Validação/sensibilidade (DLPFC; limitações de lote e ajuste) |
| GSE64810 | Huntington (HD) | Coorte principal |
| GSE68719 | Parkinson (PD) | Coorte principal |

HD e PD compartilham 44 controles de origem. A inferência conjunta considera essa dependência. No dtangle, a configuração principal é 08e (`pooled_counts`); 08g (`donor_pseudobulk_mean_cpm`) avalia sensibilidade. As proporções são contribuições relativas inferidas, não contagens absolutas de células.

## Organização

```text
scripts/
  phase01/                   # expressão diferencial do núcleo inicial
  phase01b_GSE125583/        # coorte AD principal e comparação
  phase01c_ROSMAP/           # coorte AD de validação
  phase02_deconvolution/     # referência, deconvolução, modelos e auditorias
  visualization/             # estilo, exportação e regeneração de figuras
  reports/                   # três relatórios R Markdown
  maintenance/               # testes, auditorias e reprodução isolada
workflow/
  Snakefile                  # ponto de entrada único
  Snakefile_phase01*.smk     # módulos transcriptômicos
  Snakefile_phase02*.smk     # referência e deconvolução
  Snakefile_reproduce_phase02.smk
  Snakefile_reports.smk
data/                        # insumos locais (brutos, processados e referência)
results/                     # saídas locais, históricas e reproduzidas
logs/                        # registros de execução
backups/                     # cópias locais de segurança
environment.yaml              # ambiente-base Conda
renv.lock                     # dependências R registradas
```

Os módulos são necessários e importados por `workflow/Snakefile`. Não é necessário concatená-los. Execute os comandos na raiz do projeto.

## Ambiente computacional

O ambiente usado no estudo é `rnaseq_deconv`, com R 4.3.3, Python 3.14.7 e Snakemake 9.26.1. O YAML descreve o ambiente-base e o lockfile registra 218 pacotes R, incluindo DESeq2 1.42.1, MuSiC 1.0.0, BisqueRNA 1.0.5, dtangle 2.0.10 e MIND 0.3.3. São versões registradas, não uma comprovação de instalação em ambiente limpo.

Em uma instalação nova:

```bash
conda env create -f environment.yaml
conda activate rnaseq_deconv
Rscript -e 'renv::status()'
```

A resolução Conda foi testada, mas a restauração integral dos pacotes R em ambiente limpo ainda não. O ambiente validado pode emitir aviso de divergência com o lockfile. Não execute `renv::snapshot()` ou `renv::restore()` sobre o ambiente científico validado sem conferir as diferenças. Uma reconstrução independente deve ser testada em outro ambiente.

Para registrar o ambiente ativo:

```bash
Rscript --version
python --version
snakemake --version
Rscript -e 'renv::status(); sessionInfo()'
git rev-parse HEAD
git status --short
```

## Insumos necessários

A execução depende de matrizes bulk preparadas, metadados/covariáveis aprovados, dados de referência Mathys preparados, e artefatos históricos preservados. O manifesto local de ordem das amostras PD é reconstruído pelo workflow quando os mapeamentos de identidade necessários estão disponíveis. Os 44 controles compartilhados são verificados por identidade canônica.

Não publique dados sujeitos a autorização (ROSMAP/Mathys), identificadores internos, metadados restritos ou credenciais. Arquivos externos devem ser obtidos conforme os respectivos termos de acesso. Os resultados, logs e backups locais não fazem parte da distribuição de código.

## Execução e auditoria

Comece sempre pela simulação. A ausência de jobs pendentes não prova, isoladamente, equivalência científica.

```bash
conda activate rnaseq_deconv
python3 scripts/maintenance/20_preflight_global.py
snakemake -s workflow/Snakefile --cores 1 --list-rules
snakemake -s workflow/Snakefile --cores 1 -n all
```

| Alvo | Finalidade |
|---|---|
| `phase01`, `phase01b`, `phase01c` | Etapas transcriptômicas por conjunto de coortes |
| `phase02_reference` | Preparação e auditoria da referência |
| `phase02_main` | Auditorias de identidade e resultados da deconvolução |
| `reproduce_science` | Reprodução isolada dos métodos/modelos comparados |
| `validation` | Auditoria global e equivalência histórica |
| `figures_phase01` | Regeneração gráfica a partir de insumos existentes (sem recuperação de modelos) |
| `figures_phase02` | Figuras e auditorias da deconvolução |
| `phase02_bmind` | Diagnósticos/figuras exploratórias de resultados existentes (não executa MCMC) |
| `reports` | Três relatórios HTML e auditoria estrutural |
| `all` | Integração, reprodução e auditoria global, e relatórios |

```bash
snakemake -s workflow/Snakefile --cores 1 -n reproduce_science
snakemake -s workflow/Snakefile --cores 1 -n validation
snakemake -s workflow/Snakefile --cores 1 -n reports
bash scripts/maintenance/22_test_workflow.sh
```

Execute um alvo científico sem `-n` somente após revisar os jobs previstos e confirmar disponibilidade dos insumos. Não force o workflow completo por rotina.

### Reprodução científica

Os resultados da reprodução permanecem separados dos históricos em `results/reproduction_phase02/`. Na validação de dezembro de 2026, a comparação de 38 campos de oito tabelas de MuSiC2, BisqueRNA, dtangle, modelos ajustados e inferência conjunta obteve:

- 20 campos idênticos; 18 numericamente equivalentes.
- Nenhum campo exigindo revisão (tolerância absoluta de 1e-10).
- A ordem histórica das amostras de GSE68719 foi restaurada, preservando a execução estocástica de MuSiC2.

A auditoria também verifica 48 comparações numéricas de quatro coortes, a identidade canônica de 44 controles compartilhados e quatro verificações de proveniência de dtangle 08e.

Arquivos principais: `results/reproduction_phase02/comparison_with_historical.tsv`, `results/workflow/final_pipeline_audit.tsv` e `results/workflow/final_pipeline_summary.md`.

### Figuras padronizadas (sem refazer modelos)

As figuras usam PNG de 600 dpi e PDF, com AD roxo, HD azul e PD rosa. Na revisão de dezembro de 2026, 192 pares passaram pela verificação técnica de cabeçalho/resolução. Isso não certifica a qualidade visual ou o conteúdo científico.

O alvo da Fase 01 gera em staging os 91 pares revisados, valida-os, preserva as versões anteriores em `backups/` e publica somente depois de todos os seis regeneradores passarem. Os três heatmaps (HD, PD e GSE125583) são excluídos da regeneração gráfica por decisão metodológica: a reconstrução isolada dos modelos não passou nas verificações de equivalência. Na execução científica final de dezembro de 2026, os três PNGs e o PDF de GSE125583 permaneceram idênticos aos históricos (SHA-256); os PDFs de HD e PD foram regenerados e os originais não foram recuperados. Os dois PDFs não são certificados como idênticos aos históricos. A publicação não ajusta modelos.

Antes de executar o alvo, disponibilize o registro local de proveniência dos seis arquivos (descrito abaixo).

```bash
snakemake -s workflow/Snakefile --cores 1 -n figures_phase01
snakemake -s workflow/Snakefile --cores 1 figures_phase01
python3 scripts/maintenance/29_publish_phase01_figures.py --check-published
python3 scripts/maintenance/26_inventory_figure_exports.py
```

**Ordem após uma reexecução científica:** finalize antes as etapas científicas, depois execute separadamente o alvo gráfico e os relatórios. Não rode `figures_phase01` junto de `all`, `phase01*` ou `reproduce_science`: alguns produtores científicos também escrevem nas pastas de figuras. O manifesto do alvo gráfico é uma saída independente, não uma segunda regra proprietária dos mesmos PNG/PDF. Após mudança de tabelas ou nova execução científica, force explicitamente a publicação gráfica, pois o alvo não rastreia os produtores científicos para evitar refits.

```bash
# Depois de concluir e validar a execução científica, simule:
snakemake -s workflow/Snakefile --cores 1 -n figures_phase01 --forcerun publish_phase01_figures
# Confira que somente a publicação gráfica é prevista; então execute:
snakemake -s workflow/Snakefile --cores 1 figures_phase01 --forcerun publish_phase01_figures
python3 scripts/maintenance/29_publish_phase01_figures.py --check-published
```

O manifesto de 188 arquivos registra SHA-256 e distingue os 182 arquivos regenerados, quatro arquivos históricos idênticos e dois PDFs regenerados preservados. O registro local `results/workflow/phase01_heatmap_provenance.tsv` guarda os hashes originais e os hashes das versões preservadas; é um insumo necessário do alvo gráfico. Ele deve ser preservado junto aos seis arquivos e ao manifesto anterior. A opção explícita `--record-frozen-provenance --accept-regenerated-pdfs` registra a situação, apenas depois de inspeção visual dos dois PDFs e com o manifesto anterior intacto, sem regenerar figuras. A publicação recusa heatmaps alterados em execuções posteriores; recupere as versões registradas dos backups, sem sobrescrever o registro de proveniência. Não se deve usar `--recover-heatmaps` na publicação final. As auditorias não substituem a leitura visual e a revisão de privacidade.

### Relatórios

Os três HTMLs consolidados são:

- `results/reports/01_phase01_complete.html`: análise transcriptômica inicial.
- `results/reports/02_ad_cohort_evaluation.html`: avaliação das coortes AD.
- `results/reports/03_cellular_deconvolution.html`: deconvolução, modelos e integração.

O renderizador lê as tabelas e figuras existentes. Não recalcula modelos; por isso, os insumos científicos não são dependências automáticas do alvo `reports`. Depois de mudar resultados/figuras, atualize os relatórios explicitamente:

```bash
python3 scripts/maintenance/27_inventory_report_inputs.py
unset TCC_REPORT_PREVIEW_ROOT
snakemake -s workflow/Snakefile --cores 1 -n reports --forcerun rpt_render_phase01 rpt_render_cohort_ad rpt_render_phase02
snakemake -s workflow/Snakefile --cores 1 reports --forcerun rpt_render_phase01 rpt_render_cohort_ad rpt_render_phase02
python3 scripts/maintenance/21_validate_reports.py
```

Para regenerar sem forçar os três relatórios, use os alvos específicos `reports_phase01`, `reports_cohort_ad` e `reports_phase02`. Se utilizar prévias do script 28, regenere e valide as prévias após mudar as imagens. Os HTMLs foram tecnicamente aprovados (28, 76 e 98 imagens; zero avisos de dados/colunas), mas exigem revisão científica, visual e de privacidade antes da divulgação.

## Limites da reprodução

- Não foi demonstrada reprodução a partir de FASTQ/Salmon ou em ambiente inteiramente limpo.
- Não foi demonstrada reprodução independente do MCMC de bMIND.
- A equivalência documentada cobre os campos e tabelas comparados, não todas as possíveis saídas.
- Dados preparados e artefatos históricos continuam necessários. Os controles compartilhados de HD/PD não são replicações independentes.
- O código está separado dos resultados e dados locais. Publicar o código não equivale a publicar todos os insumos.

## Controle de versão

Revise alterações e arquivos rastreados antes de enviar ao Git. Não envie arquivos grandes, dados controlados, resultados locais, backups, caches ou pacotes ZIP de manutenção.

```bash
git status --short
git diff --stat
git diff --check
git ls-files data results logs backups workflow/manifests
```

Consulte os depósitos das coortes e a publicação de Mathys et al. (2019) para descrições, citações e condições de uso.
