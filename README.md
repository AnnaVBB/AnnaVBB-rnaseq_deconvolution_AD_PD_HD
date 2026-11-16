# TCC — Análise integrativa da composição celular em Alzheimer, Parkinson e Huntington

Este repositório reúne análises transcriptômicas de dados públicos de *bulk RNA-seq* das doenças de Alzheimer (AD), Parkinson (PD) e Huntington (HD). A deconvolução utiliza uma referência comum de *snRNA-seq* do córtex pré-frontal (Mathys et al., 2019) e compara **MuSiC/MuSiC2, BisqueRNA e dtangle**. O **bMIND** foi avaliado em caráter exploratório.

> **Limite de reprodutibilidade:** o workflow atual automatiza etapas da Fase 01, a preparação da referência, auditorias, visualizações e relatórios. As análises históricas de deconvolução, os modelos ajustados e a inferência transdiagnóstica dependem, em parte, de resultados intermediários preservados. Portanto, executar `all` **não** reproduz todo o estudo desde os FASTQ nem recalcula necessariamente os algoritmos e modelos 06–14.

## Coortes e decisões analíticas

| Coorte | Doença | Papel no estudo | Observação |
|---|---|---|---|
| GSE53697 | AD | Reprodução inicial (Fase 01) | Não é a coorte AD principal das análises finais. |
| GSE125583 | AD | **Principal** | Região fusiforme; 289 amostras na preparação, 288 elegíveis em análises ajustadas. |
| ROSMAP | AD | **Validação/sensibilidade** | DLPFC, com maior compatibilidade anatômica e limitações de lote/ajuste. |
| GSE64810 | HD | Principal | Compartilha 44 controles de origem com PD. |
| GSE68719 | PD | Principal | Compartilha 44 controles de origem com HD. |

No dtangle, a configuração **08e `pooled_counts`** é a principal; a **08g `donor_pseudobulk_mean_cpm`** é uma análise de sensibilidade. As interpretações transdiagnósticas consideram a dependência decorrente dos controles compartilhados de HD/PD. As estimativas representam contribuições relativas inferidas, **não** contagens absolutas de células.

## Estrutura do repositório

```text
scripts/
  phase01/                  # núcleo inicial: GSE53697, HD e PD
  phase01b_GSE125583/      # AD principal e comparação com GSE53697
  phase01c_ROSMAP/         # AD de validação
  phase02_deconvolution/   # referência, métodos, modelos e auditorias
  visualization/           # geração, padronização e validação de figuras
  reports/                 # três relatórios HTML e recursos comuns
  maintenance/             # verificações e auditorias
workflow/
  Snakefile                # ponto de entrada do workflow atual
  Snakefile_phase01*.smk   # módulos transcriptômicos
  Snakefile_phase02*.smk   # módulos de referência e deconvolução
  phase02_*_rules.smk      # regras auxiliares da Fase 02
  Snakefile_reports.smk    # renderização dos relatórios
data/raw/                  # matrizes públicas de entrada
data/reference/mathys2019/ # arquivos de referência; podem ser restritos
data/processed/            # intermediários locais, inclusive históricos
results/                   # resultados, figuras e auditorias
logs/                      # registros locais de execução
environment.yaml           # ambiente-base Conda, não é lockfile completo
renv.lock                  # versões R a reconciliar com o ambiente validado
```

Use **`workflow/Snakefile` explicitamente** em todos os comandos. Se ainda existir um `Snakefile` na raiz, não o confunda com o orquestrador atual. Os módulos `.smk` continuam necessários: não é preciso reuni-los em um arquivo único.

## Ambiente computacional

As versões observadas durante a auditoria de **16/11/2026** foram:

| Componente | Versão observada |
|---|---|
| R | 4.3.3 |
| Python | 3.14.7 |
| Snakemake | 9.26.1 |
| Conda (ambiente ativo) | `rnaseq_deconv` |

O `environment.yaml` fornece uma **base de instalação** compatível com essas versões principais, mas **não é uma exportação exata do ambiente que gerou os resultados**. O inventário do Conda em execução foi salvo em `logs/workflow/99_ambiente_conda_atual.yaml` (diretório normalmente ignorado pelo Git). Para uma instalação nova, use-o apenas como referência após conferir dependências e compatibilidade:

```bash
conda env create -f environment.yaml
conda activate rnaseq_deconv
Rscript -e 'renv::status()'
```

**Pendência conhecida:** a auditoria identificou diferenças de versão/origem em 25 pacotes R em relação ao `renv.lock`. O arquivo também pode não abranger todos os pacotes de métodos especializados (MuSiC2, BisqueRNA, dtangle, MIND/bMIND). **Não execute `renv::snapshot()` nem `renv::restore()` automaticamente**: primeiro confronte o lockfile com o ambiente validado e teste a instalação em um ambiente separado. Recriar um ambiente Conda a partir do YAML ainda requer teste de resolução das dependências.

Para registrar o estado de uma execução:

```bash
Rscript --version
python --version
snakemake --version
git rev-parse HEAD
git status --short
```

O hash do commit identifica apenas os arquivos efetivamente versionados; modificações locais não commitadas e dados externos precisam de registro adicional.

## Verificação do Snakefile

Execute os comandos **na raiz do repositório**. As seguintes inspeções não reprocessam dados:

```bash
# Conferência prévia dos caminhos do workflow
python3 scripts/maintenance/20_preflight_global.py

# Verificação global sem execução
snakemake -s workflow/Snakefile --cores 1 --dry-run all

# Diagnóstico de alterações de regras, entradas e parâmetros
snakemake -s workflow/Snakefile --cores 1 --list-changes code all
snakemake -s workflow/Snakefile --cores 1 --list-changes input all
snakemake -s workflow/Snakefile --cores 1 --list-changes params all

# Inventário de status e proveniência
snakemake -s workflow/Snakefile --cores 1 --summary all
```

Em **16/11/2026**, o DAG foi construído, os alvos de figuras e bMIND constavam como atualizados, e `--list-changes input all` não retornou arquivos. A auditoria de 133 saídas identificou **89 saídas previstas para atualização** (incluindo alterações de parâmetros e dependências propagadas) e **duas auditorias gráficas com código de regra modificado**. Isso **não significa que 89 resultados estejam incorretos**, mas impede recomendar a reexecução global sem revisar o plano.

**Não rode `all` diretamente antes de conferir o `--dry-run`**: ele pode regenerar dados da Fase 01 e preparar novamente a referência Mathys. A execução integral e o uso de `--forceall`, `--touch` ou limpeza de metadados não são procedimentos de auditoria neutros.

## Alvos do workflow

```bash
# Etapas transcriptômicas e preparação da referência (somente simulação)
snakemake -s workflow/Snakefile --cores 1 -n phase01
snakemake -s workflow/Snakefile --cores 1 -n phase01b
snakemake -s workflow/Snakefile --cores 1 -n phase01c
snakemake -s workflow/Snakefile --cores 1 -n phase02_reference

# Auditorias e visualizações da Fase 02
snakemake -s workflow/Snakefile --cores 1 -n phase02_main
snakemake -s workflow/Snakefile --cores 1 -n figures_phase02

# Painel bMIND: revisão de resultados já existentes, sem executar MCMC
snakemake -s workflow/Snakefile --cores 1 -n phase02_bmind

# Relatórios consolidados
snakemake -s workflow/Snakefile --cores 1 -n reports
```

O alvo `figures_phase02` foi validado com **15/15 etapas concluídas**; isso atesta execução e auditorias programadas, não valida por si só a interpretação científica. Verifique que a regra ainda consta no Snakefile local, pois sua inclusão ocorreu durante a consolidação do workflow.

Os relatórios atualmente integrados são:

- `results/reports/01_phase01_complete.html` — análise transcriptômica inicial;
- `results/reports/02_ad_cohort_evaluation.html` — seleção das coortes de AD;
- `results/reports/03_cellular_deconvolution.html` — deconvolução, comparação de métodos, modelos e bMIND exploratório.

Para atualizar **somente os HTMLs** após uma revisão intencional das tabelas, utilize o renderizador dos relatórios e o validador, sem disparar os modelos científicos:

```bash
python3 scripts/maintenance/21_preflight_reports.py
Rscript scripts/reports/render_tcc_reports.R --one all --root .
python3 scripts/maintenance/21_validate_reports.py
```

As regras de relatório rastreiam seus scripts e arquivos de estilo, mas não necessariamente todas as alterações nos TSVs históricos. A auditoria em `results/reports/21_reports_audit.tsv` verifica disponibilidade e estrutura, não reproduz os modelos estatísticos.

## Resultados históricos e limites de reprodução

- **Preserve** `data/processed/deconvolution/`, `results/deconvolution/` e os objetos preparados de Mathys: são entradas reais de etapas posteriores e podem não constar no Git.
- Os algoritmos MuSiC2, dtangle e BisqueRNA, os modelos ajustados, a inferência conjunta e as análises bMIND/MCMC **não são todos reestimados** pelo alvo geral. Parte do fluxo apenas valida ou visualiza tabelas produzidas anteriormente.
- FASTQ/Salmon e quantificação de reads não integram o workflow geral atualmente documentado.
- Os 44 controles compartilhados HD/PD não constituem replicações independentes.
- Dados controlados de ROSMAP/Mathys, matrizes extensas, arquivos de acesso restrito e históricos locais **não devem ser enviados inadvertidamente ao GitHub**.
- As figuras usam AD roxo, PD rosa e HD azul; prefira PNG de alta resolução e PDF vetorial quando disponíveis.

Para detalhes de rastreabilidade, consulte `results/workflow/final_pipeline_audit.tsv`, `results/workflow/final_pipeline_summary.md`, os arquivos `*_figure_audit.tsv` e as notas de limitações.

## Controle de versão

Revise o estado local antes de publicar alterações:

```bash
git status --short
git fetch origin
git rev-list --left-right --count origin/main...HEAD
```

Inclua em cada commit somente os arquivos intencionais. Como `results/`, `logs/` e arquivos grandes são ignorados, a publicação do código **não equivale** à publicação de todos os insumos e resultados necessários para reproduzir o estudo. Guarde os registros de auditoria e os caminhos de obtenção dos dados separadamente.

## Dados, créditos e documentação

Os dados são provenientes de estudos públicos (GEO) e de recursos sujeitos aos respectivos termos de acesso, incluindo ROSMAP e Mathys et al. (2019). Consulte as publicações e os depósitos originais para descrições das amostras, citações e condições de uso. A redação científica deve distinguir proporções inferidas, expressão específica de tipo celular e quantidade absoluta de células.
