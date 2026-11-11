# Auditoria e decisões — Bloco 00–05

| Script | Alteração realizada | Cálculos alterados? | Reexecução necessária? |
|---|---|---|---|
| `00_audit_Mathys2019.R` | Caminhos dos relatórios; metadados ROSMAP opcional para Fase 01c | Não | Não se auditoria já íntegra |
| `01_prepare_metadata_Mathys2019.R` | Caminhos dos relatórios e ROSMAP opcional | Não | Não se dados preparados já íntegros |
| `02_harmonize_genes_Mathys2019.R` | Caminhos de relatórios/status 01 | Não | Não se mapeamento já íntegro |
| `03_build_reference_Mathys2019.R` | Caminhos dos relatórios/status 01 e 02 | Não | Não se objeto de referência já íntegro |
| `04_derive_markers_Mathys2019.R` | Caminhos dos relatórios/status 03 | Não | Não se conjuntos top100/top300/top500 já íntegros |
| `05_prepare_bulk_deconvolution.R` | Papéis AD, fontes da Fase 01 atual, prevenção de fallback legado, status e auditoria | Não nos algoritmos; sim nas **fontes** e **rótulos** usados | Sim, como verificação controlada, antes dos métodos |

## Fontes aprovadas para o script 05

| Coorte | Papel | Metadata | Counts |
|---|---|---|---|
| GSE125583 | AD principal | `results/phase01/GSE125583/metadata/metadata_GSE125583.tsv` | `data/raw/GSE125583/GSE125583_raw_counts_GRCh38.p13_NCBI.tsv.gz` |
| ROSMAP | AD validação | `results/phase01/ROSMAP/metadata/metadata_ROSMAP.tsv` | `results/phase01/ROSMAP/harmonization/counts_ROSMAP_GeneID_main.tsv.gz` |
| GSE64810 | HD principal | `results/phase01/core/metadata/metadata_HD.tsv` | `data/raw/GSE64810/GSE64810_raw_counts_GRCh38.p13_NCBI.tsv.gz` |
| GSE68719 | PD principal | `results/phase01/core/metadata/metadata_PD.tsv` | `data/raw/GSE68719/GSE68719_raw_counts_GRCh38.p13_NCBI.tsv.gz` |

**Cuidado de proveniência:** o script 05 pode produzir frações subsequentes diferentes daquelas já aprovadas se os arquivos originais anteriormente utilizados não eram os mesmos. Por isso, **não substitua automaticamente os RDS anteriores** antes de comparar universos e amostras. O staging `data/processed/deconvolution_phase02_review/` é usado por padrão e o 05 falha se ele já tiver arquivos. O script `05_input_resolution.tsv` registra o caminho e o tamanho dos arquivos consumidos.

## Próximo bloco

MuSiC e MuSiC2 — scripts 06–06g: padronizar nome/figuras, preservar auditorias e comparar saídas com os resultados anteriores. A definição de qual algoritmo utiliza quais marcadores permanece metodologicamente explícita.
