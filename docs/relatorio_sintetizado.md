# Relatório sintetizado — TCC

**Análise integrativa da composição celular em Alzheimer, Huntington e Parkinson**

> Versão de revisão documental (02/12/2026), baseada no README e nos relatórios HTML enviados. Não representa nova execução das análises. Sete HTMLs recebidos estão truncados; os resultados abaixo devem ser confrontados com os TSVs integrais antes da versão definitiva.

## 1. Objetivo e desenho

Investigar convergências e diferenças transcriptômicas e composicionais entre AD, HD e PD por meio de bulk RNA-seq e uma referência comum de snRNA-seq. O estudo compreende reprodução do núcleo inicial (GSE53697, GSE64810 e GSE68719), avaliação de alternativas para AD, deconvolução e inferência estatística conjunta.

## 2. Reprodução transcriptômica

As matrizes foram auditadas, harmonizadas por GeneID e submetidas a controle de qualidade, pré-filtragem, PCA, expressão diferencial por DESeq2 e enriquecimento funcional ORA/GSEA.

| Doença/coorte | Amostras | Genes testados | FDR < 0,05 | FDR < 0,05 e abs(log2FC) > 0,58 |
|---|---:|---:|---:|---:|
| AD – GSE53697 | 17 | 15.811 | 0 | 0 |
| HD – GSE64810 | 69 | 22.093 | 5.370 | 2.227 |
| PD – GSE68719 | 73 | 21.322 | 9.218 | 2.801 |

Fonte: `01_phase01_complete.html`, seção 2.3, tabelas de expressão diferencial. Valores transcritos do HTML recebido, não recalculados. A ausência de DEGs em GSE53697 pelo critério principal não demonstra ausência de alterações biológicas. A avaliação de interseções nominais e funcionais deve ser completada com os TSVs integrais da integração, indisponíveis neste envio.

## 3. Escolha da coorte de Alzheimer

| Coorte | Decisão registrada | Fundamentação e ressalvas |
|---|---|---|
| GSE53697 | Reprodução inicial | DLPFC; pequeno tamanho amostral e ausência de DEGs sob FDR |
| GSE125583 | Principal | Maior capacidade analítica; giro fusiforme, 289 amostras preparadas e 288 elegíveis em análises ajustadas |
| ROSMAP | Validação externa/sensibilidade | DLPFC/BA9; maior compatibilidade anatômica com o desenho inicial, limitações de lote e metadados |

A decisão utiliza qualidade técnica, expressão diferencial, concordância gênica, coerência funcional, estabilidade após ajuste, desempenho de deconvolução e região anatômica. A seleção não elimina a limitação regional nem implica replicação automática das estimativas.

Fonte: `02_ad_cohort_evaluation.html`, seções 1–2; README recebido.

## 4. Deconvolução e validações

A referência Mathys et al. (2019), córtex pré-frontal BA10, utiliza doadores classificados como sem patologia e oito tipos: neurônios excitatórios (Ex), inibitórios (In), astrócitos (Ast), oligodendrócitos (Oli), precursores de oligodendrócitos (Opc), micróglia (Mic), células endoteliais (End) e pericitos (Per).

- MuSiC/MuSiC2: análises de convergência, zeros, seleção gênica, ponderação e recuperação em misturas sintéticas.
- BisqueRNA: dependência da composição da referência, contexto bulk e validação sintética leave-one-donor-out.
- dtangle: estimativa principal com a configuração 08e `pooled_counts`; 08g `donor_pseudobulk_mean_cpm` como sensibilidade. A validação sintética 08f utiliza quatro doadores separados do treinamento e nove cenários por doador.
- Comparação: concordância, diferenças absolutas, zeros, variação entre amostras e robustez direcional. Os MAEs de diferentes desenhos de simulação não são diretamente comparáveis.

Fonte: `02_deconvolution.html`, seções 2–6; `03_cellular_deconvolution.html`, seção 1. Não se interpreta a fração nuclear simulada como equivalente à contribuição teórica de RNA.

## 5. Inferência conjunta

As análises individuais consideram covariáveis disponíveis por coorte e erros robustos HC3. A inferência conjunta por GLS considera a dependência de 44 controles compartilhados entre HD e PD. Um teste distinto de conjunção direcional avalia evidência de mudança no mesmo sentido nas três doenças.

### Efeitos médios estimados — cenário principal dtangle

| Tipo ou agrupamento | Efeito GLS (p.p.) | IC95% (p.p.) |
|---|---:|---:|
| Ex | −8,06 | −10,68 a −5,44 |
| In | −2,14 | −2,76 a −1,51 |
| Ast | +2,91 | +1,40 a +4,43 |
| Mic | +1,14 | +0,68 a +1,60 |
| Oli | +3,84 | +1,66 a +6,01 |
| Opc | +0,74 | +0,41 a +1,07 |
| End | +1,17 | +0,85 a +1,48 |
| Per | +1,02 | +0,78 a +1,27 |
| Neurônios | −10,18 | −13,33 a −7,03 |
| Oligodendroglia | +4,85 | +2,65 a +7,05 |
| Vascular | +2,18 | +1,62 a +2,73 |

Fonte: tabela de síntese de `03_cellular_deconvolution.html`, seção 1, que referencia `results/deconvolution/Integrated_Comparison/14_joint/14_joint_inference_with_classification.tsv` (cenário principal; dtangle).

O relatório registra dois de 11 parâmetros com FDR-BH < 0,05 no teste de conjunção e nenhum com FDR-BY < 0,05. Os sinais indicados na tabela de síntese são End (BH 0,0189; BY 0,0513) e Vascular (BH 0,0369; BY 0,0676); confirmar a identificação e a família de ajuste no TSV antes da versão final. Os valores de FDR da conjunção não são valores de FDR do efeito médio GLS. A sensibilidade com ROSMAP deve ser explicitada a partir da tabela `14_dtangle_primary_and_ROSMAP.tsv`, não disponível isoladamente neste envio.

O padrão médio é compatível com redução relativa das contribuições neuronais e aumento relativo das contribuições gliais/vasculares. Isso não demonstra perda ou proliferação celular absoluta nem estabelece alterações universais em todas as doenças. Tipos e agrupamentos são resultados relacionados, não replicações independentes.

## 6. bMIND

Investigação exploratória de expressão específica de tipo celular por indivíduo, condicionada às frações estimadas. Diagnósticos MCMC e alterações de priors não demonstram por si só precisão biológica. O bMIND não é um quarto algoritmo independente de estimação das frações.

Fonte: `02_deconvolution.html`, seção 8.

## 7. Auditorias, limitações e conclusão

A auditoria histórica exibida no relatório 01 registra 13/13 componentes PASS. O TSV de auditoria HTML registra três relatórios PASS no ambiente de origem. Esses resultados não certificam nova execução nem reprodução completa; os arquivos HTML recebidos neste envio são em sua maioria incompletos.

Limitações principais: heterogeneidade anatômica e de covariáveis; potência reduzida da coorte original de AD; referência de uma região e conjunto específicos de doadores; dependência dos controles HD/PD; natureza composicional das estimativas; diferenças entre métodos e desenhos sintéticos; ausência de confirmação sob ajuste BY no teste de conjunção; bMIND exploratório; dependência de resultados intermediários históricos.

Em conjunto, o estudo identifica padrões médios de composição inferida compatíveis com alterações neuronais, gliais e vasculares nas três doenças, com evidência de conjunção mais restrita do que a descrição dos efeitos médios. Os resultados devem ser apresentados como evidência computacional condicionada às coortes, referência, modelos e análises de sensibilidade utilizadas.

## 8. Pendências antes de fechar esta versão

- Conferir números de DEGs, interseções e enriquecimento no TSV de integração e nas tabelas DESeq2 finais; manter distintos os critérios principal, estrito e nominal histórico.
- Inserir os resultados quantitativos de concordância e validação dos métodos e a avaliação ROSMAP a partir dos TSVs definitivos.
- Conferir separadamente os resultados GLS e de conjunção, suas famílias de múltiplos testes e a tabela de reprodução dos modelos.
- Selecionar poucas figuras essenciais (fluxograma, expressão diferencial/integração, comparação de métodos e inferência conjunta), usando arquivos externos para manter o relatório leve.
- Registrar a nova auditoria de execução e o commit utilizado.
