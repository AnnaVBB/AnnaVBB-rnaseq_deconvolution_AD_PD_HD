# Decisão por script — bloco 06–06g

| Script existente | Função | Ação nesta entrega | Reexecutar ajuste pesado agora? |
|---|---|---|---|
| `06_run_MuSiC2.R` | Estimativa iterativa bulk por coorte e referência | **Preservado integralmente**; auditar paridade dos objetos antes de alterar entrada | Não |
| `06b_visualizations_MuSiC2.R` | Diagnóstico de convergência/zeros/composição | **Substituído**, leitura das tabelas antigas e figuras em `results/phase02/MuSiC/figures/06b/`; PNG 600 dpi + PDF | Não, somente gerar figuras |
| `06c_audit_MuSiC_vs_MuSiC2.R` | Comparação MuSiC convencional vs MuSiC2 | Preservar método e tabelas; renderizar gráficos por script independente | Não |
| `06d_test_marker_sensitivity_MuSiC.R` | Sensibilidade top100/top300/top500 | Preservar método e estimativas; renderizar gráficos por script independente | Não |
| `06e_audit_full_genome_MuSiC.R` | Conjunto de genes e ponderação | Preservar método e estimativas; renderizar gráficos por script independente | Não |
| `06f_validate_synthetic_pseudobulks_MuSiC.R` | Simulações leave-one-donor-out | Preservar configuração e resultados; regenerar gráficos a partir de tabelas | Não |
| `06g_validate_synthetic_MuSiC2.R` | Simulações e convergência MuSiC/MuSiC2 | Preservar script 06g com accessor corrigido, não usar versões antigas; regenerar visualização do resumo final se houver | Não |

## Cuidados científicos

1. A auditoria `06g` compara frações com valores conhecidos **em misturas derivadas da própria referência**, não comprova a mesma acurácia em bulk real.
2. Não atribuir zero estimado a ausência celular, especialmente para **In e Opc** na saída MuSiC2.
3. As coortes GSE125583 (AD principal) e ROSMAP (validação) têm origem regional diferente. Visualizações de MuSiC2 são *diagnósticas*, não novas conclusões caso–controle.
4. Os arquivos antigos usados nos resultados 09–14 devem permanecer intactos até a homologação dos objetos novos. Diferenças de ID, ordem de amostras ou valores devem ser investigadas.
5. A versão visual independente permite alterar gráficos sem repetir execução dispendiosa ou mudar estimativas científicas.

## Saída gráfica

- Um PDF vetorial acompanha cada PNG.
- Dimensões ampliadas e fontes do módulo visual centralizado.
- Paleta por tipo celular: `PLOT_PALETTES$cell`; por doença: `PLOT_PALETTES$disease`.
- A auditoria de DPI/PDF é estrutural; inspecionar legendas e tipografia no tamanho da página final do TCC.
