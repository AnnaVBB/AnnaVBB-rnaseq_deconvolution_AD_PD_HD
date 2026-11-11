# Revisão técnica — Fase 02, scripts 10–11b

## Decisões por script

| Script atual (Português) | Nome proposto (Inglês) | Ação neste pacote |
|---|---|---|
| `10_audit_deconvolution_metadata.R` | `10_audit_deconvolution_metadata.R` | Preservar cálculo; verificar status, IDs, cobertura de covariáveis e dependências antes de novo ajuste |
| `10b_recover_geo_soft_covariates.R` | `10b_recover_geo_soft_covariates.R` | Auditoria histórica; não repetir download/recuperação se metadados aprovados permanecem íntegros |
| `10c_match_hd_pd_shared_controls.R` | `10c_match_hd_pd_shared_controls.R` | Preservar cruzamento documentado dos 44 controles; não criar chaves por posição |
| `10d_prepare_hd_pd_rosmap_metadata.R` | `10d_prepare_hd_pd_rosmap_metadata.R` | Preservar candidatas e rastreabilidade; não copiar candidatas automaticamente para dados aprovados |
| `10e_prepare_extensions_and_audit_designs.R` | `10e_prepare_extensions_and_audit_designs.R` | Preservar desenho e critérios aprovados; auditoria sem reexecução obrigatória |
| `11_fit_adjusted_deconvolution_models.R` | `11_fit_adjusted_deconvolution_models.R` | **Não recalcular agora**. Ler 96 linhas históricas, rejeitar `PASS` com `effect`, IC, SE, p ou FDR inválidos |
| `11b_fit_grouped_cell_models.R` | `11b_fit_grouped_cell_models.R` | **Não recalcular agora**. Ler 36 linhas históricas (Ex+In, Oli+Opc, End+Per) |
| `11u_pd_unadjusted_contrasts.R` | `11u_pd_unadjusted_contrasts.R` | Manter exploratório e explicitamente **não ajustado**; não inserir na inferência principal |

## Resultados usados no renderizador

O renderizador utiliza exclusivamente os arquivos históricos abaixo (não troca suas fontes silenciosamente):

```text
results/deconvolution/Integrated_Comparison/11_adjusted/11_adjusted_pp_HC3.tsv
results/deconvolution/Integrated_Comparison/11_adjusted/11_clr_sensitivity.tsv
results/deconvolution/Integrated_Comparison/11b_grouped/11b_grouped_adjusted_pp_HC3.tsv
results/deconvolution/Integrated_Comparison/11b_grouped/11b_grouped_clr_sensitivity.tsv
```

Os metadados aprovados permanecem em:

```text
results/deconvolution/Integrated_Comparison/10_metadata/10_metadata_<coorte>_audited.tsv
data/processed/deconvolution/10_approved_model_plan.tsv
```

A comparação 09 já verificou que as frações do dtangle principal são **idênticas às do 08e pooled_counts** nas quatro coortes, sem diferenças numéricas.

## Riscos científicos que permanecem explícitos

1. **Coorte/região:** GSE125583 é AD principal, mas não é a mesma região anatômica do DLPFC de ROSMAP; interpretação transdiagnóstica exige ressalva.
2. **Dados composicionais:** aumentos de fração de um tipo celular podem coexistir com reduções relativas de outro; não inferir perda celular absoluta.
3. **Tipos colapsados:** MuSiC2 In/Opc pode retornar zeros; `SKIP_COLLAPSED_TYPE` não deve virar resultado inferencial.
4. **Covariáveis:** os modelos usam desenhos distintos por coorte, aprovados previamente; não reinterpretar como um único modelo ajustado homogeneamente.
5. **Controles HD–PD:** 44 controles biologicamente compartilhados, identificados por `study_sample_id`; a inferência 14 corrige covariância entre efeitos.
6. **CLR:** usar rótulos e unidade log-ratio, separadamente dos efeitos em pp.
7. **Procedência:** tabelas 11 e 11b históricas ainda não foram movidas para novos diretórios, propositalmente, para preservar o vínculo com os scripts 13–14 até a reprodução integral.

**Este pacote altera apenas apresentação, verificações e nomes de arquivo sob comando explícito; não afirma revalidação estatística independente dos modelos.**
