# Revisão visual das 192 figuras

Triagem visual das 192 prévias WebP recebidas, numeradas conforme a galeria (não conforme o TCC). Os arquivos originais PNG/PDF não foram alterados. Os PDFs originais não foram fornecidos nesta rodada e a leitura em tamanho final de publicação permanece necessária. A classificação não é uma validação de acurácia científica.

## Arquivos

- `visual_checklist_revisado.tsv`: 192 registros, incluindo caminho, idioma, layout, prioridade, observações e script candidato (quando identificado). 70 sem ajuste evidente na prévia, 100 para padronização, 16 para revisão e 6 prioritários.
- `fase02.patch`: seis scripts de apresentação. Corrige rótulos e margens do dtangle 08c/08d, traduções em MuSiC/MuSiC2 e BisqueRNA, contraste no mapa de calor, indicação explícita de zeros quando todos os valores são nulos e pontuação no bMIND. Não altera estimadores, parâmetros, grupos nem tabelas científicas originais. A visualização 06b também regenera tabelas auxiliares diagnósticas já existentes.
- `fase01_candidato.patch`: correções localizadas para Venn e ROSMAP ORA. **Não aplicar neste momento**: os scripts integram análise e gráficos; a aplicação pode disparar novas etapas no DAG. Não é uma tradução completa da Fase 01.

## Instalação (somente Fase 02)

A partir da raiz do repositório SSH, após transferir `tcc_revisao_visual_final.zip`:

```bash
python3 -m zipfile -e tcc_revisao_visual_final.zip .
git apply --check revisao_visual_final/fase02.patch
```

Se a conferência passar, fazer backup dos seis arquivos:

```bash
BACKUP=$(mktemp -d backups/visual_final_XXXXXX)
while IFS= read -r f; do
    cp --parents -- "$f" "$BACKUP/"
done < <(git apply --numstat revisao_visual_final/fase02.patch | cut -f3)
git apply revisao_visual_final/fase02.patch
```

Validar sintaxe R:

```bash
Rscript - <<'RS'
files <- c('scripts/phase02_deconvolution/06b_visualizations_MuSiC2.R',
           list.files('scripts/visualization',pattern='[.]R$',full.names=TRUE))
for (f in files) { invisible(parse(file=f,encoding='UTF-8')); cat('PASS:',f,'\n') }
RS
```

Fazer dry-run e executar somente se houver regeneradores/validadores e diagnósticos históricos:

```bash
snakemake -s workflow/Snakefile --cores 2 -n figures_phase02 phase02_bmind
snakemake -s workflow/Snakefile --cores 2 figures_phase02 phase02_bmind
python3 scripts/maintenance/26_inventory_figure_exports.py
```

Conferir especialmente as prévias 134 (Figura 34), 135, 131, 139, 143, 147, 151 e 164 (Figura 40). Não repetir toda a transferência das 192 figuras; basta enviar as imagens com alterações prioritárias, caso seja necessária nova conferência.

## Limitações da atualização

Os patches passaram em `git apply --check` contra os arquivos reconstruídos dos pacotes recebidos. R e Snakemake não estão instalados no ambiente de revisão, portanto a sintaxe R e o DAG atualizado precisam ser verificados no SSH. Não foi alterado o módulo de estilo compartilhado, o lockfile, nem o workflow científico. A Fase 01 ainda exige separar a apresentação dos cálculos para traduzir os rótulos restantes sem recalcular modelos. Os números de galeria não correspondem à numeração do TCC. As propostas não modificam os critérios científicos, e os termos oficiais de GO/KEGG e as siglas são preservados.
