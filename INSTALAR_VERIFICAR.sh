#!/usr/bin/env bash
set -euo pipefail
# Executar dentro da raiz do repositório APÓS descompactar.
SCRIPT='scripts/phase02_deconvolution/09_comparar_metodos_deconvolucao.R'
STYLE='scripts/visualization/00_plot_style.R'
for f in "$SCRIPT" "$STYLE"; do
  if [ ! -s "$f" ]; then echo "Faltando: $f" >&2; exit 1; fi
done
echo 'Arquivos instalados:'
ls -lh "$SCRIPT" "$STYLE"
if ! command -v Rscript >/dev/null 2>&1; then
  echo 'Rscript nao encontrado. Ative o ambiente rnaseq_deconv antes de executar.' >&2
  exit 2
fi
Rscript "$SCRIPT"
PNG='results/deconvolution/Integrated_Comparison/09/plots/09_03b_composicao_100pct.png'
if [ ! -s "$PNG" ]; then echo "Figura nao encontrada: $PNG" >&2; exit 3; fi
echo "Figura criada: $PNG"
