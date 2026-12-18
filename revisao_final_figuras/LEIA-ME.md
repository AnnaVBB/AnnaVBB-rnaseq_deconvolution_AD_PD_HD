# Revisão linguística e visual das figuras

A revisão estática usa o inventário de 599 linhas enviado e as versões correspondentes dos scripts (todas as 599 linhas conferidas nos arquivos-fonte). A tabela `candidate_labels_reviewed.tsv` contém as propostas; os estados não representam aprovação de imagens renderizadas. Os 192 PNGs inventariados estão acompanhados de PDFs e registram 599,999 dpi nos dois eixos (600 dpi nominal). O inventário não contém as imagens científicas.

## Aplicação restrita à Fase 02

O arquivo `rotulos_regeneradores.patch` modifica somente cinco regeneradores gráficos independentes. Na raiz do repositório, extraia o ZIP em um diretório local e utilize `git apply --check` antes de `git apply`. A aplicação do patch foi testada em uma cópia dos scripts recebidos, mas não houve execução de R neste ambiente. Não altera matrizes, modelos, chaves internas nem a paleta de cores. Execute dry-run de `figures_phase02` antes de regenerar. Não execute `all` se houver etapas científicas inesperadas.

## Fase 01 e rotinas legadas

As propostas de ajustes nos scripts que calculam resultados científicos estão registradas, mas não são aplicadas pelo patch. A Fase 01 ainda mistura análise e exportação. É necessário separar os regeneradores de figuras ou planejar uma reexecução controlada. Não traduzir identificadores de tabelas, termos de ontologias ou nomes de genes automaticamente. O inventário não captura todos os títulos construídos dinamicamente; exemplos adicionais observados: `MA plot -`, `Primary DEG criterion`, `Significant terms`, `adjusted p-value`, `Opposite direction`, `Same direction`, `Same direction + ROSMAP primary`. Revisar na camada gráfica.

## Conferência visual

Após a regeneração, atualize o inventário com `python3 scripts/maintenance/26_inventory_figure_exports.py`. Execute `python3 <diretorio-extraido>/visual_review.py` para produzir uma galeria local e checklist, sem modificar os resultados. Opcionalmente use `--previews` para produzir um ZIP de miniaturas individuais com Pillow, se instalado. Não é necessário instalar Pillow para gerar a galeria. O checklist não é sobrescrito se já existir. Revise os arquivos antes de compartilhá-los, pois figuras podem conter identificadores amostrais.

Uma pasta histórica (`results/phase01/transdiagnostic_validation/plots`) não existe no inventário; há oito PNGs na pasta `results/reproduction_phase02/transcriptomic_integration/plots`. Conferir caminhos utilizados pelos relatórios antes de tratar a ausência histórica como erro. O inventário contém apenas as pastas especificadas, não certifica a completude de todas as figuras do TCC.
