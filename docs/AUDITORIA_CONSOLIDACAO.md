# Diagnóstico de consolidação do workflow (código recebido em 11/11/2026)

## Confirmado por inspeção estática

1. O `workflow/Snakefile` original era histórico e dependia de `config/config.yaml` não incluído no ZIP; não correspondia às saídas atuais.
2. As regras 01/01b/01c estão nos arquivos `Snakefile_phase01*.smk`; o 02 incremental integra alvos 05–14 que usam tabelas históricas congeladas.
3. Havia dependência incompleta na 01b: `GSE125583_deseq2_adjusted_results.tsv` é gerado por `05_deseq2_GSE125583.R`, porém não era declarado como saída no workflow 01b; a 01c o exige. A declaração foi corrigida sem mudar o script R.
4. Para evitar interferência entre variáveis Python dos Snakefiles (`BASE`, `STYLE`, `SC` etc.), o novo fluxo usa **módulos Snakemake com prefixos de regras** em vez de `include` simples.
5. A reconstrução da referência Mathys 00–04 recebeu regras dedicadas, separadas dos algoritmos 06–14 já validados.
6. GSE125583 é coorte AD principal e ROSMAP é validação; dtangle 08e é método principal e 08g é sensibilidade; bMIND continua opcional.
7. `README.md` enviado tinha zero bytes. Foi criado um documento inicial coerente com o código disponível.
8. `renv.lock` fixa R 4.3.3 e 78 pacotes, mas não inclui várias bibliotecas utilizadas (DESeq2, MuSiC, BisqueRNA, dtangle, MIND). Não houve snapshot/restore.

## Limitações que não podem ser resolvidas somente pelo ZIP

- Este ambiente de criação não possui Snakemake nem Rscript para testar o DAG e a execução científica. O preflight Python verifica sintaxe Python, arquivos e nomes, não substitui `snakemake --dry-run`.
- O ZIP não inclui `data/raw/`, `data/reference/.../raw/`, `data/processed/` nem `results/`; essas dependências permanecem no servidor.
- Os scripts 06–14 antigos não produzem via DAG todos os TSVs utilizados nas regras incrementais; a execução principal pressupõe tabelas históricas preservadas.
- A seleção final de AD está correta nas análises estabelecidas, mas os scripts de integração 08 de 01b/01c ainda contêm caminhos legados. **Não foram adicionados ao alvo `all`** para evitar decisões contraditórias.
- R Markdown/HTML ainda precisam ser corrigidos para refletir a reorganização e os resultados finais; não foi feito render automático.
- Os resultados dos relatórios/dados históricos precisam de validação de valores biológicos/estatísticos além da checagem `PASS` dos PNGs.

## Testes realizados no pacote

- Verificação estrutural de nomes e arquivos.
- Compilação Python dos novos verificadores.
- Checagem estática de regras/outputs e do manifesto da entrega.

## Próximo teste obrigatório no servidor

1. Extrair o pacote na raiz do repositório com `python3 -m zipfile -e`.
2. Rodar `python3 scripts/maintenance/20_preflight_global.py`.
3. Rodar `snakemake -s workflow/Snakefile --cores 1 --dry-run all`.
4. Se necessário, corrigir dependências **a partir da mensagem exata**. Não desabilitar verificações para forçar sucesso.
