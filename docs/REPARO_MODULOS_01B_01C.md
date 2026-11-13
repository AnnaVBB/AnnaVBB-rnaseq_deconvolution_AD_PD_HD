# Correção de parâmetros da auditoria gráfica (Fases 01b e 01c)

**Problema:** na importação `module` do Snakefile geral, as regras de auditoria de figuras usavam `{BASE}` diretamente no campo `shell`. Variáveis Python definidas no arquivo do módulo não são variáveis automaticamente reconhecidas pela formatação do comando `shell` da regra.

**Alteração:** as regras `audit_phase01b_figures` e `audit_phase01c_figures` declaram `params: root=BASE` e executam os verificadores com `--root {params.root}`. As saídas, as demais dependências, os parâmetros das análises R e o Snakefile geral permanecem inalterados.

**Instalação:** a partir da raiz do projeto, faça primeiro backup dos arquivos atuais e depois extraia o ZIP com Python.

```bash
mkdir -p backups
cp workflow/Snakefile_phase01b.smk "backups/Snakefile_phase01b_before_module_fix_$(date +%Y%m%d_%H%M%S).smk"
cp workflow/Snakefile_phase01c.smk "backups/Snakefile_phase01c_before_module_fix_$(date +%Y%m%d_%H%M%S).smk"
cp scripts/maintenance/20_preflight_global.py "backups/20_preflight_global_before_module_fix_$(date +%Y%m%d_%H%M%S).py"
python3 -m zipfile -e TCC_GLOBAL_WORKFLOW_MODULE_PARAMS_FIX.zip .
python3 scripts/maintenance/20_preflight_global.py
snakemake --snakefile workflow/Snakefile --cores 1 --dry-run all
```

**Atenção:** executar apenas `--dry-run`, sem `--forceall` ou exclusão de arquivos. O aviso de tarefas antigas sem metadados de proveniência é independente desta correção e não representa, sozinho, falha de execução.

Se o `--dry-run` apresentar outro erro, manter os resultados intactos e conferir o traceback antes de executar `all` de verdade.
