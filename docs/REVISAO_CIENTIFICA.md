# Revisão científica do bloco bMIND

- Os scripts 12b e 12c usam MCMCglmm e relatam `Sol` (efeitos fixos) e `VCV` (variâncias e covariâncias), além de `rhat_classic` e `ess_combined`.
- Os scripts 12d, 12e e 12f armazenam a mediana da variância residual `fit$VCV[, 'units']` **por gene, modelo de prior e cadeia**, no arquivo `*_residual.tsv` (colunas `gene`, `model`, `chain`, `median`). Portanto, o boxplot não deve ter `group=interaction(gene,model)` sem identificação dos genes.
- O script 12d compara configurações `original`, `R_nu0002` e `R_nu002`; 12e e 12f utilizam apenas `R_nu002` (nu_R = 0,02). As duas últimas etapas **não são comparações entre priors**.
- Os scripts 12e e 12f computam Rhat normalizado por postos, Bulk ESS, Tail ESS e MCSE/SD para `CTS` (expressão celular reconstruída) e `VCV`, com quatro cadeias. Critérios de triagem especificados no próprio código: `rhat >= 1.01`, `ess_bulk < 400`, `ess_tail < 400`, `mcse_over_sd > 0.05`.
- O script 12f faz seleção estratificada de **um gene por uma das nove combinações** de tercis de expressão e variabilidade. O eixo de variabilidade representa tercis **dentro de cada tercil de expressão**, conforme linhas 125–133 do código original.
- A auditoria complementa os gráficos; diagnóstico computacional não constitui verificação de expressão celular biologicamente correta.
- Nenhum desses arquivos modifica a decisão de usar GSE125583 como AD principal, ROSMAP como validação, e dtangle 08e como método principal para proporções celulares.
