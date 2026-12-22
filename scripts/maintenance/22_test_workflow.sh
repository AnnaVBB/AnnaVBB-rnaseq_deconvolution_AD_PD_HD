#!/usr/bin/env bash
# Testa o DAG sem executar regras. Rodar na raiz do repositório.
set -u
workflow=workflow/Snakefile
if [[ ! -f "$workflow" || ! -d scripts ]]; then
  echo 'Execute na raiz do repositório.' >&2
  exit 2
fi
if ! command -v snakemake >/dev/null 2>&1; then
  echo 'Snakemake não encontrado. Ative o ambiente validado.' >&2
  exit 2
fi
stamp=$(date +%Y%m%d_%H%M%S)
logdir="logs/workflow/test_${stamp}_$$"
mkdir -p "$logdir" || exit 2
status="$logdir/status.tsv"
printf 'teste\tstatus\texit_code\tlog\n' > "$status"
fail=0
run_check() {
  local label=$1 rc=0 state=PASS
  shift
  "$@" > "$logdir/$label.log" 2>&1 || rc=$?
  if (( rc != 0 )); then state=FAIL; fail=1; fi
  printf '%s\t%s\t%s\t%s\n' "$label" "$state" "$rc" "$logdir/$label.log" >> "$status"
  printf '%-34s %s\n' "$label" "$state"
}
base=(snakemake -s "$workflow" --cores 1)
run_check version snakemake --version
run_check list_rules "${base[@]}" --list-rules
for target in phase01 phase01b phase01c phase02_reference phase02_main figures_phase01 figures_phase02 phase02_bmind reports_phase01 reports_cohort_ad reports_phase02 reports reproduce_science validation all; do
  run_check "dryrun_$target" "${base[@]}" --dry-run "$target"
done
for change in code input params; do
  run_check "changes_$change" "${base[@]}" --list-changes "$change" all
done
run_check summary "${base[@]}" --summary all
printf '\nLogs: %s\n' "$logdir"
cat "$status"
echo 'PASS = comando concluído; não significa que os resultados científicos foram reproduzidos ou que não há jobs pendentes.'
exit "$fail"
