#!/usr/bin/env python3
"""Read-only audit of phase02 block 00-05. Standard-library only.

Run from the repository root:
    python3 scripts/maintenance/verify_phase02_preparation.py

Only checks presence/size and static decisions: not a biological/statistical validation.
"""
from pathlib import Path
import hashlib
import sys
import csv

SRC = Path('scripts/phase02_deconvolution')
REF = Path('data/reference/mathys2019/phase02_prepared')
OUT = Path('results/phase02')

inputs = {
    'ROSMAP': (
        'results/phase01/ROSMAP/metadata/metadata_ROSMAP.tsv',
        'results/phase01/ROSMAP/harmonization/counts_ROSMAP_GeneID_main.tsv.gz'),
    'GSE125583': (
        'results/phase01/GSE125583/metadata/metadata_GSE125583.tsv',
        'data/raw/GSE125583/GSE125583_raw_counts_GRCh38.p13_NCBI.tsv.gz'),
    'GSE64810': (
        'results/phase01/core/metadata/metadata_HD.tsv',
        'data/raw/GSE64810/GSE64810_raw_counts_GRCh38.p13_NCBI.tsv.gz'),
    'GSE68719': (
        'results/phase01/core/metadata/metadata_PD.tsv',
        'data/raw/GSE68719/GSE68719_raw_counts_GRCh38.p13_NCBI.tsv.gz'),
}
references = {
    'reference_counts': 'data/reference/mathys2019/phase02_prepared/reference/mathys2019_pathology_free_geneid_counts_sparse.rds',
    'top100': 'data/reference/mathys2019/phase02_prepared/markers/mathys2019_top100_markers.tsv',
    'top300': 'data/reference/mathys2019/phase02_prepared/markers/mathys2019_top300_markers.tsv',
    'top500': 'data/reference/mathys2019/phase02_prepared/markers/mathys2019_top500_markers.tsv',
    'signature100': 'data/reference/mathys2019/phase02_prepared/markers/mathys2019_signature_top100_mean_cpm.tsv',
    'signature300': 'data/reference/mathys2019/phase02_prepared/markers/mathys2019_signature_top300_mean_cpm.tsv',
    'signature500': 'data/reference/mathys2019/phase02_prepared/markers/mathys2019_signature_top500_mean_cpm.tsv',
}
statuses = {
    '00': 'results/phase02/mathys2019/audit/00_audit_status.tsv',
    '01': 'results/phase02/mathys2019/metadata/01_prepare_metadata_status.tsv',
    '02': 'results/phase02/mathys2019/gene_harmonization/02_harmonization_status.tsv',
    '03': 'results/phase02/mathys2019/reference_build/03_reference_build_status.tsv',
    '04': 'results/phase02/mathys2019/marker_derivation/04_marker_derivation_status.tsv',
}

def stat(path):
    p = Path(path)
    return p.is_file() and p.stat().st_size > 0

def report(kind, title, path, mandatory=True):
    p = Path(path)
    ok = stat(p)
    label = 'PASS' if ok else ('MISSING' if mandatory else 'OPTIONAL-MISSING')
    size = f'{p.stat().st_size:,} bytes' if ok else '-'
    print(f'{label:<17} {kind:<12} {title:<17} {path}  ({size})')
    return ok

print('Phase 02 — preparação, scripts 00–05')
print('Diretório de trabalho:', Path.cwd())
print('Nenhum arquivo será escrito, alterado ou excluído.\n')
core_ok = True
for i, name in enumerate([
    '00_audit_Mathys2019.R', '01_prepare_metadata_Mathys2019.R',
    '02_harmonize_genes_Mathys2019.R', '03_build_reference_Mathys2019.R',
    '04_derive_markers_Mathys2019.R', '05_prepare_bulk_deconvolution.R']):
    core_ok &= report('SCRIPT', f'{i:02d}', SRC / name)

script05 = SRC / '05_prepare_bulk_deconvolution.R'
if stat(script05):
    s = script05.read_text(encoding='utf8')
    decision_ok = all(x in s for x in [
        '"ROSMAP_is_validation_AD"', '"GSE125583_is_principal_AD"',
        'ALLOW_AUTOMATIC_INPUT_DISCOVERY <- FALSE',
        '"results", "phase01", "ROSMAP", "metadata", "metadata_ROSMAP.tsv"',
        'EXPECTED_GSE125583_SAMPLES_ALLOWED <- c(288L, 289L)',
    ])
    print(('PASS' if decision_ok else 'FAIL') + ': decisões de coorte e seleção explícita no script 05')
    core_ok &= decision_ok

print('\nEntradas aprovadas da Fase 01 / contagens GEO:')
for dataset,(meta,counts) in inputs.items():
    core_ok &= report('METADATA', dataset, meta)
    core_ok &= report('COUNTS', dataset, counts)

print('\nObjetos de referência Mathys (preparados):')
refs_ok=True
for name,path in references.items():
    refs_ok &= report('REFERENCE', name, path)
print('\nStatus e auditorias do bloco 00–04:')
status_ok=True
for name,path in statuses.items():
    required = name in ('01', '02', '03', '04')
    present = report('STATUS', name, path, mandatory=required)
    if required:
        status_ok &= present
    if stat(path):
        try:
            with Path(path).open('r', encoding='utf-8-sig', errors='replace', newline='') as fh:
                records = list(csv.DictReader(fh, delimiter='\t'))
            failing = [r for r in records if (r.get('status') or '').strip().upper() == 'FAIL']
            if failing:
                print(f'FAIL: {name} contem {len(failing)} verificacoes com status FAIL.')
                status_ok = False
        except (OSError, UnicodeError, csv.Error) as exc:
            print(f'WARN: nao foi possivel inspecionar status {name}: {exc}')

print('\nObservações:')
print('- 00–04 foram mantidos matematicamente; status antigos podem ser copiados com o migrador seguro.')
print('- 289 amostras do GSE125583 na preparação não implicam 289 nos modelos ajustados (288).')
print('- Esta checagem NÃO examina a correspondência de IDs, status PASS internos ou valores numéricos.')
print('- Após a execução, confira results/phase02/bulk_preparation/05_status.tsv e 05_input_resolution.tsv.')
if core_ok and refs_ok and status_ok:
    print('\nPASS: scripts, entradas, referência e status presentes; pronto para testar o script 05.')
elif core_ok:
    print('\nATENCAO: faltam objetos/status da referência. Migre relatórios ou rode etapas 00–04 necessárias antes do 05.')
else:
    print('\nFALHA: corrigir scripts e/ou entradas ausentes antes de executar 05.')
sys.exit(0 if (core_ok and refs_ok and status_ok) else 1)
