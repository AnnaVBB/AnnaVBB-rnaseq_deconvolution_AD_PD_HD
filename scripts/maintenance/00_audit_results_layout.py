#!/usr/bin/env python3
"""Read-only inventory of TCC results and proposed phase-based destinations.

Usage (repository root): python3 scripts/maintenance/00_audit_results_layout.py
No file under results/ is changed, copied, or removed.
"""
from __future__ import annotations
import argparse
import csv
import os
from pathlib import Path
from collections import Counter, defaultdict

PREFIX = {
    '01_core_original': ('_archive/legacy_phase01/01_core_original', 'LEGACY_REVIEW', 'Old core outputs; user reports incorrect. Do not use for final reporting.'),
    'audit': ('phase01/core/audit', 'ACTIVE', 'Phase 01 core audit'),
    'metadata': ('phase01/core/metadata', 'ACTIVE', 'Phase 01 core metadata'),
    'counts': ('phase01/core/counts', 'ACTIVE', 'Phase 01 core count matrices and summaries'),
    'harmonization': ('phase01/core/harmonization', 'ACTIVE', 'Phase 01 core gene harmonization'),
    'qc': ('phase01/core/qc', 'ACTIVE', 'Phase 01 core quality control'),
    'deseq2': ('phase01/core/differential_expression', 'ACTIVE', 'Phase 01 core differential expression'),
    'enrichment': ('phase01/core/enrichment', 'ACTIVE', 'Phase 01 core enrichment'),
    'integration': ('phase01/core/integration', 'ACTIVE', 'Phase 01 core gene integration'),
    'plots': ('phase01/core/figures', 'ACTIVE_UNVERIFIED_FIGURES', 'Phase 01 core plots; regenerate and visually approve before publication'),
    'candidate_GSE125583': ('phase01/GSE125583', 'ACTIVE', 'Phase 01b alternative AD'),
    'candidate_ROSMAP': ('phase01/ROSMAP', 'ACTIVE', 'Phase 01c ROSMAP validation'),
    'phase01c_comparacao_coortes_AD': ('phase01/AD_cohort_comparison', 'REVIEW', 'Cross-cohort AD comparisons'),
    'deconvolution': ('phase02/deconvolution', 'ACTIVE', 'Phase 02 deconvolution outputs; later refine nested paths'),
    'reference': ('phase02/reference', 'REVIEW', 'Determine whether artifacts are derived PFC reference results'),
    'reports': ('reports', 'SHARED', 'Published reports and render artifacts'),
    'visualization': ('visualization', 'SHARED', 'Figure inventories and diagnostics'),
    'phase01': ('phase01', 'ALREADY_ORGANIZED', 'Existing organized Phase 01'),
    'phase02': ('phase02', 'ALREADY_ORGANIZED', 'Existing organized Phase 02'),
    '_archive': ('_archive', 'ALREADY_ORGANIZED', 'Existing archive'),
}


def write_tsv(path, columns, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=columns, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', default='.', help='Repository root (default current directory)')
    parser.add_argument('--out-dir', default='docs/audits/results_layout', help='Directory to write TSV files OUTSIDE results/')
    args = parser.parse_args()
    root = Path(args.root).resolve()
    res = root / 'results'
    if not res.is_dir():
        parser.error(f'Missing results directory: {res}')
    out = (root / args.out_dir).resolve()
    try:
        out.relative_to(res)
    except ValueError:
        pass
    else:
        parser.error('Output directory must be outside results/ to avoid changing the results tree.')

    inventory = []
    bucket_counts = defaultdict(Counter)
    bucket_sizes = Counter()
    for dirpath, dirs, files in os.walk(res, followlinks=False):
        dirs.sort()
        for fname in sorted(files):
            src = Path(dirpath) / fname
            rel = src.relative_to(res)
            parts = rel.parts
            head = parts[0]
            target_prefix, status, note = PREFIX.get(head, (f'_unclassified/{head}', 'MANUAL_REVIEW', 'Unknown top-level path; do not migrate until classified'))
            suggested = (Path('results') / target_prefix / Path(*parts[1:])).as_posix()
            try:
                stat = src.lstat()
                size = stat.st_size
                kind = 'symlink' if src.is_symlink() else 'file'
            except OSError:
                size = -1
                kind = 'unreadable'
            entry = {
                'source_path': (Path('results') / rel).as_posix(),
                'proposed_path': suggested,
                'top_level': head,
                'status': status,
                'file_type': src.suffix.lower() or '(none)',
                'size_bytes': size,
                'kind': kind,
                'note': note,
            }
            inventory.append(entry)
            bucket_counts[head][status] += 1
            if size >= 0: bucket_sizes[head] += size
    inv_cols = ['source_path', 'proposed_path', 'top_level', 'status', 'file_type', 'size_bytes', 'kind', 'note']
    write_tsv(out/'results_file_inventory.tsv', inv_cols, inventory)
    # This is a plan, NOT a migration command. Never move files based on it automatically.
    write_tsv(out/'results_migration_preview.tsv', inv_cols, [x for x in inventory if x['source_path'] != x['proposed_path']])
    summary=[]
    for head in sorted(bucket_counts):
        target, status, note = PREFIX.get(head,(f'_unclassified/{head}', 'MANUAL_REVIEW','Unknown directory'))
        summary.append({'source_dir': f'results/{head}', 'suggested_dir': f'results/{target}',
                        'status': status, 'files': sum(bucket_counts[head].values()),
                        'size_MiB': round(bucket_sizes[head]/1024**2,2), 'review_note':note})
    write_tsv(out/'results_folder_summary.tsv', ['source_dir','suggested_dir','status','files','size_MiB','review_note'], summary)
    # Report duplicate basenames across suspicious legacy/current folders, without implying equal content.
    filenames=defaultdict(set)
    for x in inventory:
        if x['top_level'] in {'plots','01_core_original'}:
            filenames[Path(x['source_path']).name].add(x['top_level'])
    collisions=[{'basename':name,'directories':';'.join(sorted(areas))} for name,areas in filenames.items() if len(areas)>1]
    write_tsv(out/'legacy_plot_name_collisions.tsv',['basename','directories'],sorted(collisions,key=lambda v:v['basename']))
    print('AUDITORIA CONCLUIDA — SOMENTE LEITURA; nenhum resultado modificado.')
    print('Arquivos inventariados:',len(inventory))
    for row in summary: print(f"{row['source_dir']}: {row['files']} arquivos / {row['size_MiB']} MiB / {row['status']}")
    print('Nomes repetidos entre results/plots e results/01_core_original:',len(collisions))
    print('Saidas:',out)
    print('ATENCAO: nao mova/deleta pastas agora; scripts e Snakefile ainda referenciam caminhos legados.')

if __name__ == '__main__':
    main()
