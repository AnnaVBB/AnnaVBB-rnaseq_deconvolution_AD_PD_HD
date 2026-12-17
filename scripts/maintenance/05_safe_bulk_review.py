#!/usr/bin/env python3
"""Run 05 in fresh staging; publish only validated outputs. Canonical bulk untouched.
Snakemake may remove declared REVIEW outputs before this wrapper starts.
Keep an external backup of the review if it must be retained byte-for-byte.
"""
import csv, os, shutil, subprocess, tempfile
from pathlib import Path

bulk = Path('data/processed/deconvolution_phase02_id_review')
qc = Path('results/phase02/bulk_preparation_id_review')
backup = Path('backups')
backup.mkdir(exist_ok=True)
work = Path(tempfile.mkdtemp(prefix='bulk_review_', dir=backup))
b, q = work/'new_bulk', work/'new_qc'
try:
    env = dict(os.environ, TCC_PHASE02_BULK_OUTPUT_ROOT=str(b), TCC_PHASE02_BULK_RESULT_ROOT=str(q))
    subprocess.run(['Rscript','scripts/phase02_deconvolution/05_prepare_bulk_deconvolution.R'],env=env,check=True)
    with (q/'05_status.tsv').open(newline='') as f:
        rows = list(csv.DictReader(f,delimiter='\t'))
    if not rows or any(r['status'] != 'PASS' for r in rows):
        raise RuntimeError('05: expected all PASS; review staging')
    for name in ['05_sample_identity_map.tsv','05_shared_HD_PD_controls.tsv']:
        if not (q/name).is_file(): raise RuntimeError(name)
    panels=('reference_intersection','top100','top300','top500')
    files=[f'bulk_{s}_{p}.rds' for s in ('counts','cpm','log2cpm') for p in panels]
    files+=['metadata_deconvolution.tsv','library_sizes.tsv','reference_intersection_geneids.tsv']
    files += [f'reference_signature_{p}_matched.tsv' for p in panels[1:]] + [f'missing_markers_{p}.tsv' for p in panels[1:]]
    for ds in ('GSE125583','ROSMAP','GSE64810','GSE68719'):
        for name in files:
            p=b/ds/name
            if not p.is_file() or not p.stat().st_size: raise RuntimeError(f'Missing/empty {p}')
    # Rewrite paths recorded in text manifests before moving. Never edit RDS.
    for p in list(q.rglob('*.tsv'))+list(q.rglob('*.txt')):
        t=p.read_text(encoding='utf-8')
        t=t.replace(str(b.resolve()),str(bulk.resolve())).replace(str(q.resolve()),str(qc.resolve()))
        t=t.replace(str(b),str(bulk)).replace(str(q),str(qc))
        p.write_text(t,encoding='utf-8')
    moved=[]; published=[]
    try:
        for dst, old in [(bulk,work/'previous_bulk'),(qc,work/'previous_qc')]:
            dst.parent.mkdir(parents=True,exist_ok=True)
            if dst.exists():
                dst.rename(old); moved.append((old,dst))
        for src,dst in [(b,bulk),(q,qc)]:
            src.rename(dst); published.append((dst,src))
    except BaseException:
        for dst,src in reversed(published): dst.rename(src)
        for old,dst in reversed(moved): old.rename(dst)
        raise
    print('PASS: 05 published. Previous remaining review files:',work)
except BaseException:
    print('FAILED: staging retained at',work,flush=True)
    raise
