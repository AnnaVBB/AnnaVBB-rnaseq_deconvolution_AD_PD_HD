#!/usr/bin/env python3
"""Audit of PNG/PDF figure pairs produced by phase01b, using stdlib only.
No files in the analysis output tree are overwritten, other than the audit TSV.
"""
from __future__ import annotations
import argparse
import csv
import struct
from pathlib import Path

PNG_SIG = b'\x89PNG\r\n\x1a\n'

def png_info(path: Path):
    width = height = dpi = None
    with path.open('rb') as fh:
        if fh.read(8) != PNG_SIG:
            raise ValueError('Invalid PNG signature')
        while True:
            chunk_length_bytes = fh.read(4)
            if len(chunk_length_bytes) < 4:
                break
            length = struct.unpack('>I', chunk_length_bytes)[0]
            typ = fh.read(4)
            if typ == b'IHDR':
                wh = fh.read(min(length, 8))
                width, height = struct.unpack('>II', wh)
                if length > 8:
                    fh.seek(length - 8, 1)
            elif typ == b'pHYs':
                b = fh.read(length)
                if len(b) >= 9 and b[8] == 1:
                    pixels_per_meter = struct.unpack('>I', b[:4])[0]
                    dpi = pixels_per_meter * .0254
            else:
                fh.seek(length, 1)
            fh.seek(4, 1)  # CRC
            if typ in (b'IDAT', b'IEND'):
                break
    return width, height, dpi

REQUIRED = [
    'qc/library_size_GSE125583.png',
    'qc/detected_genes_GSE125583.png',
    'qc/PCA_GSE125583_group.png',
    'qc/PCA_GSE125583_sex.png',
    'qc/PCA_GSE125583_age.png',
    'deseq2/MA_GSE125583.png',
    'deseq2/volcano_GSE125583.png',
    'deseq2/log2FC_main_vs_adjusted_GSE125583.png',
    'comparison_AD/AD_dataset_sample_size.png',
    'comparison_AD/AD_dataset_testable_genes.png',
    'comparison_AD/AD_dataset_DEG_counts.png',
    'comparison_AD/AD_old_vs_new_log2FC.png',
]

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    base = Path(args.root) / 'figures'
    output = Path(args.output)
    missing = [f for f in REQUIRED if not (base / f).is_file()]
    if missing:
        raise SystemExit('Required figures missing: '+', '.join(missing))
    all_pngs = sorted(base.rglob('*.png'))
    if len(all_pngs) < len(REQUIRED):
        raise SystemExit('Fewer figures than required')
    rows = []
    failure = False
    for p in all_pngs:
        pdf = p.with_suffix('.pdf')
        try:
            w,h,dpi = png_info(p)
            valid = (
                p.stat().st_size > 100 and w is not None and h is not None and
                (dpi is not None and dpi >= 595) and
                pdf.exists() and pdf.stat().st_size > 100
            )
            reason = 'PASS' if valid else 'FAIL: dimensions/dpi/PDF'
        except Exception as e:
            w=h=dpi=None
            valid=False
            reason=f'FAIL: {e}'
        failure = failure or not valid
        rows.append(dict(file=str(p),width_px=w or '',height_px=h or '',dpi=round(dpi,1) if dpi else '',pdf_present=pdf.is_file(),pdf_bytes=pdf.stat().st_size if pdf.is_file() else 0,status=reason))
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open('w', newline='', encoding='utf-8') as fh:
        writer=csv.DictWriter(fh,fieldnames=['file','width_px','height_px','dpi','pdf_present','pdf_bytes','status'],delimiter='\t')
        writer.writeheader(); writer.writerows(rows)
    print(f'Validated {len(rows)} PNGs; generated {output}')
    if failure:
        raise SystemExit('One or more files failed audit; inspect '+str(output))

if __name__ == '__main__': main()
