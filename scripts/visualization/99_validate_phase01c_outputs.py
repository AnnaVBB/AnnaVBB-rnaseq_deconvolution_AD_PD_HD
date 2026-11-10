#!/usr/bin/env python3
"""Audit ROSMAP PNG dimensions/DPI and PDF sidecars using only Python stdlib.
Does not inspect font readability or scientific content.
"""
import argparse
import csv
import struct
import sys
from pathlib import Path


def inspect_png(path):
    with path.open('rb') as stream:
        if stream.read(8) != b'\x89PNG\r\n\x1a\n':
            raise ValueError('not a PNG file')
        w = h = dpi_x = dpi_y = None
        while True:
            length_bytes = stream.read(4)
            if len(length_bytes) != 4:
                break
            n = struct.unpack('>I', length_bytes)[0]
            kind = stream.read(4)
            if n > 100_000_000:
                raise ValueError('unexpected PNG chunk size')
            if kind in (b'IHDR', b'pHYs'):
                data = stream.read(n)
            else:
                stream.seek(n, 1)
                data = None
            stream.read(4)  # CRC
            if kind == b'IHDR':
                w, h = struct.unpack('>II', data[:8])
            elif kind == b'pHYs':
                xppm, yppm, unit = struct.unpack('>IIB', data[:9])
                if unit == 1:
                    dpi_x = xppm * 0.0254
                    dpi_y = yppm * 0.0254
            elif kind == b'IEND':
                break
    return w, h, dpi_x, dpi_y


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', required=True)
    ap.add_argument('--output', required=True)
    args = ap.parse_args()
    root = Path(args.root)
    figs = root / 'figures'
    pngs = sorted(figs.rglob('*.png'))
    mandatory = [
        'qc/PCA_ROSMAP_group.png',
        'qc/PCA_ROSMAP_sequencingBatch.png',
        'deseq2/MA_ROSMAP.png',
        'deseq2/volcano_ROSMAP.png',
        'comparison_GSE125583/log2FC_GSE125583_vs_ROSMAP_main.png',
        'comparison_GSE125583/log2FC_GSE125583_vs_ROSMAP_adjusted.png',
    ]
    missing = [p for p in mandatory if not (figs / p).is_file()]
    rows = []
    fails = 0
    for png in pngs:
        pdf = png.with_suffix('.pdf')
        issues = []
        try:
            width, height, dx, dy = inspect_png(png)
            if not width or not height:
                issues.append('invalid_dimensions')
            if dx is None or dy is None or min(dx,dy) < 590:
                issues.append('dpi_below_600_or_missing')
        except Exception as exc:
            width = height = dx = dy = None
            issues.append('png_error:' + str(exc))
        pdf_ok = pdf.is_file() and pdf.stat().st_size > 100
        if pdf_ok:
            with pdf.open('rb') as f:
                pdf_ok = f.read(5) == b'%PDF-'
        if not pdf_ok:
            issues.append('pdf_missing_or_invalid')
        if issues:
            fails += 1
        rows.append({
            'png': png.as_posix(), 'width_px': width, 'height_px': height,
            'dpi_x': round(dx, 1) if dx is not None else '',
            'dpi_y': round(dy, 1) if dy is not None else '',
            'pdf': pdf.as_posix(), 'pdf_ok': pdf_ok,
            'status': 'FAIL' if issues else 'PASS', 'notes': ';'.join(issues),
        })
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=['png', 'width_px', 'height_px',
            'dpi_x', 'dpi_y', 'pdf', 'pdf_ok', 'status', 'notes'], delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    print(f'PNGs verificados: {len(rows)}; falhas: {fails}; obrigatorios ausentes: {len(missing)}')
    for p in missing:
        print('AUSENTE:', p, file=sys.stderr)
    if not rows or fails or missing:
        sys.exit(1)
    print('PASS: PNG >=600 dpi com PDF correspondente; revisao visual ainda necessaria')

if __name__ == '__main__':
    main()
