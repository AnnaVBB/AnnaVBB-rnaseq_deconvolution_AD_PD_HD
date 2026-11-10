#!/usr/bin/env python3
"""Audit PNG resolution and PDF sidecars for phase01 figures.
Does not replace visual inspection or prove that statistical outputs are correct.
"""
from pathlib import Path
from struct import unpack
import csv

ROOT = Path.cwd()
BASE = ROOT / 'results' / 'phase01' / 'core' / 'figures'
OUT = ROOT / 'results' / 'phase01' / 'core' / 'visualization' / 'phase01_png_audit.tsv'

def png_info(path):
    with path.open('rb') as stream:
        if stream.read(8) != b'\x89PNG\r\n\x1a\n':
            raise ValueError(f'Invalid PNG: {path}')
        width = height = dpi = None
        while True:
            raw = stream.read(4)
            if not raw:
                break
            size = unpack('>I', raw)[0]
            tag = stream.read(4)
            chunk = stream.read(size)
            stream.read(4)
            if tag == b'IHDR':
                width, height = unpack('>II', chunk[:8])
            if tag == b'pHYs':
                ppm_x, ppm_y, unit = unpack('>IIB', chunk)
                if unit == 1:
                    dpi = round((ppm_x + ppm_y) / 2 * 0.0254, 2)
            if tag == b'IEND':
                break
        return width, height, dpi

if not BASE.is_dir():
    raise SystemExit(f'Figure directory is missing: {BASE}')
mandatory = [BASE / d / 'PCA.png' for d in ('AD', 'HD', 'PD')]
missing = [str(f) for f in mandatory if not f.is_file()]
if missing:
    raise SystemExit('Required PCA PNG files missing: ' + ', '.join(missing))
files = sorted(BASE.rglob('*.png'))
if not files:
    raise SystemExit('No PNG files found')
OUT.parent.mkdir(parents=True, exist_ok=True)
problems = []
with OUT.open('w', newline='', encoding='utf-8') as handle:
    writer = csv.writer(handle, delimiter='\t')
    writer.writerow([
        'path', 'width_px', 'height_px', 'png_dpi_metadata',
        'dpi_close_to_600', 'pdf_sidecar', 'pdf_bytes', 'status'
    ])
    for png in files:
        width, height, dpi = png_info(png)
        pdf = png.with_suffix('.pdf')
        pdf_size = pdf.stat().st_size if pdf.is_file() else 0
        dpi_ok = dpi is not None and abs(dpi - 600) < 2
        status = 'PASS' if dpi_ok and pdf_size > 100 else 'FAIL'
        writer.writerow([
            png.relative_to(ROOT), width, height,
            '' if dpi is None else dpi, dpi_ok,
            pdf.is_file(), pdf_size, status
        ])
        if status == 'FAIL':
            problems.append(str(png.relative_to(ROOT)))
print(f'Audited {len(files)} PNGs and paired PDFs -> {OUT}')
if problems:
    raise SystemExit('PNG/PDF pairs missing or DPI not recorded as ~600: ' + '; '.join(problems))
print('PASS: PNG 600 dpi and matching nonempty PDF for all inspected figures.')
print('Note: text readability still requires visual inspection in the actual document.')
