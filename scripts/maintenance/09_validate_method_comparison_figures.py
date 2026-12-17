#!/usr/bin/env python3
"""Verify new method-comparison figures without third-party Python packages."""
import csv
import struct
from pathlib import Path

ROOT = Path('results/phase02/method_comparison')
FIG = ROOT / 'figures'
manifest = FIG / '09_figure_manifest.tsv'
if not manifest.is_file():
    raise SystemExit(f'MISSING manifest: {manifest}')


def png_info(p):
    with p.open('rb') as f:
        if f.read(8) != b'\x89PNG\r\n\x1a\n':
            raise ValueError(f'Invalid PNG: {p}')
        width = height = ppm = None
        while True:
            length_b = f.read(4)
            if not length_b:
                break
            length = struct.unpack('>I', length_b)[0]
            kind = f.read(4)
            data = f.read(length)
            f.read(4)
            if kind == b'IHDR':
                width, height = struct.unpack('>II', data[:8])
            if kind == b'pHYs' and len(data) >= 9:
                xppm, yppm, unit = struct.unpack('>IIB', data[:9])
                if unit == 1 and xppm == yppm:
                    ppm = xppm
            if kind == b'IEND':
                break
    return width, height, (ppm * 0.0254 if ppm else None)


with manifest.open(encoding='utf-8', newline='') as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
expected = {
    '09_01_spearman_concordance', '09_02_between_method_mae', '09_03_zero_fraction',
    '09_04_unadjusted_case_control', '09_05_dtangle_08g_minus_08e',
    '09_06_direction_agreement', '09_07_heatmap_sd',
}
if (len(rows) != len(expected) or {r.get('figure') for r in rows} != expected
        or any(r.get('status') != 'PASS' for r in rows)):
    raise SystemExit(f'Invalid manifest: {len(rows)} rows / expected 7 named PASS')

out = []
for row in rows:
    stem = row['figure']
    png = FIG / f'{stem}.png'
    pdf = FIG / f'{stem}.pdf'
    if not png.is_file() or not pdf.is_file():
        raise SystemExit(f'MISSING PNG or PDF: {stem}')
    w, h, dpi = png_info(png)
    with pdf.open('rb') as f:
        is_pdf = f.read(5) == b'%PDF-'
    valid = bool(w and h and w >= 4500 and h >= 3000 and dpi is not None and
                 abs(dpi - 600) <= 1.0 and is_pdf and
                 png.stat().st_size > 1000 and pdf.stat().st_size > 1000)
    out.append(dict(figure=stem, png=str(png), pdf=str(pdf),
                    width=w, height=h, dpi=f'{dpi:.1f}' if dpi else '',
                    status='PASS' if valid else 'FAIL'))
    print(f"{'PASS' if valid else 'FAIL'} {stem} {w}x{h} {dpi}")

out_path = FIG / '09_figure_audit.tsv'
with out_path.open('w', encoding='utf-8', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=out[0].keys(), delimiter='\t')
    writer.writeheader()
    writer.writerows(out)
if any(r['status'] != 'PASS' for r in out):
    raise SystemExit('FAIL: one or more figure exports are invalid')
print(f'PASS: {len(expected)}/{len(expected)} PNG 600dpi + PDF. Audit: {out_path}')
