#!/usr/bin/env python3
"""Inventário de PNGs da Fase 01 (dimensões e metadado pHYs, se presente).
Não afirma que eixos, legendas ou cores estão corretos sem inspeção visual.
"""
from pathlib import Path
from struct import unpack
import csv

ROOT = Path.cwd()
BASE = ROOT / 'results' / 'plots'
OUT = ROOT / 'results' / 'visualization' / 'phase01_png_audit.tsv'

def png_info(path):
    with path.open('rb') as f:
        if f.read(8) != b'\x89PNG\r\n\x1a\n':
            raise RuntimeError(f'Not a PNG: {path}')
        width = height = None
        dpi = None
        while True:
            raw_len = f.read(4)
            if not raw_len:
                break
            length = unpack('>I', raw_len)[0]
            chunk = f.read(4)
            if chunk == b'IHDR':
                buf = f.read(length)
                width, height = unpack('>II', buf[:8])
            elif chunk == b'pHYs':
                buf = f.read(length)
                xppm, yppm, unit = unpack('>IIB', buf)
                dpi = round((xppm + yppm) / 2 * 0.0254, 2) if unit == 1 else None
            else:
                f.seek(length, 1)
            f.read(4) # CRC
            if chunk == b'IEND':
                break
        return width, height, dpi

missing = [str(BASE / disease / 'PCA.png') for disease in ('AD','HD','PD')
           if not (BASE / disease / 'PCA.png').is_file()]
if missing:
    raise SystemExit('PCA obrigatorio ausente: ' + ', '.join(missing))
files = sorted(BASE.rglob('*.png'))
if not files:
    raise SystemExit('Nenhum arquivo PNG em results/plots')
OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open('w', newline='', encoding='utf-8') as handle:
    writer = csv.writer(handle, delimiter='\t')
    writer.writerow(['path','width_px','height_px','png_dpi_metadata','dpi_close_to_300'])
    for f in files:
        w, h, dpi = png_info(f)
        writer.writerow([f.relative_to(ROOT), w, h, '' if dpi is None else dpi,
                         '' if dpi is None else abs(dpi-300) < 2])
print(f'Inventariadas {len(files)} figuras -> {OUT}')
print('AVISO: resolução nominal PNG, eixos e cores exigem revisão visual; PNG sem pHYs não prova DPI.')
