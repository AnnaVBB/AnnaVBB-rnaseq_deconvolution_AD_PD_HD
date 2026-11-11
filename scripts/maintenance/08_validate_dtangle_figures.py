#!/usr/bin/env python3
"""Audit dtangle PNG resolution and matching vector PDFs, without extra dependencies."""
from __future__ import annotations

import csv
import math
import pathlib
import struct
import sys

ROOT = pathlib.Path('results/phase02/dtangle/figures')
MANIFEST = ROOT / '08_figure_manifest.tsv'
AUDIT = ROOT / '08_figure_audit.tsv'
PNG_MAGIC = b'\x89PNG\r\n\x1a\n'


def png_info(path: pathlib.Path) -> tuple[int, int, float | None]:
    with path.open('rb') as f:
        if f.read(8) != PNG_MAGIC:
            raise ValueError('PNG header invalid')
        width = height = None
        dpi = None
        while True:
            chunk_head = f.read(8)
            if len(chunk_head) < 8:
                break
            length, tag = struct.unpack('>I4s', chunk_head)
            if length > 100_000_000:
                raise ValueError('Invalid PNG chunk size')
            if tag == b'IHDR':
                payload = f.read(length)
                width, height = struct.unpack('>II', payload[:8])
            elif tag == b'pHYs':
                payload = f.read(length)
                ppm_x, ppm_y, unit = struct.unpack('>IIB', payload[:9])
                if unit == 1 and ppm_x and ppm_y:
                    dpi = min(ppm_x, ppm_y) * 0.0254
            elif tag == b'IDAT':
                break
            else:
                f.seek(length, 1)
            f.seek(4, 1)  # CRC
            if tag == b'IEND':
                break
        if width is None or height is None:
            raise ValueError('Missing IHDR')
        return width, height, dpi


def main() -> int:
    if not MANIFEST.is_file():
        raise SystemExit(f'Missing dtangle render manifest: {MANIFEST}')
    with MANIFEST.open(newline='', encoding='utf-8-sig') as f:
        records = list(csv.DictReader(f, delimiter='\t'))
    passed = [x for x in records if x.get('status') == 'PASS']
    optional = [x for x in records if x.get('status') == 'SKIP']
    if len([x for x in passed if x.get('stage') in {'08e', '08g'}]) < 19:
        raise SystemExit('Fewer than 19 mandatory 08e/08g figures')
    if not passed:
        raise SystemExit('No completed figures in manifest')
    results = []
    for rec in passed:
        png = pathlib.Path(rec['plot'])
        pdf = png.with_suffix('.pdf')
        details = dict(stage=rec.get('stage', ''), png=str(png), pdf=str(pdf))
        try:
            if not png.is_file() or png.stat().st_size < 1000:
                raise ValueError('PNG missing/too small')
            w, h, dpi = png_info(png)
            if min(w, h) < 2400:
                raise ValueError('Image dimensions too small')
            if dpi is None or not math.isclose(dpi, 600, abs_tol=1.1):
                raise ValueError(f'Expected nominal 600 dpi, received {dpi}')
            if not pdf.is_file() or pdf.stat().st_size < 1000:
                raise ValueError('Vector PDF missing/too small')
            with pdf.open('rb') as f:
                if not f.read(8).startswith(b'%PDF-'):
                    raise ValueError('PDF signature invalid')
            details.update(width_px=w, height_px=h, dpi=round(dpi, 2), status='PASS', detail='')
        except (OSError, ValueError, struct.error) as exc:
            details.update(width_px='', height_px='', dpi='', status='FAIL', detail=str(exc))
        results.append(details)
    if len(set(x['png'] for x in results)) != len(results):
        raise SystemExit('Duplicate PNG paths in manifest')
    AUDIT.parent.mkdir(parents=True, exist_ok=True)
    with AUDIT.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=['stage', 'png', 'pdf', 'width_px',
                         'height_px', 'dpi', 'status', 'detail'], delimiter='\t')
        writer.writeheader()
        writer.writerows(results)
    failed = [x for x in results if x['status'] != 'PASS']
    print(f'dtangle figures: {len(results)-len(failed)} PASS, '
          f'{len(optional)} optional SKIP, {len(failed)} FAIL')
    print(f'Artifact: {AUDIT}')
    for record in failed[:10]:
        print('FAIL', record['png'], record['detail'], file=sys.stderr)
    return 1 if failed else 0


if __name__ == '__main__':
    raise SystemExit(main())
