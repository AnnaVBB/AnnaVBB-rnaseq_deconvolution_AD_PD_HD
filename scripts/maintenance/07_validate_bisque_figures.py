#!/usr/bin/env python3
"""Validate every mandated Bisque PNG/PDF pair using Python stdlib only."""
import csv
import struct
import sys
from pathlib import Path

BASE = Path('results/phase02/BisqueRNA/figures')
MANIFEST = BASE / '07_figure_manifest.tsv'
AUDIT = BASE / '07_figure_audit.tsv'
DATASETS = ('ROSMAP', 'GSE125583', 'GSE64810', 'GSE68719')
SUFFIXES = ('boxplots', 'mean_composition', 'sd_by_celltype', 'zero_fraction')
EXPECTED = {f'07_{d}_{s}.png' for d in DATASETS for s in SUFFIXES}
EXPECTED |= {'07_all_zero_fraction.png', '07_all_variability.png'}


def png_meta(file):
    with file.open('rb') as f:
        if f.read(8) != b'\x89PNG\r\n\x1a\n':
            raise ValueError('bad PNG signature')
        dims = None
        dpi = None
        while True:
            head = f.read(8)
            if len(head) != 8:
                break
            size, typ = struct.unpack('>I4s', head)
            if size > 100_000_000:
                raise ValueError('unreasonable PNG chunk')
            content = f.read(size)
            f.read(4)  # CRC
            if typ == b'IHDR':
                dims = struct.unpack('>II', content[:8])
            elif typ == b'pHYs' and len(content) >= 9:
                x, y, unit = struct.unpack('>IIB', content[:9])
                if unit == 1:
                    dpi = (x * 0.0254, y * 0.0254)
            elif typ in (b'IDAT', b'IEND'):
                break
        if dims is None:
            raise ValueError('IHDR absent')
        return dims, dpi


def main():
    if not MANIFEST.is_file():
        sys.exit(f'MISSING: {MANIFEST}. Run R figure renderer first.')
    with MANIFEST.open(newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    filenames = [Path(r['file']).name for r in rows if r.get('status') == 'PASS' and r.get('section') == '07']
    if len(filenames) != len(set(filenames)) or set(filenames) != EXPECTED:
        sys.exit('FAIL: 18 mandatory Bisque figures do not match expected manifest')
    checks = []
    for r in rows:
        if r.get('status') == 'SKIP':
            checks.append(dict(file=r['file'], status='SKIP', width_px='', height_px='', dpi='', pdf='', note=r.get('note','')))
            continue
        p = Path(r['file'])
        # Disallow accidental relabeling into the historical output tree.
        if not p.is_relative_to(BASE):
            sys.exit(f'Unexpected figure path: {p}')
        pdf = p.with_suffix('.pdf')
        try:
            if not p.is_file() or p.stat().st_size < 1024:
                raise ValueError('PNG empty or missing')
            (width, height), dpis = png_meta(p)
            if dpis is None or min(dpis) < 590:
                raise ValueError('600-dpi metadata missing or below 590 dpi')
            if not pdf.is_file() or pdf.stat().st_size < 100:
                raise ValueError('PDF missing or empty')
            with pdf.open('rb') as f:
                if not f.read(5).startswith(b'%PDF-'):
                    raise ValueError('Invalid PDF signature')
            status, note = 'PASS', 'PNG dpi/size and PDF verified'
        except (ValueError, OSError) as e:
            width, height, dpis = '', '', None
            status, note = 'FAIL', str(e)
        checks.append(dict(file=str(p),status=status,width_px=width,
                           height_px=height,dpi='' if dpis is None else round(min(dpis),1),
                           pdf=str(pdf), note=note))
    with AUDIT.open('w',newline='') as f:
        w = csv.DictWriter(f, fieldnames=('file','status','width_px','height_px','dpi','pdf','note'),delimiter='\t')
        w.writeheader(); w.writerows(checks)
    passed = sum(r['status']=='PASS' for r in checks)
    failed = sum(r['status']=='FAIL' for r in checks)
    skipped = sum(r['status']=='SKIP' for r in checks)
    print(f'Bisque figures: {passed} PASS, {skipped} optional SKIP, {failed} FAIL')
    print(f'Artifact: {AUDIT}')
    if failed or passed < 18:
        sys.exit('FAIL: not all required Bisque figures verified')

if __name__ == '__main__':
    main()
