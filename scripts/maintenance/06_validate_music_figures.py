#!/usr/bin/env python3
"""Validate paired PNG/PDF generated in results/phase02/MuSiC/figures.
No data or figures are modified. PNG pHYs stores nominal DPI, not typographic legibility.
"""
from pathlib import Path
import struct, csv, sys
root=Path('results/phase02/MuSiC/figures')
if not root.is_dir():
    raise SystemExit(f'MISSING: {root} — execute os scripts de visualizacao antes.')
rows=[]
for png in sorted(root.rglob('*.png')):
    pdf=png.with_suffix('.pdf')
    with png.open('rb') as fh:
        data=fh.read(512)
    dims=(None,None)
    dpi=None
    if data.startswith(b'\x89PNG\r\n\x1a\n'):
        dims=struct.unpack('>II',data[16:24])
        offset=8
        while offset+12 <= len(data):
            n=struct.unpack('>I',data[offset:offset+4])[0]
            tag=data[offset+4:offset+8]
            if tag==b'pHYs' and n>=9:
                x,y,unit=struct.unpack('>IIB',data[offset+8:offset+17])
                if unit==1: dpi=round((x+y)/2*0.0254,1)
                break
            offset+=12+n
    good_pdf=pdf.is_file() and pdf.stat().st_size>100 and pdf.read_bytes()[:5]==b'%PDF-'
    status=('PASS' if good_pdf and dpi is not None and dpi>=590 and
            dims[0]>1200 and dims[1]>800 else 'REVIEW')
    rows.append(dict(png=str(png),pdf=str(pdf),width=dims[0],height=dims[1],dpi=dpi,
                     pdf_valid=good_pdf,status=status))
if not rows: raise SystemExit('Nenhum PNG na pasta nova; execute 06b e/ou o renderizador das auditorias.')
output=root/'06_figure_audit.tsv'
with output.open('w',newline='',encoding='utf8') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t')
    w.writeheader();w.writerows(rows)
for r in rows:
    print(f"{r['status']:6} {r['width']}x{r['height']} {r['dpi']} dpi PDF={r['pdf_valid']} {r['png']}")
print('AUDITORIA:', output, '|',sum(x['status']=='PASS' for x in rows),'/',len(rows),'PASS')
if any(r['status']!='PASS' for r in rows): sys.exit(2)
