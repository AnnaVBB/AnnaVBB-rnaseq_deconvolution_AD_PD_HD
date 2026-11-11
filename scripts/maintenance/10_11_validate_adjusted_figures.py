#!/usr/bin/env python3
"""Check 600 dpi PNG and matching PDF vector exports with standard library."""
from pathlib import Path
import csv,struct,sys
FIG = Path('results/phase02/adjusted_models/figures')
manifest=FIG/'10_11_figure_manifest.tsv'
if not manifest.is_file(): raise SystemExit('Missing figure manifest: '+str(manifest))
with manifest.open(newline='',encoding='utf-8-sig') as f:
    items=list(csv.DictReader(f,delimiter='\t'))
if len(items)!=9: raise SystemExit(f'Expected 9 figures; found {len(items)}')
if len(set(x['figure'] for x in items))!=len(items): raise SystemExit('Duplicate figure names')

def inspect_png(path):
    with path.open('rb') as f:
        content=f.read(10000)
    if not content.startswith(b'\x89PNG\r\n\x1a\n'): raise ValueError('Invalid PNG')
    w,h=struct.unpack('>II',content[16:24])
    ix=content.find(b'pHYs')
    if ix<0 or ix+13>len(content): raise ValueError('Missing PNG pHYs DPI metadata')
    x,y,unit=struct.unpack('>IIB',content[ix+4:ix+13])
    if unit!=1 or x!=y: raise ValueError('Inconsistent DPI units')
    return w,h,round(x*0.0254,1)

seen=[];fails=0
for row in items:
    png=Path(row['png']);pdf=Path(row['pdf']);status='PASS';reason=''
    try:
        if not png.is_file() or not pdf.is_file() or min(png.stat().st_size,pdf.stat().st_size)<=100:
            raise ValueError('Missing/empty PNG or PDF')
        w,h,dpi=inspect_png(png)
        if w<2500 or h<1800 or not (599.8<=dpi<=600.2):
            raise ValueError(f'Unexpected resolution {w}x{h} {dpi}dpi')
        with pdf.open('rb') as f: head=f.read(8)
        if not head.startswith(b'%PDF-'): raise ValueError('Invalid PDF signature')
    except Exception as e:
        w=h=0;dpi=0.0;status='FAIL';reason=str(e);fails+=1
    seen.append({'figure':row['figure'],'png':str(png),'pdf':str(pdf),
                'width':w,'height':h,'dpi':dpi,'status':status,'reason':reason})
    print(status,row['figure'],w,h,dpi,reason)
output=FIG/'10_11_figure_audit.tsv'
with output.open('w',newline='',encoding='utf-8') as f:
    writer=csv.DictWriter(f,fieldnames=seen[0].keys(),delimiter='\t');writer.writeheader();writer.writerows(seen)
print(f'Figure audit: {len(seen)-fails}/{len(seen)} PASS -> {output}')
if fails:sys.exit(1)
