#!/usr/bin/env python3
"""Validate 10 figure pairs: standard-library PNG metadata and PDF presence."""
from pathlib import Path
import csv,struct,sys
manifest=Path('results/phase02/transdiagnostic_inference/figures/13_14_figure_manifest.tsv')
output=manifest.with_name('13_14_figure_audit.tsv')
if not manifest.is_file():raise SystemExit('Missing '+str(manifest))
with manifest.open(newline='',encoding='utf-8-sig') as f: records=list(csv.DictReader(f,delimiter='\t'))
if len(records)!=10 or len({r['figure'] for r in records})!=10:raise SystemExit('Expected 10 distinct figures')
def png_meta(path):
    with open(path,'rb') as f:
        if f.read(8)!=b'\x89PNG\r\n\x1a\n':return (0,0,0.0)
        f.read(4); assert f.read(4)==b'IHDR'; head=f.read(8);w,h=struct.unpack('>II',head)
        f.seek(8)
        dpi=0.0
        while True:
            n=f.read(4)
            if len(n)!=4:break
            size=struct.unpack('>I',n)[0];tag=f.read(4)
            if tag==b'pHYs':
                payload=f.read(size)
                if len(payload)>=9 and payload[8]==1:
                    ppm=struct.unpack('>I',payload[:4])[0];dpi=ppm*0.0254
                break
            if tag==b'IDAT':break
            f.seek(size+4,1)
    return (w,h,dpi)
audit=[]
for r in records:
    png=Path(r['png']);pdf=Path(r['pdf']); status='PASS'
    if not png.is_file() or not pdf.is_file() or png.stat().st_size<100 or pdf.stat().st_size<100:
        status='FAIL';w=h=0;dpi=0
    else:
        try:w,h,dpi=png_meta(png)
        except Exception:w=h=0;dpi=0.0
        if min(w,h)<2500 or abs(dpi-600)>1.0:status='FAIL'
        with pdf.open('rb') as f:
            if not f.read(5).startswith(b'%PDF-'):status='FAIL'
    audit.append((r['figure'],str(png),str(pdf),w,h,f'{dpi:.1f}',status))
    print(f'{status} | {r["figure"]} | {w}x{h} | {dpi:.1f} dpi | PDF={pdf.is_file()}')
with output.open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(('figure','png','pdf','width','height','dpi','status'));w.writerows(audit)
print('Artifact:',output)
print('Figure audit:',sum(x[-1]=='PASS' for x in audit),'/',len(audit),'PASS')
if any(x[-1]!='PASS' for x in audit):sys.exit(1)
