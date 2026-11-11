#!/usr/bin/env python3
"""Check actual PNG dimensions/DPI and matching PDFs using Python stdlib only."""
import csv, struct
from pathlib import Path
root=Path('results/phase02/bMIND_pilot/figures')
manifest=root/'12_figure_manifest.tsv'
if not manifest.exists():raise SystemExit('Missing figure manifest: '+str(manifest))
with manifest.open(encoding='utf-8') as f:rows=list(csv.DictReader(f,delimiter='\t'))
if not rows:raise SystemExit('Empty figure manifest')
audit=[];bad=0
for r in rows:
    result={'stage':r['stage'],'figure':r['figure'],'status':r['status'],'png':r['png'],'pdf':r['pdf'],
            'width':'','height':'','dpi':'','reason':r['reason']}
    if r['status']=='SKIP':
        audit.append(result);continue
    if r['status']!='GENERATED':
        result['status']='FAIL';bad+=1;audit.append(result);continue
    p=Path(r['png']); q=Path(r['pdf'])
    try:
        blob=p.read_bytes(); pdf=q.read_bytes()
        if not blob.startswith(b'\x89PNG\r\n\x1a\n') or not pdf.startswith(b'%PDF-'):
            raise ValueError('Invalid file header')
        w,h=struct.unpack('>II',blob[16:24]); res=None; off=8
        while off+12<=len(blob):
            n=struct.unpack('>I',blob[off:off+4])[0];typ=blob[off+4:off+8]
            if typ==b'pHYs' and n>=9:
                x,y,unit=struct.unpack('>IIB',blob[off+8:off+17])
                if unit==1:res=x*.0254
                break
            off+=12+n
        if w<2400 or h<1800 or res is None or abs(res-600)>5 or q.stat().st_size<100:
            raise ValueError('Insufficient size/DPI or PDF size')
        result.update(width=w,height=h,dpi=round(res,1),status='PASS')
    except (OSError,ValueError,struct.error) as e:
        result.update(status='FAIL',reason=str(e));bad+=1
    audit.append(result)
root.mkdir(parents=True,exist_ok=True)
p=root/'12_figure_audit.tsv'
with p.open('w',newline='',encoding='utf-8') as f:
    keys=['stage','figure','png','pdf','width','height','dpi','status','reason'];w=csv.DictWriter(f,fieldnames=keys,delimiter='\t');w.writeheader();w.writerows(audit)
print('bMIND figure audit:',sum(r['status']=='PASS' for r in audit),'PASS,',sum(r['status']=='SKIP' for r in audit),'SKIP,',bad,'FAIL')
print('Report:',p)
if bad:raise SystemExit(1)
