#!/usr/bin/env python3
"""Preview/apply English filenames for 13, 13b, 14; update exact source-code references."""
from pathlib import Path
from datetime import datetime
import argparse,tarfile
p=argparse.ArgumentParser();p.add_argument('--apply',action='store_true');a=p.parse_args()
base=Path('scripts/phase02_deconvolution')
mapping={
 '13_descriptive_transdiagnostic_integration.R':'13_descriptive_transdiagnostic_integration.R',
 '13b_adjusted_transdiagnostic_integration.R':'13b_adjusted_transdiagnostic_integration.R',
 '14_shared_control_aware_inference.R':'14_shared_control_aware_inference.R'
}
for old,new in mapping.items():print(f'{old} -> {new}')
files=[]
for root in [Path('scripts'),Path('workflow'),Path('docs')]:
 if root.exists():
  files.extend(p for p in root.rglob('*') if p.is_file() and p.suffix.lower() in {'.r','.rmd','.py','.smk','.md','.txt','.yaml','.yml'} and not p.name.endswith('.bak'))
touched=[]
for f in files:
 try: text=f.read_text(encoding='utf-8')
 except UnicodeDecodeError:continue
 if any(o in text for o in mapping):touched.append(f)
print('Text references:',*[str(x) for x in touched],sep='\n - ')
if not a.apply:print('PREVIEW ONLY: no files changed; use --apply');raise SystemExit(0)
for o,n in mapping.items():
 src=base/o;dst=base/n
 if dst.exists() and src.exists():raise SystemExit('Both old and new filenames exist, refusing overwrite: '+str(dst))
 if not src.is_file() and not dst.is_file():raise SystemExit('Missing both variants: '+o)
Path('backups').mkdir(exist_ok=True)
back=Path('backups')/f'phase02_13_14_before_rename_{datetime.now():%Y%m%d_%H%M%S}.tar.gz'
with tarfile.open(back,'w:gz') as z:
 for old in mapping:
  f=base/old
  if f.is_file():z.add(f,arcname=str(f))
 for f in touched:z.add(f,arcname=str(f))
for old,new in mapping.items():
 src=base/old
 if src.is_file():src.rename(base/new)
# Includes the recently renamed R script itself; corrects 14 input-manifest path too.
for f in files:
 fnew=base/mapping[f.name] if f.parent==base and f.name in mapping else f
 if not fnew.is_file():continue
 try:text=fnew.read_text(encoding='utf-8')
 except UnicodeDecodeError:continue
 revised=text
 for old,new in mapping.items():revised=revised.replace(old,new)
 if revised!=text:fnew.write_text(revised,encoding='utf-8')
print('PASS: 13, 13b, 14 renamed and exact textual references updated. Backup:',back)
