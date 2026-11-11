#!/usr/bin/env python3
"""Copy historical Mathys *reports* into phase02 result path, without deletion.

Default: preview only. Run from repo root.
    python3 scripts/maintenance/migrate_phase02_reference_reports.py
    python3 scripts/maintenance/migrate_phase02_reference_reports.py --copy

Only copies reports/status under results/deconvolution/mathys2019;
scientific objects under data/reference are NEVER moved or copied here.
"""
import argparse
import hashlib
import shutil
import sys
from pathlib import Path

SOURCE=Path('results/deconvolution/mathys2019')
TARGET=Path('results/phase02/mathys2019')

def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):
            h.update(block)
    return h.digest()

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--copy',action='store_true',help='Copiar sem sobrescrever; por padrão apenas simular')
args=parser.parse_args()
if not SOURCE.is_dir():
    print('Nenhuma pasta antiga encontrada:',SOURCE)
    print('Rode 00–04 normalmente se os status novos e os objetos estiverem ausentes.')
    sys.exit(0)
files=sorted(p for p in SOURCE.rglob('*') if p.is_file())
if not files:
    print('Diretório histórico vazio:',SOURCE); sys.exit(0)
print('Origem:',SOURCE,'Destino:',TARGET,'Arquivos:',len(files))
conflicts=[]
for p in files:
    dest=TARGET / p.relative_to(SOURCE)
    if dest.exists():
        if not dest.is_file() or digest(p)!=digest(dest):
            print('CONFLITO (não sobrescrever):',dest)
            conflicts.append(dest)
        else:
            print('IDÊNTICO:',dest)
    else:
        print(('COPIAR:' if args.copy else 'PREVISÃO:'),p,'->',dest)
if conflicts:
    sys.exit('Abortado: destino já possui arquivos diferentes. Nenhuma cópia efetuada.')
if args.copy:
    n=0
    for p in files:
        dest=TARGET / p.relative_to(SOURCE)
        if not dest.exists():
            dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(p,dest)
            n+=1
    print(f'Concluído: {n} arquivos copiados; originais preservados.')
else:
    print('Simulação concluída. Para copiar, use --copy.')
