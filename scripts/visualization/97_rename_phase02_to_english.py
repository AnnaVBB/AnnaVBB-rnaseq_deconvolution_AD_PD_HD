#!/usr/bin/env python3
"""Migra nomes dos scripts da Fase 02 para inglês após aprovação.
Uso: python3 scripts/visualization/97_rename_phase02_to_english.py [--apply]
Sem --apply: verifica todos os nomes sem alterar o repositório.
Com --apply: renomeia arquivos e atualiza referências textuais em scripts e documentação.
Execute num commit limpo e revise git diff antes de prosseguir.
"""
import argparse
from pathlib import Path
import csv
import subprocess
import sys

PARSER = argparse.ArgumentParser()
PARSER.add_argument('--apply', action='store_true')
args = PARSER.parse_args()
root = Path.cwd()
phase02 = root / 'scripts' / 'phase02_deconvolution'
map_path = root / 'docs' / 'phase02_rename_map.tsv'
if not phase02.is_dir() or not map_path.is_file():
    raise SystemExit('Execute na raiz do repositorio; faltam scripts/phase02_deconvolution ou docs/phase02_rename_map.tsv')
with map_path.open(encoding='utf-8', newline='') as f:
    rename = {row['old_filename']: row['new_filename'] for row in csv.DictReader(f, delimiter='\t')}
if len(set(rename.values())) != len(rename):
    raise SystemExit('Mapa tem nomes de destino duplicados.')
missing = [f for f in rename if not (phase02 / f).is_file()]
if missing:
    raise SystemExit('Arquivos de origem ausentes: '+', '.join(missing))
conflicts = [f for old,f in rename.items() if old != f and (phase02 / f).exists()]
if conflicts:
    raise SystemExit('Arquivos de destino já existem: '+', '.join(conflicts))
print(f'Validados {len(rename)} scripts da Fase 02.')
for a,b in rename.items():
    if a!=b: print(a,'->',b)
if not args.apply:
    print('\nDRY RUN: nenhum arquivo alterado. Depois da validação da Fase 01, execute --apply.')
    sys.exit(0)

# Antes de renomear, localizar referências nos scripts e documentação.
exts={'.R','.Rmd','.md','.txt','.yaml','.yml','.py','.smk'}
texts=[]
for folder in ('scripts','workflow','docs'):
    base=root/folder
    if not base.exists(): continue
    for p in base.rglob('*'):
        if p.is_file() and p.suffix in exts and p.name != Path(__file__).name:
            try:
                txt=p.read_text(encoding='utf-8')
            except UnicodeDecodeError:
                continue
            new=txt
            for old,newname in rename.items():
                new=new.replace(old,newname)
            if new!=txt: texts.append((p,new))
# Incluir também arquivos de documentação e orquestração na raiz.
for p in [root/'Snakefile',root/'README.md',root/'config.yaml',root/'config.yml']:
    if p.is_file():
        try: txt = p.read_text(encoding='utf-8')
        except UnicodeDecodeError: continue
        new = txt
        for old,newname in rename.items(): new = new.replace(old,newname)
        if new != txt: texts.append((p,new))
# git mv preserva historico quando disponível
inside_git = subprocess.run(['git','rev-parse','--is-inside-work-tree'],
                            cwd=root,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL).returncode==0
for old,new in rename.items():
    if old == new: continue
    a,b=phase02/old,phase02/new
    tracked = inside_git and subprocess.run(
        ['git','ls-files','--error-unmatch',str(a.relative_to(root))],
        cwd=root,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL
    ).returncode == 0
    if tracked:
        subprocess.run(['git','mv','--',str(a.relative_to(root)),str(b.relative_to(root))],cwd=root,check=True)
    else:
        a.rename(b)
for oldpath,newtxt in texts:
    # atualizar o arquivo sob seu novo caminho, se ele próprio foi renomeado
    actual = phase02/rename[oldpath.name] if oldpath.parent==phase02 and oldpath.name in rename else oldpath
    actual.write_text(newtxt,encoding='utf-8')
print(f'MIGRAÇÃO CONCLUÍDA: {len(rename)} scripts auditados, {len(texts)} textos atualizados.')
print('Revisar git diff, buscar nomes antigos e executar testes de sintaxe e dependência.')
