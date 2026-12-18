#!/usr/bin/env python3
"""Read-only review of existing plots. Run from the repository root."""
import argparse
import csv
import html
import os
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--inventory', default='logs/workflow/figure_review/figure_exports.tsv')
parser.add_argument('--previews', action='store_true', help='Also make a portable ZIP of WebP previews (requires Pillow).')
args = parser.parse_args()
root = Path.cwd().resolve()
review = root / 'logs/workflow/figure_review'
review.mkdir(parents=True, exist_ok=True)
with open(args.inventory, encoding='utf-8-sig', newline='') as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
assert rows, 'Inventário vazio.'
assert len({r['png'] for r in rows}) == len(rows), 'PNG duplicado no inventário.'
for r in rows:
    for k in ('png', 'pdf'):
        p = (root / r[k]).resolve()
        if not p.is_relative_to(root) or not p.is_file():
            raise SystemExit(f'Arquivo ausente ou fora do repositório: {r[k]}')

def escape(x):
    return html.escape(str(x), quote=True)

parts = ['<!doctype html><html lang="pt-BR"><meta charset="utf-8"><title>Revisão visual das figuras</title>',
         '<style>body{font:16px system-ui,sans-serif;margin:2rem;background:#f5f6f7;color:#17202a} article{background:white;padding:1.25rem;margin:1rem 0;border:1px solid #ddd} img{display:block;width:100%;max-width:1200px;height:auto;margin:auto} small{overflow-wrap:anywhere} h2{margin-top:2rem} a{color:#174a82}</style>',
         f'<h1>Revisão visual de {len(rows)} figuras</h1><p>Confira português, acentos, cortes, sobreposição, legibilidade e consistência. O PNG original e o PDF estão disponíveis nos links. Esta página não altera os arquivos científicos nem comprova aprovação visual.</p>']
last = None
for i,r in enumerate(rows,1):
    if r['folder'] != last:
        last = r['folder']
        parts.append(f'<h2>{escape(last)}</h2>')
    png = escape(os.path.relpath(root/r['png'],review))
    pdf = escape(os.path.relpath(root/r['pdf'],review))
    parts.append(f'<article><h3>{i:03d} — {escape(Path(r["png"]).name)}</h3><small>{escape(r["png"])}</small><p><a href="{png}">PNG original</a> · <a href="{pdf}">PDF original</a></p><img loading="lazy" src="{png}" alt="{escape(r["png"])}"></article>')
parts.append('</html>')
gallery = review/'galeria_visual.html'
gallery.write_text('\n'.join(parts),encoding='utf-8')
print('PASS: galeria local criada:',gallery.relative_to(root))
# A separate review sheet is initialized once, without losing manually recorded decisions.
checklist = review/'visual_checklist.tsv'
if not checklist.exists():
    with checklist.open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['id','png','language','layout','visual_status','notes'])
        for i,r in enumerate(rows,1): w.writerow([f'{i:03d}',r['png'],'PENDENTE','PENDENTE','PENDENTE',''])
print('Checklist:', checklist.relative_to(root))
if args.previews:
    try:
        from PIL import Image
        import io
    except ImportError:
        raise SystemExit('Galeria criada. Pré-visualizações opcionais requerem Pillow; nenhum pacote instalado.')
    dest = review/'figure_previews.zip'
    # Only downscaled existing images and a path index; no matrices, source data or PDFs.
    with ZipFile(dest,'w',ZIP_DEFLATED) as z:
        for i,r in enumerate(rows,1):
            with Image.open(root/r['png']) as im:
                im.thumbnail((2000,2000),Image.Resampling.LANCZOS)
                if im.mode!='RGB':
                    rgb=Image.new('RGB',im.size,'white')
                    rgba=im.convert('RGBA');rgb.paste(rgba,mask=rgba.getchannel('A'));im=rgb
                buff=io.BytesIO();im.save(buff,format='WEBP',quality=90)
                z.writestr(f'{i:03d}_{Path(r["png"]).stem}.webp',buff.getvalue())
        z.write(checklist,'visual_checklist.tsv')
    with ZipFile(dest) as z: assert z.testzip() is None
    print('PASS: prévias compactadas:',dest.relative_to(root))
    print('Revise as imagens antes de compartilhá-las. Elas podem conter rótulos amostrais.')
