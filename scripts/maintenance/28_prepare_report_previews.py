#!/usr/bin/env python3
"""Cria cópias reduzidas, somente para HTML, dos PNGs oficiais.
Os arquivos oficiais permanecem intocados. Requer Pillow.
"""
from pathlib import Path
import csv
import hashlib
import sys

try:
    from PIL import Image
except ImportError:
    sys.exit("Pillow indisponível. Ative o PYTHONPATH do cache de revisão de figuras.")
root=Path.cwd()
dest=root/"logs/reports/previews"
dest.mkdir(parents=True,exist_ok=True)
folders = [
    "results/phase01/core/figures",
    "results/phase01/GSE125583/figures",
    "results/phase01/ROSMAP/figures",
    "results/reproduction_phase02/transcriptomic_integration/plots",
    *[f"results/phase02/{d}/figures" for d in
      ("MuSiC","BisqueRNA","dtangle","method_comparison","adjusted_models",
       "transdiagnostic_inference","bMIND_pilot")],
]
paths = sorted({p for d in folders for p in (root/d).rglob("*.png") if p.is_file()})
if not paths:
    sys.exit("Nenhuma figura encontrada.")
def md5(path):
    h=hashlib.md5()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""): h.update(b)
    return h.hexdigest()
rows=[]
for i,p in enumerate(paths,1):
    rel=p.relative_to(root)
    q=dest/rel
    q.parent.mkdir(parents=True,exist_ok=True)
    digest=md5(p)
    with Image.open(p) as im:
        w,h=im.size
        im.thumbnail((2400,2400),Image.Resampling.LANCZOS)
        # Preservar fundo branco e legibilidade do gráfico.
        if im.mode=="RGBA":
            background=Image.new("RGB",im.size,"white")
            background.paste(im,mask=im.getchannel("A"))
            im=background
        elif im.mode not in ("RGB","L"):
            im=im.convert("RGB")
        temp=q.with_suffix(".tmp.png")
        im.save(temp,format="PNG",optimize=True)
        dims=im.size
        temp.replace(q)
    if md5(p)!=digest:
        sys.exit(f"Fonte alterada durante a operação: {rel}")
    rows.append(dict(source=str(rel),source_md5=digest,preview=str(q.relative_to(root)),
                     source_width=w,source_height=h,preview_width=dims[0],preview_height=dims[1]))
    if i%20==0 or i==len(paths):
        print(f"Prévia {i}/{len(paths)}",flush=True)
with (dest/"manifest.tsv").open("w",encoding="utf-8",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t");w.writeheader();w.writerows(rows)
print(f"PASS: {len(rows)} prévias HTML; integridade MD5 das fontes preservada.")
