#!/usr/bin/env python3
"""Inventário de dependências dos Rmd. Somente caminhos, tamanhos e cabeçalhos.
Não lê registros individuais, não altera dados ou resultados científicos.
"""
from pathlib import Path
from collections import Counter
import csv
import re
import sys

root = Path.cwd()
reports = root / "scripts/reports"
names = ("01_phase01_complete.Rmd", "02_ad_cohort_evaluation.Rmd", "03_cellular_deconvolution.Rmd")
out = root / "logs/reports/report_input_inventory.tsv"
out.parent.mkdir(parents=True, exist_ok=True)
rows = []
for name in names:
    f = reports / name
    if not f.is_file():
        sys.exit(f"Rmd ausente: {f}")
    text = f.read_text(encoding="utf-8")
    chunks = "\n".join(re.findall(r"^```\{r[^\n]*\n(.*?)^```\s*$", text, re.M | re.S))
    required = set(re.findall(r"['\"]((?:results|data)/[^'\"]+?\.tsv)['\"]",
                             "\n".join(re.findall(r"rpt_required\(c\((.*?)\)\)", chunks, re.S))))
    refs = sorted(set(re.findall(r"['\"]((?:results|data)/[^'\"]+?\.tsv)['\"]", chunks)))
    for rel in refs:
        path = root / rel
        status = "PASS" if path.is_file() and path.stat().st_size > 0 else "MISSING"
        header = ""
        if status == "PASS":
            with path.open(encoding="utf-8-sig", errors="replace") as handle:
                header = handle.readline(16384).rstrip("\r\n").replace("\t", " | ")
        rows.append(dict(report=name, kind="required_tsv" if rel in required else "tsv",
                         path=rel, status=status, bytes=path.stat().st_size if status=="PASS" else 0,
                         header=header, figures=""))
    galleries = sorted(set(re.findall(r"rpt_gallery\(['\"]((?:results|data)/[^'\"]+)['\"]", chunks)))
    for rel in galleries:
        path = root / rel
        files = sorted(p for p in path.rglob("*.png") if p.is_file() and p.stat().st_size>0) if path.is_dir() else []
        rows.append(dict(report=name, kind="gallery", path=rel, status="PASS" if files else "MISSING",
                         bytes=sum(p.stat().st_size for p in files), header="", figures=len(files)))
with out.open("w", encoding="utf-8", newline="") as handle:
    w = csv.DictWriter(handle, fieldnames=("report","kind","path","status","bytes","header","figures"),delimiter="\t")
    w.writeheader()
    w.writerows(rows)
print("Inventário:", out.relative_to(root), dict(Counter(r["status"] for r in rows)))
for r in rows:
    if r["status"]!="PASS":
        print("MISSING",r["report"],r["kind"],r["path"])
print("LIMIT: valida existência e cabeçalhos, sem inspeção dos registros.")
sys.exit(1 if any(r["status"]!="PASS" for r in rows) else 0)
