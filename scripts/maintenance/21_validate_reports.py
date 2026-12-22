#!/usr/bin/env python3
"""Audita os HTMLs produzidos sem executar análises científicas."""
from pathlib import Path
from html.parser import HTMLParser
from collections import Counter
import argparse
import csv
import sys

parser=argparse.ArgumentParser()
parser.add_argument("--directory",default="results/reports")
args=parser.parse_args()
base=Path(args.directory)
base.mkdir(parents=True,exist_ok=True)
reports={
 "phase01":"01_phase01_complete.html",
 "ad_cohort":"02_ad_cohort_evaluation.html",
 "phase02":"03_cellular_deconvolution.html",
}
class Images(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.n=0
        self.embedded=0
    def handle_starttag(self,tag,attrs):
        if tag=="img":
            self.n+=1
            self.embedded+=dict(attrs).get("src","").startswith("data:image/")
rows=[]
for report,name in reports.items():
    p=base/name
    row=dict(report=report,path=str(p),bytes=0,images=0,embedded_images=0,
             missing_data_notices=0,empty_gallery_notices=0,missing_column_notices=0,status="FAIL_MISSING")
    if p.is_file():
        row["bytes"]=p.stat().st_size
        try:
            body=p.read_text(encoding="utf-8",errors="strict")
            parsed=Images()
            parsed.feed(body)
            row.update(images=parsed.n,embedded_images=parsed.embedded,
                       missing_data_notices=body.count("Dados não disponíveis nesta execução."),
                       empty_gallery_notices=body.count("Não foram encontrados PNGs na seleção"),
                       missing_column_notices=body.count("Colunas solicitadas não disponíveis:"))
            valid=row["bytes"]>10_000 and "<html" in body.lower() and parsed.n>0 and parsed.n==parsed.embedded
            warnings=any(row[k] for k in ("missing_data_notices","empty_gallery_notices","missing_column_notices"))
            row["status"]="FAIL_HTML" if not valid else "PASS_WITH_WARNINGS" if warnings else "PASS"
        except (OSError,UnicodeError,ValueError) as e:
            print(f"Erro de leitura: {report}: {e}",file=sys.stderr)
            row["status"]="FAIL_HTML"
    rows.append(row)
    print(row["status"],report,row["bytes"],"bytes;",row["images"],"imagens;",
          row["missing_data_notices"],"avisos de dados;",row["empty_gallery_notices"],
          "seleções vazias;",row["missing_column_notices"],"avisos de colunas")
out=base/"21_reports_audit.tsv"
with out.open("w",encoding="utf-8",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t");w.writeheader();w.writerows(rows)
print("Auditoria:",out,dict(Counter(r["status"] for r in rows)))
print("LIMIT: integridade HTML, imagens incorporadas e avisos. Revisão visual, científica e de privacidade ainda necessária.")
sys.exit(1 if any(r["status"].startswith("FAIL") for r in rows) else 0)
