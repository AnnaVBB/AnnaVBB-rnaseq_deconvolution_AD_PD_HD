#!/usr/bin/env python3
"""Read-only inventory of published figure folders and candidate label review.
Writes TSVs to logs only; does not render, refit, delete or certify language/layout.
"""
import argparse
import csv
import re
import struct
from collections import Counter
from pathlib import Path

FOLDERS = [
    "results/phase01/core/figures",
    "results/phase01/GSE125583/figures",
    "results/phase01/ROSMAP/figures",
    "results/phase01/transdiagnostic_validation/plots",
    "results/reproduction_phase02/transcriptomic_integration/plots",
    "results/phase02/MuSiC/figures",
    "results/phase02/BisqueRNA/figures",
    "results/phase02/dtangle/figures",
    "results/phase02/method_comparison/figures",
    "results/phase02/adjusted_models/figures",
    "results/phase02/transdiagnostic_inference/figures",
    "results/phase02/bMIND_pilot/figures",
]

def png_info(path):
    w = h = dx = dy = None
    with path.open("rb") as f:
        if f.read(8) != b"\x89PNG\r\n\x1a\n":
            raise ValueError("Invalid PNG signature")
        while True:
            b = f.read(8)
            if len(b) != 8:
                raise ValueError("Truncated PNG before image data")
            n, tag = struct.unpack(">I4s", b)
            if tag in (b"IHDR", b"pHYs"):
                expected = 13 if tag == b"IHDR" else 9
                if n != expected:
                    raise ValueError("Invalid PNG header chunk")
                d = f.read(n)
                if len(d) != n:
                    raise ValueError("Truncated PNG header chunk")
                if tag == b"IHDR":
                    w, h = struct.unpack(">II", d[:8])
                else:
                    x, y, unit = struct.unpack(">IIB", d)
                    if unit == 1:
                        dx, dy = x * .0254, y * .0254
            elif tag in (b"IDAT", b"IEND"):
                break
            else:
                f.seek(n, 1)
            if len(f.read(4)) != 4:
                raise ValueError("Missing PNG chunk CRC")
    if not w or not h:
        raise ValueError("Invalid image dimensions")
    return w, h, dx, dy

def assess(path):
    pdf = path.with_suffix(".pdf")
    issues = []
    w = h = dx = dy = None
    try:
        w, h, dx, dy = png_info(path)
        # pHYs stores integer pixels/metre: allow only rounding around 600.
        if dx is None or dy is None or min(dx, dy) < 599.9:
            issues.append("LOW_OR_MISSING_DPI")
    except (OSError, ValueError, struct.error):
        issues.append("INVALID_PNG_HEADER")
    if not pdf.is_file() or pdf.stat().st_size <= 100:
        issues.append("MISSING_OR_EMPTY_PDF")
    else:
        with pdf.open("rb") as f:
            if f.read(5) != b"%PDF-":
                issues.append("INVALID_PDF_HEADER")
    return dict(folder="", png=str(path), pdf=str(pdf), width_px=w,
                height_px=h, dpi_x=round(dx, 3) if dx is not None else "",
                dpi_y=round(dy, 3) if dy is not None else "",
                export_status="REVIEW" if issues else "PASS",
                issues=";".join(issues),
                visual_review="PENDING")

def write_tsv(path, records, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(records)

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--output-dir", type=Path,
                   default=Path("logs/workflow/figure_review"))
    a = p.parse_args()
    out = a.output_dir
    results, folders, labels, low = [], [], [], []
    for folder in FOLDERS:
        base = Path(folder)
        pngs = sorted(base.rglob("*.png"))
        for png in pngs:
            row = assess(png)
            row["folder"] = folder
            results.append(row)
        folders.append(dict(folder=folder, exists=base.is_dir(),
                            png_count=len(pngs),
                            status="PRESENT" if pngs else "REVIEW_NO_PNG"))
    # Candidate literal labels, not proof of actual plotted text or correct accents.
    label_pat = re.compile(r"\b(?:title|subtitle|caption|x|y|fill|colour|color|shape|label|labels)\s*=\s*['\"]")
    low_pat = re.compile(r"\b(?:dpi|res)\s*=\s*([1-5]\d\d)\b")
    for f in sorted(Path("scripts").rglob("*.R")):
        for i, line in enumerate(f.read_text(encoding="utf-8").splitlines(), 1):
            if line.lstrip().startswith("#"):
                continue
            if label_pat.search(line):
                labels.append(dict(script=str(f), line=i, code=line.strip(), review="PENDING"))
            if low_pat.search(line):
                low.append(dict(script=str(f), line=i, code=line.strip()))
    write_tsv(out/"figure_exports.tsv", results,
              ["folder","png","pdf","width_px","height_px","dpi_x","dpi_y","export_status","issues","visual_review"])
    write_tsv(out/"figure_folders.tsv", folders, ["folder","exists","png_count","status"])
    write_tsv(out/"candidate_labels.tsv", labels, ["script","line","code","review"])
    write_tsv(out/"low_dpi_literals.tsv", low, ["script","line","code"])
    print("Figure exports:", len(results), dict(Counter(r["export_status"] for r in results)))
    print("Candidate literal labels:", len(labels))
    print("Explicit sub-600 DPI sites:", len(low))
    print("Inventory:", out)
    print("LIMIT: metadata/header checks only. Layout, language, actual PDF content, completeness and accuracy require review.")

if __name__ == "__main__":
    main()
