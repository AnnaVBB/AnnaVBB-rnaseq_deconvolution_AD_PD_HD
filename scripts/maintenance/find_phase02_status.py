#!/usr/bin/env python3
"""Localiza relatórios de status 00--04 da referência Mathys sem alterar arquivos.

Execute na raiz do repositório: python3 scripts/maintenance/find_phase02_status.py
"""
from pathlib import Path

names = {
    "00": "00_audit_status.tsv",
    "01": "01_prepare_metadata_status.tsv",
    "02": "02_harmonization_status.tsv",
    "03": "03_reference_build_status.tsv",
    "04": "04_marker_derivation_status.tsv",
}
roots = [Path("results"), Path("data/reference/mathys2019")]
print("Localização de status 00--04 (somente leitura)")
for stage, filename in names.items():
    matches = []
    for root in roots:
        if root.is_dir():
            matches.extend(p for p in root.rglob(filename) if p.is_file())
    matches = sorted(set(matches), key=str)
    print(f"\nEtapa {stage}: {filename}")
    if not matches:
        print("  AUSENTE nas pastas results/ e data/reference/mathys2019/")
    else:
        for p in matches:
            print(f"  {p} ({p.stat().st_size} bytes)")
print("\nEste programa não cria, migra ou valida biologicamente os arquivos.")
