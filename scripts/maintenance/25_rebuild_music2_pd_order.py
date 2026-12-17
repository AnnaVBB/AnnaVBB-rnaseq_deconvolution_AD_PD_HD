#!/usr/bin/env python3
"""Rebuild the private MuSiC2 PD order from public GEO accessions and the audited map.
Run from repository root; never print sample identifiers.
"""
import argparse
import csv
import io
import os
import re
import tempfile
from collections import Counter
from pathlib import Path

PUBLIC = Path("workflow/manifests/music2_GSE68719_GEO_sample_order.tsv")
IDENTITY = Path("results/phase02/bulk_preparation_id_review/05_sample_identity_map.tsv")
METADATA = Path("data/processed/deconvolution_phase02_id_review/GSE68719/metadata_deconvolution.tsv")
OUTPUT = Path("workflow/manifests/music2_GSE68719_sample_order.tsv")
N = 73

def read_table(path, required):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames or not set(required) <= set(reader.fieldnames):
            raise ValueError(f"Required columns missing: {path}")
        rows = list(reader)
    if any(None in r or any(r[k] is None for k in required) for r in rows):
        raise ValueError(f"Malformed rows: {path}")
    return rows

def valid_ids(ids):
    return (len(ids) == N and len(set(ids)) == N
            and all(x and x == x.strip() and x.upper() not in {"NA", "NULL", "NAN"} for x in ids))

def order(rows):
    if len(rows) != N or {r["sample_order"] for r in rows} != {str(i) for i in range(1, N+1)}:
        raise ValueError("Expected a permutation of positions 1 through 73")
    return sorted(rows, key=lambda r: int(r["sample_order"]))

def reconstruct(public, identity, metadata):
    pub = order(read_table(public, ("sample_order", "geo_accession")))
    accessions = [r["geo_accession"] for r in pub]
    if not valid_ids(accessions) or not all(re.fullmatch(r"GSM[0-9]+", a) for a in accessions):
        raise ValueError("Expected 73 unique GSM accessions")
    pd = [r for r in read_table(identity, ("dataset", "sample_id", "geo_accession", "group"))
          if r["dataset"] == "GSE68719"]
    if not valid_ids([r["sample_id"] for r in pd]) or not valid_ids([r["geo_accession"] for r in pd]):
        raise ValueError("PD identity map is not a bijection")
    if set(accessions) != {r["geo_accession"] for r in pd}:
        raise ValueError("Public GEO manifest and PD identity map have different accessions")
    if Counter(r["group"] for r in pd) != {"Control": 44, "PD": 29}:
        raise ValueError("Unexpected group counts in PD identity map")
    md = read_table(metadata, ("sample_id", "group"))
    if not valid_ids([r["sample_id"] for r in md]):
        raise ValueError("PD metadata has invalid or duplicate IDs")
    if {r["sample_id"]: r["group"] for r in md} != {r["sample_id"]: r["group"] for r in pd}:
        raise ValueError("PD metadata and identity map disagree")
    by_geo = {r["geo_accession"]: r["sample_id"] for r in pd}
    return [{"sample_order": r["sample_order"], "sample_id": by_geo[r["geo_accession"]]} for r in pub]

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--public", type=Path, default=PUBLIC)
    p.add_argument("--identity", type=Path, default=IDENTITY)
    p.add_argument("--metadata", type=Path, default=METADATA)
    p.add_argument("--output", type=Path, default=OUTPUT)
    p.add_argument("--check-existing", action="store_true")
    a = p.parse_args()
    expected = reconstruct(a.public, a.identity, a.metadata)
    def same():
        actual = order(read_table(a.output, ("sample_order", "sample_id")))
        return [(r["sample_order"], r["sample_id"]) for r in actual] == [
            (r["sample_order"], r["sample_id"]) for r in expected]
    if a.check_existing:
        if not a.output.is_file() or not same():
            raise SystemExit("FAIL: existing local order does not match GEO reconstruction")
        print("PASS: existing local manifest matches 73 positions (44 controls, 29 PD); no files modified")
        return
    if a.output.is_file():
        if not same():
            raise SystemExit("FAIL: existing local manifest differs; archive and investigate before replacing")
        print("PASS: local order already identical; no files modified")
        return
    a.output.parent.mkdir(parents=True, exist_ok=True)
    buf = io.StringIO(newline="")
    w = csv.DictWriter(buf, fieldnames=["sample_order", "sample_id"], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(expected)
    with tempfile.NamedTemporaryFile(dir=a.output.parent, mode="w", encoding="utf-8",
                                     newline="", prefix=".music2_order_", delete=False) as f:
        tmp = Path(f.name)
        f.write(buf.getvalue())
    try:
        os.chmod(tmp, 0o600)
        os.replace(tmp, a.output)
    finally:
        tmp.unlink(missing_ok=True)
    if not same():
        raise RuntimeError("Written manifest failed verification")
    print("PASS: reconstructed 73 historical positions (44 controls, 29 PD)")

if __name__ == "__main__":
    main()
