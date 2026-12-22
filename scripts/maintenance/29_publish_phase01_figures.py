#!/usr/bin/env python3
"""Stage all six phase01 plot generators; publish 91 pairs only after validation.
No science rules, model recovery or historical heatmap generation is invoked.
Run from the repository root, without another workflow/plot process running.
"""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import runpy
import re
import shutil
import subprocess
import tempfile

GENERATORS = [
    ("02_regenerate_phase01_priority.R", 7),
    ("03_regenerate_phase01_expression.R", 10),
    ("04_regenerate_phase01_enrichment.R", 30),
    ("05_regenerate_phase01_comparison_qc.R", 18),
    ("05b_regenerate_phase01_integration.R", 15),
    ("05c_regenerate_phase01_pca_heatmaps.R", 11),
]
FROZEN = {
    Path("results/phase01/core/figures/HD/heatmap_top50_DEGs.png"),
    Path("results/phase01/core/figures/PD/heatmap_top50_DEGs.png"),
    Path("results/phase01/GSE125583/figures/deseq2/heatmap_GSE125583_top50_primary.png"),
}
PREFIXES = tuple(Path(p) for p in [
    "results/phase01/core/figures",
    "results/phase01/GSE125583/figures",
    "results/phase01/ROSMAP/figures",
    "results/phase01/transdiagnostic_validation/plots",
    "results/reproduction_phase02/transcriptomic_integration/plots",
])
DEFAULT_MANIFEST = Path("results/workflow/phase01_publication_manifest.tsv")
PROVENANCE = Path("results/workflow/phase01_heatmap_provenance.tsv")
ALLOWED_REGENERATED_PDFS = {
    Path("results/phase01/core/figures/HD/heatmap_top50_DEGs.pdf"),
    Path("results/phase01/core/figures/PD/heatmap_top50_DEGs.pdf"),
}
PROVENANCE_FIELDS = ["path", "original_sha256", "retained_sha256", "status"]


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def pairset(pngs):
    return set(pngs) | {p.with_suffix(".pdf") for p in pngs}


def checked_path(raw):
    p = Path(raw)
    if (p.is_absolute() or ".." in p.parts or
            p.suffix not in (".png", ".pdf") or
            not any(p.is_relative_to(base) for base in PREFIXES) or
            not p.resolve().is_relative_to(Path.cwd())):
        raise ValueError(f"Unexpected figure path: {raw}")
    return p


def check_pair(path, assess):
    row = assess(path)
    if row["export_status"] != "PASS" or path.stat().st_size <= 100:
        raise ValueError(f"Invalid export: {path}: {row['issues']}")


def existing_pngs():
    return {checked_path(p) for base in PREFIXES for p in base.rglob("*.png")}


def atomic_copy(src, dst):
    # Same-directory temporary file prevents publication of a partial file.
    fd, name = tempfile.mkstemp(prefix=".tcc-figure-", dir=dst.parent)
    os.close(fd)
    tmp = Path(name)
    try:
        shutil.copy2(src, tmp)
        os.replace(tmp, dst)
    finally:
        tmp.unlink(missing_ok=True)


def write_manifest(path, rows, fields=("path", "generator", "status", "sha256")):
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmpname = tempfile.mkstemp(prefix=".tcc-manifest-", dir=path.parent)
    tmp = Path(tmpname)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fields,
                                    delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def read_frozen_provenance():
    if not PROVENANCE.is_file():
        raise ValueError("Missing frozen heatmap provenance; record it explicitly before publication.")
    with PROVENANCE.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    frozen = {checked_path(row["path"]): row for row in rows}
    if len(rows) != 6 or set(frozen) != pairset(FROZEN):
        raise ValueError("Provenance must contain exactly six preserved heatmap files.")
    for p, row in frozen.items():
        original, retained = row["original_sha256"], row["retained_sha256"]
        if not all(re.fullmatch(r"[0-9a-f]{64}", h) for h in (original, retained)):
            raise ValueError(f"Invalid SHA-256: {p}")
        status = "HISTORICAL_PRESERVED" if original == retained else "PDF_REGENERATED_PRESERVED"
        if row["status"] != status or (original != retained and p not in ALLOWED_REGENERATED_PDFS):
            raise ValueError(f"Unexpected heatmap provenance: {p}")
        if not p.is_file() or digest(p) != retained:
            raise ValueError(f"Pinned heatmap changed: {p}. Recover a matching backup; do not reset provenance.")
    return frozen


def record_frozen_provenance(manifest, assess, accept_regenerated_pdfs):
    # This is a one-time adoption of a documented earlier publication manifest,
    # not a mechanism for silently resetting hashes after future science runs.
    if PROVENANCE.exists():
        read_frozen_provenance()
        print("PASS: existing pinned heatmap provenance verified (no changes).")
        return
    if not manifest.is_file():
        raise ValueError("The previous publication manifest is required to record original hashes.")
    with manifest.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    previous = {checked_path(row["path"]): row for row in rows}
    if len(rows) != 188 or set(previous) != pairset(existing_pngs()):
        raise ValueError("Previous manifest must cover the 94 existing phase01 pairs.")
    retained = []
    changed = set()
    for p in sorted(pairset(FROZEN)):
        row = previous[p]
        if row["status"] != "HISTORICAL_PRESERVED" or not re.fullmatch(r"[0-9a-f]{64}", row["sha256"]):
            raise ValueError(f"Previous historical provenance missing: {p}")
        if not p.is_file():
            raise ValueError(f"Missing heatmap: {p}")
        current = digest(p)
        if current != row["sha256"]:
            changed.add(p)
        retained.append(dict(path=str(p), original_sha256=row["sha256"], retained_sha256=current,
                             status="HISTORICAL_PRESERVED" if current == row["sha256"] else "PDF_REGENERATED_PRESERVED"))
    if changed - ALLOWED_REGENERATED_PDFS:
        raise ValueError(f"Unexpected changed historical files: {sorted(changed - ALLOWED_REGENERATED_PDFS)}")
    if changed and not accept_regenerated_pdfs:
        raise ValueError("Original PDFs differ; inspect them and explicitly approve only the regenerated HD/PD PDFs.")
    for p in FROZEN:
        check_pair(p, assess)
    Path("backups").mkdir(exist_ok=True)
    backup = Path(tempfile.mkdtemp(prefix="phase01_frozen_provenance_", dir="backups"))
    shutil.copy2(manifest, backup / manifest.name)
    for row in retained:
        p = Path(row["path"])
        dest = backup / p
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, dest)
        if digest(dest) != row["retained_sha256"] or digest(p) != row["retained_sha256"]:
            raise ValueError(f"Heatmap backup or concurrent modification detected: {p}")
    # Verify any planned adoption is explicit and make a separate local ledger.
    write_manifest(PROVENANCE, retained, PROVENANCE_FIELDS)
    read_frozen_provenance()
    print(f"PASS: {6-len(changed)} unchanged historical files; {len(changed)} regenerated PDFs pinned.")
    print(f"Provenance: {PROVENANCE}; backup: {backup}")
    print("LIMIT: this records hash provenance, not PDF visual equivalence.")


def frozen_summary(frozen):
    exact = sum(row["status"] == "HISTORICAL_PRESERVED" for row in frozen.values())
    return f"{exact} original historical files; {len(frozen)-exact} regenerated PDFs preserved"


def check_manifest(manifest, assess):
    frozen = read_frozen_provenance()
    with manifest.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    paths = {checked_path(row["path"]): row for row in rows}
    if len(rows) != 188 or set(paths) != pairset(existing_pngs()):
        raise ValueError("Manifest must cover the 94 existing phase01 pairs")
    for p, row in paths.items():
        expected = frozen[p]["status"] if p in frozen else "REGENERATED"
        if row["status"] != expected or row["sha256"] != digest(p):
            raise ValueError(f"Figure changed since publication: {p}")
        if p.suffix == ".png":
            check_pair(p, assess)
    print(f"PASS: 91 regenerated pairs; {frozen_summary(frozen)} (SHA-256).")


def publish(manifest, assess):
    frozen = read_frozen_provenance()
    initial = existing_pngs()
    if len(initial) != 94 or not FROZEN <= initial:
        raise ValueError("Expected 94 original PNGs, including the three historical heatmaps.")
    originals = pairset(initial)
    if any(not p.is_file() or p.stat().st_size <= 100 for p in originals):
        raise ValueError("An original PNG/PDF file is missing or empty.")
    before = {p: digest(p) for p in originals}
    for p in FROZEN:
        check_pair(p, assess)

    logroot = Path("logs/workflow/figure_review")
    logroot.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix="phase01_all_", dir=logroot))
    print(f"Staging: {stage}", flush=True)
    planned = {}
    for script, pairs in GENERATORS:
        subdir = stage / script.removesuffix(".R")
        subdir.mkdir()
        env = dict(os.environ, TCC_PHASE01_STAGE_ROOT=str(subdir.resolve()))
        # No --publish, no --recover-heatmaps and no --allow-visual-tolerance.
        log = subdir / "run.log"
        with log.open("w", encoding="utf-8") as f:
            subprocess.run(["Rscript", f"scripts/visualization/{script}"],
                           env=env, stdout=f, stderr=subprocess.STDOUT, check=True)
        manifests = list(subdir.glob("*/manifest.tsv"))
        if len(manifests) != 1:
            raise ValueError(f"Unexpected staging manifests: {script}")
        base = manifests[0].parent
        with manifests[0].open(encoding="utf-8", newline="") as f:
            entries = [checked_path(row["path"]) for row in csv.DictReader(f, delimiter="\t")]
        pngs = {p for p in entries if p.suffix == ".png"}
        if (len(entries) != 2 * pairs or len(pngs) != pairs or set(entries) != pairset(pngs)
                or set(entries) & (set(planned) | pairset(FROZEN))):
            raise ValueError(f"Unexpected or duplicate figure pairs: {script}")
        for p in pngs:
            check_pair(base / p, assess)
        planned.update({p: (base/p, script) for p in entries})
        print(f"PASS staging: {script}: {pairs} pairs", flush=True)

    if set(planned) != originals - pairset(FROZEN):
        raise ValueError("The six manifests do not exactly cover the 91 replaceable pairs.")
    if any(digest(p) != h for p, h in before.items()):
        raise ValueError("Original figures changed during staging. Stop concurrent jobs.")

    backup_dir = Path("backups")
    backup_dir.mkdir(exist_ok=True)
    backup = Path(tempfile.mkdtemp(prefix="phase01_publication_", dir=backup_dir))
    for p in sorted(originals):
        dst = backup/p
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, dst)
        if digest(dst) != before[p]:
            raise ValueError(f"Backup failed: {p}")
    print(f"Backup: {backup}", flush=True)
    hashes = {p: digest(src) for p, (src, _) in planned.items()}
    changed = []
    try:
        for p, (src, _) in sorted(planned.items()):
            changed.append(p)
            atomic_copy(src, p)
        if any(digest(p) != h for p,h in hashes.items()):
            raise ValueError("Published figure hash mismatch")
        if any(digest(p) != before[p] for p in pairset(FROZEN)):
            raise ValueError("Historical heatmap changed; stop concurrent jobs.")
        rows = [{"path": str(p), "generator": planned[p][1] if p in planned else "",
                 "status": "REGENERATED" if p in planned else frozen[p]["status"],
                 "sha256": hashes[p] if p in planned else before[p]} for p in sorted(originals)]
        write_manifest(manifest, rows)
    except BaseException:
        failures = []
        for p in changed:
            try:
                atomic_copy(backup/p, p)
                if digest(p) != before[p]:
                    failures.append(str(p))
            except Exception:
                failures.append(str(p))
        if failures:
            print("ROLLBACK FAILED:", failures, "Use backup:", backup, flush=True)
        else:
            print("ROLLBACK PASS: originals restored.", flush=True)
        raise
    print(f"PASS: 91 pairs published; {frozen_summary(frozen)}. Manifest: {manifest}")
    print("LIMIT: header/DPI/hash checks, not a new visual or statistical validation.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check-published", action="store_true")
    mode.add_argument("--record-frozen-provenance", action="store_true")
    parser.add_argument("--accept-regenerated-pdfs", action="store_true")
    args = parser.parse_args()
    if args.accept_regenerated_pdfs and not args.record_frozen_provenance:
        parser.error("--accept-regenerated-pdfs requires --record-frozen-provenance")
    if args.manifest != DEFAULT_MANIFEST:
        raise ValueError(f"Use the canonical manifest path: {DEFAULT_MANIFEST}")
    assess = runpy.run_path("scripts/maintenance/26_inventory_figure_exports.py")["assess"]
    if args.record_frozen_provenance:
        record_frozen_provenance(args.manifest, assess, args.accept_regenerated_pdfs)
    elif args.check_published:
        check_manifest(args.manifest, assess)
    else:
        publish(args.manifest, assess)


if __name__ == "__main__":
    main()
