"""Automatic Stage Deliverable Verification Gate (`metauq verify-stage`).

Validates that a bioinformatics stage not only produced output files, but that each
deliverable is non-empty, structurally valid (FASTA, TSV with required columns, JSON,
or non-empty bin directory), and records a SHA-256 `.verified.json` checkpoint receipt
before allowing Nextflow / Slurm pipelines to advance to the next stage.
"""
from __future__ import annotations

import csv
import hashlib
import json
from dataclasses import asdict, dataclass
from pathlib import Path


@dataclass(frozen=True)
class VerificationResult:
    stage: str
    path: str
    kind: str
    passed: bool
    size_bytes: int
    record_count: int
    sha256: str
    reason: str


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_stage_deliverable(
    stage: str,
    path: Path,
    kind: str,
    required_cols: list[str] | None = None,
    min_records: int = 1,
) -> VerificationResult:
    """Verify a single stage deliverable (`tsv`, `fasta`, `json`, `dir`, or `file`)."""
    if not path.exists():
        return VerificationResult(stage, str(path), kind, False, 0, 0, "", "missing_output")

    if kind == "dir":
        if not path.is_dir():
            return VerificationResult(stage, str(path), kind, False, 0, 0, "", "not_a_directory")
        files = [f for f in path.iterdir() if f.is_file() and f.stat().st_size > 0]
        if len(files) < min_records:
            return VerificationResult(
                stage, str(path), kind, False, 0, len(files), "", f"too_few_nonempty_files:{len(files)}<{min_records}"
            )
        tot_sz = sum(f.stat().st_size for f in files)
        return VerificationResult(stage, str(path), kind, True, tot_sz, len(files), "", "ok")

    size = path.stat().st_size
    if size == 0:
        return VerificationResult(stage, str(path), kind, False, 0, 0, "", "empty_file")

    digest = _sha256(path)

    if kind == "tsv":
        with path.open() as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            fields = set(reader.fieldnames or [])
            missing = [c for c in (required_cols or []) if c not in fields]
            if missing:
                return VerificationResult(
                    stage, str(path), kind, False, size, 0, digest, f"missing_columns:{','.join(missing)}"
                )
            n_rows = sum(1 for _ in reader)
        if n_rows < min_records:
            return VerificationResult(
                stage, str(path), kind, False, size, n_rows, digest, f"too_few_rows:{n_rows}<{min_records}"
            )
        return VerificationResult(stage, str(path), kind, True, size, n_rows, digest, "ok")

    if kind == "fasta":
        n_seq = 0
        with path.open() as fh:
            for line in fh:
                if line.startswith(">"):
                    n_seq += 1
        if n_seq < min_records:
            return VerificationResult(
                stage, str(path), kind, False, size, n_seq, digest, f"too_few_sequences:{n_seq}<{min_records}"
            )
        return VerificationResult(stage, str(path), kind, True, size, n_seq, digest, "ok")

    if kind == "json":
        try:
            obj = json.loads(path.read_text())
        except Exception as exc:
            return VerificationResult(stage, str(path), kind, False, size, 0, digest, f"invalid_json:{exc}")
        n_rec = len(obj) if isinstance(obj, (dict, list)) else 1
        return VerificationResult(stage, str(path), kind, True, size, n_rec, digest, "ok")

    return VerificationResult(stage, str(path), kind, True, size, 1, digest, "ok")


def write_verification_receipt(res: VerificationResult, receipt_path: Path) -> None:
    receipt_path.parent.mkdir(parents=True, exist_ok=True)
    receipt_path.write_text(json.dumps(asdict(res), indent=2) + "\n")
