"""Automatic Stage Deliverable Verification & Provenance Receipt (`metauq verify-stage`).

Validates that a bioinformatics stage produced non-empty, structurally valid outputs
(FASTA, TSV with required columns, JSON, or non-empty bin directory) and records a
per-stage SHA-256 provenance receipt containing:
  - stage, path, kind, passed, size_bytes, record_count, sha256
  - input_sources, container_or_tool_version, db_version, failure_reason
"""
from __future__ import annotations

import csv
import hashlib
import json
from dataclasses import asdict, dataclass, field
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
    input_sources: list[str] = field(default_factory=list)
    container_or_tool_version: str = ""
    db_version: str = ""
    failure_reason: str = ""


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
    input_sources: list[str] | None = None,
    container_or_tool_version: str = "",
    db_version: str = "",
) -> VerificationResult:
    """Verify a single stage deliverable (`tsv`, `fasta`, `json`, `dir`, or `file`)."""
    srcs = list(input_sources or [])

    def _fail(reason: str, size: int = 0, recs: int = 0, digest: str = "") -> VerificationResult:
        return VerificationResult(
            stage=stage,
            path=str(path),
            kind=kind,
            passed=False,
            size_bytes=size,
            record_count=recs,
            sha256=digest,
            reason=reason,
            input_sources=srcs,
            container_or_tool_version=container_or_tool_version,
            db_version=db_version,
            failure_reason=reason,
        )

    def _ok(size: int, recs: int, digest: str) -> VerificationResult:
        return VerificationResult(
            stage=stage,
            path=str(path),
            kind=kind,
            passed=True,
            size_bytes=size,
            record_count=recs,
            sha256=digest,
            reason="ok",
            input_sources=srcs,
            container_or_tool_version=container_or_tool_version,
            db_version=db_version,
            failure_reason="",
        )

    if not path.exists():
        return _fail("missing_output")

    if kind == "dir":
        if not path.is_dir():
            return _fail("not_a_directory")
        files = [f for f in path.iterdir() if f.is_file() and f.stat().st_size > 0]
        if len(files) < min_records:
            return _fail(f"too_few_nonempty_files:{len(files)}<{min_records}", recs=len(files))
        tot_sz = sum(f.stat().st_size for f in files)
        return _ok(tot_sz, len(files), "")

    size = path.stat().st_size
    if size == 0:
        return _fail("empty_file")

    digest = _sha256(path)

    if kind == "tsv":
        with path.open() as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            fields = set(reader.fieldnames or [])
            missing = [c for c in (required_cols or []) if c not in fields]
            if missing:
                return _fail(f"missing_columns:{','.join(missing)}", size=size, digest=digest)
            n_rows = sum(1 for _ in reader)
        if n_rows < min_records:
            return _fail(f"too_few_rows:{n_rows}<{min_records}", size=size, recs=n_rows, digest=digest)
        return _ok(size, n_rows, digest)

    if kind == "fasta":
        n_seq = 0
        header_seen = False
        sequence_seen = False
        try:
            with path.open() as fh:
                for raw_line in fh:
                    line = raw_line.rstrip()
                    if not line or line.startswith(";"):
                        continue
                    if line.startswith(">"):
                        if header_seen and not sequence_seen:
                            return _fail("invalid_fasta:empty_sequence", size=size, recs=n_seq, digest=digest)
                        if not line[1:].strip():
                            return _fail("invalid_fasta:empty_header", size=size, recs=n_seq, digest=digest)
                        header_seen = True
                        sequence_seen = False
                    elif not header_seen:
                        return _fail("invalid_fasta:sequence_before_header", size=size, digest=digest)
                    elif not sequence_seen:
                        n_seq += 1
                        sequence_seen = True
        except UnicodeError:
            return _fail("invalid_fasta:invalid_text", size=size, digest=digest)
        if header_seen and not sequence_seen:
            return _fail("invalid_fasta:empty_sequence", size=size, recs=n_seq, digest=digest)
        if n_seq < min_records:
            return _fail(f"too_few_sequences:{n_seq}<{min_records}", size=size, recs=n_seq, digest=digest)
        return _ok(size, n_seq, digest)

    if kind == "json":
        try:
            obj = json.loads(path.read_text())
        except Exception as exc:
            return _fail(f"invalid_json:{exc}", size=size, digest=digest)
        n_rec = len(obj) if isinstance(obj, (dict, list)) else 1
        return _ok(size, n_rec, digest)

    return _ok(size, 1, digest)


def write_verification_receipt(res: VerificationResult, receipt_path: Path) -> None:
    receipt_path.parent.mkdir(parents=True, exist_ok=True)
    receipt_path.write_text(json.dumps(asdict(res), indent=2) + "\n")
