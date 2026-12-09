"""Verify the published outcomes of executed Binette refinement tasks."""
import csv
import hashlib
import json
from pathlib import Path
import re

from .metauq_verify import verify_stage_deliverable


def _digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _zero_proof(path, quality):
    proof = json.loads(path.read_text())
    if not isinstance(proof, dict):
        raise ValueError(f"{path}: invalid Binette proof")
    counts = proof.get("original_bins_assessed", {})
    hashes = proof.get("native_file_sha256", {})
    if (proof.get("tool") != "Binette 1.2.0" or proof.get("status") != "no_bins" or
            type(proof.get("selected_bins")) is not int or proof["selected_bins"] != 0 or
            not isinstance(counts, dict) or not isinstance(hashes, dict) or len(counts) < 2 or
            any(type(count) is not int or count < 1 for count in counts.values())):
        raise ValueError(f"{path}: unverified native Binette zero selection")
    if (hashes.get("final_bins_quality_reports.tsv") != _digest(quality) or
            hashes.get("final_contig_to_bin.tsv") != hashlib.sha256(b"").hexdigest() or
            "binette.native.log" not in hashes or
            len([name for name in hashes if name.startswith("input_bins_quality_reports/")]) != len(counts) or
            any(not isinstance(value, str) or not re.fullmatch(r"[a-f0-9]{64}", value) for value in hashes.values())):
        raise ValueError(f"{path}: missing or inconsistent native Binette evidence")
    return _digest(path)


def _binette_products(directory: Path, tag: str, stub: bool):
    status_path = directory / f"{tag}_binette_status.tsv"
    with status_path.open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t", strict=True))
    if len(rows) != 1 or set(rows[0]) != {"status", "detail"}:
        raise ValueError(f"{status_path}: expected one refinement outcome")
    state, reason = rows[0]["status"], rows[0]["detail"]
    if (state, reason) not in {("produced", "refined_bins"), ("produced", "stub"),
                              ("passthrough", "only_one_binner_with_bins"), ("no_bins", "no_upstream_bins"),
                              ("no_bins", "binette_selected_zero")}:
        raise ValueError(f"{status_path}: unknown refinement outcome")
    if reason == "stub" and not stub:
        raise ValueError(f"{status_path}: a real task published stub refinement status")
    quality = directory / f"{tag}_binette_quality.tsv"
    with quality.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", strict=True)
        fields = reader.fieldnames or []
        name_col = "name" if "name" in fields else "Name"
        if name_col not in fields:
            raise ValueError(f"{quality}: missing bin name column")
        quality_names = []
        for row in reader:
            if not row[name_col] or None in row or None in row.values():
                raise ValueError(f"{quality}: invalid refinement quality row")
            quality_names.append(row[name_col])
    bins = {}
    for path in sorted((directory / f"{tag}_refined_bins").iterdir()):
        if path.suffix not in (".fa", ".fna", ".fasta") or path.stem in bins:
            raise ValueError(f"{path}: unexpected refinement product")
        report = verify_stage_deliverable("binette_refinement", path, "fasta")
        if not report.passed:
            raise ValueError(f"{path}: invalid refined FASTA ({report.reason})")
        bins[path.stem] = report.sha256
    if (state == "no_bins") != (not bins):
        raise ValueError(f"{status_path}: refined FASTAs disagree with the declared outcome")
    if (state == "produced" and sorted(quality_names) != sorted(bins)) or (state != "produced" and quality_names):
        raise ValueError(f"{quality}: measured bin names disagree with the refinement outcome")
    proof = directory / f"{tag}_binette_zero.json"
    proof_sha = _zero_proof(proof, quality) if reason == "binette_selected_zero" else None
    if proof_sha is None and proof.exists():
        raise ValueError(f"{proof}: unexpected zero-selection record for {reason}")
    return {"state": state, "reason": reason, "files": bins, "quality_sha256": _digest(quality),
            "native_zero_proof_sha256": proof_sha}


def binette_evidence(trace: Path, results: Path, stub: bool):
    tags = set()
    with trace.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            name = row["name"].rsplit(":", 1)[-1]
            if not name.startswith(("V1_BINETTE_ENSEMBLE_REFINE (", "V1_BINETTE_REFINE (")) or row["status"] not in ("COMPLETED", "CACHED"):
                continue
            match = re.fullmatch(r"V1_BINETTE_(?:ENSEMBLE_)?REFINE \(([A-Za-z0-9][A-Za-z0-9_.-]*)\)", name)
            if not match:
                raise ValueError(f"Invalid Binette input tag in trace: {name}")
            tags.add(match[1])
    return {tag: _binette_products(results / "v1_binette", tag, stub) for tag in sorted(tags)}
