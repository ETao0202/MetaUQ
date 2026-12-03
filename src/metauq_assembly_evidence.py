"""Measure comparable assembly and binning outputs from explicit manifests."""

from __future__ import annotations

import csv
import gzip
from pathlib import Path
import re


MANIFEST_COLUMNS = {
    "run_id", "workflow", "assembly_id", "samples", "assembler", "binner", "contigs", "bin_evidence", "bin_source",
}
UNBINNED = re.compile(r"(?:^|[._-])(unbinned|noclass|remaining)(?:$|[._-])", re.IGNORECASE)


def tsv_rows(path: Path, columns: set[str]):
    with path.open() as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not columns.issubset(reader.fieldnames or ()):
            raise ValueError(f"{path}: expected TSV columns {', '.join(sorted(columns))}")
        yield from reader


def fasta_lengths(path: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    open_fasta = gzip.open if path.suffix == ".gz" else open
    with open_fasta(path, "rt") as stream:
        contig = None
        for line in stream:
            line = line.strip()
            if line.startswith(">"):
                ids = line[1:].split()
                if not ids or ids[0] in lengths:
                    raise ValueError(f"{path}: empty or duplicate FASTA identifier {line}")
                contig = ids[0]
                lengths[contig] = 0
            elif line:
                if contig is None:
                    raise ValueError(f"{path}: sequence before first FASTA identifier")
                lengths[contig] += len(line)
    return lengths


def _assembly_lengths(path: Path) -> dict[str, int]:
    if path.suffix != ".tsv":
        return fasta_lengths(path)
    lengths = {}
    for row in tsv_rows(path, {"contig_id", "length_bp"}):
        contig = row["contig_id"]
        if not contig or contig in lengths:
            raise ValueError(f"{path}: empty or duplicate contig identifier {contig!r}")
        lengths[contig] = int(row["length_bp"])
    return lengths


def _bin_membership(path: Path, kind: str, assembly: str, binner: str) -> dict[str, str] | None:
    if kind == "bin_fastas":
        files = sorted(f for f in path.iterdir() if f.is_file() and
                       f.name.removesuffix(".gz").endswith((".fa", ".fna", ".fasta")) and not UNBINNED.search(f.name))
        if not files:
            return None
        pairs = ((contig, f.name) for f in files for contig in fasta_lengths(f))
    elif kind == "nfcore_map":
        pairs = ((row["contig_id"].split()[0], row["bin_id"]) for row in
                 tsv_rows(path, {"assembly_id", "contig_id", "binner", "bin_id"})
                 if row["assembly_id"] == assembly and row["binner"] == binner)
    elif kind == "metauq_map":
        pairs = ((row["contig_id"], row["bin_id"]) for row in tsv_rows(path, {"contig_id", "bin_id"}))
    else:
        raise ValueError(f"Unsupported bin_evidence {kind!r}")

    result = {}
    observed = False
    for contig, bin_id in pairs:
        if not contig or not bin_id:
            raise ValueError(f"{path}: missing contig or bin identifier")
        observed = True
        if UNBINNED.search(bin_id):
            continue
        if contig in result and result[contig] != bin_id:
            raise ValueError(f"{path}: {contig!r} is assigned to multiple bins for {assembly}/{binner}")
        result[contig] = bin_id
    return result if observed or kind == "metauq_map" else None


def audit_assemblies(manifest: Path) -> list[dict]:
    out = []
    used = set()
    for row in tsv_rows(manifest, MANIFEST_COLUMNS):
        run, workflow, assembly, assembler, binner = (
            row[key] for key in ("run_id", "workflow", "assembly_id", "assembler", "binner")
        )
        samples = sorted(s.strip() for s in row["samples"].split(","))
        key = (run, assembly, binner)
        if not all((run, workflow, assembly, assembler, binner)) or not all(samples) or len(set(samples)) != len(samples):
            raise ValueError(f"{manifest}: incomplete identity or duplicate sample in {key}")
        if key in used:
            raise ValueError(f"{manifest}: duplicate assembly evidence {key}")
        used.add(key)
        contigs = manifest.parent / row["contigs"]
        if not row["contigs"]:
            raise ValueError(f"{manifest}: missing contigs path for {key}")
        lengths = _assembly_lengths(contigs)
        if not lengths or min(lengths.values()) <= 0:
            raise ValueError(f"{contigs}: assembly has no sequences or contains a zero-length contig")
        kind, source = row["bin_evidence"], row["bin_source"]
        if bool(kind) != bool(source):
            raise ValueError(f"{manifest}: bin_evidence and bin_source must be set together for {key}")
        members = _bin_membership(manifest.parent / source, kind, assembly, binner) if source else None
        if members is not None:
            unknown = members.keys() - lengths.keys()
            if unknown:
                raise ValueError(f"{source}: {len(unknown)} bin members absent from {contigs}, e.g. {min(unknown)}")
        assembled_bp = sum(lengths.values())
        binned_bp = sum(lengths[c] for c in members) if members is not None else None
        out.append({
            "run_id": run, "workflow": workflow, "assembly_id": assembly, "samples": ",".join(samples),
            "assembler": assembler, "binner": binner, "n_contigs": len(lengths), "assembled_bp": assembled_bp,
            "bin_evidence_state": "MEASURED" if members is not None else "UNAVAILABLE",
            "n_bins": len(set(members.values())) if members is not None else None,
            "binned_bp": binned_bp, "binned_bp_fraction": binned_bp / assembled_bp if binned_bp is not None else None,
        })
    if not out:
        raise ValueError(f"{manifest}: no assemblies to audit")
    return sorted(out, key=lambda row: (row["samples"], row["run_id"], row["assembly_id"], row["binner"]))
