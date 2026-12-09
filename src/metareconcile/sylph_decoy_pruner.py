"""Sylph-gated reference pruning & Layer-2 Attribution Uncertainty Quantification (MetaReconcile).

Filters candidate reference genomes before CoverM/minimap2/strobealign competitive mapping
using purely observable Sylph profiling signals, AND outputs per-genome:
  - read_theft_risk:         heuristic [0, 1] score for possible reference competition;
                             a missing profile receives the maximum score
  - attribution_uncertainty: [0, 1] near-neighbor k-mer reassignment ambiguity score
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class SylphRecord:
    accession: str
    genome_file: str
    eff_cov: float
    adjusted_ani: float
    containment_num: int
    containment_den: int
    kmers_reassigned: int

    @property
    def containment_frac(self) -> float:
        return self.containment_num / max(self.containment_den, 1)

    @property
    def reassigned_frac(self) -> float:
        denom = self.containment_num + self.kmers_reassigned
        return self.kmers_reassigned / max(denom, 1)


@dataclass(frozen=True)
class PruningConfig:
    min_eff_cov: float = 0.25
    min_containment_frac: float = 0.15
    min_adjusted_ani: float = 95.0
    max_reassigned_frac: float = 0.50


def genome_accession(filename: str) -> str:
    """Strip a compression suffix and FASTA extension, preserving accession versions."""
    path = Path(filename)
    if path.suffix.lower() == ".gz":
        path = path.with_suffix("")
    return path.stem if path.suffix.lower() in {".fa", ".fna", ".fasta", ".fas"} else path.name


def parse_sylph_profile(path: Path) -> dict[str, SylphRecord]:
    records: dict[str, SylphRecord] = {}
    with path.open() as fh:
        rows = csv.DictReader(fh, delimiter="\t")
        required = {"Genome_file", "Eff_cov", "Adjusted_ANI", "Containment_ind", "kmers_reassigned"}
        if not required <= set(rows.fieldnames or []):
            raise ValueError(f"{path}: invalid Sylph profile header")
        for row in rows:
            gfile = row["Genome_file"]
            acc = genome_accession(gfile)
            if not acc or acc in records:
                raise ValueError(f"{path}: empty or duplicate Sylph accession {acc!r}")
            c_num_s, c_den_s = row["Containment_ind"].split("/")
            records[acc] = SylphRecord(
                accession=acc,
                genome_file=gfile,
                eff_cov=float(row["Eff_cov"]),
                adjusted_ani=float(row["Adjusted_ANI"]),
                containment_num=int(c_num_s),
                containment_den=int(c_den_s),
                kmers_reassigned=int(row["kmers_reassigned"]),
            )
    return records


def score_attribution_uncertainty(
    acc: str,
    sylph_records: dict[str, SylphRecord],
) -> tuple[float, float]:
    """Return (read_theft_risk, attribution_uncertainty) in [0.0, 1.0]."""
    rec = sylph_records.get(acc)
    if rec is None:
        return 1.0, 1.0
    c_deficit = max(0.0, min(1.0, 1.0 - rec.containment_frac))
    r_frac = max(0.0, min(1.0, rec.reassigned_frac))
    ani_prox = max(0.0, min(1.0, (rec.adjusted_ani - 90.0) / 10.0))
    # Read-theft risk increases when k-mers are heavily reassigned or containment is sparse
    read_theft_risk = max(0.0, min(1.0, 0.55 * r_frac + 0.45 * c_deficit))
    # Attribution uncertainty captures close-ANI strain competition
    attr_unc = max(0.0, min(1.0, 0.70 * r_frac + 0.30 * (c_deficit * ani_prox)))
    return read_theft_risk, attr_unc


def prune_reference_candidates(
    candidate_accessions: list[str],
    sylph_records: dict[str, SylphRecord],
    config: PruningConfig | None = None,
) -> tuple[list[str], list[tuple[str, str]]]:
    """Return (retained_accessions, [(pruned_accession, reason), ...])."""
    cfg = config or PruningConfig()
    retained: list[str] = []
    pruned: list[tuple[str, str]] = []
    for acc in candidate_accessions:
        rec = sylph_records.get(acc)
        if rec is None:
            pruned.append((acc, "not_detected_by_sylph"))
            continue
        if rec.eff_cov < cfg.min_eff_cov:
            pruned.append((acc, f"eff_cov<{cfg.min_eff_cov}"))
            continue
        if rec.containment_frac < cfg.min_containment_frac:
            pruned.append((acc, f"containment_frac<{cfg.min_containment_frac}"))
            continue
        if rec.adjusted_ani < cfg.min_adjusted_ani:
            pruned.append((acc, f"adjusted_ani<{cfg.min_adjusted_ani}"))
            continue
        if rec.reassigned_frac > cfg.max_reassigned_frac:
            pruned.append((acc, f"reassigned_frac>{cfg.max_reassigned_frac}"))
            continue
        retained.append(acc)
    return retained, pruned
