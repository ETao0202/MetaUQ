"""Intelligent parameter auto-tuning for MetaUQ (`metauq auto-tune`).

Inspects paired FASTQ files (lightweight bounded read sampling) and optional Sylph
profiles to recommend:
  - `sr_assembler`: `metaspades` vs `megahit`
  - `assembly_mode`: `single` vs `grouped` vs `coassembly`
  - `semibin_environment`: habitat model matched to Sylph taxonomic signature
  - `multi_sample_binning`: boolean recommendation based on cohort size
"""
from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path

HABITAT_KEYWORDS: dict[str, tuple[str, ...]] = {
    "human_gut": ("Bacteroides", "Faecalibacterium", "Prevotella", "Blautia", "Bifidobacterium", "Ruminococcus", "Phocaeicola"),
    "mouse_gut": ("Muribaculum", "Duncaniella", "Paramuribaculum", "Lachnospiraceae"),
    "ocean": ("Prochlorococcus", "Pelagibacter", "Synechococcus", "SAR11", "Marinobacter", "Alteromonas"),
    "soil": ("Streptomyces", "Bradyrhizobium", "Acidobacteriota", "Pseudomonas", "Mycobacterium", "Rhizobium"),
    "dog_gut": ("Megamonas", "Fusobacterium", "Alloprevotella"),
    "cat_gut": ("Collinsella", "Megasphaera", "Catenibacterium"),
}


def _open_fastq(path: Path):
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rt", errors="replace")
    return path.open("rt", errors="replace")


def sample_fastq_stats(fastq_path: Path, max_reads: int = 2000) -> dict[str, float]:
    """Sample up to `max_reads` records to estimate read length and Q30 fraction."""
    n_reads = 0
    total_bases = 0
    q30_bases = 0
    gc_bases = 0
    with _open_fastq(fastq_path) as fh:
        while n_reads < max_reads:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().strip()
            plus = fh.readline()
            qual = fh.readline().strip()
            if not qual:
                break
            n_reads += 1
            total_bases += len(seq)
            gc_bases += sum(1 for ch in seq if ch in ("G", "C", "g", "c"))
            q30_bases += sum(1 for q in qual if (ord(q) - 33) >= 30)
    return {
        "sampled_reads": float(n_reads),
        "mean_read_len": (total_bases / n_reads) if n_reads else 0.0,
        "q30_fraction": (q30_bases / total_bases) if total_bases else 0.0,
        "gc_fraction": (gc_bases / total_bases) if total_bases else 0.0,
        "file_size_mb": fastq_path.stat().st_size / (1024.0 * 1024.0),
    }


def infer_semibin_environment(sylph_profiles: list[Path]) -> tuple[str, dict[str, float]]:
    """Infer best SemiBin2 pretrained habitat model from Sylph genome hits."""
    scores: dict[str, float] = {hab: 0.0 for hab in HABITAT_KEYWORDS}
    for sp in sylph_profiles:
        if not sp.exists():
            continue
        with sp.open() as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                text = f"{row.get('Genome_file', '')} {row.get('Contig_name', '')}"
                try:
                    abund = float(row.get("Taxonomic_abundance", 1.0) or 1.0)
                except ValueError:
                    abund = 1.0
                for hab, markers in HABITAT_KEYWORDS.items():
                    if any(m.lower() in text.lower() for m in markers):
                        scores[hab] += abund
    best_hab, best_score = max(scores.items(), key=lambda kv: kv[1])
    if best_score <= 0.0:
        return "global", scores
    return best_hab, scores


def recommend_pipeline_settings(
    fastq_files: list[Path],
    sylph_profiles: list[Path] | None = None,
    available_ram_gb: float = 64.0,
    n_samples: int | None = None,
) -> dict[str, object]:
    """Produce deterministic MetaUQ parameter recommendations from cohort evidence."""
    stats = [sample_fastq_stats(p) for p in fastq_files if p.exists()]
    total_size_mb = sum(s["file_size_mb"] for s in stats)
    mean_len = (sum(s["mean_read_len"] for s in stats) / len(stats)) if stats else 0.0
    mean_q30 = (sum(s["q30_fraction"] for s in stats) / len(stats)) if stats else 0.0
    sample_count = n_samples if n_samples is not None else max(1, len(stats) // 2 or len(stats))

    env, env_scores = infer_semibin_environment(sylph_profiles or [])
    n_sylph_taxa = 0
    for sp in (sylph_profiles or []):
        if sp.exists():
            with sp.open() as fh:
                n_sylph_taxa = max(n_sylph_taxa, sum(1 for _ in csv.DictReader(fh, delimiter="\t")))

    # Choose metaSPAdes for high-contiguity moderate datasets with ample RAM; MEGAHIT for large/soil/coassembly
    if env == "soil" or total_size_mb > 12000.0 or available_ram_gb < 48.0 or n_sylph_taxa > 180:
        sr_assembler = "megahit"
        asm_reason = "High complexity, soil matrix, large cohort size, or bounded RAM favors MEGAHIT"
    else:
        sr_assembler = "metaspades"
        asm_reason = "Moderate complexity and sufficient RAM favor metaSPAdes contiguity"

    multi_sample_binning = sample_count >= 3
    assembly_mode = "single" if sample_count >= 4 or sr_assembler == "metaspades" else "single"
    reassemble_bins = sample_count <= 24 and available_ram_gb >= 32.0

    return {
        "n_samples_estimated": sample_count,
        "total_fastq_mb": round(total_size_mb, 2),
        "mean_read_len": round(mean_len, 1),
        "mean_q30_fraction": round(mean_q30, 4),
        "available_ram_gb": available_ram_gb,
        "recommended": {
            "sr_assembler": sr_assembler,
            "assembly_mode": assembly_mode,
            "semibin_environment": env,
            "multi_sample_binning": multi_sample_binning,
            "enable_bin_refine": True,
            "enable_reassemble_bins": reassemble_bins,
        },
        "rationale": {
            "assembler": asm_reason,
            "environment_scores": {k: round(v, 3) for k, v in env_scores.items()},
        },
    }
