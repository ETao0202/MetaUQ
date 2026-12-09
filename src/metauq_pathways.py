"""Summarize KO annotations from KofamScan, DRAM, or eggNOG into MetaUQ pathway tables.

Produces `*_pathways.tsv` with columns `bin_id`, `module`, `observed`, `prior_calibrated`
ready for `metauq calibrate-pathways`. Pure Python stdlib with built-in core KEGG module
definitions (central carbon, SCFAs, amino acids, sulfur/nitrogen/methane cycling) and
optional user-supplied `--module-defs` TSV (`module\tko_ids`).
"""
from __future__ import annotations

import csv
import math
import re
from collections import defaultdict
from pathlib import Path

KO_RE = re.compile(r"\bK\d{5}\b")

# Core KEGG Modules covering central metabolism, SCFA, nitrogen/sulfur, & clinically relevant pathways
DEFAULT_KEGG_MODULES: dict[str, tuple[str, ...]] = {
    "M00001": ("K00844", "K01810", "K00850", "K01623", "K01803", "K00134", "K00927", "K01834", "K01689", "K00873"),
    "M00002": ("K01803", "K00134", "K00927", "K01834", "K01689", "K00873"),
    "M00003": ("K01596", "K01689", "K01834", "K00927", "K00134", "K01803", "K01623", "K03841", "K01810"),
    "M00004": ("K00036", "K01057", "K00033", "K01807", "K01783", "K00615", "K00616"),
    "M00009": ("K01647", "K01681", "K00031", "K00164", "K01902", "K00234", "K01676", "K00025"),
    "M00011": ("K01647", "K01681", "K00031", "K01676", "K00025"),
    "M00176": ("K00956", "K00957", "K00860", "K00390", "K00380", "K00381"),
    "M00529": ("K00370", "K00371", "K00368", "K04561", "K00376"),
    "M00530": ("K02567", "K00368", "K04561", "K00376"),
    "M00567": ("K00200", "K00672", "K01499", "K00319", "K01400", "K00577", "K00399"),
    "M00579": ("K00625", "K00925", "K01895"),
    "M00595": ("K17222", "K17223", "K17224", "K17225", "K17226", "K17227"),
    "M00596": ("K11180", "K11181", "K00394", "K00395"),
    "M00844": ("K01581", "K01585", "K01480", "K01583", "K01425"),
    "M00845": ("K01581", "K01585", "K01480", "K10536", "K12251"),
    "M00916": ("K01875", "K01874", "K00626", "K00074", "K01692", "K00248", "K01034"),
}


def load_module_definitions(path: Path | None = None) -> dict[str, tuple[str, ...]]:
    """Load KEGG module -> KO definitions from TSV, or return built-in core modules."""
    if path is None or not path.exists():
        return dict(DEFAULT_KEGG_MODULES)
    defs: dict[str, tuple[str, ...]] = {}
    with path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            mod = (row.get("module") or "").strip()
            kos = tuple(sorted(set(KO_RE.findall(row.get("ko_ids") or ""))))
            if mod and kos:
                defs[mod] = kos
    return defs or dict(DEFAULT_KEGG_MODULES)


def _extract_kos_from_kofam(path: Path, bin_id: str) -> set[str]:
    kos: set[str] = set()
    with path.open() as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            # KofamScan detail-tsv: '*' marks hits passing adaptive threshold
            if parts[0].strip() == "*" and len(parts) >= 3:
                kos.update(KO_RE.findall(parts[2]))
            elif len(parts) >= 2 and not parts[0].startswith("*"):
                # Accept plain 2-col gene\tKO or detail lines without star when score >= thr
                if len(parts) >= 5:
                    try:
                        thr = float(parts[3])
                        score = float(parts[4])
                        if score >= thr:
                            kos.update(KO_RE.findall(parts[2]))
                    except ValueError:
                        pass
                else:
                    kos.update(KO_RE.findall(line))
    return kos


def collect_bin_kos(inputs: list[Path], default_bin_id: str = "sample") -> dict[str, set[str]]:
    """Parse KO sets grouped by bin_id from KofamScan, DRAM, or eggNOG annotation files."""
    bin_kos: dict[str, set[str]] = defaultdict(set)
    for path in inputs:
        if not path.exists() or path.stat().st_size == 0:
            continue
        name = path.name
        if name.endswith(".kofam.tsv") or "kofam" in name.lower():
            bid = name.replace(".kofam.tsv", "").removesuffix(".tsv") or default_bin_id
            bin_kos[bid].update(_extract_kos_from_kofam(path, bid))
            continue

        if "emapper" in name.lower():
            bid = name.split(".emapper")[0] or default_bin_id
            with path.open() as fh:
                for line in fh:
                    if line.startswith("#") or not line.strip():
                        continue
                    kos = KO_RE.findall(line)
                    if kos:
                        bin_kos[bid].update(kos)
            continue

        # Generic TSV (DRAM annotations.tsv or bin_id/ko_id TSV)
        with path.open() as fh:
            lines = [ln for ln in fh if ln.strip() and not ln.startswith("##")]
        if not lines:
            continue
        reader = csv.DictReader(lines, delimiter="\t")
        fields = reader.fieldnames or []
        if "fasta" in fields or "bin_id" in fields:
            bcol = "bin_id" if "bin_id" in fields else "fasta"
            for row in reader:
                bid = (row.get(bcol) or default_bin_id).strip()
                ko_val = " ".join(str(row.get(c, "")) for c in fields if "ko" in c.lower() or "kegg" in c.lower())
                kos = KO_RE.findall(ko_val)
                if kos:
                    bin_kos[bid].update(kos)
        else:
            bid = path.stem or default_bin_id
            for line in lines[1:]:
                bin_kos[bid].update(KO_RE.findall(line))
    return dict(bin_kos)


def summarize_pathways(
    bin_kos: dict[str, set[str]],
    module_defs: dict[str, tuple[str, ...]],
    bin_completeness: dict[str, float] | None = None,
) -> list[dict[str, str]]:
    """Compute observed module fullness and Bayesian genome-completeness-calibrated prior."""
    comp_map = bin_completeness or {}
    # Cohort-wide prevalence prior across bins for empirical shrinkage when genome is incomplete
    n_bins = max(len(bin_kos), 1)
    cohort_obs: dict[str, list[float]] = defaultdict(list)
    raw_obs: dict[tuple[str, str], float] = {}
    for bid, kos in sorted(bin_kos.items()):
        for mod, req in sorted(module_defs.items()):
            frac = len(kos.intersection(req)) / max(len(req), 1)
            raw_obs[(bid, mod)] = frac
            cohort_obs[mod].append(frac)

    rows: list[dict[str, str]] = []
    for bid in sorted(bin_kos):
        comp_frac = max(0.20, min(1.0, float(comp_map.get(bid, 85.0)) / 100.0))
        for mod in sorted(module_defs):
            obs = raw_obs[(bid, mod)]
            cohort_mean = sum(cohort_obs[mod]) / n_bins
            # Completeness-adjusted expectation + mild empirical Bayes shrinkage (alpha=0.15)
            debiased = min(1.0, obs / comp_frac) if obs > 0 else 0.0
            prior = max(0.0, min(1.0, 0.85 * debiased + 0.15 * cohort_mean * (1.0 - math.exp(-obs * 4.0))))
            if obs == 0.0:
                # Zero-observed prior comes strictly from completeness gap * cohort prevalence
                prior = max(0.0, min(1.0, (1.0 - comp_frac) * cohort_mean))
            rows.append(
                {
                    "bin_id": bid,
                    "module": mod,
                    "observed": f"{obs:.6f}",
                    "prior_calibrated": f"{prior:.6f}",
                }
            )
    return rows


def load_checkm2_completeness(paths: list[Path]) -> dict[str, float]:
    comp: dict[str, float] = {}
    for p in paths:
        if not p.exists():
            continue
        sid = p.name.replace(".checkm2.tsv", "").replace("_checkm2_quality.tsv", "")
        with p.open() as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                name = (row.get("Name") or "").strip()
                try:
                    val = float(row.get("Completeness", 0.0))
                except ValueError:
                    continue
                if name:
                    comp[name] = val
                    if sid:
                        comp[f"{sid}__{name}"] = val
                        comp[sid] = max(comp.get(sid, 0.0), val)
    return comp


def write_pathway_summary(
    annotation_paths: list[Path],
    output_path: Path,
    module_defs_path: Path | None = None,
    checkm2_paths: list[Path] | None = None,
    default_bin_id: str = "sample",
) -> int:
    module_defs = load_module_definitions(module_defs_path)
    bin_kos = collect_bin_kos(annotation_paths, default_bin_id=default_bin_id)
    comp = load_checkm2_completeness(checkm2_paths or [])
    rows = summarize_pathways(bin_kos, module_defs, bin_completeness=comp)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["bin_id", "module", "observed", "prior_calibrated"], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)
