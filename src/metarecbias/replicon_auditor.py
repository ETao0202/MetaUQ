"""Layer-3 Replicon-Aware Binning Cliff Auditor & Retention Uncertainty Quantification.

Addresses BOTH replicon failure modes proven empirically across MetaBAT2 & SemiBin2:
  1. Plasmid omission -> `unbinned_plasmid_rescue` with per-contig `rescue_confidence`
  2. Binned-plasmid wrong-host assignment -> `verify_plasmid_host_coabundance`
  3. Exact Wilson 95% confidence bounds on replicon retention & plasmid loss rates
"""
from __future__ import annotations

import csv
import math
from dataclasses import dataclass
from pathlib import Path

from src.schemas import REPLICON_CONTIG_COLS, REPLICON_SUMMARY_COLS


def _wilson_ci(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """Exact Wilson score 95% confidence interval for binomial proportion k/n."""
    if n <= 0:
        return 0.0, 1.0
    p = k / n
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (p + z2 / (2.0 * n)) / denom
    half = (z / denom) * math.sqrt((p * (1.0 - p) + z2 / (4.0 * n)) / n)
    return max(0.0, center - half), min(1.0, center + half)


@dataclass(frozen=True)
class RepliconAuditSummary:
    replicon_class: str
    total_contigs: int
    binned_contigs: int
    contig_retention: float
    retention_ci_low: float
    retention_ci_high: float
    loss_bound_low: float
    loss_bound_high: float
    total_bp: int
    binned_bp: int
    bp_retention: float
    unbinned_rescue_contigs: int
    rescued_feature_count: int


def _pearson_r(xs: list[float], ys: list[float]) -> float | None:
    if len(xs) < 3 or len(xs) != len(ys):
        return None
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    dx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    dy = math.sqrt(sum((y - my) ** 2 for y in ys))
    if dx < 1e-12 or dy < 1e-12:
        return None
    return num / (dx * dy)


def verify_plasmid_host_coabundance(
    annotated_contigs: list[dict[str, object]],
    coverage_matrix: dict[str, list[float]],
    min_corr: float = 0.70,
) -> list[dict[str, object]]:
    """Verify binned plasmids against their assigned bin's chromosomal cross-sample coverage."""
    bin_chr_vecs: dict[str, list[list[float]]] = {}
    for row in annotated_contigs:
        if row["replicon_class"] == "chromosome" and int(row["is_binned"]) == 1:
            vec = coverage_matrix.get(str(row["contig_id"]))
            if vec:
                bin_chr_vecs.setdefault(str(row["bin_id"]), []).append(vec)

    bin_host_profile: dict[str, list[float]] = {}
    for bid, vecs in bin_chr_vecs.items():
        k = len(vecs[0])
        bin_host_profile[bid] = [sum(v[i] for v in vecs) / len(vecs) for i in range(k)]

    updated: list[dict[str, object]] = []
    for row in annotated_contigs:
        rec = dict(row)
        if rec["metauq_action"] == "binned_plasmid_verify_host":
            p_vec = coverage_matrix.get(str(rec["contig_id"]))
            h_vec = bin_host_profile.get(str(rec["bin_id"]))
            r = _pearson_r(p_vec, h_vec) if (p_vec and h_vec) else None
            if r is not None:
                rec["host_coabundance_r"] = f"{r:.4f}"
                rec["metauq_action"] = (
                    "binned_plasmid_host_confirmed"
                    if r >= min_corr
                    else "binned_plasmid_host_mismatch_alert"
                )
            else:
                rec["host_coabundance_r"] = "NA"
        else:
            rec["host_coabundance_r"] = "NA"
        updated.append(rec)
    return updated


def load_feature_map(feature_table: Path | None) -> dict[str, list[str]]:
    if feature_table is None or not feature_table.exists():
        return {}
    fmap: dict[str, list[str]] = {}
    with feature_table.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            cid = str(r.get("contig_id", "")).strip()
            if not cid:
                continue
            if r.get("feature_label"):
                label = str(r["feature_label"]).strip()
            else:
                ft = str(r.get("feature_type", "FEAT")).strip()
                fn = str(r.get("feature_name", "unknown")).strip()
                label = f"{ft}:{fn}"
            fmap.setdefault(cid, []).append(label)
    return fmap


def audit_replicon_binning(
    contigs: list[dict[str, object]],
    plasmid_score_threshold: float = 0.70,
    feature_map: dict[str, list[str]] | None = None,
) -> tuple[list[dict[str, object]], list[RepliconAuditSummary]]:
    """Classify contigs into chromosome vs plasmid and compute binning cliff + Wilson 95% CI."""
    fmap = feature_map or {}
    annotated: list[dict[str, object]] = []
    buckets: dict[str, dict[str, int]] = {
        "chromosome": {"tot_n": 0, "bin_n": 0, "tot_bp": 0, "bin_bp": 0, "rescue": 0, "rfeat": 0},
        "plasmid": {"tot_n": 0, "bin_n": 0, "tot_bp": 0, "bin_bp": 0, "rescue": 0, "rfeat": 0},
    }

    for row in contigs:
        cid = str(row["contig_id"])
        length_bp = int(row["length_bp"])
        raw_bin = str(row.get("bin_id", "") or "").strip()
        is_binned = bool(raw_bin) and raw_bin.lower() not in {"unbinned", "none", "na", "."}

        explicit_cls = str(row.get("replicon_class", "") or "").strip().lower()
        p_score = float(row.get("plasmid_score", 0.0) or 0.0)
        if explicit_cls in {"plasmid", "chromosome"}:
            rcls = explicit_cls
            eff_score = p_score if p_score > 0.0 else (0.95 if rcls == "plasmid" else 0.05)
        else:
            rcls = "plasmid" if p_score >= plasmid_score_threshold else "chromosome"
            eff_score = p_score

        feats = fmap.get(cid, [])
        if rcls == "plasmid" and not is_binned:
            action = "unbinned_plasmid_rescue"
            # Calibrated rescue confidence combines geNomad posterior with contig-length support
            len_support = 1.0 - math.exp(-max(length_bp, 1) / 2500.0)
            rescue_conf = max(0.0, min(1.0, eff_score * (0.5 + 0.5 * len_support)))
        elif rcls == "plasmid" and is_binned:
            action = "binned_plasmid_verify_host"
            rescue_conf = 0.0
        elif is_binned:
            action = "binned_chromosome"
            rescue_conf = 0.0
        else:
            action = "unbinned_chromosome"
            rescue_conf = 0.0

        b = buckets[rcls]
        b["tot_n"] += 1
        b["tot_bp"] += length_bp
        if is_binned:
            b["bin_n"] += 1
            b["bin_bp"] += length_bp
        elif rcls == "plasmid":
            b["rescue"] += 1
            b["rfeat"] += len(feats)

        annotated.append(
            {
                "contig_id": cid,
                "length_bp": length_bp,
                "bin_id": raw_bin if is_binned else "unbinned",
                "replicon_class": rcls,
                "plasmid_score": f"{p_score:.4f}",
                "is_binned": int(is_binned),
                "metauq_action": action,
                "rescue_confidence": f"{rescue_conf:.4f}",
                "rescued_features": ";".join(feats) if action == "unbinned_plasmid_rescue" else "",
            }
        )

    summaries: list[RepliconAuditSummary] = []
    for rcls in ("chromosome", "plasmid"):
        b = buckets[rcls]
        ci_lo, ci_hi = _wilson_ci(b["bin_n"], b["tot_n"])
        summaries.append(
            RepliconAuditSummary(
                replicon_class=rcls,
                total_contigs=b["tot_n"],
                binned_contigs=b["bin_n"],
                contig_retention=(b["bin_n"] / b["tot_n"]) if b["tot_n"] else 0.0,
                retention_ci_low=ci_lo,
                retention_ci_high=ci_hi,
                loss_bound_low=max(0.0, 1.0 - ci_hi),
                loss_bound_high=min(1.0, 1.0 - ci_lo),
                total_bp=b["tot_bp"],
                binned_bp=b["bin_bp"],
                bp_retention=(b["bin_bp"] / b["tot_bp"]) if b["tot_bp"] else 0.0,
                unbinned_rescue_contigs=b["rescue"],
                rescued_feature_count=b["rfeat"],
            )
        )
    return annotated, summaries


def load_coverage_matrix(coverage_path: Path | None) -> dict[str, list[float]]:
    """Load cross-sample contig coverage vectors from generic TSV or JGI depth TSV."""
    if coverage_path is None or not coverage_path.exists():
        return {}
    matrix: dict[str, list[float]] = {}
    with coverage_path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = list(reader.fieldnames or [])
        if not fields:
            return {}
        id_col = "contigName" if "contigName" in fields else ("contig_id" if "contig_id" in fields else fields[0])
        if "contigName" in fields and "totalAvgDepth" in fields:
            # jgi_summarize_bam_contig_depths output: ignore variance columns (*-var) and metadata
            cov_cols = [
                c
                for c in fields
                if c not in {"contigName", "contigLen", "totalAvgDepth"} and not c.endswith("-var")
            ]
        else:
            cov_cols = [c for c in fields if c != id_col]
        if not cov_cols:
            return {}
        for row in reader:
            cid = str(row.get(id_col, "") or "").strip()
            if not cid:
                continue
            vec: list[float] = []
            for col in cov_cols:
                try:
                    vec.append(float(row.get(col, 0.0) or 0.0))
                except ValueError:
                    vec.append(0.0)
            matrix[cid] = vec
    return matrix


def run_replicon_audit_files(
    input_tsv: Path,
    out_contigs_tsv: Path,
    out_summary_tsv: Path,
    plasmid_score_threshold: float = 0.70,
    feature_table: Path | None = None,
    coverage_matrix_path: Path | None = None,
    min_host_corr: float = 0.70,
) -> list[RepliconAuditSummary]:
    """Run replicon binning audit and optional cross-sample plasmid-host coabundance verification."""
    with input_tsv.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    fmap = load_feature_map(feature_table)
    annotated, summaries = audit_replicon_binning(
        rows,
        plasmid_score_threshold=plasmid_score_threshold,
        feature_map=fmap,
    )
    cov_matrix = load_coverage_matrix(coverage_matrix_path)
    contig_cols = list(REPLICON_CONTIG_COLS)
    if cov_matrix:
        annotated = verify_plasmid_host_coabundance(annotated, cov_matrix, min_corr=min_host_corr)
        if "host_coabundance_r" not in contig_cols:
            contig_cols.append("host_coabundance_r")

    out_contigs_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_contigs_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=contig_cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(annotated)

    out_summary_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_summary_tsv.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(REPLICON_SUMMARY_COLS)
        for s in summaries:
            w.writerow(
                [
                    s.replicon_class,
                    s.total_contigs,
                    s.binned_contigs,
                    f"{s.contig_retention:.6f}",
                    f"{s.retention_ci_low:.6f}",
                    f"{s.retention_ci_high:.6f}",
                    f"{s.loss_bound_low:.6f}",
                    f"{s.loss_bound_high:.6f}",
                    s.total_bp,
                    s.binned_bp,
                    f"{s.bp_retention:.6f}",
                    s.unbinned_rescue_contigs,
                    s.rescued_feature_count,
                ]
            )
    return summaries
