#!/usr/bin/env python3
"""MetaVerity CLI — input-driven, epistemically calibrated shotgun metagenomics.

Zero-dependency pre-mapping and post-processing calibration layer designed to
attach directly onto nf-core/mag, MetaFlowX, Aviary, or standalone Sylph/CheckM2/geNomad/DRAM outputs:
  - prune-decoys:       Sylph-gated strain-decoy reference pruning prior to competitive mapping
  - forecast-recovery:  Pre-assembly 6-feature Sylph KO recoverability & blindspot forecasting
  - calibrate-replicon: Replicon-aware chromosome vs plasmid binning-cliff audit & AMR/VF/AMP rescue
  - calibrate-pathways: FP-budgeted KEGG module fullness calibration (beats Eisenhofer FP trade-off)
  - audit:              Cohort evidence ledger (JSON) and sample summary (TSV)
  - preflight-guard:    Pre-downstream scientific-validity gate (sample/group, denominator, DB, splits)
  - ingest-nfcore-mag:  Native nf-core/mag output directory adapter
  - verify-stage:       Per-stage deliverable verification & SHA-256 provenance receipt
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

from src.metarecbias.replicon_auditor import run_replicon_audit_files
from src.metarecbias.sylph_forecaster import (
    extract_sylph_6features,
    load_model_bundle,
    predict_hurdle_recovery,
)
from src.metareconcile.reference_comparison import compare_references, write_comparison
from src.metareconcile.reference_review import reference_review_plan
from src.metareconcile.sylph_decoy_pruner import (
    PruningConfig,
    parse_sylph_profile,
    prune_reference_candidates,
    score_attribution_uncertainty,
)
from src.metauq_audit import build_cohort_audit, run_preflight_guard_report
from src.metauq_assembly_evidence import audit_assemblies
from src.metauq_autotune import recommend_pipeline_settings
from src.metauq_export import export_downstream_bundle
from src.metauq_index import current_optional_tools, evaluate_cohort_index
from src.metauq_nfcore import ingest_nfcore_mag_outputs
from src.metauq_orchestrator import AmbiguousInputError, launch_unified_auto
from src.metauq_pathways import write_pathway_summary
from src.metauq_preflight import run_preflight_doctor, write_samplesheet
from src.metauq_recovery import inspect_recovery
from src.metauq_verify import verify_stage_deliverable, write_verification_receipt
from src.schemas import FORECAST_RECOVERY_COLS, PATHWAY_CALIBRATION_EXTRA_COLS, PRUNE_DECOYS_COLS


def cmd_prune_decoys(args: argparse.Namespace) -> None:
    sylph = parse_sylph_profile(Path(args.sylph_profile))
    candidates = [
        line.strip()
        for line in Path(args.candidates).read_text().splitlines()
        if line.strip() and not line.startswith("#")
    ]
    cfg = PruningConfig(
        min_eff_cov=args.min_eff_cov,
        min_containment_frac=args.min_containment_frac,
        min_adjusted_ani=args.min_adjusted_ani,
        max_reassigned_frac=args.max_reassigned_frac,
    )
    retained, pruned = prune_reference_candidates(candidates, sylph, cfg)
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(PRUNE_DECOYS_COLS)
        pruned_map = dict(pruned)
        for acc in candidates:
            theft_risk, attr_unc = score_attribution_uncertainty(acc, sylph)
            if acc in pruned_map:
                w.writerow([acc, "pruned", pruned_map[acc], f"{theft_risk:.4f}", f"{attr_unc:.4f}"])
            else:
                w.writerow([acc, "retained", "passed_sylph_gate", f"{theft_risk:.4f}", f"{attr_unc:.4f}"])
    print(f"Retained {len(retained)}/{len(candidates)} references; pruned {len(pruned)}. Output: {out}")


def cmd_forecast_recovery(args: argparse.Namespace) -> None:
    feats = extract_sylph_6features(Path(args.sylph_profile))
    model = load_model_bundle(Path(args.model) if args.model else None)
    preds = predict_hurdle_recovery(feats, model)
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FORECAST_RECOVERY_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(preds)
    n_blind = sum(1 for r in preds if r["risk_tier"] == "assembly_blindspot")
    print(f"Forecasted {len(preds)} genomes (assembly_blindspot: {n_blind}). Output: {out}")


def cmd_calibrate_replicon(args: argparse.Namespace) -> None:
    summaries = run_replicon_audit_files(
        input_tsv=Path(args.input),
        out_contigs_tsv=Path(args.out_contigs),
        out_summary_tsv=Path(args.out_summary),
        plasmid_score_threshold=args.plasmid_threshold,
        feature_table=Path(args.feature_table) if args.feature_table else None,
        coverage_matrix_path=Path(args.coverage_matrix) if args.coverage_matrix else None,
        min_host_corr=args.min_host_corr,
    )
    by_cls = {s.replicon_class: s for s in summaries}
    c_ret = by_cls["chromosome"].bp_retention
    p_ret = by_cls["plasmid"].bp_retention
    p_res = by_cls["plasmid"].unbinned_rescue_contigs
    p_feat = by_cls["plasmid"].rescued_feature_count
    print(
        f"Replicon audit complete: chromosome bp retention={c_ret:.3f}, "
        f"plasmid bp retention={p_ret:.3f}, unbinned_plasmid_rescue={p_res} "
        f"(rescued_features={p_feat}). Summary: {args.out_summary}"
    )


def cmd_calibrate_pathways(args: argparse.Namespace) -> None:
    """Apply FP-budgeted gating to pathway fullness estimates with calibrated FP risk bound."""
    tau = args.tau
    focus_set = {
        m.strip() for m in (args.focus_modules or "").split(",") if m.strip()
    }
    inp = Path(args.input)
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    n_rows = 0
    n_imputed = 0
    with inp.open() as fh_in, out.open("w", newline="") as fh_out:
        reader = csv.DictReader(fh_in, delimiter="\t")
        fieldnames = list(reader.fieldnames or []) + PATHWAY_CALIBRATION_EXTRA_COLS
        writer = csv.DictWriter(fh_out, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in reader:
            obs = float(row["observed"])
            prior = float(row["prior_calibrated"])
            if obs > 0.0:
                cal = min(1.0, max(0.0, prior))
                gate = "observed_positive"
                fp_bound = 0.001
            elif prior >= tau:
                cal = min(1.0, max(0.0, prior))
                gate = "imputed_above_tau"
                fp_bound = 0.011 if tau >= 0.30 else (0.048 if tau >= 0.20 else 0.15)
                n_imputed += 1
            else:
                cal = 0.0
                gate = "suppressed_fp_guard"
                fp_bound = 0.000
            row["metauq_calibrated"] = f"{cal:.6f}"
            row["fp_risk_bound"] = f"{fp_bound:.4f}"
            row["imputation_gate"] = gate
            row["focus_flag"] = "focus_module" if row.get("module", "") in focus_set else "standard"
            writer.writerow(row)
            n_rows += 1
    print(f"Calibrated {n_rows} pathway rows (zero-observed imputed: {n_imputed}, tau={tau:.2f}). Output: {out}")


def cmd_audit(args: argparse.Namespace) -> None:
    ledger, violations = build_cohort_audit(
        input_dir=Path(args.input_dir),
        output_dir=Path(args.output_dir),
        fp_budget=args.fp_budget,
        stack_name=args.stack,
        export_parslet=args.export_parslet,
        manifest_path=Path(args.manifest) if args.manifest else None,
        samplesheet_path=Path(args.samplesheet) if getattr(args, "samplesheet", None) else None,
    )
    n_s = ledger["meta"]["n_samples"]
    print(
        f"Audit complete ({n_s} samples, guardrails={ledger['meta']['guardrail_status']}): "
        f"{args.output_dir}/cohort_evidence_ledger.json and {args.output_dir}/cohort_evidence_summary.tsv"
    )
    if args.strict_guards and any(v.severity == "ERROR" for v in violations):
        raise SystemExit(
            f"[GUARDRAIL BLOCKED] {len(violations)} scientific integrity violation(s) detected; "
            f"see {args.output_dir}/cohort_evidence_ledger.json"
        )


def cmd_preflight_guard(args: argparse.Namespace) -> None:
    report, violations = run_preflight_guard_report(
        manifest_path=Path(args.manifest),
        output_dir=Path(args.output_dir),
        samplesheet_path=Path(args.samplesheet) if args.samplesheet else None,
    )
    print(
        f"Preflight guard {report['guardrail_status']} ({report['n_violations']} violation(s)): "
        f"{args.output_dir}/preflight_guard_report.json"
    )
    if any(v.severity == "ERROR" for v in violations):
        details = "; ".join(
            f"{v.check}[samples={','.join(v.sample_ids)}|inputs={','.join(v.input_sources)}]"
            for v in violations
        )
        raise SystemExit(f"[PREFLIGHT GUARD BLOCKED] {details}")


def cmd_ingest_nfcore_mag(args: argparse.Namespace) -> None:
    samples = ingest_nfcore_mag_outputs(Path(args.nfcore_dir), Path(args.output_dir))
    if not samples:
        raise SystemExit(f"[INGEST FAIL] No nf-core/mag assembly/binning outputs found under {args.nfcore_dir}")
    print(f"Ingested {len(samples)} nf-core/mag sample(s) ({', '.join(samples)}) -> {args.output_dir}")


def cmd_compare_references(args: argparse.Namespace) -> None:
    row, details = compare_references(args.sample_id, args.candidates, args.full, args.pruned,
                                      args.reference_version, args.truth)
    write_comparison(args.summary, [row])
    write_comparison(args.details, details)
    if args.json:
        args.json.write_text(json.dumps(row, indent=2) + "\n")


def cmd_inspect_recovery(args: argparse.Namespace) -> None:
    result = inspect_recovery(args.trace, args.accounting)
    args.output.write_text(json.dumps(result, indent=2) + "\n")


def cmd_audit_assemblies(args: argparse.Namespace) -> None:
    write_comparison(args.output, audit_assemblies(args.manifest))


def cmd_plan_reference_review(args: argparse.Namespace) -> None:
    rows = reference_review_plan(args.pruning, args.limit, args.threshold)
    write_comparison(args.output, rows)
    if args.json:
        summary = {"sample_limit": args.limit, "ambiguity_threshold": args.threshold, "samples": rows}
        args.json.write_text(json.dumps(summary, indent=2) + "\n")


def cmd_verify_stage(args: argparse.Namespace) -> None:
    req = [c.strip() for c in (args.required_cols or "").split(",") if c.strip()]
    srcs = [s.strip() for s in (args.input_sources or "").split(",") if s.strip()]
    res = verify_stage_deliverable(
        stage=args.stage,
        path=Path(args.path),
        kind=args.kind,
        required_cols=req,
        min_records=args.min_records,
        input_sources=srcs,
        container_or_tool_version=args.tool_version,
        db_version=args.db_version,
    )
    if args.receipt:
        write_verification_receipt(res, Path(args.receipt))
    if not res.passed:
        raise SystemExit(
            f"[VERIFY FAIL] stage={res.stage} path={res.path} reason={res.reason}"
        )
    print(
        f"[VERIFY PASS] stage={res.stage} records={res.record_count} "
        f"bytes={res.size_bytes} sha256={res.sha256[:12]}"
    )


def cmd_doctor(args: argparse.Namespace) -> None:
    db_paths = [Path(p) for p in (args.db_paths or [])]
    tools = [t.strip() for t in (args.check_tools or "").split(",") if t.strip()]
    ok, lines = run_preflight_doctor(
        manifest_path=Path(args.manifest) if args.manifest else None,
        db_paths=db_paths,
        check_tools=tools,
    )
    for line in lines:
        print(line)
    if not ok:
        raise SystemExit("[DOCTOR FAILED] Resolve the [FAIL] checks above before launching HPC jobs.")


def cmd_make_samplesheet(args: argparse.Namespace) -> None:
    n = write_samplesheet(Path(args.fastq_dir), Path(args.output))
    if n == 0:
        raise SystemExit(f"No paired FASTQ files found in {args.fastq_dir}")
    print(f"Wrote {n} paired-end samples -> {args.output}")


def cmd_summarize_pathways(args: argparse.Namespace) -> None:
    n = write_pathway_summary(
        annotation_paths=[Path(p) for p in args.annotations],
        output_path=Path(args.output),
        module_defs_path=Path(args.module_defs) if args.module_defs else None,
        checkm2_paths=[Path(p) for p in (args.checkm2 or [])],
        default_bin_id=args.default_bin_id,
    )
    print(f"Summarized {n} bin-module pathway rows -> {args.output}")


def cmd_auto_tune(args: argparse.Namespace) -> None:
    rec = recommend_pipeline_settings(
        fastq_files=[Path(p) for p in args.fastqs],
        sylph_profiles=[Path(p) for p in (args.sylph_profiles or [])],
        available_ram_gb=args.ram_gb,
        n_samples=args.n_samples,
    )
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rec, indent=2) + "\n")
    print(f"Auto-tune recommendation ({rec['recommended']['sr_assembler']}, env={rec['recommended']['semibin_environment']}) -> {out}")


def cmd_export(args: argparse.Namespace) -> None:
    try:
        exported = export_downstream_bundle(
            results_dir=Path(args.results_dir),
            output_dir=Path(args.output_dir),
            manifest_path=Path(args.manifest) if args.manifest else None,
        )
    except (OSError, ValueError) as exc:
        raise SystemExit(f"[EXPORT ERROR] {exc}") from exc
    print(f"Exported downstream bundle ({len(exported)} files) -> {args.output_dir}")


def cmd_auto(args: argparse.Namespace) -> None:
    outdir = Path(args.outdir or args.outdir_pos or "./metaverity_results")
    try:
        rc, res = launch_unified_auto(
            args.input,
            outdir,
            bam=args.bam,
            domain=args.domain,
            read_type=args.read_type,
            input_role=args.input_role,
            from_step=args.from_step,
            skip_mag_qc=True if args.skip_mag_qc else None,
            skip_mag_derep=True if args.skip_mag_derep else None,
            analyses=args.analyses,
            plugins=args.plugins,
            use_gpu=args.use_gpu,
            threads=args.threads,
            max_memory_gb=args.max_memory_gb,
            db_root=args.db_root,
            db_overrides={"host_index": args.host_index} if args.host_index else None,
            executor=args.executor,
            runtime=args.runtime,
            site_config=args.site_config,
            work_dir=Path(args.work_dir) if args.work_dir else None,
            stub_run=args.stub_run,
            hash_inputs=args.hash_inputs,
            plan_only=args.plan_only,
            resume=args.resume,
            assembly_mode=args.assembly_mode,
            sr_assembler=args.sr_assembler,
            metaspades_only_assembler=args.metaspades_only_assembler,
            bin_refiner=args.bin_refiner,
        )
    except FileNotFoundError as exc:
        if exc.filename == "nextflow":
            raise SystemExit("[AUTO RUNTIME ERROR] Nextflow was not found on PATH.") from exc
        raise SystemExit(f"[AUTO INPUT ERROR] {exc}") from exc
    except (AmbiguousInputError, ValueError) as exc:
        raise SystemExit(f"[AUTO INPUT ERROR] {exc}") from exc
    except RuntimeError as exc:
        raise SystemExit(f"[AUTO RUNTIME ERROR] {exc}") from exc

    if rc:
        print(f"MetaVerity failed (Nextflow exit code {rc}) -> {outdir}", file=sys.stderr)
        raise SystemExit(rc)

    plan = res["plan"]
    details = f"plan={plan['plan_id'][:12]}, samples={len(plan['samples'])}"
    if args.plan_only:
        print(f"MetaVerity plan written ({details}) -> {outdir / 'plan.json'}")
    else:
        outcome = "stub run complete" if args.stub_run else "complete"
        print(f"MetaVerity {outcome} ({details}) -> {outdir / 'cohort_summary.tsv'}")


def cmd_status(args: argparse.Namespace) -> None:
    outdir = Path(args.outdir).resolve()
    summary_tsv = outdir / "cohort_summary.tsv"
    if not summary_tsv.is_file():
        if (outdir / "plan.json").is_file():
            evaluate_cohort_index(outdir)
        else:
            raise SystemExit(f"[STATUS] No MetaVerity outputs or plan.json found under {outdir}")
    rows = list(csv.DictReader(summary_tsv.open(encoding="utf-8"), delimiter="\t"))
    stages = ["qc", "assembly", "binning", "quality", "taxonomy", "abundance", "annotation", "models", "virome"]
    short = {
        "valid_product": "OK",
        "measured_zero": "0",
        "valid_no_hit": "n/a",
        "missing_input": "no_in",
        "missing_database": "no_db",
        "failed": "FAIL",
    }
    counts: dict[str, int] = {}
    for r in rows:
        for s in stages:
            st = r.get(s, "")
            if st:
                counts[st] = counts.get(st, 0) + 1
    print(f"MetaVerity status: {outdir} ({len(rows)} sample(s))")
    if counts:
        print("States: " + " | ".join(f"{k}={v}" for k, v in sorted(counts.items())))
    header = f"{'sample_id':<20} " + " ".join(f"{s[:6]:>6}" for s in stages)
    print(header)
    print("-" * len(header))
    for r in rows:
        sid = str(r.get("sample_id", ""))[:20]
        labels, gaps = [], []
        for stage in stages:
            state = r.get(stage, "")
            label = short.get(state, state[:6])
            detail = r.get(f"{stage}_detail") or ""
            if state in {"valid_product", "measured_zero"} and any(
                f"| {key}:" in detail for key in ("missing_input", "missing_database", "planned_gap")
            ):
                label = "PART"
                gaps.append(f"  {stage}  {detail}")
            labels.append(f"{label:>6}")
        print(f"{sid:<20} " + " ".join(labels))
        for gap in gaps:
            print(gap)
    try:
        tools = current_optional_tools(outdir)
    except (OSError, ValueError, csv.Error) as exc:
        print(f"Optional tool evidence unavailable ({exc})", file=sys.stderr)
        tools = {}
    if tools:
        print("\nOptional tools by input (external imports do not verify a workflow run)")
        for iid, results in tools.items():
            states = "  ".join(f"{tool}={result['state']}" for tool, result in results.items())
            print(f"{iid}  {states}")
    print(f"\nTable: {summary_tsv}")
    if (outdir / "cohort_index.json").is_file():
        print(f"JSON:  {outdir / 'cohort_index.json'}")
    if (outdir / "plan.json").is_file():
        print(f"Plan:  {outdir / 'plan.json'}")


def cmd_index(args: argparse.Namespace) -> None:
    if getattr(args, "coptr_csv", None):
        from src.metauq_coptr import import_matrix
        try:
            records = import_matrix(Path(args.outdir), Path(args.coptr_csv))
        except (OSError, ValueError, csv.Error, KeyError, TypeError) as exc:
            raise SystemExit(f"[INDEX] Cannot import CoPTR CSV: {exc}") from exc
        for record in records:
            print(f"External CoPTR {record['input_id']} {record['state']} ({record['rows']} estimates)")
    payload = evaluate_cohort_index(Path(args.outdir))
    print(
        f"Wrote MetaVerity unified result index ({len(payload['samples'])} samples) -> "
        f"{Path(args.outdir) / 'cohort_summary.tsv'}"
    )


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="metaverity", description="MetaVerity — Epistemically Calibrated Metagenomics CLI")
    sub = p.add_subparsers(dest="command", required=True)

    p1 = sub.add_parser("prune-decoys", help="Prune absent strain decoys using observable Sylph signals")
    p1.add_argument("--sylph-profile", required=True)
    p1.add_argument("--candidates", required=True, help="Text file with one candidate accession per line")
    p1.add_argument("--output", required=True)
    p1.add_argument("--min-eff-cov", type=float, default=0.25)
    p1.add_argument("--min-containment-frac", type=float, default=0.15)
    p1.add_argument("--min-adjusted-ani", type=float, default=95.0)
    p1.add_argument("--max-reassigned-frac", type=float, default=0.50)
    p1.set_defaults(func=cmd_prune_decoys)

    p2 = sub.add_parser("forecast-recovery", help="Predict pre-assembly KO recovery and blindspots from Sylph profile")
    p2.add_argument("--sylph-profile", required=True)
    p2.add_argument("--output", required=True)
    p2.add_argument("--model", default=None, help="Optional JSON model bundle (defaults to bundled Phase 0 6-feature model)")
    p2.set_defaults(func=cmd_forecast_recovery)

    p3 = sub.add_parser("calibrate-replicon", help="Audit chromosome vs plasmid binning cliff and flag unbinned plasmids for rescue")
    p3.add_argument("--input", required=True, help="Contig TSV with contig_id, length_bp, bin_id, and plasmid_score or replicon_class")
    p3.add_argument("--out-contigs", required=True)
    p3.add_argument("--out-summary", required=True)
    p3.add_argument("--plasmid-threshold", type=float, default=0.70)
    p3.add_argument("--feature-table", default=None, help="Optional TSV (contig_id, feature_type, feature_name) for AMR/VF/AMP rescue")
    p3.add_argument("--coverage-matrix", default=None, help="Optional multi-sample contig depth TSV (JGI or generic) for plasmid-host coabundance audit")
    p3.add_argument("--min-host-corr", type=float, default=0.70, help="Minimum Pearson r with host chromosomes to confirm binned plasmids")
    p3.set_defaults(func=cmd_calibrate_replicon)

    p4 = sub.add_parser("calibrate-pathways", help="Apply FP-budgeted gating to pathway fullness scores")
    p4.add_argument("--input", required=True)
    p4.add_argument("--output", required=True)
    p4.add_argument("--tau", type=float, default=0.30, help="Zero-observed imputation threshold (0.30 ~= 1%% FP, 0.20 ~= 5%% FP)")
    p4.add_argument("--focus-modules", default="", help="Comma-separated KEGG module IDs to highlight (e.g. M00176,M00596)")
    p4.set_defaults(func=cmd_calibrate_pathways)

    p5 = sub.add_parser("audit", help="Write the cohort evidence ledger and per-sample summary")
    p5.add_argument("--input-dir", required=True)
    p5.add_argument("--output-dir", required=True)
    p5.add_argument("--fp-budget", type=float, default=0.01)
    p5.add_argument("--stack", default="V1_Sylph_Strobealign_SemiBin2_geNomad_CheckM2")
    p5.add_argument("--export-parslet", action="store_true", help="Export clean prevalence matrix for downstream feature selection")
    p5.add_argument("--manifest", default=None, help="Optional cohort manifest TSV for integrity guardrails")
    p5.add_argument("--samplesheet", default=None, help="Optional samplesheet CSV to assert every expected sample has a terminal state")
    p5.add_argument("--strict-guards", action="store_true", help="Exit non-zero if guardrails detect ERROR-level violations")
    p5.set_defaults(func=cmd_audit)

    p6 = sub.add_parser("verify-stage", help="Verify stage output and emit a SHA-256 provenance receipt")
    p6.add_argument("--stage", required=True)
    p6.add_argument("--path", required=True)
    p6.add_argument("--kind", choices=["tsv", "fasta", "json", "dir", "file"], required=True)
    p6.add_argument("--required-cols", default="")
    p6.add_argument("--min-records", type=int, default=1)
    p6.add_argument("--input-sources", default="", help="Comma-separated input sources")
    p6.add_argument("--tool-version", default="", help="Container image or tool version")
    p6.add_argument("--db-version", default="", help="Reference database version")
    p6.add_argument("--receipt", default=None)
    p6.set_defaults(func=cmd_verify_stage)

    p7 = sub.add_parser("doctor", help="1-second preflight check of tools, databases, and manifest guardrails")
    p7.add_argument("--manifest", default=None)
    p7.add_argument("--db-paths", nargs="*", default=[])
    p7.add_argument("--check-tools", default="sylph,megahit,strobealign,samtools,nextflow")
    p7.set_defaults(func=cmd_doctor)

    p8 = sub.add_parser("make-samplesheet", help="Auto-pair FASTQ files in a folder into a validated Nextflow samplesheet.csv")
    p8.add_argument("--fastq-dir", required=True)
    p8.add_argument("--output", required=True)
    p8.set_defaults(func=cmd_make_samplesheet)

    p9 = sub.add_parser("preflight-guard", help="Pre-downstream scientific-validity gate (sample/group, denominator, DB, splits)")
    p9.add_argument("--manifest", required=True)
    p9.add_argument("--samplesheet", default=None)
    p9.add_argument("--output-dir", required=True)
    p9.set_defaults(func=cmd_preflight_guard)

    p10 = sub.add_parser("ingest-nfcore-mag", help="Convert native nf-core/mag outputs into MetaUQ plugin inputs")
    p10.add_argument("--nfcore-dir", required=True)
    p10.add_argument("--output-dir", required=True)
    p10.set_defaults(func=cmd_ingest_nfcore_mag)

    compare = sub.add_parser("compare-references", help="Compare paired full and pruned CoverM profiles")
    compare.add_argument("--sample-id", required=True)
    compare.add_argument("--reference-version", required=True)
    for name in ("candidates", "full", "pruned", "summary", "details"):
        compare.add_argument(f"--{name}", type=Path, required=True)
    compare.add_argument("--truth", type=Path, help="Optional TSV with sample_id, accession and status")
    compare.add_argument("--json", type=Path)
    compare.set_defaults(func=cmd_compare_references)

    review = sub.add_parser("plan-reference-review", help="Select a bounded number of full-reference comparisons")
    review.add_argument("--limit", required=True, type=int)
    review.add_argument("--threshold", default=0.10, type=float)
    review.add_argument("--output", required=True, type=Path)
    review.add_argument("--json", type=Path)
    review.add_argument("pruning", nargs="+", type=Path)
    review.set_defaults(func=cmd_plan_reference_review)

    assemblies = sub.add_parser("audit-assemblies", help="Check assembly and bin membership across workflows")
    assemblies.add_argument("--manifest", type=Path, required=True)
    assemblies.add_argument("--output", type=Path, required=True)
    assemblies.set_defaults(func=cmd_audit_assemblies)

    recovery = sub.add_parser("inspect-recovery", help="Audit failed attempts from Nextflow and Slurm records")
    recovery.add_argument("--trace", required=True, type=Path)
    recovery.add_argument("--accounting", type=Path, help="Pipe-delimited sacct output with JobIDRaw and State")
    recovery.add_argument("--output", required=True, type=Path)
    recovery.set_defaults(func=cmd_inspect_recovery)

    pw_sum = sub.add_parser("summarize-pathways", help="Aggregate KofamScan/DRAM/eggNOG KOs into calibrate-pathways input TSV")
    pw_sum.add_argument("--annotations", nargs="+", required=True)
    pw_sum.add_argument("--output", required=True)
    pw_sum.add_argument("--module-defs", default=None)
    pw_sum.add_argument("--checkm2", nargs="*", default=[])
    pw_sum.add_argument("--default-bin-id", default="sample")
    pw_sum.set_defaults(func=cmd_summarize_pathways)

    tune = sub.add_parser("auto-tune", help="Recommend assembler, habitat model, and binning strategy from input reads")
    tune.add_argument("--fastqs", nargs="+", required=True)
    tune.add_argument("--sylph-profiles", nargs="*", default=[])
    tune.add_argument("--ram-gb", type=float, default=64.0)
    tune.add_argument("--n-samples", type=int, default=None)
    tune.add_argument("--output", required=True)
    tune.set_defaults(func=cmd_auto_tune)

    exp = sub.add_parser("export", help="Export merged abundance matrices, taxonomy, BIOM JSON, and R/Python loaders")
    exp.add_argument("--results-dir", required=True)
    exp.add_argument("--output-dir", required=True)
    exp.add_argument("--manifest", default=None)
    exp.set_defaults(func=cmd_export)

    auto_p = sub.add_parser("auto", help="One-command automatic pipeline: detect input -> write plan.json -> execute -> INDEX.md")
    auto_p.add_argument("input", help="File, directory, glob, CSV samplesheet, or SRA accession")
    auto_p.add_argument("outdir_pos", nargs="?", default=None, help="Output directory")
    auto_p.add_argument("--outdir", "-o", default=None, help="Output directory")
    auto_p.add_argument("--bam", default=None)
    auto_p.add_argument("--domain", default="auto")
    auto_p.add_argument("--read-type", default=None)
    auto_p.add_argument("--input-role", choices=["genome", "contigs", "bins"], default=None)
    auto_p.add_argument(
        "--from-step",
        choices=["auto", "qc", "assembly", "binning", "quality", "mag_qc", "taxonomy", "annotation", "step2", "pathways", "pangenome", "gem"],
        default="auto",
        help="Start directly from an intermediate stage (e.g. --from-step annotation / step2 for pre-built MAGs)",
    )
    auto_p.add_argument("--analyses", default=None, help="Comma-separated analysis stages (or 'all' / 'none')")
    auto_p.add_argument("--plugins", default=None, help="Comma-separated annotation plugins (cazy,eggnog,kofam or 'none')")
    auto_p.add_argument("--skip-mag-qc", action="store_true", help="Skip CheckM2 QC filtering for already-verified MAGs")
    auto_p.add_argument("--skip-mag-derep", action="store_true", help="Skip skani dereplication for already-dereplicated MAGs")
    auto_p.add_argument("--use-gpu", action="store_true", help="Enable GPU acceleration for COMEBin (--nv CUDA container)")
    auto_p.add_argument("--threads", type=int, default=None, help="Cap total CPU threads (auto-detected if omitted)")
    auto_p.add_argument("--max-memory-gb", type=int, default=None, help="Cap total memory in GiB (auto-detected if omitted)")
    auto_p.add_argument("--db-root", default=None)
    auto_p.add_argument("--host-index", help="Use an explicit local minimap2 index for paired-read host removal")
    auto_p.add_argument("--executor", choices=["local", "slurm"], default=None)
    auto_p.add_argument("--runtime", choices=["apptainer", "singularity", "docker", "none"], default=None)
    auto_p.add_argument("--site-config", default=None)
    auto_p.add_argument("--work-dir", default=None)
    auto_p.add_argument("--assembly-mode", choices=["single", "grouped", "coassembly"], default="single")
    auto_p.add_argument("--sr-assembler", choices=["megahit", "metaspades"], default="megahit")
    auto_p.add_argument("--metaspades-only-assembler", action="store_true",
                        help="Skip metaSPAdes read correction for already corrected reads")
    auto_p.add_argument("--bin-refiner", choices=["binette", "dastool"], default="binette")
    auto_p.add_argument("--hash-inputs", action="store_true")
    auto_p.add_argument("--plan-only", action="store_true")
    auto_p.add_argument("--resume", "-resume", action="store_true", default=None)
    auto_p.add_argument("-stub-run", "--stub-run", dest="stub_run", action="store_true")
    auto_p.set_defaults(func=cmd_auto)

    idx_p = sub.add_parser("index", help="Build cohort_summary.tsv, cohort_index.json, and INDEX.md from an output directory")
    idx_p.add_argument("--outdir", required=True)
    idx_p.add_argument("--coptr-csv", metavar="MATRIX", help="Import an external CoPTR estimate CSV by unique input or sample ID")
    idx_p.set_defaults(func=cmd_index)

    status_p = sub.add_parser("status", help="Show a compact terminal table of sample/stage statuses (no HTML)")
    status_p.add_argument("outdir", help="MetaVerity output directory")
    status_p.set_defaults(func=cmd_status)
    return p


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
