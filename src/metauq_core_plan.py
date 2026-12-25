"""Freeze and execute MetaUQ's multi-input core route."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from .metauq_catalogue_evidence import catalogue_evidence
from .metauq_refinement_evidence import binette_evidence
from .metauq_export import NRMAG_SUFFIX, merge_coverm_tables


REPO = Path(__file__).resolve().parents[1]
RUNTIMES = ("apptainer", "singularity", "docker")
PATH_OPTIONS = ("auto_db_root", "checkm2_db", "eukcc_db", "host_index")
BOOL_OPTIONS = (
    "skip_qc", "skip_fastp", "enable_fastqc", "skip_host_removal", "save_clean_reads",
    "enable_bin_refine", "enable_vamb", "enable_metabat2", "fungal_catalog",
)
CHOICES = {
    "auto_lr_binner": ("quickbin", "semibin2"),
    "lr_assembler": ("metamdbg", "myloasm", "flye", "hifiasm_meta"),
    "lr_polisher": ("none", "racon"),
    "auto_domain": ("auto", "bacteria", "archaea", "eukaryote", "fungi"),
    "assembly_mode": ("single", "grouped", "coassembly"),
    "sr_assembler": ("megahit", "metaspades"),
    "bin_refiner": ("binette", "dastool"),
    "dehoster": ("minimap2", "hostile"),
}
NUMBERS = {
    "fungal_min_completeness": float, "fungal_max_contamination": float,
    "auto_lr_min_length": int, "auto_lr_min_quality": int,
    "fastp_q": int, "fastp_min_len": int, "derep_ani": float, "derep_af": float,
    "mag_min_completeness": float, "mag_max_contamination": float,
    "coverm_min_covered_fraction": float,
}
STRINGS = ("semibin_environment", "db_version")
CORE_OPTIONS = {*PATH_OPTIONS, *BOOL_OPTIONS, *CHOICES, *NUMBERS, *STRINGS}


def boolean(value: str) -> bool:
    if value.lower() not in ("true", "false"):
        raise argparse.ArgumentTypeError("expected true or false")
    return value.lower() == "true"


def parser() -> argparse.ArgumentParser:
    cli = argparse.ArgumentParser(prog="metaverity")
    commands = cli.add_subparsers(dest="command", required=True)
    plan = commands.add_parser("plan", help="freeze a multi-input core plan")
    plan.add_argument("input", help="FASTQ directory, genome, or multi-input CSV")
    plan.add_argument("--preset", choices=["core"], default="core")
    plan.add_argument("--output", type=Path, default=Path("plan.json"))
    plan.add_argument("--no-overwrite", action="store_true", help="publish the plan only if the output does not exist")
    plan.add_argument("--outdir", type=Path, default=Path("results_metauq"))
    plan.add_argument("--work-dir", "-w", type=Path)
    plan.add_argument("--site-config", type=Path)
    plan.add_argument("--runtime", choices=[*RUNTIMES, "none"])
    plan.add_argument("--executor", choices=["local", "slurm"])
    plan.add_argument("--hash-inputs", action="store_true", help="verify SHA-256 of sequence and alignment inputs at plan and run time")
    plan.add_argument("-stub-run", action="store_true")
    for name in PATH_OPTIONS:
        plan.add_argument(f"--{name}", type=Path)
    for name in BOOL_OPTIONS:
        plan.add_argument(f"--{name}", type=boolean, nargs="?", const=True)
    for name, choices in CHOICES.items():
        plan.add_argument(f"--{name}", choices=choices)
    for name, number_type in NUMBERS.items():
        plan.add_argument(f"--{name}", type=number_type)
    for name in STRINGS:
        plan.add_argument(f"--{name}")
    run = commands.add_parser("run", help="execute a frozen multi-input core plan")
    run.add_argument("--plan", type=Path, required=True)
    run.add_argument("-resume", action="store_true")
    return cli


def file_digest(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(2**20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def workflow_digest() -> str:
    modules = REPO / "nextflow"
    paths = [REPO / "main.nf", REPO / "nextflow.config", *sorted(modules.rglob("*.nf")), *sorted(modules.rglob("*.py"))]
    digest = hashlib.sha256()
    for path in paths:
        digest.update(path.relative_to(REPO).as_posix().encode() + b"\0")
        digest.update(path.read_bytes() + b"\0")
    return digest.hexdigest()


def runner_fingerprints() -> dict[str, str]:
    return {name: file_digest(REPO / "src" / name)
            for name in ("metauq_core_plan.py", "metauq_export.py", "metauq_catalogue_evidence.py", "metauq_refinement_evidence.py", "metauq_verify.py", "schemas.py")}


def fingerprint(path: str, hash_content: bool = False) -> dict[str, int | str]:
    file = Path(path)
    stat = file.stat()
    if not file.is_file() or not stat.st_size:
        raise ValueError(f"expected a nonempty file: {file}")
    result: dict[str, int | str] = {"size": stat.st_size, "mtime_ns": stat.st_mtime_ns}
    if hash_content:
        result["sha256"] = file_digest(file)
        after = file.stat()
        if (stat.st_size, stat.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
            raise ValueError(f"input changed while hashing: {file}")
    return result


def plan_id(plan: dict) -> str:
    body = {key: value for key, value in plan.items() if key != "plan_id"}
    return hashlib.sha256(json.dumps(body, sort_keys=True, allow_nan=False).encode()).hexdigest()


def nextflow_command(execution: dict) -> list[str]:
    config = [str(REPO / "nextflow.config")]
    if execution["site_config"]:
        config.append(execution["site_config"]["path"])
    if any("," in path for path in config):
        raise ValueError("Nextflow configuration paths cannot contain commas")
    profile = ["slurm" if execution["executor"] == "slurm" else "standard"]
    if execution["runtime"] != "none":
        profile.append(execution["runtime"])
    command = ["nextflow", "-C", ",".join(config), "run", str(REPO),
               "-profile", ",".join(profile), "-ansi-log", "false"]
    if execution["stub_run"]:
        command.append("-stub-run")
    return command


def use_nextflow(command: list[str], parameters: dict, cwd: Path) -> int:
    with tempfile.TemporaryDirectory(prefix="metauq-params-") as directory:
        path = Path(directory) / "params.json"
        path.write_text(json.dumps(parameters, allow_nan=False), encoding="utf-8")
        return subprocess.run([*command, "-params-file", str(path)], cwd=cwd, check=False).returncode


def create_plan(args: argparse.Namespace) -> int:
    runtime = args.runtime or os.environ.get("METAVERITY_RUNTIME") or os.environ.get("METAUQ_RUNTIME") or next(
        (candidate for candidate in RUNTIMES if shutil.which(candidate)), None
    )
    executor = args.executor or os.environ.get("METAVERITY_EXECUTOR") or os.environ.get("METAUQ_EXECUTOR") or (
        "slurm" if shutil.which("sbatch") else "local"
    )
    if runtime not in (*RUNTIMES, "none"):
        raise ValueError("select --runtime docker, apptainer or singularity")
    if executor not in ("local", "slurm"):
        raise ValueError("select --executor local or slurm")
    if runtime == "none" and (not args.stub_run or executor != "local"):
        raise ValueError("--runtime none requires -stub-run and --executor local")
    site = args.site_config or os.environ.get("METAVERITY_SITE_CONFIG") or os.environ.get("METAUQ_SITE_CONFIG")
    site_config = None
    if site:
        path = Path(site).resolve(strict=True)
        site_config = {"path": str(path), "sha256": file_digest(path)}
    outdir = args.outdir.resolve()
    execution = {
        "executor": executor,
        "runtime": runtime,
        "stub_run": args.stub_run,
        "site_config": site_config,
        "outdir": str(outdir),
        "work_dir": str(args.work_dir.resolve() if args.work_dir else outdir / ".metauq" / "work"),
        "workflow_sha256": workflow_digest(),
        "runner_fingerprints": runner_fingerprints(),
    }
    options = {name: getattr(args, name) for name in CORE_OPTIONS if getattr(args, name) is not None}
    env_db_root = os.environ.get("METAVERITY_DB_ROOT") or os.environ.get("METAUQ_DB_ROOT")
    if "auto_db_root" not in options and env_db_root:
        options["auto_db_root"] = Path(env_db_root)
    for name in PATH_OPTIONS:
        if name in options:
            options[name] = str(options[name].resolve())
    parameters = {**options, "mode": "auto", "auto_analyses": "none", "outdir": str(outdir)}
    output = args.output.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".metauq-plan-", dir=output.parent) as directory:
        snapshot = Path(directory) / "plan.json"
        result = use_nextflow(nextflow_command(execution), {
            **parameters, "input": args.input, "plan_only": True, "core_plan_output": str(snapshot),
            "outdir": str(snapshot.parent / "preview"),
        }, Path.cwd())
        if result:
            return result
        if not snapshot.is_file():
            raise ValueError("Nextflow did not produce a core plan")
        plan = json.loads(snapshot.read_text(encoding="utf-8"))
        input_files = {path for sample in plan["samples"] for key, path in sample.items()
                       if key in {"fastq_1", "fastq_2", "genome", "long_reads", "contigs", "bam"}}
        tracked = input_files | set(plan["dependencies"])
        if output in {Path(path).resolve() for path in tracked} or output == Path(args.input).resolve():
            raise ValueError("plan output cannot replace an input file")
        plan.update(schema_version=1, preset="core", execution=execution, parameters=parameters,
                    file_fingerprints={path: fingerprint(path, args.hash_inputs and path in input_files) for path in sorted(tracked)})
        plan["plan_id"] = plan_id(plan)
        snapshot.write_text(json.dumps(plan, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        if args.no_overwrite:
            os.link(snapshot, output)
        else:
            snapshot.replace(output)
    print(f"Wrote {output} for {len(plan['samples'])} input records")
    return 0


def abundance_evidence(plan: dict, events: list[dict], results: Path) -> list[dict]:
    samples = {(row["sample_id"], row.get("library_id") or ""): row for row in plan["samples"]}
    observed = {}
    for row in events:
        if row["stage"] != "abundance":
            continue
        key = (row["sample_id"], row.get("library_id") or "")
        if key in observed or key not in samples:
            raise ValueError(f"unexpected or duplicate abundance event for {key}")
        observed[key] = row
    products = []
    for (sample, library), spec in samples.items():
        reads = any(spec.get(key) for key in ("fastq_1", "long_reads", "accession"))
        if not reads and not (spec.get("genome") or spec.get("contigs")):
            continue
        row = observed.get((sample, library))
        if row is None:
            raise ValueError(f"missing abundance outcome for {sample}/{library}")
        state = row["status"]
        if not reads:
            if state != "missing_reads":
                raise ValueError(f"expected missing_reads for {sample}/{library}")
            continue
        input_id = f"{sample}__{library}" if library else sample
        if state not in ("produced", "no_passing_mags") or row.get("detail") != input_id + NRMAG_SUFFIX:
            raise ValueError(f"invalid abundance outcome or product name for {input_id}")
        table = results / "v1_nrmag_quant" / row["detail"]
        genomes, _, values, empty = merge_coverm_tables([table], NRMAG_SUFFIX)
        if (state == "no_passing_mags" and not empty) or (state == "produced" and not values):
            raise ValueError(f"abundance content differs from {state} for {input_id}")
        products.append({"input_id": input_id, "state": state, "genome_rows": len(genomes),
                         "measured_values": len(values), "sha256": file_digest(table)})
    return products


def trace_evidence(plan: dict, trace: Path, ledger: Path) -> dict:
    observed, attempted = set(), set()
    terminal = {}
    counts = Counter()
    with trace.open() as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not {"name", "status", "exit"} <= set(reader.fieldnames or ()):
            raise ValueError("invalid execution trace header")
        for row in reader:
            state = row["status"]
            counts[state] += 1
            name = row["name"]
            process = name.split(" (", 1)[0].rsplit(":", 1)[-1]
            attempted.add(process)
            terminal[name] = state
            if (state == "COMPLETED" and row["exit"] == "0") or (state == "CACHED" and row["exit"] in ("0", "-", "")):
                observed.add(process)
            elif state not in ("FAILED", "ABORTED"):
                raise ValueError(f"unverified task state {state} for {row['name']}")
    unfinished = sorted(k for k, v in terminal.items() if v in {"FAILED", "ABORTED"})
    if unfinished:
        raise ValueError(f"terminal task failures in execution trace: {unfinished}")
    stages, conditional = set(plan["stages"]), set(plan["conditional_stages"])
    missing, extra = sorted(stages - conditional - observed), sorted(attempted - stages)
    if not observed or missing or extra:
        raise ValueError(f"trace differs from plan: missing mandatory stages {missing}, unexpected stages {extra}")
    with ledger.open() as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not {"sample_id", "stage", "status", "run_type"} <= set(reader.fieldnames or ()):
            raise ValueError("invalid input status ledger")
        run_type = "stub" if plan["execution"]["stub_run"] else "real"
        events = [row for row in reader if row["run_type"] == run_type and row["stage"] in ("input", "abundance")]
        validated = Counter((r["sample_id"], r.get("library_id") or "") for r in events
                            if r["stage"] == "input" and r["status"] == "validated")
    expected = Counter((r["sample_id"], r.get("library_id") or "") for r in plan["samples"])
    if not validated or validated != expected:
        raise ValueError("validated inputs do not match the planned biological samples and libraries")
    products = abundance_evidence(plan, events, ledger.parent.parent)
    return {"counts_by_task_status": dict(counts), "executed_stages": sorted(observed),
            "abundance_products": products,
            "unused_conditional_stages": sorted(conditional - observed), "validated_inputs": sum(validated.values()),
            "trace_sha256": file_digest(trace), "status_sha256": file_digest(ledger)}


def save_execution_receipt(path: Path, record: dict) -> None:
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(record, sort_keys=True, indent=2) + "\n")
    temp.replace(path)


def run_plan(args: argparse.Namespace) -> int:
    data = args.plan.read_text(encoding="utf-8")
    plan = json.loads(data)
    if not isinstance(plan, dict) or plan.get("schema_version") != 1 or plan.get("preset") != "core":
        raise ValueError("expected a schema version 1 multi-input core plan")
    if plan.get("plan_id") != plan_id(plan):
        raise ValueError("plan integrity check failed. Create a new plan instead of editing this file")
    execution = plan["execution"]
    options = plan["parameters"]
    if set(options) - (CORE_OPTIONS | {"mode", "auto_analyses", "outdir"}):
        raise ValueError("unexpected parameters in this core plan")
    site = execution["site_config"]
    if site and file_digest(Path(site["path"])) != site["sha256"]:
        raise ValueError("site config changed since planning. Create a new plan")
    if workflow_digest() != execution["workflow_sha256"]:
        raise ValueError("MetaUQ workflow changed since planning. Create a new plan")
    if "runner_fingerprints" in execution and execution["runner_fingerprints"] != runner_fingerprints():
        raise ValueError("MetaUQ core runner or abundance parser changed since planning. Create a new plan")
    for path, expected in plan["file_fingerprints"].items():
        if fingerprint(path, "sha256" in expected) != expected:
            raise ValueError(f"input or database changed since planning: {path}")
    if execution["executor"] == "slurm" and not shutil.which("sbatch"):
        raise ValueError("cannot find sbatch in PATH")
    runtime = execution["runtime"]
    if runtime != "none" and not shutil.which(runtime):
        raise ValueError(f"cannot find {runtime} in PATH")
    if runtime == "docker" and subprocess.run(
        ["docker", "info"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False
    ).returncode:
        raise ValueError("Docker is not running or this shell cannot connect to it")
    outdir = Path(execution["outdir"])
    session = outdir / ".metauq"
    session.mkdir(parents=True, exist_ok=True)
    with (session / "lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError(f"a run is already active for {outdir}") from exc
        saved = session / "plan.json"
        if saved.exists():
            saved_plan = json.loads(saved.read_text(encoding="utf-8"))
            if saved_plan.get("plan_id") != plan["plan_id"]:
                raise ValueError("output directory belongs to a different plan; choose a new --outdir")
            if saved_plan != plan:
                raise ValueError("saved execution plan differs from the verified input plan")
            if not args.resume:
                raise ValueError("this plan already has a run. Use -resume or make a plan for a new --outdir")
        else:
            if args.resume:
                raise ValueError("no existing run for this plan to resume")
            if (outdir / "auto" / "status.tsv").exists() or (outdir / "pipeline_info" / "execution_trace.tsv").exists():
                raise ValueError("output directory already has MetaUQ results; choose a new --outdir")
            saved.write_text(data, encoding="utf-8")
        command = [*nextflow_command(execution), "-w", execution["work_dir"]]
        if args.resume:
            command.append("-resume")
        trace = outdir / "pipeline_info" / "execution_trace.tsv"
        command.extend(["-with-trace", str(trace)])
        receipt = session / "execution_receipt.json"
        record = {"plan_id": plan["plan_id"], "state": "running", "resume": args.resume}
        save_execution_receipt(receipt, record)
        try:
            code = use_nextflow(command, {**options, "core_plan_input": str(saved)}, session)
            record["workflow_exit_code"] = code
            if code:
                record["state"] = "workflow_failed"
                return code
            record.update(trace_evidence(plan, trace, outdir / "auto" / "status.tsv"))
            record["catalogue_products"] = catalogue_evidence(plan, outdir, record["abundance_products"])
            record["refinement_products"] = binette_evidence(trace, outdir, execution["stub_run"])
            products = {"catalogue": record["catalogue_products"], "abundance": record["abundance_products"],
                        "refinement": record["refinement_products"]}
            digest = hashlib.sha256(json.dumps(products, sort_keys=True).encode()).hexdigest()
            checkpoint = session / "last_verified_products.json"
            measurement = {"plan_id": plan["plan_id"], "sha256": digest}
            all_cached = set(record["counts_by_task_status"]) == {"CACHED"}
            if args.resume and all_cached and checkpoint.is_file():
                if json.loads(checkpoint.read_text()) != measurement:
                    raise ValueError("Fully cached catalogue or abundance products changed since verification")
            save_execution_receipt(checkpoint, measurement)
            record["state"] = "verified"
            return 0
        except KeyboardInterrupt:
            record["state"] = "interrupted"
            raise
        except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
            record.update(state="verification_failed", detail=str(exc))
            raise
        finally:
            save_execution_receipt(receipt, record)


def main() -> None:
    args = parser().parse_args()
    action = create_plan if args.command == "plan" else run_plan
    try:
        code = action(args)
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
        print(f"MetaVerity: {exc}", file=sys.stderr)
        code = 2
    raise SystemExit(code)


if __name__ == "__main__":
    main()
