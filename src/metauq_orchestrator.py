"""Unified Input Recognizer, Ambiguity Guard, and Automatic `plan.json` Engine."""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
from dataclasses import replace
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from src.metauq_registry import REGISTRY_BY_ID, STEP_REGISTRY, StepSpec

FASTQ_RE = re.compile(r"^(.+?)[._-]R?([12])(?:[._-]([0-9]+))?\.(?:fq|fastq)(?:\.gz)?$", re.IGNORECASE)
ANY_FASTQ_RE = re.compile(r".+\.(?:fq|fastq)(?:\.gz)?$", re.IGNORECASE)
FASTA_RE = re.compile(r".+\.(?:fa|fna|fasta)(?:\.gz)?$", re.IGNORECASE)
SRA_RE = re.compile(r"^(?:SRR|ERR|DRR)[0-9]+$", re.IGNORECASE)
SAMPLE_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,79}$")
HIFI_HDR_RE = re.compile(r"^@m[^/\s]+/[0-9]+/ccs(?:/(?:fwd|rev))?(?:/[0-9]+_[0-9]+)?", re.IGNORECASE)
ONT_HDR_RE = re.compile(r"^@[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}", re.IGNORECASE)


DEFAULT_MICOM_MEDIUM = Path(__file__).resolve().parents[1] / "assets" / "default_micom_medium.tsv"

FROM_STEP_PROFILES: dict[str, dict[str, Any]] = {
    "auto": {"analyses": None, "skip_mag_qc": False, "skip_mag_derep": False, "default_fasta_role": None},
    "qc": {"analyses": None, "skip_mag_qc": False, "skip_mag_derep": False, "default_fasta_role": None},
    "assembly": {"analyses": None, "skip_mag_qc": False, "skip_mag_derep": False, "default_fasta_role": None},
    "binning": {"analyses": None, "skip_mag_qc": False, "skip_mag_derep": False, "default_fasta_role": None},
    "quality": {"analyses": None, "skip_mag_qc": False, "skip_mag_derep": False, "default_fasta_role": "genome"},
    "mag_qc": {"analyses": None, "skip_mag_qc": False, "skip_mag_derep": False, "default_fasta_role": "genome"},
    "taxonomy": {
        "analyses": "taxonomy,chimera,annotation,pathways,pangenome,gem,audit,export",
        "skip_mag_qc": True,
        "skip_mag_derep": True,
        "default_fasta_role": "genome",
    },
    "annotation": {
        "analyses": "annotation,pathways,pangenome,gem,taxonomy,chimera,audit,export",
        "skip_mag_qc": True,
        "skip_mag_derep": True,
        "default_fasta_role": "genome",
    },
    "step2": {
        "analyses": "annotation,pathways,pangenome,gem,taxonomy,chimera,audit,export",
        "skip_mag_qc": True,
        "skip_mag_derep": True,
        "default_fasta_role": "genome",
    },
    "pathways": {
        "analyses": "annotation,pathways,audit,export",
        "skip_mag_qc": True,
        "skip_mag_derep": True,
        "default_fasta_role": "genome",
    },
    "pangenome": {
        "analyses": "annotation,pangenome,audit,export",
        "skip_mag_qc": True,
        "skip_mag_derep": True,
        "default_fasta_role": "genome",
    },
    "gem": {
        "analyses": "gem,audit,export",
        "skip_mag_qc": True,
        "skip_mag_derep": True,
        "default_fasta_role": "genome",
    },
}


def _detect_host_resources(max_cpus: int | None = None, max_memory_gb: int | None = None) -> tuple[int, int]:
    """Return safe (cpus, memory_gb) from Slurm cgroups or host OS limits."""
    cpus = int(os.environ.get("SLURM_CPUS_ON_NODE") or (os.cpu_count() or 4))
    mem_gb: int | None = None
    slurm_mem = os.environ.get("SLURM_MEM_PER_NODE")
    slurm_mem_cpu = os.environ.get("SLURM_MEM_PER_CPU")
    if slurm_mem and slurm_mem.isdigit():
        mem_gb = max(4, int(int(slurm_mem) * 0.94) // 1024)
    elif slurm_mem_cpu and slurm_mem_cpu.isdigit():
        mem_gb = max(4, int(int(slurm_mem_cpu) * cpus * 0.94) // 1024)
    if mem_gb is None:
        meminfo = Path("/proc/meminfo")
        if meminfo.is_file():
            for line in meminfo.read_text(encoding="utf-8", errors="ignore").splitlines():
                if line.startswith("MemTotal:"):
                    kb = int(line.split()[1])
                    mem_gb = max(4, int((kb / (1024 * 1024)) * 0.90))
                    break
    if mem_gb is None:
        try:
            out = subprocess.check_output(["sysctl", "-n", "hw.memsize"], text=True, stderr=subprocess.DEVNULL).strip()
            mem_gb = max(4, int((int(out) / (1024 ** 3)) * 0.90))
        except (OSError, ValueError, subprocess.SubprocessError):
            mem_gb = 32
    if max_cpus and max_cpus > 0:
        cpus = min(cpus, max_cpus)
    if max_memory_gb and max_memory_gb > 0:
        mem_gb = min(mem_gb, max_memory_gb)
    return max(1, cpus), max(4, mem_gb)


def _write_auto_resource_config(path: Path, avail_cpus: int, avail_mem_gb: int) -> Path:
    """Emit host-clamped Nextflow limits so concurrent eggNOG/Bakta/GTDB-Tk jobs do not OOM."""
    eggnog_mem = min(avail_mem_gb, 72)
    bakta_mem = min(avail_mem_gb, 24)
    carveme_mem = min(avail_mem_gb, 10)
    plugin_mem = min(avail_mem_gb, 24)
    gunc_mem = min(avail_mem_gb, 32)
    gtdb_mem = min(avail_mem_gb, 160)
    high_mem = min(avail_mem_gb, 32)
    med_mem = min(avail_mem_gb, 16)
    eggnog_forks = max(1, min(4, avail_mem_gb // max(1, eggnog_mem)))
    bakta_forks = max(1, min(4, avail_mem_gb // 32))
    carveme_forks = max(1, min(6, avail_mem_gb // 16))
    plugin_forks = max(1, min(4, avail_mem_gb // 32))
    comebin_forks = max(1, min(4, avail_cpus // 8))
    lines = [
        f"executor.cpus = {avail_cpus}",
        f"executor.memory = {avail_mem_gb}.GB",
        "process {",
        "    withLabel: 'process_single' {",
        f"        cpus = {min(avail_cpus, 2)}",
        f"        memory = {{ Math.min({avail_mem_gb}, 4 * task.attempt).GB }}",
        "    }",
        "    withLabel: 'process_medium' {",
        f"        cpus = {min(avail_cpus, 4)}",
        f"        memory = {{ Math.min({avail_mem_gb}, {med_mem} * task.attempt).GB }}",
        "    }",
        "    withLabel: 'process_high' {",
        f"        cpus = {min(avail_cpus, 8)}",
        f"        memory = {{ Math.min({avail_mem_gb}, {high_mem} * task.attempt).GB }}",
        "    }",
        "    withName: '.*AUTO_.*EGGNOG.*' {",
        f"        cpus = {min(avail_cpus, 8)}",
        f"        memory = {{ Math.min({avail_mem_gb}, {eggnog_mem} * task.attempt).GB }}",
        f"        maxForks = {eggnog_forks}",
        "    }",
        "    withName: '.*AUTO_BAKTA_MAG|.*V1_BAKTA_ANNOTATE' {",
        f"        cpus = {min(avail_cpus, 4)}",
        f"        memory = {{ Math.min({avail_mem_gb}, {bakta_mem} * task.attempt).GB }}",
        f"        maxForks = {bakta_forks}",
        "    }",
        "    withName: '.*AUTO_CARVEME_MAG|.*V1_CARVEME_OR_GAPSEQ_GEM' {",
        f"        cpus = {min(avail_cpus, 4)}",
        f"        memory = {{ Math.min({avail_mem_gb}, {carveme_mem} * task.attempt).GB }}",
        f"        maxForks = {carveme_forks}",
        "    }",
        "    withName: '.*AUTO_DBCAN|.*AUTO_KOFAM' {",
        f"        cpus = {min(avail_cpus, 4)}",
        f"        memory = {{ Math.min({avail_mem_gb}, {plugin_mem} * task.attempt).GB }}",
        f"        maxForks = {plugin_forks}",
        "    }",
        "    withName: '.*AUTO_GUNC|.*V1_GUNC_CHIMERA' {",
        f"        cpus = {min(avail_cpus, 8)}",
        f"        memory = {{ Math.min({avail_mem_gb}, {gunc_mem} * task.attempt).GB }}",
        "        maxForks = 1",
        "    }",
        "    withName: '.*AUTO_GTDB_TK|.*V1_GTDBTK_CLASSIFY' {",
        f"        cpus = {min(avail_cpus, 8)}",
        f"        memory = {{ Math.min({avail_mem_gb}, {gtdb_mem} * task.attempt).GB }}",
        "        maxForks = 1",
        "    }",
        "    withName: '.*V1_COMEBIN_BIN' {",
        f"        cpus = {min(avail_cpus, 8)}",
        f"        maxForks = {comebin_forks}",
        "        time = { 24.h * task.attempt }",
        "    }",
        "}",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def resolve_container_runtime(runtime: str | None = None, *, stub_run: bool = False, allow_fallback: bool = False) -> str:
    """Resolve the active container runtime from explicit arg, env, or PATH."""
    if stub_run:
        return "none"
    explicit = runtime or os.environ.get("METAVERITY_RUNTIME") or os.environ.get("METAUQ_RUNTIME")
    if explicit:
        if explicit not in {"apptainer", "singularity", "docker", "none"}:
            raise ValueError("Invalid --runtime or METAVERITY_RUNTIME. Choose apptainer, singularity, docker, or none.")
        return explicit
    for candidate in ("apptainer", "singularity", "docker"):
        if shutil.which(candidate):
            return candidate
    if allow_fallback:
        return "apptainer"
    raise RuntimeError(
        "No container runtime found in PATH. Install or load Apptainer, Singularity, or Docker, or pass --runtime / METAVERITY_RUNTIME."
    )


class AmbiguousInputError(ValueError):
    """Raised when input type cannot be determined reliably without explicit user guidance."""


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(2**20), b""):
            h.update(chunk)
    return h.hexdigest()


def _stat_fingerprint(path: Path, compute_hash: bool = False) -> dict[str, Any]:
    st = path.stat()
    fp: dict[str, Any] = {"path": str(path), "size": st.st_size, "mtime_ns": st.st_mtime_ns}
    if compute_hash and path.is_file():
        fp["sha256"] = _sha256_file(path)
    elif path.is_dir():
        members = sorted(p for p in path.iterdir() if p.is_file())
        fp["dir_files"] = [{"name": p.name, "size": p.stat().st_size, "mtime_ns": p.stat().st_mtime_ns} for p in members[:200]]
    return fp


def _count_fasta_records(path: Path, limit: int = 25) -> int:
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    count = 0
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                count += 1
                if count >= limit:
                    break
    return count


def detect_fastq_platform(path: Path) -> str:
    """Return 'hifi', 'ont', or 'short' by inspecting up to 16 FASTQ records."""
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"FASTQ file is missing or empty: {path}")
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    lines: list[str] = []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for _ in range(64):
            ln = fh.readline()
            if not ln:
                break
            lines.append(ln.rstrip("\r\n"))
    if len(lines) < 4:
        raise ValueError(f"FASTQ file has no complete 4-line records: {path}")
    platforms: set[str] = set()
    for idx in range(0, len(lines) - 3, 4):
        hdr, seq, plus, qual = lines[idx], lines[idx + 1], lines[idx + 2], lines[idx + 3]
        if not hdr.startswith("@") or not seq or not plus.startswith("+") or len(seq) != len(qual):
            raise ValueError(f"Malformed FASTQ record in {path} at line {idx + 1}")
        toks = hdr.split()
        if HIFI_HDR_RE.match(toks[0]):
            platforms.add("hifi")
        elif ONT_HDR_RE.match(toks[0]) and any(re.match(r"^ch(?:=|:i:)[0-9]+$", t) for t in toks[1:]):
            platforms.add("ont")
        else:
            platforms.add("short")
    if len(platforms) > 1:
        raise AmbiguousInputError(
            f"FASTQ '{path}' mixes multiple platform header formats ({sorted(platforms)}). "
            "Split each platform into separate files or declare `read_type` explicitly in a CSV samplesheet."
        )
    return next(iter(platforms))


def _resolve_optional_file(base: Path, raw: str | None) -> str | None:
    if not raw or not raw.strip():
        return None
    p = Path(raw.strip())
    if not p.is_absolute():
        p = (base / p).resolve()
    else:
        p = p.resolve()
    if not p.exists():
        raise ValueError(f"Referenced input path does not exist: {p}")
    return str(p)


def _normalize_domain(raw: str | None, default: str = "auto") -> str:
    dom = (raw or default or "auto").strip().lower()
    if dom in ("fungi", "fungus", "eukarya"):
        return "eukaryote"
    if dom in ("bacteria", "archaea", "eukaryote", "virus", "auto"):
        return dom
    raise ValueError(f"Invalid domain '{raw}'. Choose auto, bacteria, archaea, eukaryote/fungi, or virus.")


def _find_third_party_layout(directory: Path) -> str | None:
    if (directory / "Assembly").is_dir() or (directory / "GenomeBinning").is_dir():
        return "nfcore_mag"
    if (directory / "megahit").is_dir() or (directory / "Megahit").is_dir() or (directory / "magscot").is_dir():
        return "tofu_maapo"
    if (directory / "BIN_REFINEMENT").is_dir() or (directory / "INITIAL_BINNING").is_dir() or (directory / "metawrap_bins").is_dir():
        return "metawrap"
    return None


def _discover_csv_inputs(csv_path: Path, default_domain: str, default_read_type: str | None) -> list[dict[str, Any]]:
    base = csv_path.parent
    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise ValueError(f"Samplesheet CSV is empty: {csv_path}")

    samples: list[dict[str, Any]] = []
    seen_ids: set[str] = set()
    for row_idx, row in enumerate(rows, start=2):
        sample_id = (row.get("sample_id") or "").strip()
        library_id = (row.get("library_id") or "").strip()
        if not sample_id or not SAMPLE_ID_RE.match(sample_id):
            raise ValueError(f"{csv_path}:{row_idx}: invalid or missing sample_id '{sample_id}'")
        if library_id and not SAMPLE_ID_RE.match(library_id):
            raise ValueError(f"{csv_path}:{row_idx}: invalid library_id '{library_id}'")
        input_id = f"{sample_id}__{library_id}" if library_id else sample_id
        if input_id.lower() in seen_ids:
            raise ValueError(f"{csv_path}:{row_idx}: duplicate input identifier '{input_id}' (add distinct library_id)")
        seen_ids.add(input_id.lower())

        p_single = (row.get("parent_library_id") or "").strip()
        p_multi = (row.get("parent_library_ids") or "").strip()
        if p_single and p_multi:
            raise ValueError(f"{csv_path}:{row_idx}: specify either parent_library_id or parent_library_ids, not both")
        parents = [p_single] if p_single else ([x.strip() for x in p_multi.split(";") if x.strip()] if p_multi else [])

        fq1 = _resolve_optional_file(base, row.get("fastq_1"))
        fq2 = _resolve_optional_file(base, row.get("fastq_2"))
        fq_se = _resolve_optional_file(base, row.get("single_reads") or row.get("fastq_se"))
        lr = _resolve_optional_file(base, row.get("long_reads"))
        acc = (row.get("accession") or "").strip().upper() or None
        contigs = _resolve_optional_file(base, row.get("contigs"))
        bam = _resolve_optional_file(base, row.get("bam"))
        genome = _resolve_optional_file(base, row.get("genome"))
        bins_dir = _resolve_optional_file(base, row.get("bins_dir"))
        viral_contigs = _resolve_optional_file(base, row.get("viral_contigs"))
        viral_bins_dir = _resolve_optional_file(base, row.get("viral_bins_dir"))
        genomad_dir = _resolve_optional_file(base, row.get("genomad_dir"))
        checkv_tsv = _resolve_optional_file(base, row.get("checkv_tsv"))
        gtdbtk_tsv = _resolve_optional_file(base, row.get("gtdbtk_tsv"))
        checkm2_tsv = _resolve_optional_file(base, row.get("checkm2_tsv"))

        if bool(fq1) != bool(fq2):
            raise ValueError(
                f"{csv_path}:{row_idx}: sample '{input_id}' supplied only one mate in fastq_1/fastq_2. "
                "For single-end reads use column `single_reads` (or `fastq_se`)."
            )
        if fq1 and fq_se:
            raise ValueError(f"{csv_path}:{row_idx}: choose either fastq_1/fastq_2 or single_reads per row.")

        rt_decl = (row.get("read_type") or default_read_type or "").strip().lower() or None
        if rt_decl and rt_decl not in ("short", "single", "hifi", "ont", "hybrid"):
            raise ValueError(f"{csv_path}:{row_idx}: unsupported read_type '{rt_decl}'.")
        if fq1 and rt_decl == "single":
            raise ValueError(f"{csv_path}:{row_idx}: fastq_1/fastq_2 pair cannot declare read_type=single.")

        lr_plat = None
        if lr:
            if rt_decl in ("hifi", "ont"):
                lr_plat = rt_decl
            else:
                detected = detect_fastq_platform(Path(lr))
                if detected == "short":
                    raise AmbiguousInputError(
                        f"{csv_path}:{row_idx}: long_reads '{lr}' does not look like PacBio HiFi or ONT; "
                        "set `read_type` to hifi or ont, or move it to `single_reads`."
                    )
                lr_plat = detected

        has_short = bool(fq1 or fq_se)
        if has_short and lr:
            source = "hybrid"
        elif fq1 and fq2:
            source = "short"
        elif fq_se:
            source = "short_se"
        elif lr:
            source = lr_plat or "ont"
        elif acc:
            if not SRA_RE.match(acc):
                raise ValueError(f"{csv_path}:{row_idx}: invalid SRA/ENA accession '{acc}'")
            source = "sra"
        elif contigs and bam:
            source = "contigs_bam"
        elif contigs:
            source = "contigs_only"
        elif bins_dir:
            if not Path(bins_dir).is_dir():
                raise ValueError(f"{csv_path}:{row_idx}: bins_dir is not a directory: {bins_dir}")
            bins = [p for p in Path(bins_dir).iterdir() if p.is_file() and FASTA_RE.match(p.name) and p.stat().st_size > 0]
            if not bins:
                raise ValueError(f"{csv_path}:{row_idx}: bins_dir contains no nonempty FASTA files: {bins_dir}")
            source = "bins_dir"
        elif genome:
            source = "genome"
        elif any((viral_contigs, viral_bins_dir, genomad_dir, checkv_tsv, gtdbtk_tsv, checkm2_tsv)):
            source = "external_artifacts"
        else:
            raise ValueError(
                f"{csv_path}:{row_idx}: sample '{input_id}' has no recognized inputs. "
                "Provide fastq_1+fastq_2, single_reads, accession, long_reads, contigs(+bam), bins_dir, genome, or artifact columns."
            )

        domain = _normalize_domain(row.get("domain"), default_domain)
        if (row.get("domain") or "").strip().lower() in ("fungi", "fungus"):
            declared_fungus = True
        else:
            declared_fungus = False

        reused = {
            k: v
            for k, v in {
                "contigs": contigs if source not in ("contigs_only", "contigs_bam") else contigs,
                "bam": bam,
                "bins_dir": bins_dir,
                "viral_contigs": viral_contigs,
                "viral_bins_dir": viral_bins_dir,
                "genomad_dir": genomad_dir,
                "checkv_tsv": checkv_tsv,
                "gtdbtk_tsv": gtdbtk_tsv,
                "checkm2_tsv": checkm2_tsv,
            }.items()
            if v is not None
        }
        files = {
            k: v
            for k, v in {
                "fastq_1": fq1,
                "fastq_2": fq2,
                "single_reads": fq_se,
                "long_reads": lr,
                "contigs": contigs,
                "bam": bam,
                "genome": genome,
                "bins_dir": bins_dir,
                "viral_contigs": viral_contigs,
                "viral_bins_dir": viral_bins_dir,
                "genomad_dir": genomad_dir,
                "checkv_tsv": checkv_tsv,
                "gtdbtk_tsv": gtdbtk_tsv,
                "checkm2_tsv": checkm2_tsv,
            }.items()
            if v is not None
        }
        samples.append(
            {
                "sample_id": sample_id,
                "library_id": library_id,
                "input_id": input_id,
                "parent_library_ids": parents,
                "group_id": (row.get("group_id") or "").strip() or None,
                "source": source,
                "long_read_platform": lr_plat,
                "domain": domain,
                "declared_fungus": declared_fungus,
                "accession": acc,
                "files": files,
                "reused_artifacts": reused,
            }
        )
    return samples


def _discover_fastq_collection(
    fastqs: list[Path],
    default_domain: str,
    default_read_type: str | None,
) -> list[dict[str, Any]]:
    paired_buckets: dict[str, dict[str, Any]] = {}
    se_or_long: list[tuple[Path, str]] = []

    for fq in sorted(fastqs):
        m = FASTQ_RE.match(fq.name)
        if m:
            stem, mate, suffix = m.group(1), m.group(2), m.group(3) or ""
            key = f"{stem}::{suffix}"
            paired_buckets.setdefault(key, {"stem": stem, "mates": {}})[ "mates" ][mate] = fq.resolve()
        else:
            plat = default_read_type if default_read_type in ("hifi", "ont") else detect_fastq_platform(fq)
            if default_read_type == "single":
                plat = "short"
            se_or_long.append((fq.resolve(), plat))

    samples_by_name: dict[str, dict[str, Any]] = {}
    for bucket in paired_buckets.values():
        mates = bucket["mates"]
        stem = bucket["stem"]
        if set(mates) == {"1", "2"}:
            samples_by_name[stem] = {
                "sample_id": stem,
                "library_id": "",
                "input_id": stem,
                "parent_library_ids": [],
                "group_id": None,
                "source": "short",
                "long_read_platform": None,
                "domain": default_domain,
                "declared_fungus": False,
                "accession": None,
                "files": {"fastq_1": str(mates["1"]), "fastq_2": str(mates["2"])},
                "reused_artifacts": {},
            }
        else:
            # Unpaired mate without partner -> treat as single-end short read unless declared long
            for fq in mates.values():
                plat = default_read_type if default_read_type in ("hifi", "ont") else detect_fastq_platform(fq)
                se_or_long.append((fq, plat))

    for fq, plat in se_or_long:
        stem = re.sub(r"\.(?:fq|fastq)(?:\.gz)?$", "", fq.name, flags=re.IGNORECASE)
        base_sample = re.sub(r"[._-](?:hifi|ont|nanopore|pacbio|se|single)$", "", stem, flags=re.IGNORECASE)
        if plat in ("hifi", "ont") and base_sample in samples_by_name and samples_by_name[base_sample]["source"] in ("short", "short_se"):
            # Automatic hybrid linkage when same sample prefix shares short + long reads!
            entry = samples_by_name[base_sample]
            entry["source"] = "hybrid"
            entry["long_read_platform"] = plat
            entry["files"]["long_reads"] = str(fq)
        else:
            src = "short_se" if plat == "short" else plat
            sid = stem if stem not in samples_by_name else f"{stem}_{src}"
            file_key = "single_reads" if src == "short_se" else "long_reads"
            samples_by_name[sid] = {
                "sample_id": sid,
                "library_id": "",
                "input_id": sid,
                "parent_library_ids": [],
                "group_id": None,
                "source": src,
                "long_read_platform": plat if src in ("hifi", "ont") else None,
                "domain": default_domain,
                "declared_fungus": False,
                "accession": None,
                "files": {file_key: str(fq)},
                "reused_artifacts": {},
            }
    return [samples_by_name[k] for k in sorted(samples_by_name)]


def discover_inputs(
    input_spec: str,
    *,
    bam: str | None = None,
    domain: str = "auto",
    read_type: str | None = None,
    input_role: str | None = None,
    from_step: str = "auto",
) -> list[dict[str, Any]]:
    """Recognize any user input (file, directory, CSV, SRA accession) and reject ambiguous bare FASTAs."""
    norm_step = from_step.strip().lower()
    if norm_step not in FROM_STEP_PROFILES:
        raise ValueError(f"Unsupported --from-step '{from_step}'. Choose from: {', '.join(FROM_STEP_PROFILES)}.")
    step_default_role = FROM_STEP_PROFILES[norm_step]["default_fasta_role"]
    eff_role = input_role or step_default_role
    norm_domain = _normalize_domain(domain)
    spec_str = input_spec.strip()
    if SRA_RE.match(spec_str):
        acc = spec_str.upper()
        return [
            {
                "sample_id": acc,
                "library_id": "",
                "input_id": acc,
                "parent_library_ids": [],
                "group_id": None,
                "source": "sra",
                "long_read_platform": None,
                "domain": norm_domain,
                "declared_fungus": False,
                "accession": acc,
                "files": {},
                "reused_artifacts": {},
            }
        ]

    path = Path(spec_str)
    if not path.exists():
        raise ValueError(f"Input path or accession does not exist: {spec_str}")
    path = path.resolve()

    if path.is_file():
        if path.name.lower().endswith(".csv"):
            return _discover_csv_inputs(path, norm_domain, read_type)
        if ANY_FASTQ_RE.match(path.name):
            return _discover_fastq_collection([path], norm_domain, read_type)
        if FASTA_RE.match(path.name):
            if bam:
                bam_path = Path(bam).resolve()
                if not bam_path.is_file() or bam_path.stat().st_size == 0:
                    raise ValueError(f"BAM file is missing or empty: {bam_path}")
                sid = re.sub(r"\.(?:fa|fna|fasta)(?:\.gz)?$", "", path.name, flags=re.IGNORECASE)
                return [
                    {
                        "sample_id": sid,
                        "library_id": "",
                        "input_id": sid,
                        "parent_library_ids": [],
                        "group_id": None,
                        "source": "contigs_bam",
                        "long_read_platform": None,
                        "domain": norm_domain,
                        "declared_fungus": False,
                        "accession": None,
                        "files": {"contigs": str(path), "bam": str(bam_path)},
                        "reused_artifacts": {"contigs": str(path), "bam": str(bam_path)},
                    }
                ]
            if not eff_role:
                n_rec = _count_fasta_records(path)
                hint = (
                    "It contains multiple sequences (>= %d), so it may be unbinned assembled `contigs` OR a fragmented `genome`."
                    if n_rec > 1
                    else "Clarify whether it is an unbinned assembly `contigs` or an external `genome`."
                )
                msg = hint % n_rec if "%d" in hint else hint
                raise AmbiguousInputError(
                    f"Ambiguous FASTA input '{path}'. {msg} "
                    "Pass `--input-role genome` (external MAG/isolate), `--input-role contigs` (assembly without BAM), "
                    "`--bam <file.bam>` (assembly + alignment), `--from-step annotation` (already QC'd MAG), or supply a CSV with column `genome` or `contigs`."
                )
            sid = re.sub(r"\.(?:fa|fna|fasta)(?:\.gz)?$", "", path.name, flags=re.IGNORECASE)
            if eff_role == "contigs":
                return [
                    {
                        "sample_id": sid,
                        "library_id": "",
                        "input_id": sid,
                        "parent_library_ids": [],
                        "group_id": None,
                        "source": "contigs_only",
                        "long_read_platform": None,
                        "domain": norm_domain,
                        "declared_fungus": False,
                        "accession": None,
                        "files": {"contigs": str(path)},
                        "reused_artifacts": {"contigs": str(path)},
                    }
                ]
            if eff_role == "genome":
                return [
                    {
                        "sample_id": sid,
                        "library_id": "",
                        "input_id": sid,
                        "parent_library_ids": [],
                        "group_id": None,
                        "source": "genome",
                        "long_read_platform": None,
                        "domain": norm_domain,
                        "declared_fungus": False,
                        "accession": None,
                        "files": {"genome": str(path)},
                        "reused_artifacts": {},
                    }
                ]
            raise ValueError(f"Unsupported --input-role '{eff_role}' for single FASTA file.")
        raise ValueError(f"Unsupported input file format: {path}")

    # Directory discovery
    layout = _find_third_party_layout(path)
    if layout:
        return [
            {
                "sample_id": path.name,
                "library_id": "",
                "input_id": path.name,
                "parent_library_ids": [],
                "group_id": None,
                "source": "external_artifacts",
                "external_layout": layout,
                "long_read_platform": None,
                "domain": norm_domain,
                "declared_fungus": False,
                "accession": None,
                "files": {"external_dir": str(path)},
                "reused_artifacts": {"external_dir": str(path)},
            }
        ]

    entries = sorted(p for p in path.iterdir() if p.is_file())
    fastqs = [p for p in entries if ANY_FASTQ_RE.match(p.name)]
    fastas = [p for p in entries if FASTA_RE.match(p.name)]
    bams = [p for p in entries if p.name.lower().endswith(".bam")]

    if fastqs and not fastas and not bams:
        return _discover_fastq_collection(fastqs, norm_domain, read_type)

    if len(fastas) == 1 and len(bams) == 1 and not fastqs:
        sid = re.sub(r"\.(?:fa|fna|fasta)(?:\.gz)?$", "", fastas[0].name, flags=re.IGNORECASE)
        return [
            {
                "sample_id": sid,
                "library_id": "",
                "input_id": sid,
                "parent_library_ids": [],
                "group_id": None,
                "source": "contigs_bam",
                "long_read_platform": None,
                "domain": norm_domain,
                "declared_fungus": False,
                "accession": None,
                "files": {"contigs": str(fastas[0]), "bam": str(bams[0])},
                "reused_artifacts": {"contigs": str(fastas[0]), "bam": str(bams[0])},
            }
        ]

    if fastas and not fastqs and not bams:
        if not eff_role:
            raise AmbiguousInputError(
                f"Directory '{path}' contains {len(fastas)} FASTA files and no BAM/FASTQ files. "
                "MetaVerity will not guess whether these FASTAs are a single sample's `bins_dir`, separate `genome`s, or assembled `contigs`. "
                "Pass `--input-role bins` (one sample's MAG bins directory), `--input-role genome` (each FASTA is a genome), "
                "`--from-step annotation` (jump directly to MAG annotation), `--input-role contigs` (assemblies without BAM), or supply a CSV samplesheet."
            )
        if eff_role == "bins":
            return [
                {
                    "sample_id": path.name,
                    "library_id": "",
                    "input_id": path.name,
                    "parent_library_ids": [],
                    "group_id": None,
                    "source": "bins_dir",
                    "long_read_platform": None,
                    "domain": norm_domain,
                    "declared_fungus": False,
                    "accession": None,
                    "files": {"bins_dir": str(path)},
                    "reused_artifacts": {"bins_dir": str(path)},
                }
            ]
        key = "contigs" if eff_role == "contigs" else "genome"
        src = "contigs_only" if eff_role == "contigs" else "genome"
        out: list[dict[str, Any]] = []
        for fa in fastas:
            sid = re.sub(r"\.(?:fa|fna|fasta)(?:\.gz)?$", "", fa.name, flags=re.IGNORECASE)
            out.append(
                {
                    "sample_id": sid,
                    "library_id": "",
                    "input_id": sid,
                    "parent_library_ids": [],
                    "group_id": None,
                    "source": src,
                    "long_read_platform": None,
                    "domain": norm_domain,
                    "declared_fungus": False,
                    "accession": None,
                    "files": {key: str(fa)},
                    "reused_artifacts": {key: str(fa)} if key == "contigs" else {},
                }
            )
        return out

    # Support multi-sample MAG directories: <root>/<sample_id>/*.fa
    if not fastqs and not fastas and not bams and eff_role in ("bins", "genome"):
        sub_bins = []
        for sub in sorted(p for p in path.iterdir() if p.is_dir()):
            sub_fastas = [f for f in sub.iterdir() if f.is_file() and f.stat().st_size > 0 and FASTA_RE.match(f.name)]
            if sub_fastas:
                sub_bins.append(
                    {
                        "sample_id": sub.name,
                        "library_id": "",
                        "input_id": sub.name,
                        "parent_library_ids": [],
                        "group_id": None,
                        "source": "bins_dir",
                        "long_read_platform": None,
                        "domain": norm_domain,
                        "declared_fungus": False,
                        "accession": None,
                        "files": {"bins_dir": str(sub)},
                        "reused_artifacts": {"bins_dir": str(sub)},
                    }
                )
        if sub_bins:
            return sub_bins

    raise AmbiguousInputError(
        f"Directory '{path}' contains mixed or unsupported inputs "
        f"(fastqs={len(fastqs)}, fastas={len(fastas)}, bams={len(bams)}). "
        "Supply a CSV samplesheet to explicitly link multiple files/libraries per sample."
    )


def discover_default_db_root(explicit: str | Path | None = None) -> str | None:
    """Resolve DB root from explicit arg, env vars, or common local database directories."""
    if explicit:
        return str(explicit)
    env_val = os.environ.get("METAVERITY_DB_ROOT") or os.environ.get("METAUQ_DB_ROOT")
    if env_val:
        return env_val
    candidates = [
        Path.cwd() / "databases",
        Path.cwd() / "metaverity_db",
        Path.cwd() / "metaverity-databases",
        Path.home() / "metaverity_db",
        Path.home() / "metaverity-databases",
    ]
    for cand in candidates:
        if cand.is_dir() and any(cand.iterdir()):
            return str(cand.resolve())
    return None


def _humann_db_problem(root: Path) -> str | None:
    """Check the pinned HUMAnN 3.9 data layout, including optional local MetaPhlAn."""
    choco = root / "chocophlan"
    if any(choco.glob("SGB*_pangenome*.fna*")):
        return "incompatible_database (humann_db: HUMAnN 4 SGB files require replacement with v201901_v31)"
    if not any(p.is_file() and p.stat().st_size for p in choco.glob("*v201901_v31.ffn*")):
        return "missing_database (humann_db/chocophlan: need v201901_v31)"
    if not any(p.is_file() and p.stat().st_size for p in (root / "uniref").glob("*201901*.dmnd")):
        return "missing_database (humann_db/uniref: need a HUMAnN 3 UniRef DIAMOND index)"
    markers = root / "metaphlan"
    if markers.exists() or markers.is_symlink():
        indexes = list(markers.glob("mpa_*.pkl"))
        parts = ("1", "2", "3", "4", "rev.1", "rev.2")
        if len(indexes) != 1 or not indexes[0].is_file() or not indexes[0].stat().st_size:
            return "missing_database (humann_db/metaphlan: expected exactly one mpa_*.pkl)"
        if not indexes[0].name.startswith(("mpa_v3", "mpa_vJun23_")):
            return "incompatible_database (HUMAnN 3.9 needs MetaPhlAn v3 or vJun23)"
        if not any(all((p := markers / f"{indexes[0].stem}.{part}.{ext}").is_file()
                       and p.stat().st_size for part in parts) for ext in ("bt2l", "bt2")):
            return "missing_database (humann_db/metaphlan: incomplete Bowtie 2 index)"
    return None


def scan_databases(db_root: str | Path | None, overrides: dict[str, str | None] | None = None) -> dict[str, dict[str, Any]]:
    """Inspect METAVERITY_DB_ROOT and explicit overrides to determine available vs missing DBs."""
    root = Path(db_root).resolve() if db_root else None
    ovr = overrides or {}
    specs: dict[str, tuple[str, str | None]] = {
        "checkm2_db": ("checkm2_db", None),
        "gtdbtk_db": ("gtdbtk_db", "metadata/metadata.txt"),
        "gunc_db": ("gunc_db/gunc_db_progenomes2.1.dmnd", None),
        "bakta_db": ("bakta_db", "version.json"),
        "eggnog_db": ("eggnog_db", "eggnog.db"),
        "metaeuk_proteins": ("metaeuk_proteins.faa", None),
        "dbcan_db": ("dbcan_db", "CAZy.dmnd"),
        "kofam_db": ("kofam_db", "ko_list"),
        "genomad_db": ("genomad_db", "version.txt"),
        "checkv_db": ("checkv_db", "genome_db"),
        "eukcc_db": ("eukcc_db", "db_base/db_info.json"),
        "sylph_db": ("gtdb-r220-c200-dbv1.syldb", None),
        "singlem_db": ("singlem_db", "CONTENTS.json"),
        "humann_db": ("humann_db", None),
        "kraken2_db": ("kraken2_db", "hash.k2d"),
        "iphop_db": ("iphop_db", None),
        "micom_medium": ("micom_medium.tsv", None),
        "host_index": ("host_index.mmi", None),
    }
    res: dict[str, dict[str, Any]] = {}
    for key, (rel, marker) in specs.items():
        cfg = ovr.get(key)
        cand = Path(cfg).resolve() if cfg else (root / rel if root else None)
        avail = False
        used_bundled = False
        if cand is not None:
            if key == "checkm2_db" and cand.is_dir():
                for sub in (cand / "uniref100.KO.1.dmnd", cand / "CheckM2_database" / "uniref100.KO.1.dmnd"):
                    if sub.is_file() and sub.stat().st_size:
                        cand = sub
                        avail = True
                        break
            elif key == "checkm2_db" and cand.is_file():
                avail = cand.stat().st_size > 0
            elif key == "metaeuk_proteins":
                avail = cand.is_file() and cand.stat().st_size > 0
            elif marker:
                if cand.is_dir() and (cand / marker).exists():
                    avail = True
                elif cand.is_dir():
                    nested = [d for d in cand.iterdir() if d.is_dir() and (d / marker).exists()]
                    if len(nested) == 1:
                        cand = nested[0]
                        avail = True
            else:
                avail = cand.is_file() or (cand.is_dir() and any(cand.iterdir()))
        if not avail and key == "micom_medium" and cfg is None and DEFAULT_MICOM_MEDIUM.is_file():
            cand = DEFAULT_MICOM_MEDIUM
            avail = True
            used_bundled = True
        reason = "bundled_default" if used_bundled else ("ready" if avail else f"missing_database ({key})")
        if avail and key == "kraken2_db" and cand is not None:
            for part in ("hash.k2d", "opts.k2d", "taxo.k2d"):
                if not (cand / part).is_file() or not (cand / part).stat().st_size:
                    avail, reason = False, f"missing_database (kraken2_db/{part})"
                    break
        if avail and key == "singlem_db" and cand is not None:
            # Both the Zenodo .zb wrapper and the metapackage have CONTENTS.json.
            if (cand / "payload_directory" / "CONTENTS.json").is_file():
                cand = cand / "payload_directory"
        if avail and key == "humann_db" and cand is not None:
            problem = _humann_db_problem(cand)
            if problem:
                avail, reason = False, problem
        res[key] = {
            "available": avail,
            "path": str(cand) if avail and cand is not None else None,
            "reason": reason,
        }
    return res


def _sample_available_slots(sample: dict[str, Any], cohort_samples: list[dict[str, Any]]) -> set[str]:
    src = sample["source"]
    reused = sample.get("reused_artifacts", {})
    dom = sample["domain"]
    bio_id = sample["sample_id"]
    same_bio_has_reads = any(
        s["sample_id"] == bio_id and s["source"] in ("short", "short_se", "sra", "hifi", "ont", "hybrid")
        for s in cohort_samples
    )
    slots: set[str] = set()
    if src == "sra":
        slots |= {"accession", "short_reads", "clean_short", "any_reads", "sylph_profile", "singlem_profile"}
    if src in ("short", "short_se", "hybrid"):
        slots |= {"short_reads", "clean_short", "any_reads", "sylph_profile", "singlem_profile"}
    if src in ("hifi", "ont", "hybrid"):
        slots |= {"long_reads", "clean_long", "any_reads"}
    if src in ("short", "short_se", "sra", "hifi", "ont", "hybrid", "contigs_bam"):
        slots |= {
            "contigs",
            "bam",
            "candidate_bins",
            "candidate_genomes",
            "viral_contigs",
            "vamb_bins_or_contigs",
            "genomad_summary",
            "abundance",
        }
    if src == "contigs_only":
        slots |= {"contigs", "viral_contigs", "genomad_summary"}
        if same_bio_has_reads:
            slots |= {"any_reads", "bam", "candidate_bins", "candidate_genomes", "abundance"}
    if src in ("bins_dir", "genome"):
        slots |= {"candidate_genomes"}
        if same_bio_has_reads:
            slots |= {"any_reads", "abundance"}
    if src == "external_artifacts":
        ext_path = sample.get("files", {}).get("external_dir")
        expanded = _expand_third_party_dir(Path(ext_path), dom) if ext_path else []
        if any("bins_dir" in row for row in expanded) or not expanded:
            slots |= {"candidate_genomes"}
        if any("contigs" in row for row in expanded):
            slots |= {"contigs", "viral_contigs", "genomad_summary"}
        if same_bio_has_reads:
            slots |= {"any_reads", "abundance"}
    if "contigs" in reused:
        slots.add("contigs")
    if "bam" in reused:
        slots.add("bam")
    if "bins_dir" in reused:
        slots.add("candidate_genomes")
    if "viral_contigs" in reused or "genomad_dir" in reused:
        slots.add("viral_contigs")
        slots.add("viral_contigs_or_external")

    # Domain filtering determines downstream prok/bacterial/euk slots
    if dom in ("auto", "bacteria", "archaea"):
        slots |= {"prok_genomes", "accepted_mags", "nrmag_catalog"}
    if dom in ("auto", "bacteria"):
        slots |= {"bacterial_reps", "bacterial_proteins", "bakta_gffs", "kofam_out", "gem_xml"}
    if dom in ("auto", "eukaryote"):
        slots |= {"euk_genomes"}
    return slots


def _auto_options(analyses: str, plugins: str | None) -> tuple[str, str, set[str]]:
    """Normalize CLI selections and mirror the optional gates in auto_analysis.nf."""
    requested = [item.strip().lower() for item in analyses.split(",")]
    choices = set(requested)
    if "" in choices or len(choices) != len(requested) or (len(choices) > 1 and choices & {"all", "none"}):
        raise ValueError("--analyses expects all, none, or a list of distinct analysis names")
    allowed = {"all", "none", "annotation", "gem", "community", "virome", "compare",
               "taxonomy", "chimera", "euk_binning", "forecast", "pathways", "strains",
               "pangenome", "singlem", "humann", "kraken2", "audit", "export"}
    if choices - allowed:
        raise ValueError("Unknown --analyses selection: " + ", ".join(sorted(choices - allowed)))
    if plugins is None:
        # The full and annotation profiles include all three plugins. A targeted
        # request without annotation should not silently enable those branches.
        plugins = "cazy,eggnog,kofam" if choices & {"all", "annotation"} else (
            "kofam" if "pathways" in choices else "none"
        )
    plugin_list = [item.strip().lower() for item in plugins.split(",")]
    if plugin_list in (["none"], [""]):
        plugin_list = []
    enabled_plugins = set(plugin_list)
    if len(enabled_plugins) != len(plugin_list) or enabled_plugins - {"cazy", "eggnog", "kofam"}:
        raise ValueError("--plugins expects none or a distinct subset of cazy,eggnog,kofam")

    # Nextflow's all preset omits explicitly requested read profilers. The
    # Python launcher has also historically enabled SingleM in the full preset.
    full = "all" in choices
    forecast = full or bool(choices & {"compare", "forecast"})
    selected = {
        "sylph_profile": forecast,
        "forecast_recovery": forecast,
        "singlem_profile": full or "singlem" in choices,
        "singlem_appraise": full or "singlem" in choices,
        "kraken2_profile": "kraken2" in choices,
        "humann_profile": "humann" in choices,
        "binning_euk": full or "euk_binning" in choices,
        "gunc_chimera": full or "chimera" in choices,
        "taxonomy_gtdbtk": full or "taxonomy" in choices,
        "annotate_bakta": full or bool(choices & {"annotation", "pathways", "pangenome"} or enabled_plugins),
        "annotate_eggnog": "eggnog" in enabled_plugins,
        "annotate_dbcan": "cazy" in enabled_plugins,
        "annotate_kofam": "kofam" in enabled_plugins,
        "pathway_calibration": (full or "pathways" in choices) and "kofam" in enabled_plugins,
        "pangenome_panaroo": full or "pangenome" in choices,
        "gem_carveme": full or bool(choices & {"gem", "community"}),
        "community_micom": full or "community" in choices,
        "export_bundle": full or "export" in choices,
    }
    excluded = {step_id for step_id, enabled in selected.items() if not enabled}
    if not full and "virome" not in choices:
        excluded.update(spec.step_id for spec in STEP_REGISTRY if spec.stage_group == "virome")
    return ",".join(requested), ",".join(plugin_list) or "none", excluded


def evaluate_sample_step(
    spec: StepSpec,
    sample: dict[str, Any],
    cohort_samples: list[dict[str, Any]],
    dbs: dict[str, dict[str, Any]],
    *,
    skip_mag_qc: bool = False,
    skip_mag_derep: bool = False,
    excluded_steps: set[str] | None = None,
    prebuilt_entry: bool = False,
) -> dict[str, Any]:
    """Classify a planned `(sample, step)` state deterministically."""
    skip_reason = None
    if skip_mag_qc and spec.step_id == "quality_checkm2":
        skip_reason = "Skipped CheckM2 MAG QC (--from-step / --skip-mag-qc)."
    elif skip_mag_derep and spec.step_id == "derep_nrmag":
        skip_reason = "Skipped MAG dereplication (--from-step / --skip-mag-derep)."
    elif prebuilt_entry and sample["source"] in ("genome", "bins_dir") and spec.stage_group == "binning":
        skip_reason = "Using pre-built MAGs at the requested --from-step entry."
    elif excluded_steps and spec.step_id in excluded_steps:
        skip_reason = "Not selected by the active --from-step, --analyses and --plugins options."
    if skip_reason:
        return {
            "status": "skipped_by_user",
            "reason": skip_reason,
            "tool": spec.tool_name,
            "tool_version": spec.tool_version,
            "depends_on": list(spec.depends_on),
            "expected_outputs": [],
        }
    if spec.reuse_artifact_key and spec.reuse_artifact_key in sample.get("reused_artifacts", {}):
        return {
            "status": "reused_existing",
            "reason": f"Reusing user-supplied artifact ({spec.reuse_artifact_key})",
            "tool": spec.tool_name,
            "tool_version": spec.tool_version,
            "depends_on": list(spec.depends_on),
            "expected_outputs": [sample["reused_artifacts"][spec.reuse_artifact_key]],
        }
    if spec.implemented_status == "planned_gap":
        return {
            "status": "planned_gap",
            "reason": spec.gap_note or "Dedicated backend is not bundled unless external artifact is provided.",
            "tool": spec.tool_name,
            "tool_version": spec.tool_version,
            "depends_on": list(spec.depends_on),
            "expected_outputs": [],
        }

    src = sample["source"]
    dom = sample["domain"]
    if spec.supported_sources and src not in spec.supported_sources:
        needs_upstream = any(s in spec.required_slots for s in ("any_reads", "contigs", "abundance", "bam"))
        return {
            "status": "missing_input" if needs_upstream else "not_applicable",
            "reason": f"Input source '{src}' does not provide required slots {list(spec.required_slots)}",
            "tool": spec.tool_name,
            "tool_version": spec.tool_version,
            "depends_on": list(spec.depends_on),
            "expected_outputs": [],
        }
    if dom != "auto" and spec.supported_domains and dom not in spec.supported_domains:
        return {
            "status": "not_applicable",
            "reason": f"Domain '{dom}' is outside step domains {list(spec.supported_domains)}",
            "tool": spec.tool_name,
            "tool_version": spec.tool_version,
            "depends_on": list(spec.depends_on),
            "expected_outputs": [],
        }

    slots = _sample_available_slots(sample, cohort_samples)
    missing_slots = [s for s in spec.required_slots if s not in slots]
    if missing_slots:
        return {
            "status": "missing_input",
            "reason": f"Missing upstream inputs: {', '.join(missing_slots)}",
            "tool": spec.tool_name,
            "tool_version": spec.tool_version,
            "depends_on": list(spec.depends_on),
            "expected_outputs": [],
        }

    missing_dbs = [db for db in spec.required_dbs if not dbs.get(db, {}).get("available")]
    if missing_dbs:
        return {
            "status": "missing_database",
            "reason": f"Database(s) unavailable: {', '.join(missing_dbs)}",
            "tool": spec.tool_name,
            "tool_version": spec.tool_version,
            "depends_on": list(spec.depends_on),
            "expected_outputs": [],
        }

    iid = sample["input_id"]
    outputs = [pat.replace("{input_id}", iid) for pat in spec.output_globs]
    return {
        "status": "scheduled",
        "reason": "All input conditions and database requirements satisfied",
        "tool": spec.tool_name,
        "tool_version": spec.tool_version,
        "depends_on": list(spec.depends_on),
        "expected_outputs": outputs,
    }


def _compute_plan_id(body: dict[str, Any]) -> str:
    clean = {k: v for k, v in body.items() if k not in ("plan_id", "created_at", "incremental_diff")}
    # A preview and the corresponding launch describe the same requested work.
    if "execution" in clean:
        clean["execution"] = {k: v for k, v in clean["execution"].items() if k != "plan_only"}
    return hashlib.sha256(json.dumps(clean, sort_keys=True, default=str).encode("utf-8")).hexdigest()


def build_auto_plan(
    input_spec: str,
    outdir: Path,
    *,
    db_root: str | Path | None = None,
    db_overrides: dict[str, str | None] | None = None,
    bam: str | None = None,
    domain: str = "auto",
    read_type: str | None = None,
    input_role: str | None = None,
    from_step: str = "auto",
    skip_mag_qc: bool | None = None,
    skip_mag_derep: bool | None = None,
    analyses: str | None = None,
    plugins: str | None = None,
    hash_inputs: bool = False,
    executor: str = "local",
    runtime: str | None = None,
    stub_run: bool = False,
    plan_only: bool = False,
    site_config: str | None = None,
    assembly_mode: str = "single",
    sr_assembler: str = "megahit",
    metaspades_only_assembler: bool = False,
    bin_refiner: str = "binette",
    use_gpu: bool = False,
) -> dict[str, Any]:
    """Build complete `OUTDIR/plan.json` and diff against any previous plan for incremental resume."""
    if metaspades_only_assembler and (sr_assembler != "metaspades" or assembly_mode != "single"):
        raise ValueError("--metaspades-only-assembler requires --sr-assembler metaspades and single assembly")
    norm_step = from_step.strip().lower()
    if norm_step not in FROM_STEP_PROFILES:
        raise ValueError(f"Unsupported --from-step '{from_step}'. Choose from: {', '.join(FROM_STEP_PROFILES)}.")
    prof = FROM_STEP_PROFILES[norm_step]
    eff_skip_qc = prof["skip_mag_qc"] if skip_mag_qc is None else bool(skip_mag_qc)
    eff_skip_derep = prof["skip_mag_derep"] if skip_mag_derep is None else bool(skip_mag_derep)
    eff_analyses, eff_plugins, excluded_steps = _auto_options(
        analyses if analyses is not None else (prof["analyses"] or "all"), plugins
    )

    eff_runtime = resolve_container_runtime(runtime, stub_run=stub_run, allow_fallback=True)
    samples = discover_inputs(
        input_spec,
        bam=bam,
        domain=domain,
        read_type=read_type,
        input_role=input_role,
        from_step=norm_step,
    )
    eff_db_root = discover_default_db_root(db_root)
    dbs = scan_databases(eff_db_root, db_overrides)
    host_index = (db_overrides or {}).get("host_index")
    if not (host_index or site_config or os.getenv("METAVERITY_SITE_CONFIG") or os.getenv("METAUQ_SITE_CONFIG")):
        excluded_steps.add("dehost_short")
    if host_index and (not Path(host_index).is_file() or not Path(host_index).stat().st_size):
        raise ValueError("--host-index requires a nonempty minimap2 index file")

    outdir = outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    plan_path = outdir / "plan.json"
    prev_plan: dict[str, Any] | None = None
    if plan_path.is_file():
        try:
            prev_plan = json.loads(plan_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            prev_plan = None

    sample_fps: dict[str, dict[str, Any]] = {}
    for sample in samples:
        fps: dict[str, Any] = {}
        for k, fpath in sorted(sample["files"].items()):
            fps[k] = _stat_fingerprint(Path(fpath), compute_hash=hash_inputs)
        if sample.get("accession"):
            fps["accession"] = sample["accession"]
        sample_fps[sample["input_id"]] = fps

    per_sample_plan: dict[str, dict[str, Any]] = {}
    selected_steps: dict[str, dict[str, Any]] = {}
    for sample in samples:
        iid = sample["input_id"]
        step_map: dict[str, Any] = {}
        for spec in STEP_REGISTRY:
            if spec.step_id == "annotate_eggnog" and sample["domain"] == "eukaryote":
                # The eukaryotic route receives its proteins from MetaEuk.
                spec = replace(
                    spec, required_slots=("euk_genomes",), depends_on=("quality_eukcc",),
                    required_dbs=("eggnog_db", "metaeuk_proteins"),
                    process_names=("AUTO_EUK_FUNCTION",),
                    output_globs=tuple(p for p in spec.output_globs if "eukaryotic_functions" in p),
                )
            dec = evaluate_sample_step(
                spec,
                sample,
                samples,
                dbs,
                skip_mag_qc=eff_skip_qc,
                skip_mag_derep=eff_skip_derep,
                excluded_steps=excluded_steps,
                prebuilt_entry=prof["default_fasta_role"] == "genome",
            )
            step_map[spec.step_id] = dec
            if dec["status"] in ("scheduled", "reused_existing") and spec.step_id in selected_steps:
                current = selected_steps[spec.step_id]
                for key in ("depends_on", "required_dbs", "process_names"):
                    current[key] = list(dict.fromkeys([*current[key], *getattr(spec, key)]))
            elif dec["status"] in ("scheduled", "reused_existing"):
                selected_steps[spec.step_id] = {
                    "step_id": spec.step_id,
                    "tool": spec.tool_name,
                    "tool_version": spec.tool_version,
                    "depends_on": list(spec.depends_on),
                    "required_dbs": list(spec.required_dbs),
                    "process_names": list(spec.process_names),
                }
        per_sample_plan[iid] = step_map

    # Detect incremental invalidation vs prior plan.json
    changed_inputs: list[str] = []
    if prev_plan:
        prev_fps = prev_plan.get("input_fingerprints", {})
        for iid, fps in sample_fps.items():
            if prev_fps.get(iid) != fps:
                changed_inputs.append(iid)
        for iid in set(prev_fps) - set(sample_fps):
            changed_inputs.append(iid)
    else:
        changed_inputs = [s["input_id"] for s in samples]

    plan: dict[str, Any] = {
        "schema_version": 2,
        "mode": "unified_auto",
        "created_at": datetime.now(timezone.utc).isoformat(),
        "input_spec": input_spec,
        "outdir": str(outdir),
        "execution": {
            "executor": executor,
            "runtime": eff_runtime,
            "stub_run": stub_run,
            "plan_only": plan_only,
            "from_step": norm_step,
            "assembly_mode": assembly_mode,
            "sr_assembler": sr_assembler,
            "metaspades_only_assembler": metaspades_only_assembler,
            "bin_refiner": bin_refiner,
            "use_gpu": use_gpu,
            "analyses": eff_analyses,
            "plugins": eff_plugins,
            "enable_singlem": "singlem_profile" not in excluded_steps,
            "enable_export": "export_bundle" not in excluded_steps,
            "skip_mag_qc": eff_skip_qc,
            "skip_mag_derep": eff_skip_derep,
            "auto_resume_detected": prev_plan is not None,
        },
        "samples": samples,
        "input_fingerprints": sample_fps,
        "databases": dbs,
        "selected_steps": selected_steps,
        "per_sample_plan": per_sample_plan,
        "incremental_diff": {
            "previous_plan_id": prev_plan.get("plan_id") if prev_plan else None,
            "changed_inputs": sorted(changed_inputs),
            "reused_unchanged_inputs": sorted(s["input_id"] for s in samples if s["input_id"] not in changed_inputs) if prev_plan else [],
        },
    }
    plan["plan_id"] = _compute_plan_id(plan)
    plan_path.write_text(json.dumps(plan, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return plan


def _expand_third_party_dir(ext_dir: Path, domain: str) -> list[dict[str, Any]]:
    """Discover bins and assembly contigs inside nf-core/mag, TOFU-MAaPO, or metaWRAP directories."""
    rows: list[dict[str, Any]] = []
    seen_dirs: set[Path] = set()
    # Check candidate bin directories across supported third-party layouts (e.g. GenomeBinning/SemiBin2/bins)
    bin_candidates = [
        *(sorted((ext_dir / "GenomeBinning").glob("*bins")) if (ext_dir / "GenomeBinning").is_dir() else []),
        *(sorted((ext_dir / "GenomeBinning").glob("*/bins")) if (ext_dir / "GenomeBinning").is_dir() else []),
        *(sorted((ext_dir / "BIN_REFINEMENT").glob("metawrap_*_bins")) if (ext_dir / "BIN_REFINEMENT").is_dir() else []),
        *([ext_dir / "metawrap_bins"] if (ext_dir / "metawrap_bins").is_dir() else []),
        *([ext_dir / "INITIAL_BINNING"] if (ext_dir / "INITIAL_BINNING").is_dir() else []),
        *([ext_dir / "magscot"] if (ext_dir / "magscot").is_dir() else []),
    ]
    for bdir in bin_candidates:
        resolved = bdir.resolve()
        if resolved in seen_dirs:
            continue
        if any(p.is_file() and FASTA_RE.match(p.name) and p.stat().st_size > 0 for p in bdir.iterdir()):
            seen_dirs.add(resolved)
            lib_name = f"{bdir.parent.name}_{bdir.name}" if bdir.name == "bins" and bdir.parent != ext_dir else bdir.name
            rows.append(
                {
                    "sample_id": ext_dir.name,
                    "library_id": lib_name,
                    "domain": domain,
                    "bins_dir": str(bdir),
                }
            )

    contig_candidates: list[Path] = []
    for sub_name in ("Assembly", "megahit", "metaspades"):
        sub = ext_dir / sub_name
        if sub.is_dir():
            contig_candidates.extend(
                fa for fa in sorted(sub.rglob("*.fa*"))
                if fa.is_file() and FASTA_RE.match(fa.name) and fa.stat().st_size > 0
            )
    if not rows and not contig_candidates:
        bin_roots = {d.resolve() for d in seen_dirs}
        for fa in sorted(ext_dir.rglob("*.fa*")):
            if fa.is_file() and FASTA_RE.match(fa.name) and fa.stat().st_size > 0 and fa.parent.resolve() not in bin_roots:
                contig_candidates.append(fa)
                break
    for fa in contig_candidates[:1]:
        rows.append({"sample_id": ext_dir.name, "library_id": fa.stem, "domain": domain, "contigs": str(fa)})
    return rows


def write_normalized_samplesheet(plan: dict[str, Any], csv_path: Path) -> Path:
    """Materialize a unified Nextflow-ready CSV covering all discovered input types."""
    cols = [
        "sample_id",
        "library_id",
        "parent_library_ids",
        "group_id",
        "domain",
        "read_type",
        "fastq_1",
        "fastq_2",
        "single_reads",
        "long_reads",
        "accession",
        "contigs",
        "bam",
        "bins_dir",
        "genome",
        "viral_contigs",
    ]
    rows: list[dict[str, str]] = []
    for sample in plan.get("samples", []):
        files = sample.get("files", {})
        if sample.get("source") == "external_artifacts" and "external_dir" in files:
            expanded = _expand_third_party_dir(Path(files["external_dir"]), sample.get("domain", "auto"))
            for erow in expanded:
                full = {c: "" for c in cols}
                full.update(erow)
                rows.append(full)
            continue
        r = {c: "" for c in cols}
        r["sample_id"] = sample["sample_id"]
        r["library_id"] = sample.get("library_id") or ""
        r["parent_library_ids"] = ";".join(sample.get("parent_library_ids") or [])
        r["group_id"] = sample.get("group_id") or ""
        r["domain"] = "fungi" if sample.get("declared_fungus") else (sample.get("domain") or "auto")
        r["read_type"] = sample.get("long_read_platform") or ""
        for k in ("fastq_1", "fastq_2", "single_reads", "long_reads", "contigs", "bam", "bins_dir", "genome", "viral_contigs"):
            r[k] = files.get(k) or ""
        r["accession"] = sample.get("accession") or ""
        rows.append(r)

    csv_path.parent.mkdir(parents=True, exist_ok=True)
    with csv_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    return csv_path


def launch_unified_auto(
    input_spec: str,
    outdir: Path,
    *,
    bam: str | None = None,
    domain: str = "auto",
    read_type: str | None = None,
    input_role: str | None = None,
    from_step: str = "auto",
    skip_mag_qc: bool | None = None,
    skip_mag_derep: bool | None = None,
    analyses: str | None = None,
    plugins: str | None = None,
    use_gpu: bool = False,
    threads: int | None = None,
    max_memory_gb: int | None = None,
    db_root: str | Path | None = None,
    db_overrides: dict[str, str | None] | None = None,
    executor: str | None = None,
    runtime: str | None = None,
    site_config: str | None = None,
    work_dir: Path | None = None,
    stub_run: bool = False,
    hash_inputs: bool = False,
    plan_only: bool = False,
    resume: bool | None = None,
    assembly_mode: str = "single",
    sr_assembler: str = "megahit",
    metaspades_only_assembler: bool = False,
    bin_refiner: str = "binette",
) -> tuple[int, dict[str, Any]]:
    """Single-command auto launcher: plan -> Nextflow conditional run/resume -> 6-state index."""
    from src.metauq_index import evaluate_cohort_index

    repo = Path(__file__).resolve().parents[1]
    eff_runtime = resolve_container_runtime(runtime, stub_run=stub_run, allow_fallback=plan_only)
    default_exec = "slurm" if (shutil.which("sbatch") and not os.environ.get("SLURM_JOB_ID")) else "local"
    eff_exec = executor or os.environ.get("METAVERITY_EXECUTOR") or os.environ.get("METAUQ_EXECUTOR") or default_exec
    if eff_exec not in {"local", "slurm"}:
        raise ValueError("Invalid --executor or METAVERITY_EXECUTOR. Choose local or slurm.")
    eff_db_root = discover_default_db_root(db_root)

    plan = build_auto_plan(
        input_spec,
        outdir,
        db_root=eff_db_root,
        db_overrides=db_overrides,
        bam=bam,
        domain=domain,
        read_type=read_type,
        input_role=input_role,
        from_step=from_step,
        skip_mag_qc=skip_mag_qc,
        skip_mag_derep=skip_mag_derep,
        analyses=analyses,
        plugins=plugins,
        hash_inputs=hash_inputs,
        executor=eff_exec,
        runtime=eff_runtime,
        stub_run=stub_run,
        plan_only=plan_only,
        site_config=site_config,
        assembly_mode=assembly_mode,
        sr_assembler=sr_assembler,
        metaspades_only_assembler=metaspades_only_assembler,
        bin_refiner=bin_refiner,
        use_gpu=use_gpu,
    )
    session_dir = outdir.resolve() / ".metauq"
    csv_path = write_normalized_samplesheet(plan, session_dir / "auto_inputs.csv")
    eff_work = (work_dir or (session_dir / "work")).resolve()

    if plan_only:
        idx = evaluate_cohort_index(outdir.resolve(), plan)
        return 0, {"plan": plan, "index": idx, "samplesheet": str(csv_path)}

    configs = [str(repo / "nextflow.config")]
    if not stub_run:
        avail_cpus, avail_mem_gb = _detect_host_resources(max_cpus=threads, max_memory_gb=max_memory_gb)
        res_cfg = _write_auto_resource_config(session_dir / "auto_resources.config", avail_cpus, avail_mem_gb)
        configs.append(str(res_cfg))
    if stub_run and (repo / "tests" / "nextflow.config").is_file():
        configs.append(str(repo / "tests" / "nextflow.config"))
    site = site_config or os.environ.get("METAVERITY_SITE_CONFIG") or os.environ.get("METAUQ_SITE_CONFIG")
    if site:
        configs.append(str(Path(site).resolve()))

    profiles = ["slurm" if eff_exec == "slurm" else "standard"]
    if eff_runtime != "none":
        profiles.append(eff_runtime)

    trace_path = outdir.resolve() / "pipeline_info" / "execution_trace.tsv"
    exec_cfg = plan["execution"]
    eff_plugins = "" if exec_cfg["plugins"].strip().lower() == "none" else exec_cfg["plugins"]
    params_payload: dict[str, Any] = {
        "mode": "auto",
        "input": str(csv_path),
        "outdir": str(outdir.resolve()),
        "auto_analyses": exec_cfg["analyses"],
        "auto_mag_plugins": eff_plugins,
        "skip_missing_dbs": True,
        "skip_mag_qc": exec_cfg["skip_mag_qc"],
        "skip_mag_derep": exec_cfg["skip_mag_derep"],
        "use_gpu": bool(use_gpu),
        "enable_vamb": True,
        "enable_metabat2": True,
        "enable_bin_refine": True,
        "enable_vrhyme": True,
        "enable_phamb": True,
        "enable_singlem": exec_cfg["enable_singlem"],
        "enable_export": exec_cfg["enable_export"],
        "assembly_mode": assembly_mode,
        "sr_assembler": sr_assembler,
        "metaspades_only_assembler": metaspades_only_assembler,
        "bin_refiner": bin_refiner,
        "auto_domain": domain,
    }
    if eff_db_root:
        params_payload["auto_db_root"] = str(Path(eff_db_root).resolve())
    for k, v in (db_overrides or {}).items():
        if v:
            params_payload[k] = str(Path(v).resolve())

    params_file = session_dir / "auto_params.json"
    params_file.write_text(json.dumps(params_payload, indent=2) + "\n", encoding="utf-8")

    cmd = [
        "nextflow",
        "-C",
        ",".join(configs),
        "run",
        str(repo / "main.nf"),
        "-profile",
        ",".join(profiles),
        "-params-file",
        str(params_file),
        "-w",
        str(eff_work),
        "-with-trace",
        str(trace_path),
        "-ansi-log",
        "false",
    ]
    if stub_run:
        cmd.append("-stub-run")
    use_resume = plan["execution"]["auto_resume_detected"] if resume is None else resume
    if use_resume and (outdir.resolve() / ".nextflow").exists() or (use_resume and eff_work.exists() and any(eff_work.iterdir())):
        cmd.append("-resume")
    elif resume:
        cmd.append("-resume")

    rc = subprocess.run(cmd, cwd=str(outdir.resolve()), check=False).returncode
    idx = evaluate_cohort_index(outdir.resolve(), plan)
    return rc, {"plan": plan, "index": idx, "samplesheet": str(csv_path)}

