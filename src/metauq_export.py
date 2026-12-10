"""Export per-sample CoverM abundance without turning missing values into zero."""

from __future__ import annotations

import csv
import json
import math
import re
from datetime import datetime, timezone
from pathlib import Path
from tempfile import TemporaryDirectory

from .schemas import METAUQ_VERSION

NRMAG_SUFFIX = "_nrmag_abundance.tsv"
VOTU_SUFFIX = "_votu_abundance.tsv"
ABUNDANCE_COLUMN = "Relative Abundance (%)"
EMPTY_CATALOG_HEADER = ["Genome", ABUNDANCE_COLUMN, "Mean", "Covered Fraction"]
SAMPLE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,79}")
INPUT_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,161}")
FASTA_EXTENSION = re.compile(r"\.(?:fa|fna|fasta)(?:\.gz)?$", re.IGNORECASE)
RANKS = ("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species")


def merge_coverm_tables(
    files: list[Path],
    suffix: str,
) -> tuple[list[str], list[str], dict[tuple[str, str], float], bool]:
    samples: dict[str, tuple[str, Path]] = {}
    genomes: set[str] = set()
    values: dict[tuple[str, str], float] = {}
    only_empty_catalog_tables = bool(files)
    for path in sorted(files):
        sample = path.name.removesuffix(suffix)
        if not INPUT_ID.fullmatch(sample):
            raise ValueError(f"{path}: invalid sample ID {sample!r}")
        if sample.casefold() in samples:
            _, previous = samples[sample.casefold()]
            raise ValueError(f"{path}: duplicate sample ID {sample!r}; also found in {previous}")
        samples[sample.casefold()] = (sample, path)

        with path.open(encoding="utf-8-sig", newline="") as stream:
            rows = csv.DictReader(stream, delimiter="\t", strict=True)
            fields = rows.fieldnames or []
            abundance_columns = [
                field for field in fields
                if field == ABUNDANCE_COLUMN or field.endswith(f" {ABUNDANCE_COLUMN}")
            ]
            mean_columns = [field for field in fields if field == "Mean" or field.endswith(" Mean")]
            cov_columns = [field for field in fields if field == "Covered Fraction" or field.endswith(" Covered Fraction")]
            if "Genome" not in fields or len(abundance_columns) != 1 or len(fields) != len(set(fields)):
                raise ValueError(f"{path}: expected a unique Genome column and one {ABUNDANCE_COLUMN} column")
            if fields != EMPTY_CATALOG_HEADER:
                only_empty_catalog_tables = False

            seen_genomes: set[str] = set()
            for row in rows:
                only_empty_catalog_tables = False
                location = f"{path}:{rows.line_num}"
                if None in row or any(value is None for value in row.values()):
                    raise ValueError(f"{location}: expected {len(fields)} tab-separated fields")
                genome = FASTA_EXTENSION.sub("", Path(row["Genome"].strip()).name)
                if not genome or genome in {".", ".."} or any(char in genome for char in "\t\r\n"):
                    raise ValueError(f"{location}: invalid genome ID {row['Genome']!r}")
                if genome in seen_genomes:
                    raise ValueError(f"{location}: duplicate genome ID {genome!r}")
                seen_genomes.add(genome)
                raw = row[abundance_columns[0]].strip()
                abundance = None
                if raw and raw.upper() != "NA":
                    if raw.lower() == "nan" and mean_columns and cov_columns:
                        mean_raw = row[mean_columns[0]].strip()
                        cov_raw = row[cov_columns[0]].strip()
                        try:
                            mean_v = 0.0 if mean_raw.upper() in ("NA", "NAN", "") else float(mean_raw)
                            cov_v = 0.0 if cov_raw.upper() in ("NA", "NAN", "") else float(cov_raw)
                        except ValueError:
                            mean_v, cov_v = float("nan"), float("nan")
                        if mean_v == 0.0 and cov_v == 0.0:
                            abundance = 0.0
                    if abundance is None:
                        try:
                            abundance = float(raw)
                        except ValueError as exc:
                            raise ValueError(f"{location}: invalid relative abundance {raw!r}") from exc
                        if not math.isfinite(abundance) or not 0 <= abundance <= 100:
                            raise ValueError(f"{location}: relative abundance must be a finite percentage from 0 to 100")
                if genome != "unmapped":
                    genomes.add(genome)
                    if abundance is not None:
                        values[genome, sample] = abundance
    return sorted(genomes), sorted(sample for sample, _ in samples.values()), values, only_empty_catalog_tables


def _input_tables(results_dir: Path, output_dir: Path, suffix: str) -> list[Path]:
    output_is_subdir = output_dir != results_dir and output_dir.is_relative_to(results_dir)
    tables = []
    published = results_dir / ("v1_nrmag_quant" if suffix == NRMAG_SUFFIX else "v1_votu_quant")
    source = published if published.is_dir() else results_dir
    for table in source.rglob(f"*{suffix}"):
        if ".metauq" in table.relative_to(results_dir).parts:
            continue
        if table.is_relative_to(output_dir):
            if output_is_subdir or table.relative_to(output_dir).parts[0].startswith(".export-"):
                continue
        if table.name == f"merged{suffix}":
            in_place = table.parent == output_dir
            if in_place or table.with_name("merged_taxonomy.tsv").is_file():
                with table.open(encoding="utf-8-sig") as stream:
                    if stream.readline().split("\t", 1)[0] in {"genome_id", "votu_id"}:
                        continue
                if in_place:
                    raise ValueError(f"{table}: export would overwrite an input table; choose a different output directory")
        tables.append(table)
    return tables


def _write_matrix(
    path: Path,
    genome_column: str,
    genomes: list[str],
    samples: list[str],
    values: dict[tuple[str, str], float],
) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow([genome_column, *samples])
        for genome in genomes:
            row = [values.get((genome, sample)) for sample in samples]
            writer.writerow([genome, *("NA" if value is None else f"{value:.6f}" for value in row)])


def _collect_gtdbtk_taxonomy(results_dir: Path) -> dict[str, dict[str, str]]:
    taxonomy = {}
    paths = sorted(results_dir.rglob("gtdbtk.*.summary.tsv")) + sorted(results_dir.rglob("*_gtdbtk_summary.tsv"))
    for path in paths:
        with path.open(encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                genome = (row.get("user_genome") or "").strip()
                classification = (row.get("classification") or "").strip()
                if genome and classification:
                    parsed = dict.fromkeys(RANKS, "Unclassified")
                    for rank, token in zip(RANKS, classification.split(";")):
                        parsed[rank] = token.split("__", 1)[-1] or "Unclassified"
                    taxonomy[genome] = parsed
    return taxonomy


def read_membership_table(path: Path) -> dict[str, str]:
    members = {}
    with path.open(encoding="utf-8", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t", strict=True)
        if not {"genome_id", "catalogue"} <= set(rows.fieldnames or ()):
            raise ValueError(f"{path}: invalid catalogue membership header")
        for row in rows:
            genome = row["genome_id"]
            if not genome or genome in members or not row["catalogue"]:
                raise ValueError(f"{path}:{rows.line_num}: invalid catalogue member")
            members[genome] = row["catalogue"]
    return members


def _catalogue_members(results_dir: Path) -> dict[str, str] | None:
    for path in (results_dir / "auto" / "quant_catalog" / "catalogue_members.tsv",
                 results_dir / "catalogue_members.tsv"):
        if path.is_file():
            return read_membership_table(path)
    return None


def _read_sample_metadata(manifest: Path | None) -> dict[str, dict[str, str]]:
    metadata: dict[str, dict[str, str]] = {}
    if manifest is None:
        return metadata
    if not manifest.is_file():
        raise ValueError(f"{manifest}: sample metadata manifest does not exist")
    with manifest.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t", strict=True)
        fields = rows.fieldnames or []
        if "sample_id" not in fields or len(fields) != len(set(fields)):
            raise ValueError(f"{manifest}: expected a unique sample_id column")
        sample_ids: set[str] = set()
        for row in rows:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{manifest}:{rows.line_num}: expected {len(fields)} tab-separated fields")
            sample = row["sample_id"].strip()
            if not SAMPLE_ID.fullmatch(sample) or sample.casefold() in sample_ids:
                raise ValueError(f"{manifest}:{rows.line_num}: invalid or duplicate sample ID {sample!r}")
            sample_ids.add(sample.casefold())
            metadata[sample] = row
    return metadata


def _measurement_metadata(
    results_dir: Path, measurements: list[str], manifest: Path | None,
) -> dict[str, dict[str, str]]:
    annotations = _read_sample_metadata(manifest)
    candidates = [results_dir / "auto" / "input_libraries.tsv", results_dir / "input_libraries.tsv"]
    lineage = next((path for path in candidates if path.is_file()), None)
    inputs = {}
    if lineage:
        with lineage.open(encoding="utf-8", newline="") as stream:
            rows = csv.DictReader(stream, delimiter="\t", strict=True)
            required = {"input_id", "sample_id", "library_id", "parent_library_ids", "input_type"}
            if not required.issubset(rows.fieldnames or []):
                raise ValueError(f"{lineage}: incomplete input lineage header")
            for row in rows:
                input_id = row["input_id"]
                if (not INPUT_ID.fullmatch(input_id or "") or not SAMPLE_ID.fullmatch(row["sample_id"] or "")
                        or input_id in inputs or None in row or any(value is None for value in row.values())):
                    raise ValueError(f"{lineage}:{rows.line_num}: invalid input lineage")
                inputs[input_id] = row
        missing = set(measurements) - inputs.keys()
        if missing:
            raise ValueError(f"{lineage}: missing input provenance for {sorted(missing)}")
    read_inputs = {key for key, row in inputs.items() if row["input_type"] in {"short", "hifi", "ont", "sra"}}
    metadata = {}
    for measurement in sorted(set(measurements) | read_inputs):
        row = inputs.get(measurement, {"input_id": measurement, "sample_id": measurement,
                                     "library_id": "", "parent_library_ids": "", "input_type": ""})
        metadata[measurement] = {**annotations.get(row["sample_id"], {}), **row}
    return metadata


def export_downstream_bundle(
    results_dir: Path,
    output_dir: Path,
    manifest_path: Path | None = None,
) -> dict[str, str]:
    """Write TSVs with NA for missing cells. BIOM is written for complete nrMAG matrices."""
    original_output = output_dir
    results_dir, output_dir = results_dir.resolve(), output_dir.resolve()
    if not results_dir.is_dir():
        raise ValueError(f"{results_dir}: results directory does not exist")
    nrmag_files = _input_tables(results_dir, output_dir, NRMAG_SUFFIX)
    if not nrmag_files:
        raise ValueError(f"{results_dir}: no sample nrMAG abundance tables (*{NRMAG_SUFFIX}) found")
    genomes, samples, values, empty_catalog = merge_coverm_tables(nrmag_files, NRMAG_SUFFIX)
    sample_metadata = _measurement_metadata(results_dir, samples, manifest_path)
    missing_tables = sorted(sample_metadata.keys() - set(samples))
    samples = list(sample_metadata)
    members = _catalogue_members(results_dir)
    if members is not None:
        unexpected = set(genomes) - members.keys()
        if unexpected:
            raise ValueError(f"{results_dir}: abundance refers to genomes outside the catalogue: {sorted(unexpected)}")
        genomes = sorted(members)
        empty_catalog = not genomes and empty_catalog
    if not genomes and not empty_catalog:
        raise ValueError(f"{results_dir}: nrMAG tables contain no genome rows or verified empty catalogue headers")
    missing_count = len(genomes) * len(samples) - len(values)
    if missing_tables or missing_count:
        status, biom_reason = "partial", "missing_abundance"
    elif empty_catalog:
        status, biom_reason = "empty_catalog", "empty_catalog"
    else:
        status, biom_reason = "complete", None

    votu_files = _input_tables(results_dir, output_dir, VOTU_SUFFIX)
    votu_genomes, votu_samples, votu_values, _ = merge_coverm_tables(votu_files, VOTU_SUFFIX)
    taxonomy = _collect_gtdbtk_taxonomy(results_dir)
    for genome, catalogue in (members or {}).items():
        if catalogue == "fungal_catalog":
            taxonomy[genome] = {"Domain": "Eukaryota"}
    taxonomy_rows = [
        [taxonomy.get(genome, {}).get(rank, "Unclassified") for rank in RANKS]
        for genome in genomes
    ]
    exported = {
        "abundance_tsv": "merged_nrmag_abundance.tsv",
        "taxonomy_tsv": "merged_taxonomy.tsv",
        "metadata_tsv": "measurement_metadata.tsv",
        "status_json": "export_status.json",
    }
    optional = {
        "biom_json": "metauq_biom.json",
        "phyloseq_r": "load_phyloseq.R",
        "anndata_py": "load_anndata.py",
        "votu_abundance_tsv": "merged_votu_abundance.tsv",
    }
    if biom_reason is None:
        exported["biom_json"] = optional["biom_json"]
    if not empty_catalog:
        exported["phyloseq_r"] = optional["phyloseq_r"]
        exported["anndata_py"] = optional["anndata_py"]
    if votu_files:
        exported["votu_abundance_tsv"] = optional["votu_abundance_tsv"]

    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".export-", dir=output_dir) as temporary:
        staged = Path(temporary)
        _write_matrix(staged / exported["abundance_tsv"], "genome_id", genomes, samples, values)
        if votu_files:
            _write_matrix(staged / exported["votu_abundance_tsv"], "votu_id", votu_genomes, votu_samples, votu_values)
        with (staged / exported["taxonomy_tsv"]).open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow(["genome_id", *RANKS])
            for genome, ranks in zip(genomes, taxonomy_rows):
                writer.writerow([genome, *ranks])

        with (staged / exported["metadata_tsv"]).open("w", encoding="utf-8", newline="") as stream:
            fields = ["input_id", "sample_id", "library_id", "parent_library_ids", "input_type"]
            extra = sorted({field for row in sample_metadata.values() for field in row} - set(fields))
            writer = csv.DictWriter(stream, fieldnames=fields + extra, delimiter="\t")
            writer.writeheader()
            writer.writerows(sample_metadata.values())

        if biom_reason is None:
            biom = {
                "id": "MetaUQ_nrMAG_Catalog",
                "format": "Biological Observation Matrix 1.0.0",
                "format_url": "http://biom-format.org",
                "type": "OTU table",
                "generated_by": f"MetaUQ {METAUQ_VERSION}",
                "date": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%S"),
                "matrix_type": "dense",
                "matrix_element_type": "float",
                "shape": [len(genomes), len(samples)],
                "rows": [
                    {"id": genome, "metadata": {"taxonomy": ranks}}
                    for genome, ranks in zip(genomes, taxonomy_rows)
                ],
                "columns": [
                    {"id": sample, "metadata": sample_metadata.get(sample, {})}
                    for sample in samples
                ],
                "data": [[values[genome, sample] for sample in samples] for genome in genomes],
            }
            (staged / exported["biom_json"]).write_text(json.dumps(biom, allow_nan=False, indent=2) + "\n", encoding="utf-8")

        if not empty_catalog:
            (staged / exported["phyloseq_r"]).write_text(PHYLOSEQ_LOADER, encoding="utf-8")
            (staged / exported["anndata_py"]).write_text(ANNDATA_LOADER, encoding="utf-8")

        export_status = {
            "schema_version": 1,
            "status": status,
            "nrmag": {
                "sample_ids": samples,
                "biological_sample_ids": sorted({row["sample_id"] for row in sample_metadata.values()}),
                "measurement_count": len(samples),
                "genome_count": len(genomes),
                "missing_measurement_tables": missing_tables,
                "observed_cells": len(values),
                "missing_cells": missing_count,
                "missing_tsv_value": "NA",
                "biom_omitted_reason": biom_reason,
            },
            "files": exported,
        }
        status_name = exported["status_json"]
        (staged / status_name).write_text(json.dumps(export_status, indent=2) + "\n", encoding="utf-8")
        _publish_bundle(staged, output_dir, exported, optional)
    return {key: str(original_output / name) for key, name in exported.items()}


def _publish_bundle(staged: Path, output_dir: Path, exported: dict[str, str], optional: dict[str, str]) -> None:
    # Both supported runtime platforms provide fcntl. Keep imports usable elsewhere for the other commands.
    import fcntl

    status = exported["status_json"]
    with (output_dir / ".metauq-export.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        # The status file is the completion marker. Publish it only after replacing all product files.
        (output_dir / status).unlink(missing_ok=True)
        for key in optional.keys() - exported.keys():
            (output_dir / optional[key]).unlink(missing_ok=True)
        for name in exported.values():
            if name != status:
                (staged / name).replace(output_dir / name)
        (staged / status).replace(output_dir / status)


PHYLOSEQ_LOADER = '''#!/usr/bin/env Rscript
library(phyloseq)
otu <- as.matrix(read.delim("merged_nrmag_abundance.tsv", row.names = 1, check.names = FALSE,
                            colClasses = "character", na.strings = NULL))
otu[otu == "NA"] <- NA_character_
storage.mode(otu) <- "double"
tax <- as.matrix(read.delim("merged_taxonomy.tsv", row.names = 1, check.names = FALSE,
                            colClasses = "character", na.strings = NULL))
metadata <- read.delim("measurement_metadata.tsv", row.names = 1, check.names = FALSE,
                       colClasses = "character", na.strings = NULL)
ps <- phyloseq(otu_table(otu, taxa_are_rows = TRUE), tax_table(tax), sample_data(metadata))
print(ps)
'''


ANNDATA_LOADER = '''#!/usr/bin/env python3
"""Load MetaUQ nrMAG outputs into AnnData. Missing abundances become NaN."""
import csv

import anndata as ad
import pandas as pd

with open("merged_nrmag_abundance.tsv", encoding="utf-8", newline="") as stream:
    samples = next(csv.reader(stream, delimiter="\\t"))[1:]
raw = pd.read_csv("merged_nrmag_abundance.tsv", sep="\\t", keep_default_na=False, dtype=str)
abund = raw.iloc[:, 1:]
abund = abund.mask(abund.eq("NA")).astype(float)
abund.index = pd.Index(raw.iloc[:, 0], name="genome_id")
abund.columns = samples
tax = pd.read_csv("merged_taxonomy.tsv", sep="\\t", keep_default_na=False, dtype=str).set_index("genome_id")
metadata = pd.read_csv("measurement_metadata.tsv", sep="\\t", keep_default_na=False, dtype=str).set_index("input_id")
adata = ad.AnnData(X=abund.T.values, obs=metadata.loc[samples], var=tax.reindex(abund.index))
print(adata)
'''
