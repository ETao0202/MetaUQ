"""Verify published core representatives against their cluster and inclusion records."""
import csv
from pathlib import Path

from .metauq_export import NRMAG_SUFFIX, merge_coverm_tables, read_membership_table
from .metauq_verify import verify_stage_deliverable


def _representatives(cluster_table: Path) -> set[str]:
    with cluster_table.open(newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t", strict=True)
        if not {"cluster_id", "representative_mag", "member_mag"} <= set(rows.fieldnames or ()):
            raise ValueError(f"{cluster_table}: invalid cluster header")
        group_reps = {}
        members = {}
        for row in rows:
            group, rep, member = (row[key] for key in ("cluster_id", "representative_mag", "member_mag"))
            if not all((group, rep, member)) or member in members or group_reps.setdefault(group, rep) != rep:
                raise ValueError(f"{cluster_table}:{rows.line_num}: inconsistent cluster membership")
            members[member] = group
        if any(members.get(rep) != group for group, rep in group_reps.items()):
            raise ValueError(f"{cluster_table}: representative is absent from its own cluster")
        return set(group_reps.values())


def _fasta_records(directory: Path, expected: set[str]) -> dict:
    # A published empty directory is valid when its independent table is empty.
    observed = {entry.name for entry in directory.iterdir()}
    names = {f"{member}.fa" for member in expected}
    if observed != names:
        raise ValueError(f"{directory}: representative files differ from membership "
                         f"(missing={sorted(names - observed)}, extra={sorted(observed - names)})")
    records = {}
    for member in sorted(expected):
        path = directory / f"{member}.fa"
        result = verify_stage_deliverable("catalogue_representative", path, "fasta")
        if not result.passed:
            raise ValueError(f"{path}: invalid catalogue representative ({result.reason})")
        records[member] = {"sha256": result.sha256, "bytes": result.size_bytes, "contigs": result.record_count}
    return records


def catalogue_evidence(plan: dict, results: Path, abundance_products: list[dict]) -> dict:
    source_dirs = {"prok_catalog": results / "v1_nrmag_catalog"}
    joint = "AUTO_COMBINE_CATALOGS" in plan["stages"]
    if joint:
        source_dirs["fungal_catalog"] = results / "auto" / "fungal_catalog"
    sources, records = {}, {}
    for source, directory in source_dirs.items():
        members = _representatives(directory / "nrmag_clusters.tsv")
        if members & sources.keys():
            raise ValueError("Representative identifiers overlap across source catalogues")
        records.update(_fasta_records(directory / "nrmag_catalog", members))
        sources.update(dict.fromkeys(members, source))

    admitted, withheld = sources, {}
    if joint:
        directory = results / "auto" / "quant_catalog"
        admitted = read_membership_table(directory / "catalogue_members.tsv")
        withheld = read_membership_table(directory / "withheld_representatives.tsv")
        if admitted.keys() & withheld.keys() or (admitted | withheld) != sources:
            raise ValueError("Joint and withheld representatives do not reconcile with both source catalogues")
        joint_records = _fasta_records(directory / "quant_catalog", set(admitted))
        if any(info != records[member] for member, info in joint_records.items()):
            raise ValueError("A published joint representative differs from its source sequence")

    missing = {}
    for product in abundance_products:
        empty_measurement = product["state"] == "no_passing_mags"
        if empty_measurement != (len(admitted) == 0):
            raise ValueError(f"{product['input_id']}: abundance outcome disagrees with the verified catalogue")
        input_id = product["input_id"]
        table = results / "v1_nrmag_quant" / f"{input_id}{NRMAG_SUFFIX}"
        genomes, _, _, _ = merge_coverm_tables([table], NRMAG_SUFFIX)
        if set(genomes) - admitted.keys():
            raise ValueError(f"{table}: abundance contains genomes outside the verified catalogue")
        if absent := sorted(admitted.keys() - set(genomes)):
            missing[input_id] = absent
    return {"missing_abundance_rows": missing,
            "representatives": {member: {"source": source, **records[member]}
                                for member, source in sorted(admitted.items())},
            "withheld": {member: {"source": source, **records[member]} for member, source in sorted(withheld.items())}}
