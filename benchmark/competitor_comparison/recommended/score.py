"""Check native final producer evidence, then score each final FASTA with the frozen evaluator."""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from collections import Counter, defaultdict

from canonical_bins import build_truth, score_truth, sequences, write_collection


def table(path, delimiter="\t"):
    with path.open() as file:
        return list(csv.DictReader(file, delimiter=delimiter))


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def accounting(job):
    cmd = ["sacct", "-P", "-j", job, "-o", "JobIDRaw,State,ExitCode,ElapsedRaw,TotalCPU,MaxRSS,AllocCPUS"]
    rows = list(csv.DictReader(subprocess.check_output(cmd, text=True).splitlines(), delimiter="|"))
    allocation, = [r for r in rows if r["JobIDRaw"] == job]
    return allocation, rows


def fasta_bins(path):
    if not path.is_dir():
        raise ValueError("canonical final directory missing")
    bins = {}
    for f in sorted(path.rglob("*")):
        if f.suffix.lower() in {".fna", ".fasta", ".fa"}:
            if f.stem in bins or not f.is_file() or not f.stat().st_size:
                raise ValueError("duplicate or empty final bin")
            bins[f.stem] = f
    return bins


def verify_mw(run):
    final = run/"refinement/metawrap_50_10_bins"
    bins = fasta_bins(final)
    named = {r["bin"] for r in table(run/"refinement/metawrap_50_10_bins.stats")}
    if named != set(bins):
        raise ValueError("metaWRAP final FASTAs and CheckM statistics disagree")
    inputs = [d.name for d in (run/"binning").glob("*_bins") if d.is_dir()]
    if set(inputs) != {"metabat2_bins", "concoct_bins", "maxbin2_bins"}:
        raise ValueError("three native binner directories not confirmed")
    return bins, {"native_binner_dirs": sorted(inputs),
                  "reused_native_assembly": (run/"reused-assembly.sha256").read_text().split()[0]}


def verify_tofu(run, *, include_vamb=True):
    trace = table(run/"trace.tsv")
    stages = {r["name"].split(" (")[0].rsplit(":",1)[-1]:r for r in trace}
    required = {"METABAT","MAXBIN2","CONCOCT","VAMB","SEMIBIN","COMEBIN","MARKER_IDENT","MAGSCOT","EXTRACT_REFINED_BINS"}
    if not include_vamb:
        required.remove("VAMB")
        if "VAMB" in stages:
            raise ValueError("Five-binner configuration unexpectedly ran VAMB")
    if missing := required - set(stages):
        raise ValueError("mandatory native stages missing: " + ",".join(sorted(missing)))
    failed = {s for s in required if stages[s]["exit"] != "0" or stages[s]["status"] != "COMPLETED"}
    if failed:
        raise ValueError("mandatory native stages failed: " + ",".join(sorted(failed)))
    sample, = [p for p in (run/"results/magscot").iterdir() if p.is_dir()]
    bins = fasta_bins(sample / "refined_bins")
    assigned, = sample.glob("*.refined.contig_to_bin.out")
    assigned_by_bin = defaultdict(set)
    contig_owners = {}
    with assigned.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t", strict=True)
        if reader.fieldnames != ["binnew", "contig"]:
            raise ValueError("Invalid native MAGScoT assignment header")
        for row in reader:
            name, contig = row["binnew"], row["contig"]
            if not name or not contig or contig in contig_owners or None in row:
                raise ValueError("Missing or repeated native MAGScoT contig assignment")
            contig_owners[contig] = name
            assigned_by_bin[name].add(contig)
    if set(assigned_by_bin) != set(bins):
        raise ValueError("MAGScoT final assignment identifiers and FASTAs disagree")
    for name, path in bins.items():
        identifiers = {contig for contig, _ in sequences(path)}
        if identifiers != assigned_by_bin[name]:
            raise ValueError(f"MAGScoT contig assignments differ for {name}")
    return bins, {"trace_sha256":sha(run/"trace.tsv"), "required_task_status":{s:stages[s]["status"] for s in sorted(required)},
                  "all_task_status_counts":dict(Counter(r["status"] for r in trace)),
                  "refinement_assignment_sha256":sha(assigned)}


def main():
    root, c = map(Path, sys.argv[1:3])
    out = root/("score-"+sys.argv[5])
    out.mkdir()
    manifest = table(c/"score-8950168/truth.tsv")
    truth = build_truth([(r["genome_id"],Path(r["fasta"])) for r in manifest],out,"makeblastdb")
    output = {}
    for arm, job in zip(("metawrap","tofu"),sys.argv[3:5]):
        run = root/(arm+"-"+job)
        allocation, steps = accounting(job)
        record = {"job":job, "scope":"native MAG refinement", "slurm":steps}
        if allocation["State"] != "COMPLETED" or allocation["ExitCode"] != "0:0":
            record.update(state="failed", reason="native allocation did not complete successfully")
        else:
            try:
                bins, validated = verify_mw(run) if arm == "metawrap" else verify_tofu(run)
                records = list(bins.items())
                query = out/(arm+"-query.fa")
                owners, sizes = write_collection(records, query, "q", reject_duplicate_bins=True)
                scores, recovered = score_truth(query, owners, sizes, truth, "blastn", 4, out/(arm+"-hits.tsv"))
                record.update(state="verified", final_bins=len(bins), strict_recovered=len(recovered), bins=scores, **validated)
            except (ValueError, OSError) as error:
                record.update(state="unverified", reason=str(error))
        output[arm] = record
    (out/"aggregate.json").write_text(json.dumps(output, indent=2, sort_keys=True)+"\n")
    print({arm:x["state"] for arm,x in output.items()})


if __name__ == "__main__":
    main()
