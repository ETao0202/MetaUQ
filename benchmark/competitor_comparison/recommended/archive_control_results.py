"""Save completed study endpoints and scheduler outcomes to a new project-storage archive."""
import argparse
import csv
import hashlib
import json
import shutil
import subprocess
import tempfile
from pathlib import Path


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def archive(base, target, include_followup=False):
    runs = base / "runs"
    comp = base / "competitors/recommended-pilot"
    wine = base / "wine-yeast-pilot"
    sources = [
        ("metauq_8cpu",8952404,runs/"routing-pe-final-blast-8952404",["genome-scores.tsv","sample-scores.tsv","inputs.tsv"]),
        ("metauq_16cpu",8952569,runs/"metauq-budget-score-8952569",["genome-scores.tsv","sample-scores.tsv","inputs.tsv"]),
        ("native_defaults",8951782,comp/"score-8951782",["aggregate.json"]),
        ("metawrap",8952724,comp/"metawrap-score-8952724",["metawrap.json"]),
        ("tofu_five",8952783,comp/"tofu-five-score-8952783",["tofu_five.json"]),
        ("wine_mix1",8952393,wine/"score-run-SRR3017086-8952391-8952393",["receipt.json","species.tsv"]),
        ("wine_mix2_36GiB",8952394,wine/"score-run-SRR3017088-8952392-8952394",["receipt.json","species.tsv"]),
        ("wine_mix2_64GiB",8952711,wine/"score-run-SRR3017088-8952392-8952711",["receipt.json","species.tsv"]),
        ("wine_mix1_purity",8952914,wine,["purity-SRR3017086-8952914.json"]),
        ("wine_mix2_purity",8952915,wine,["purity-SRR3017088-8952915.json"]),
        ("slurm_v6_multi",8952688,runs/"site-three-8952688",["multi_input_summary.json","children.psv","inputs.csv","parent_files.sha256"]),
        ("profile_repeats",8952678,runs/"profile-repeat-8952678",["summary.json","selection_frequency.tsv","profile_evidence.tsv","inputs.sha256","schedule.tsv"])
    ]
    if include_followup:
        sources.extend([
            ("tofu_five_verified",8953082,comp/"tofu-five-score-8953082",["tofu_five.json"]),
            ("wine_mix1_candidates",8953025,wine,["candidates-SRR3017086-8953025.json"]),
            ("wine_mix2_candidates",8953026,wine,["candidates-SRR3017088-8953026.json"])
        ])
    producer_jobs = {8951720,8951781,8952782,8952401,8952568,8951285,8951287,8952391,8952392,8952710}
    job_ids = {j for _,j,_,_ in sources} | producer_jobs
    allocation = subprocess.check_output(["sacct","-X","-P","-j",",".join(map(str,sorted(job_ids))),
        "-o","JobIDRaw,State,ExitCode,ElapsedRaw,ReqMem,ReqCPUS,AllocCPUS"],text=True)
    states = {int(r["JobIDRaw"]):r for r in csv.DictReader(allocation.splitlines(),delimiter="|")}
    if set(states) != job_ids:
        raise ValueError("Incomplete Slurm accounting")
    if target.exists():
        raise FileExistsError(target)
    target.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as td:
        out=Path(td)/"evidence"
        out.mkdir()
        (out/"slurm.psv").write_text(allocation)
        records={}
        for name,job,src,files in sources:
            row=states[job]
            record={"job":job,"scheduler_state":row["State"],"exit_code":row["ExitCode"],"files":{}}
            records[name]=record
            if row["State"] in {"RUNNING","PENDING","COMPLETING"}:
                raise ValueError(f"Premature archive for {job}")
            if row["State"] != "COMPLETED" or row["ExitCode"] != "0:0":
                record["measurement"]="unavailable"
                continue
            (out/name).mkdir()
            for f in files:
                source=src/f
                if not source.is_file() or not source.stat().st_size: raise ValueError(f"Missing aggregate {source}")
                sha=digest(source)
                target_file=out/name/f
                shutil.copyfile(source,target_file)
                if digest(target_file) != sha: raise IOError(f"Checksum mismatch for {source}")
                record["files"][f]=sha
            record["measurement"]="captured"
        (out/"collection.json").write_text(json.dumps(records,indent=2,sort_keys=True)+"\n")
        manifest=sorted(p for p in out.rglob("*") if p.is_file())
        (out/"SHA256SUMS").write_text("".join(f"{digest(p)}  {p.relative_to(out)}\n" for p in manifest))
        out.rename(target)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("base",type=Path)
    cli.add_argument("target",type=Path)
    cli.add_argument("--include-followup",action="store_true")
    args=cli.parse_args()
    archive(args.base,args.target,args.include_followup)
