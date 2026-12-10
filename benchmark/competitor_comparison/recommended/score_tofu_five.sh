#!/bin/bash
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --job-name=MUQ_tofu5truth
source /etc/profile.d/lmod.sh
set -euo pipefail
module load python/3.12
py=$(command -v python3)
base=/fs/scratch/PCON0721/metauq-nc-impl-p3np1v11/competitors
dir="$base/recommended-pilot"
export PATH="/fs/scratch/PCON0721/MetaUQ/micromamba/envs/metauq_phase0/bin:$PATH"
export PYTHONPATH="$base:$dir"
"$py" - "$base" "$dir" "$SLURM_JOB_ID" "$1" <<'PY'
import json,sys
from pathlib import Path
import score_configured as score
base, directory = map(Path,sys.argv[1:3])
job=sys.argv[4]
acct, steps=score.accounting(job)
assert acct['State']=='COMPLETED' and acct['ExitCode']=='0:0'
out=directory/('tofu-five-score-'+sys.argv[3])
out.mkdir()
bins, native=score.verify_tofu(directory/('tofu-five-'+job), include_vamb=False)
manifest=score.table(base/'score-8950168/truth.tsv')
truth=score.build_truth([(r['genome_id'],Path(r['fasta'])) for r in manifest],out,'makeblastdb')
query=out/'query.fa'
owners,sizes=score.write_collection(list(bins.items()),query,'q',reject_duplicate_bins=True)
values,recovered=score.score_truth(query,owners,sizes,truth,'blastn',4,out/'hits.tsv')
record={'job':job,'scoring_job':sys.argv[3],'final_bins':len(bins),'strict_recovered':len(recovered),'bins':values,'slurm':steps,**native}
(out/'tofu_five.json').write_text(json.dumps(record,indent=2,sort_keys=True)+'\n')
PY
