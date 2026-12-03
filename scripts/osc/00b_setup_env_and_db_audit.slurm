#!/usr/bin/env bash
#SBATCH --job-name=metauq_env_setup
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/00b_env_setup_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/00b_env_setup_%j.err

# MetaUQ Phase 0 — Step 00b: Audit Lab Conda/DBs & Install Clean Scratch Micromamba Env
set -euo pipefail

ESS_ROOT="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH_ROOT="/fs/scratch/PCON0721/MetaUQ"
MAMBA_ROOT="${SCRATCH_ROOT}/micromamba"
ENV_NAME="metauq_phase0"
QC_ENV="metauq_checkm2"

mkdir -p "${MAMBA_ROOT}/bin" "${ESS_ROOT}/results/osc_audit"

echo "=== 1. Check Existing Lab Scripts & Lmod ==="
source /etc/profile.d/lmod.sh 2>/dev/null || true
module avail 2>&1 | grep -iE "miniconda|mamba|python|apptainer|nextflow|blast|samtools" | head -n 40 || true
echo "--- Lab MetaPhlAn/Kraken script paths ---"
grep -E "conda|mamba|db|DB|metaphlan|checkm|gunc|kraken" /fs/ess/PCON0721/Ke_lab/Shudi/03_script/run_metaphlan4_PE.sh /fs/ess/PCON0721/Ke_lab/Shudi/03_script/run_kraken_shotgun.sh 2>/dev/null | head -n 40 || true

echo "=== 2. Install Standalone Micromamba in /fs/scratch (keeps /fs/ess clean) ==="
MM_BIN="${MAMBA_ROOT}/bin/micromamba"
if [ ! -x "${MM_BIN}" ]; then
  curl -fLsS --retry 3 https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xvj -C "${MAMBA_ROOT}" bin/micromamba
fi
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT}"

echo "=== 3. Create / Verify ${ENV_NAME} Environment ==="
if [ ! -s "${MAMBA_ROOT}/envs/${ENV_NAME}/conda-meta/history" ]; then
  "${MM_BIN}" create -y -n "${ENV_NAME}" --strict-channel-priority -c conda-forge -c bioconda \
    python=3.11 \
    insilicoseq \
    megahit \
    metabat2 \
    minimap2 \
    samtools \
    blast \
    sylph \
    coverm \
    skani \
    prodigal \
    barrnap \
    trnascan-se \
    numpy pandas scipy scikit-learn lightgbm matplotlib seaborn pyarrow
fi

echo "=== 4. CheckM2 has its own Python and TensorFlow dependencies ==="
QC_PREFIX="${MAMBA_ROOT}/envs/${QC_ENV}"
if [[ ! -x "${QC_PREFIX}/bin/checkm2" || ! -s "${QC_PREFIX}/conda-meta/history" ]]; then
  if [[ -e "${QC_PREFIX}" ]]; then
    mv "${QC_PREFIX}" "${QC_PREFIX}.partial.${SLURM_JOB_ID:-$$}"
  fi
  # OSC home can be at quota. Keep the cache on scratch and disable home registration.
  set +u
  source /etc/profile.d/lmod.sh
  module load miniconda3/24.1.2-py310
  set -u
  CONDA_REGISTER_ENVS=false CONDA_PKGS_DIRS="${MAMBA_ROOT}/pkgs" \
    conda create -y --prefix "${QC_PREFIX}" --override-channels --strict-channel-priority \
      -c conda-forge -c bioconda python=3.12 checkm2=1.1.0 'tensorflow=2.18=cpu*'
fi

echo "=== 5. Record Exact Verified Tool Versions ==="
VER_OUT="${ESS_ROOT}/results/osc_audit/verified_tool_versions.tsv"
"${MM_BIN}" run -n "${QC_ENV}" checkm2 --version
"${MAMBA_ROOT}/envs/${ENV_NAME}/bin/python" - "${MAMBA_ROOT}/envs" "${ENV_NAME}" "${QC_ENV}" > "${VER_OUT}.tmp" <<'PYEOF'
import json
import sys
from pathlib import Path

envs, core, qc = sys.argv[1:]
packages_by_env = {
    core: "insilicoseq megahit metabat2 minimap2 samtools blast sylph coverm skani prodigal barrnap trnascan-se".split(),
    qc: ["checkm2"],
}
print("package\tenv\tversion\tbuild")
for env, names in packages_by_env.items():
    metadata = {}
    for path in (Path(envs) / env / "conda-meta").glob("*.json"):
        record = json.loads(path.read_text())
        metadata[record["name"]] = record
    for name in names:
        record = metadata[name]
        print(name, env, record["version"], record["build"], sep="\t")
PYEOF
mv "${VER_OUT}.tmp" "${VER_OUT}"

echo "=== 6. Check / Download CheckM2 Database to /fs/scratch ==="
CM2_DB_DIR="${SCRATCH_ROOT}/db/checkm2"
mkdir -p "${CM2_DB_DIR}"
if [[ -z $(find "${CM2_DB_DIR}" -type f -name 'uniref100.KO.1.dmnd' -size +0c -print -quit) ]]; then
  "${MM_BIN}" run -n "${QC_ENV}" checkm2 database --download --path "${CM2_DB_DIR}"
fi
CM2_DB=$(find "${CM2_DB_DIR}" -type f -name 'uniref100.KO.1.dmnd' -size +0c -print -quit)
[[ -n "${CM2_DB}" ]] || { echo "CheckM2 database missing under ${CM2_DB_DIR}" >&2; exit 1; }
"${MM_BIN}" list -n "${ENV_NAME}" --explicit > "${ESS_ROOT}/results/osc_audit/metauq_phase0_explicit.txt"
"${MM_BIN}" list -n "${QC_ENV}" --explicit > "${ESS_ROOT}/results/osc_audit/metauq_checkm2_explicit.txt"

echo "Environment setup complete. Versions written to ${VER_OUT}:"
cat "${VER_OUT}"
