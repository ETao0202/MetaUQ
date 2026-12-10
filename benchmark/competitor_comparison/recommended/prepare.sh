#!/bin/bash
#SBATCH --account=PCON0721
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:10:00
source /etc/profile.d/lmod.sh
set -euo pipefail
module load python/3.12
root=$1
c=$2
cd "$root"
mkdir -p images tmp cache checkm1
export APPTAINER_CACHEDIR="$root/cache"
export APPTAINER_TMPDIR="$root/tmp"
for image in "$c/tofu-images"/*.img; do
    ln -sfn "$(readlink -f "$image")" "images/$(basename "$image")"
done
archive="$root/checkm_data_2015_01_16.tar.gz"
if [[ ! -s "$archive" ]]; then
    curl -fsSL --retry 3 --max-time 1500 --continue-at - --output "$archive.part" \
        https://data.ace.uq.edu.au/public/CheckM_databases/checkm_data_2015_01_16.tar.gz
    [[ $(stat -c %s "$archive.part") = 288590617 ]]
    echo "631012fa598c43fdeb88c619ad282c4d  $archive.part" | md5sum --check
    mv "$archive.part" "$archive"
fi
echo "631012fa598c43fdeb88c619ad282c4d  $archive" | md5sum --check
python3 - "$archive" "$root/checkm1" <<'PY'
import sys, tarfile
with tarfile.open(sys.argv[1]) as source:
    source.extractall(sys.argv[2], filter='data')
PY
test -s "$root/checkm1/hmms/checkm.hmm"
touch "$root/checkm1.ready"
for ref in ikmb/magscot:v1.1 quay.io/biocontainers/maxbin2:2.2.7--h87f3376_4 \
           quay.io/biocontainers/semibin:2.2.0--pyhdfd78af_0 eikematthias/comebin:1.0.4; do
    image_name=$(echo "$ref" | sed -e 's|/|-|g' -e 's|:|-|g').img
    if [[ ! -s "$root/images/$image_name" ]]; then
        apptainer pull --disable-cache "$root/images/$image_name" "docker://$ref"
    fi
    sha256sum "$root/images/$image_name"
done
apptainer exec --cleanenv "$root/images/ikmb-magscot-v1.1.img" sh -c \
   'test -s /opt/hmm/gtdbtk_rel207_tigrfam.hmm && test -s /opt/hmm/gtdbtk_rel207_Pfam-A.hmm'
touch "$root/tofu.ready"
