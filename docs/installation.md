# Installation

## Choose a setup bundle

Install a supported container runtime first. On a Mac, start Docker Desktop.
On a cluster, load the Apptainer or Singularity module provided by your site.
Use the [environment check](tutorial.md#1-identify-your-computer-or-cluster)
if you are unsure which runtime is available. Running the workflow also
requires Nextflow and compatible Java. CI uses Nextflow 24.04.4 and Java 17.

| Goal | Bundle | Prepared resources |
| --- | --- | --- |
| Try MetaVerity on your machine | `smoke` | The MetaVerity image and bundled test inputs |
| Prepare the short-read workflow on Linux x86-64 | `core` | 16 images and the three core databases |
| Cache pinned images from the current checkout on Linux x86-64 | `full` | 49 registry images and the same three core databases. LorBin uses a separate build. |

The [command reference](commands.md) provides copyable setup commands for
each runtime, separate download phases, and shared cache options. Site-managed
or module-specific databases are listed below.

## Prepare the core databases

The three core databases need about 20 GB, plus space for references,
containers, inputs, and intermediate files. If images are already available,
use the database phase from a fresh working directory. This example uses
Apptainer on Linux x86-64.

```bash
curl -fsSLo metauq-setup.sh https://raw.githubusercontent.com/ETao0202/MetaUQ/setup-v1.1.1/scripts/metaverity_setup.sh && bash metauq-setup.sh --bundle core --phase databases --runtime apptainer
```

The setup writes `metauq-setup/core-databases.yml`. Supply your FASTQs or
public accession and study-specific reference files when you
[run the core workflow](commands.md#run-from-the-prepared-installation).

| Database | Used by | Workflow parameter |
| --- | --- | --- |
| Sylph GTDB-R220 sketch | Core taxonomic profiling | `--sylph_db` |
| geNomad database | Core contig classification | `--genomad_db` |
| CheckM2 DIAMOND v3 | MAG quality and Binette refinement | `--checkm2_db` |
| Host reference index | Optional minimap2 host removal | `--host_index` |
| GTDB-Tk and GUNC databases | Optional taxonomy and quality checks | `--gtdbtk_db`, `--gunc_db` |
| CheckV and iPHoP databases | Optional contig annotation | `--checkv_db`, `--iphop_db` |
| Bakta database | Optional genome annotation and pangenome path | `--bakta_db` |

The one-command setup downloads the first three databases. Follow the
[tool catalogue](modules.md) for the requirements of any optional path you
enable.

## Install the standalone Python CLI

Use this path when you want the `metaverity` commands outside Nextflow. It requires
Python 3.10 or newer.

```bash
git clone --branch v1.1.1 https://github.com/ETao0202/MetaUQ.git
cd MetaUQ
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
metaverity --help
```
