# MetaUQ command reference

Choose a bundle, then choose whether to download everything for that bundle
in one run or prepare images and databases in separate phases.

| Bundle | Image downloads | Database downloads |
| --- | --- | --- |
| `smoke` | One multi-platform MetaUQ image for the public test | None |
| `core` | 16 images covering the short-read core and its input/QC choices | Sylph GTDB-R220, geNomad and CheckM2 DIAMOND v3 |
| `full` | 38 images from the pinned setup release. The checkout's installer lists the images for that checkout | The same three core databases |

Optional database-backed modules may need site-managed databases or custom
runtimes. See the [tool catalogue](modules.md) for those requirements.
Your samples and study-specific reference FASTAs are provided when running an
analysis. Some registries and download hosts may need to be accessible from
a site's network-enabled node.

## Set up and test on a Mac

Start Docker Desktop and ensure `nextflow -version` works. From a new
directory, run:

```bash
curl -fsSLo metauq-setup.sh https://raw.githubusercontent.com/ETao0202/MetaUQ/setup-v1.1.1/scripts/metauq_setup.sh && bash metauq-setup.sh --bundle smoke --runtime docker --test
```

You can also use the smoke bundle on Linux with Docker, Apptainer or
Singularity. Replace the runtime flag with the one your computer provides.
Without `--test`, image and database preparation can be run separately from
Nextflow and Java.

## Prepare a Linux workstation or HPC project

Use a Linux x86-64 machine. For Slurm, use a shared project directory readable
by the compute nodes. Check your environment in the
[tutorial](tutorial.md#1-identify-your-computer-or-cluster).

```bash
curl -fsSLo metauq-setup.sh https://raw.githubusercontent.com/ETao0202/MetaUQ/setup-v1.1.1/scripts/metauq_setup.sh && bash metauq-setup.sh --bundle core --runtime apptainer
```

Replace `--bundle core` with `--bundle full` to download all released
images. Choose `--runtime docker` or `--runtime singularity` where appropriate.
The core databases require about 20 GB of storage before counting container
images and task data.

### Preview, split or resume preparation

| What you want | Command |
| --- | --- |
| See the full image list before downloading | `bash metauq-setup.sh --bundle full --phase images --list` |
| Prepare only the full set of images | `bash metauq-setup.sh --bundle full --phase images --runtime apptainer` |
| Prepare only the core databases | `bash metauq-setup.sh --bundle core --phase databases --runtime apptainer` |
| Use shared caches already present at your site | Add `--cache-dir /shared/images` and `--db-dir /shared/db` |
| Store the setup outside your working directory | Add `--directory /shared/project/metauq-setup` |
| Test the prepared environment | Add `--test` |

Rerun the same command after an interrupted download. Completed SIF
images and prepared core databases are reused. Docker keeps its own image
store. An Apptainer or Singularity cache prepared using `--cache-dir` is
written into the generated Nextflow configuration.

## Run from the prepared installation

The default setup directory includes a local source checkout, a container
configuration, and, after the database phase, `core-databases.yml`.

Run the fixture later from a new study directory using the prepared paths:

```bash
nextflow -c /path/to/metauq-setup/containers.config run /path/to/metauq-setup/source-v1.1.1 -profile test,apptainer
```

For a paired FASTQ study from the directory where you prepared `./metauq-setup`:

```bash
nextflow -c ./metauq-setup/containers.config run ./metauq-setup/source-v1.1.1 \
  -profile apptainer -params-file ./metauq-setup/core-databases.yml \
  --input samplesheet.csv --reference_candidates accessions.txt \
  --ref_genome_dir ref_genomes -resume
```

| Change the run | Choose |
| --- | --- |
| Use a public paired run | Replace `--input samplesheet.csv` with `--sra DRR032968` or `--sra_list sra_accessions.txt` |
| Submit tasks to Slurm | Add `-c cluster.config` before `run` and use `-profile slurm,apptainer`. Set the account and partition in the local config |
| Compare reference catalogues | Add `--compare_references` |
| Cap additional reference comparisons | Add `--reference_review_limit 10` on its own |
| Group samples for assembly | Add `--assembly_mode grouped` and include `group_id` in the sample sheet |
| Add an optional analysis | Choose a flag from the [tool catalogue](modules.md) |
| Assemble long reads, bin existing contigs, or assess eukaryotic MAGs | Choose a [standalone analysis](usage.md#8-standalone-analyses) |

For sample-sheet and reference formats, see the [tutorial](tutorial.md).
For published file names and units, see [outputs](output.md).
For a manual acceptance run with explicit checks, see [self-test](self-test.md).

## Check the evaluation tools

Run the [public benchmark controls](../benchmark/public_controls/README.md)
with Docker, Apptainer, or Singularity. They verify the scoring inputs and
TSV outputs for assembly, binning, taxonomic profiles, and dereplication.

## Print long-read choices in the terminal

```bash
nextflow run ETao0202/MetaUQ -r main -latest --help
nextflow run ETao0202/MetaUQ -r main -latest --list_longread_presets
```

Choose an assembly-only or assembly-and-binning preset for your read type.
See the [tool selection examples](usage.md#choose-a-long-read-preset-or-tools).
