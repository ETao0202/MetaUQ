# Public benchmark controls

Run from a checkout of MetaUQ. Use Python 3.10 or later and select an available
container runtime. The runner downloads small, versioned public controls and
uses four pinned Linux x86-64 images. Docker Desktop can run these images on
Apple Silicon with amd64 emulation. Use an x86-64 Linux node for Apptainer or
Singularity. The first run needs access to Quay.io, NCBI and GitHub.

```bash
python3 benchmark/public_controls/run.py all --runtime docker
```

On a Linux workstation or an HPC compute node:

```bash
python3 benchmark/public_controls/run.py all --runtime apptainer \
  --threads 4 --outdir /path/to/project/metauq-benchmark-controls
```

For SingularityCE, use `--runtime singularity`. Select `assembly`, `binning`,
`profiling` or `dereplication` in place of `all` to run one control. Docker uses
four CPUs and 4 GiB of memory by default. On Slurm, request resources from the
scheduler and match `--threads` to the allocation. No separate databases are
needed for these controls. Specify an empty or new output directory for every run.

| Control | Tool | What is checked |
| --- | --- | --- |
| `assembly` | [MetaQUAST 5.3.0](https://github.com/ablab/quast/releases/tag/quast_5.3.0) (GPL v2) | Combined and per-reference genome fraction when a known genome is omitted. The absent per-reference result remains missing in the native TSV. |
| `binning` | [AMBER 2.0.8](https://github.com/CAMI-challenge/AMBER/tree/v2.0.8) (GPL-3.0) | Base-pair F1 for the public CAMI_low gold standard and the supplied MetaBAT result. |
| `profiling` | [OPAL 1.0.13](https://github.com/CAMI-challenge/OPAL/tree/v1.0.13) (Apache-2.0) | Species detection F1 and Bray–Curtis distance before and after rank normalization. The control retains the same taxon IDs and changes their abundances. |
| `dereplication` | [Galah 0.8.0](https://github.com/wwood/galah/releases/tag/v0.8.0) (GPL-3.0) | Two copies of a genome share one representative selected using an explicit quality table. A distinct genome keeps its own representative. |

`benchmark-output/checks.tsv` records the assertions. The per-tool directories
contain native TSVs, logs, and `run.json` with image digests, input checksums,
arguments and measured wall time. AMBER and OPAL use their native metric writers
with rendering disabled. The output directory contains zero HTML files.

## Compare workflows on labeled data

The four questions below describe proposed comparisons. See [current comparison coverage](../../docs/comparison-coverage.md) for the evidence available from actual runs and controls.

Use these controls to validate the evaluators before benchmarking workflow runs.
Keep one frozen manifest of accessions, truth files, database versions, workflow
revisions and parameters. Record resource use with the same limits in each arm.

| Question | Matched comparison | Primary evidence |
| --- | --- | --- |
| Which assembly recovers more of the known community? | MEGAHIT and metaSPAdes on the same reads with supplied reference genomes | Per-reference genome fraction and misassemblies per assembled Mb |
| Does binning recover more known genomes? | MetaUQ/SemiBin2 and MetaBAT2 on the same assembly and coverage data | Base-pair F1, assigned bases and recovered-genome counts at stated completeness and contamination cutoffs |
| Which profile estimates abundances more accurately? | Sylph and MetaPhlAn 4 on the same reads, with taxon IDs and abundance denominators reconciled | Species F1, Bray–Curtis and total reported abundance before rank normalization |
| Does dereplication scale with accuracy preserved? | MetaUQ/skani and Galah using the same genomes, quality table and ANI and aligned-fraction thresholds | Cluster agreement with labeled membership, retained genomes, wall time and peak RAM |

For a binning comparison, map predictions and truth to the same contig IDs and
keep unassigned contigs in the evaluation universe. Use reference-aligned
contigs to establish truth for comparisons across different assemblies. Treat
detection and abundance as separate outcomes. Use matching taxonomies and report
any taxa that could not be reconciled between the reference and profiler outputs.

## Export run provenance

To produce Workflow Run RO-Crate JSON, use Nextflow 26.10 or later with the
optional configuration. Launch from a study directory using a public repository
revision when you want the Git URL and commit recorded.

```bash
nextflow -c /path/to/MetaUQ/benchmark/public_controls/provenance.config \
  run ETao0202/MetaUQ -r v1.1.1 -profile test,docker
```

The first run downloads [nf-prov 1.8.0](https://github.com/nextflow-io/nf-prov/tree/1.8.0)
(Apache-2.0). Review `provenance/` for local paths and parameter values before
sharing. Keep the Nextflow execution trace and SHA-256 stage receipts with the
run record.

## Score your own binning runs

Run the binners on the same contigs and alignments. Prepare a single-sample
CAMI gold standard whose `@@SEQUENCEID`, `BINID` and `_LENGTH` columns give the
contig ID, source genome and contig length in bases. For cross-binner comparisons,
freeze this entire contig set before comparing the predictions.

```bash
python3 benchmark/public_controls/run.py binning --runtime apptainer \
  --binning-gold truth.binning \
  --binning-prediction quickbin=quickbin/bin_assignments.tsv \
  --binning-prediction semibin2=semibin2/bin_assignments.tsv \
  --binning-prediction lorbin=lorbin/bin_assignments.tsv \
  --outdir binning-benchmark
```

Each prediction is a TSV with `contig_id` and `bin_id` columns. Contigs without
an assignment stay in the gold standard. The scorer rejects duplicate contig
assignments and prediction IDs absent from the gold standard. See
`binning/results.tsv` for AMBER's base-pair scores and
`binning/assigned_bases.tsv` for assigned bases out of the truth set.
A binner that returns zero assignments has an assigned-base count of zero.
