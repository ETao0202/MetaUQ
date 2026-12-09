"""Zero-invasion adapter for native nf-core/mag output directories.

Detects and ingests standard nf-core/mag directory layouts:
  - Assembly/MEGAHIT/<sample>.contigs.fa(.gz)  (or Assembly/SPAdes/*)
  - GenomeBinning/<binner>/bins/<sample>*.fa(.gz)  (MetaBAT2 / SemiBin2 / DASTool / MaxBin2)
  - Optional: geNomad or plasmid summary TSVs (*_plasmid_summary.tsv)
  - Optional: Sylph profiles (*_sylph.tsv) and KEGG pathway tables (*_pathways.tsv)

Emits standard MetaUQ `<sample>_contigs.tsv` (and copies any discovered sylph/pathway TSVs)
so `nextflow run main.nf --mode plugin_only --input <nfcore_mag_dir>` runs end-to-end
without requiring manual renaming or re-running assembly/binning.
"""
from __future__ import annotations

import csv
import gzip
import shutil
from pathlib import Path


def _open_maybe_gz(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open("rt")


def is_nfcore_mag_dir(root: Path) -> bool:
    """Return True if `root` matches nf-core/mag or TOFU-MAaPO directory structures."""
    return (
        (root / "Assembly").is_dir()
        or (root / "GenomeBinning").is_dir()
        or (root / "Megahit").is_dir()
        or (root / "megahit").is_dir()
        or (root / "magscot").is_dir()
    )


def _infer_sample_id_from_assembly(fa: Path) -> str:
    name = fa.name
    if fa.parent.name in {"Megahit", "megahit"}:
        for tofu_suffix in ("_final.contigs.fa.gz", "_final.contigs.fa"):
            if name.endswith(tofu_suffix):
                return name.removesuffix(tofu_suffix)
    for suffix in (
        ".contigs.fa.gz",
        ".contigs.fa",
        "_contigs.fa.gz",
        "_contigs.fa",
        ".scaffolds.fasta.gz",
        ".scaffolds.fasta",
        ".fasta.gz",
        ".fasta",
        ".fa.gz",
        ".fa",
    ):
        if name.endswith(suffix):
            stem = name[: -len(suffix)]
            # nf-core/mag names assemblies like MEGAHIT-S01.contigs.fa.gz or MEGAHIT-group1-S01
            for prefix in ("MEGAHIT-", "SPAdes-", "SPAdesHybrid-"):
                if stem.startswith(prefix):
                    stem = stem[len(prefix) :]
            return stem
    return fa.stem


def _collect_contig_to_bin(nfcore_dir: Path, sample_id: str) -> dict[str, str]:
    """Scan GenomeBinning/*/bins or TOFU-MAaPO magscot/binning folders for `sample_id`."""
    c2b: dict[str, str] = {}
    gb = nfcore_dir / "GenomeBinning"
    binner_dirs: list[Path] = []
    if gb.is_dir():
        # Prefer refined bins (DASTool) if present, else SemiBin2/MetaBAT2/MaxBin2
        binner_priority = ["DASTool", "SemiBin2", "MetaBAT2", "MaxBin2"]
        for name in binner_priority:
            d = gb / name / "bins"
            if d.is_dir():
                binner_dirs.append(d)
        for d in sorted(gb.glob("*/bins")):
            if d.is_dir() and d not in binner_dirs:
                binner_dirs.append(d)

    for bdir in binner_dirs:
        matched_bins = [
            f
            for f in sorted(bdir.glob("*.fa*"))
            if f.is_file() and (sample_id in f.name)
        ]
        if not matched_bins:
            continue
        for bf in matched_bins:
            with _open_maybe_gz(bf) as fh:
                for line in fh:
                    if line.startswith(">"):
                        cid = line[1:].split()[0]
                        c2b.setdefault(cid, bf.name)
        if c2b:
            break
    if not c2b:
        # Support TOFU-MAaPO / MAGScoT contig-to-bin TSVs or bin FASTA folders
        for folder in ("magscot", "MAGScoT", "binning"):
            root = nfcore_dir / folder
            if not root.is_dir():
                continue
            for tsv in sorted(root.rglob("*.tsv")) + sorted(root.rglob("*.contig_to_bin*")):
                if sample_id not in tsv.name and sample_id not in str(tsv.parent):
                    continue
                with tsv.open() as fh:
                    for line in fh:
                        if not line.strip():
                            continue
                        parts = line.rstrip("\n").split("\t")
                        if len(parts) >= 2 and parts[0] not in {"contig_id", "contig", "bin_id"}:
                            c2b.setdefault(parts[1] if "bin" in parts[0].lower() and "." in parts[0] else parts[0], parts[0] if "bin" in parts[0].lower() and "." in parts[0] else parts[1])
            if not c2b:
                for bf in sorted(root.rglob("*.fa*")):
                    if bf.is_file() and sample_id in bf.name:
                        with _open_maybe_gz(bf) as fh:
                            for line in fh:
                                if line.startswith(">"):
                                    c2b.setdefault(line[1:].split()[0], bf.name)
            if c2b:
                break
    return c2b


def _collect_plasmid_scores(nfcore_dir: Path, sample_id: str) -> dict[str, float]:
    scores: dict[str, float] = {}
    for tsv in sorted(nfcore_dir.rglob("*plasmid_summary.tsv")):
        if sample_id not in tsv.name and sample_id not in str(tsv.parent):
            continue
        with tsv.open() as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                cid = (r.get("seq_name") or r.get("contig_id") or "").strip()
                if cid:
                    scores[cid] = float(r.get("plasmid_score") or 0.0)
    return scores


def ingest_nfcore_mag_outputs(nfcore_dir: Path, output_dir: Path) -> list[str]:
    """Convert native nf-core/mag outputs into MetaUQ plugin-ready TSVs.

    Returns the sorted list of ingested sample IDs.
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    asm_root = nfcore_dir / "Assembly"
    asm_files: list[Path] = []
    if asm_root.is_dir():
        for pattern in ("*/*contigs.fa*", "*/*scaffolds.fasta*", "*/*.fa*", "*.fa*"):
            for f in sorted(asm_root.glob(pattern)):
                if f.is_file() and f not in asm_files:
                    asm_files.append(f)
    for tofu_asm in (nfcore_dir / "Megahit", nfcore_dir / "megahit", nfcore_dir / "assembly"):
        if tofu_asm.is_dir():
            for f in sorted(tofu_asm.rglob("*.fa*")):
                if f.is_file() and f not in asm_files:
                    asm_files.append(f)

    ingested_samples: list[str] = []
    for fa in asm_files:
        sid = _infer_sample_id_from_assembly(fa)
        c2b = _collect_contig_to_bin(nfcore_dir, sid)
        pscores = _collect_plasmid_scores(nfcore_dir, sid)

        out_tsv = output_dir / f"{sid}_contigs.tsv"
        n_contigs = 0
        with _open_maybe_gz(fa) as fin, out_tsv.open("w", newline="") as fout:
            w = csv.writer(fout, delimiter="\t")
            w.writerow(["contig_id", "length_bp", "bin_id", "plasmid_score"])
            cid: str | None = None
            clen = 0
            for line in fin:
                if line.startswith(">"):
                    if cid is not None:
                        # If plasmid score not externally provided, preserve 0.0 unless contig header marks plasmid
                        ps = pscores.get(cid, 0.90 if "plasmid" in cid.lower() else 0.0)
                        w.writerow([cid, clen, c2b.get(cid, "unbinned"), f"{ps:.4f}"])
                        n_contigs += 1
                    cid = line[1:].split()[0]
                    clen = 0
                else:
                    clen += len(line.strip())
            if cid is not None:
                ps = pscores.get(cid, 0.90 if "plasmid" in cid.lower() else 0.0)
                w.writerow([cid, clen, c2b.get(cid, "unbinned"), f"{ps:.4f}"])
                n_contigs += 1

        if n_contigs > 0:
            ingested_samples.append(sid)

    # Pass through any pre-existing MetaUQ-compatible TSVs in the nf-core/mag tree
    for suffix in ("*_sylph.tsv", "*_candidates.txt", "*_features.tsv", "*_pathways.tsv"):
        for f in sorted(nfcore_dir.rglob(suffix)):
            if f.is_file():
                dst = output_dir / f.name
                if not dst.exists():
                    shutil.copy2(f, dst)

    return sorted(set(ingested_samples))
