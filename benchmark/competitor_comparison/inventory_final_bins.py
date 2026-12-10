#!/usr/bin/env python3
"""Inventory immediate FASTA files in one explicitly selected final catalogue."""
import argparse
import csv
import os
import re
from pathlib import Path

from compare_pipelines import confirmed_empty


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--final-directory", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--layout", choices=("final", "tofu-metabat-1.6.0", "metawrap-metabat2-1.3.2"), default="final")
    p.add_argument("--empty-report", type=Path)
    args = p.parse_args()
    try:
        files = {}
        for path in sorted(args.final_directory.iterdir()):
            if (args.layout == "tofu-metabat-1.6.0" and path.name.endswith("_bin.emptydummy.fa")
                    and path.is_file() and path.stat().st_size == 0):
                continue  # Native 1.6.0 METABAT task unconditionally touches this sentinel.
            name = path.name.removesuffix(".gz")
            if args.layout == "metawrap-metabat2-1.3.2" and name.lower().endswith(".fa"):
                if name in {"bin.unbinned.fa", "bin.tooShort.fa", "bin.lowDepth.fa"}:
                    continue
                if not re.fullmatch(r"bin\.\d+\.fa", name):
                    raise ValueError(f"{path}: unexpected metaWRAP 1.3.2 MetaBAT2 FASTA")
            if name.lower().endswith((".fasta", ".fna", ".fa")):
                key = name.rsplit(".", 1)[0]
                if key in files or not path.is_file() or not path.stat().st_size:
                    raise ValueError(f"{path}: duplicate or empty final FASTA")
                files[key] = path
        if not files:
            if not args.empty_report:
                raise ValueError("no final FASTAs; explicit --empty-report required")
            confirmed_empty(args.empty_report, args.sample)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("x", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["bin_id", "fasta"])
            w.writerows((k, os.path.relpath(v, args.output.parent)) for k, v in files.items())
    except (ValueError, OSError) as ex:
        p.exit(2, f"inventory error: {ex}\n")


if __name__ == "__main__":
    main()
