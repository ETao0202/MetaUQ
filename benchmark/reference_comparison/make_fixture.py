"""Generate a deterministic paired-end benchmark from random DNA."""

import argparse
from pathlib import Path
import random


def generate(root: Path) -> None:
    rng = random.Random(2407)
    bases = "ACGT"
    complement = str.maketrans(bases, "TGCA")
    ref_a, ref_b = ("".join(rng.choices(bases, k=24_000)) for _ in range(2))

    # The sampled source has a divergent reference patch. The absent catalogue
    # entry matches the source there and diverges elsewhere.
    def substitute(base: str, rate: float) -> str:
        return rng.choice(bases.replace(base, "")) if rng.random() < rate else base

    patch = slice(10_000, 11_000)
    source_a = ref_a[:patch.start] + "".join(substitute(b, 0.035) for b in ref_a[patch]) + ref_a[patch.stop:]
    absent = ("".join(substitute(b, 0.05) for b in ref_a[:patch.start]) + source_a[patch]
              + "".join(substitute(b, 0.05) for b in ref_a[patch.stop:]))
    refs = root / "refs"
    refs.mkdir(parents=True, exist_ok=True)
    for name, sequence in [("origin_a", ref_a), ("origin_b", ref_b), ("absent_neighbor", absent)]:
        (refs / f"{name}.fna").write_text(f">{name}\n{sequence}\n")
    (root / "candidates.txt").write_text("origin_a\norigin_b\nabsent_neighbor\n")
    (root / "truth.tsv").write_text(
        "sample_id\taccession\tstatus\n"
        "demo\torigin_a\tpresent\n"
        "demo\torigin_b\tpresent\n"
        "demo\tabsent_neighbor\tabsent\n"
    )

    with (root / "demo_R1.fastq").open("w") as left, (root / "demo_R2.fastq").open("w") as right:
        for accession, sequence in [("origin_a", source_a), ("origin_b", ref_b)]:
            for i in range(4000):
                start = rng.randrange(len(sequence) - 349)
                fragment = sequence[start:start + 350]
                left.write(f"@{accession}_{i}/1\n{fragment[:150]}\n+\n{'I' * 150}\n")
                right.write(f"@{accession}_{i}/2\n{fragment[-150:].translate(complement)[::-1]}\n+\n{'I' * 150}\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("outdir", type=Path)
    generate(parser.parse_args().outdir)
