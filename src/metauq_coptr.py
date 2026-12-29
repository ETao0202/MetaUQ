"""Read external CoPTR 1.1.4 estimate matrices separately from workflow products."""
from __future__ import annotations

import csv
from hashlib import sha256
from io import StringIO
import json
import math
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory


HEADER = "log2(PTR):genome_id/sample_id"
# Tokens are copied verbatim to TSV. float() also accepts underscores and Unicode digits.
_NUMBER = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", re.ASCII)


def valid_estimate_token(value: str) -> bool:
    """Require a portable numeric literal in both imported CSV and reported TSV."""
    return _NUMBER.fullmatch(value) is not None and math.isfinite(float(value))


def _bind(columns: list[str], samples: list[dict]) -> list[tuple[str, str]]:
    aliases: dict[str, set[str]] = {}
    labels: dict[str, str] = {}
    for sample in samples:
        iid = sample["input_id"]
        sid = sample.get("sample_id", iid)
        if (not isinstance(iid, str) or not isinstance(sid, str) or not iid or not sid
                or "/" in iid or "\\" in iid or iid in {".", ".."} or iid in labels
                or not iid.isprintable() or not sid.isprintable()):
            raise ValueError("Invalid or duplicate identifier in plan.json")
        labels[iid] = sid
        for identifier in (iid, sid):
            aliases.setdefault(identifier, set()).add(iid)
    bindings = []
    for key in columns:
        if len(aliases.get(key, ())) != 1:
            raise ValueError(f"Unknown or ambiguous CoPTR column {key!r}. Use unique plan input IDs.")
        iid, = aliases[key]
        bindings.append((iid, labels[iid]))
    if len(set(bindings)) != len(columns):
        raise ValueError("Multiple CoPTR columns point to the same input")
    return bindings


def import_matrix(outdir: Path, source: Path) -> list[dict]:
    """Validate the entire CSV before writing. Never replace previous imports."""
    plan = json.loads((outdir / "plan.json").read_text(encoding="utf-8"))
    if plan.get("execution", {}).get("stub_run"):
        raise ValueError("Cannot import external results into a stub run")
    raw = source.read_bytes()
    digest = sha256(raw).hexdigest()
    reader = csv.reader(StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    header = next(reader, [])
    if len(header) < 2 or header[0] != HEADER:
        raise ValueError(f"Expected a CoPTR estimate CSV starting with {HEADER!r}")
    bindings = _bind(header[1:], plan["samples"])
    outputs = [StringIO() for _ in bindings]
    counts = [0] * len(outputs)
    seen = set()
    for row in reader:
        if not row:
            continue
        if len(row) != len(header):
            raise ValueError(f"Wrong column count at line {reader.line_num}")
        key = row[0]
        if (not key.strip() or key != key.strip() or not key.isprintable()
                or '"' in key or key in seen):
            raise ValueError(f"Invalid or duplicate genome ID at line {reader.line_num}")
        seen.add(key)
        for i, cell in enumerate(row[1:]):
            value = cell.strip()
            if value.lower() in {"", "na", "nan"}:
                continue
            if not valid_estimate_token(value):
                raise ValueError(f"Invalid or non-finite estimate at line {reader.line_num}, column {i + 2}")
            outputs[i].write(f"{key}\t{value}\n")
            counts[i] += 1

    folder = outdir / "v1_strain_growth"
    if folder.is_symlink():
        raise ValueError("Refusing to write through a symbolic link")
    folder.mkdir(exist_ok=True)
    receipts = []
    with TemporaryDirectory(dir=folder, prefix=".coptr-") as tmp:
        pending = []
        for i, (iid, sid) in enumerate(bindings):
            table = ("genome\tlog2_ptr\n" + outputs[i].getvalue()).encode("utf-8")
            info = dict(schema=1, input_id=iid, sample_id=sid, source="coptr_csv",
                        source_column=header[i+1], source_sha256=digest,
                        table_sha256=sha256(table).hexdigest(), rows=counts[i],
                        state="imported" if counts[i] else "no_estimates")
            receipts.append(info)
            receipt = (json.dumps(info, sort_keys=True) + "\n").encode("utf-8")
            for suffix, content in (("tsv", table), ("json", receipt)):
                dest = folder / f"{iid}_coptr_import.{suffix}"
                if dest.is_symlink() or (dest.exists() and dest.read_bytes() != content):
                    raise ValueError(f"Conflicting prior import at {dest.name}")
                if not dest.exists():
                    stage = Path(tmp) / dest.name
                    stage.write_bytes(content)
                    pending.append((stage, dest))
        published = []
        try:
            for stage, dest in pending:
                os.link(stage, dest)
                published.append(dest)
        except OSError:
            for dest in reversed(published):
                dest.unlink(missing_ok=True)
            raise
    return receipts
