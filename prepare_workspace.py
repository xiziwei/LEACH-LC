"""Verify the public LEACH-LC sources and, optionally, restore their original paths."""
import argparse
import csv
import hashlib
import os
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parent
EMPTY_DIRS = (
    "leach/0924_risk_fusion_train", "leach/0924_risk_fusion",
    "TTE_target388858_20261117/data", "TTE_target388858_20261117/tables",
    "TTE_target388858_20261117/figures",
    "evaluation/main_analysis_R0p125/figure5_single_nns_20261117/data",
    "evaluation/main_analysis_R0p125/figure5_single_nns_20261117/figures",
)


def safe_path(value):
    path = PurePosixPath(value)
    if (not path.parts or path.is_absolute() or ".." in path.parts
            or "\\" in value or ":" in value or ".git" in path.parts):
        raise ValueError(f"Invalid relative path: {value}")
    return Path(*path.parts)


def verify_sources():
    with (ROOT / "SOURCE_INDEX.csv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 88:
        raise ValueError("Expected 87 study scripts and one TreeAge file map.")
    for key in ("source_path", "runtime_path"):
        if len({row[key].casefold() for row in rows}) != len(rows):
            raise ValueError(f"Duplicate {key} in SOURCE_INDEX.csv")
    verified = []
    for row in rows:
        source = ROOT / safe_path(row["source_path"])
        dest = safe_path(row["runtime_path"])
        if ROOT not in source.resolve().parents or not source.is_file():
            raise ValueError(f"Missing or external source: {source}")
        data = source.read_bytes()
        if hashlib.sha256(data).hexdigest() != row["sha256"]:
            raise ValueError(f"Source checksum mismatch: {source}")
        verified.append((dest, data))
    return verified


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, metavar="NEW_DIRECTORY",
                        help="copy verified files into a new, separate analysis tree")
    args = parser.parse_args()
    files = verify_sources()
    print(f"Verified {len(files)} study files.")
    if args.output is None:
        return
    out = args.output.resolve()
    if out == ROOT or ROOT in out.parents or out.exists():
        parser.error("Choose a new directory outside the repository.")
    # Historical figure paths may exceed the classic Windows path limit.
    if os.name == "nt" and not str(out).startswith("\\\\?\\"):
        raw = str(out)
        out = Path("\\\\?\\UNC\\" + raw[2:] if raw.startswith("\\\\") else "\\\\?\\" + raw)
    out.mkdir(parents=True, exist_ok=False)
    for relative, data in files:
        target = out / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open("xb") as handle:
            handle.write(data)
        if target.read_bytes() != data:
            raise OSError(f"Copy verification failed: {target}")
    for folder in EMPTY_DIRS:
        (out / folder).mkdir(parents=True, exist_ok=True)
    print(f"Restored the original source layout in {args.output.resolve()}")


if __name__ == "__main__":
    main()
