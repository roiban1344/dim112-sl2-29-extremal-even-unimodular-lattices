"""Rebuild the recorded norm-seven blocks using the signed-five and signed-six inputs."""

import argparse
import csv
from hashlib import file_digest
from pathlib import Path
import shlex
import subprocess
import sys


def read_table(path):
    with Path(path).open(newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def check_hash(path, expected):
    with path.open("rb") as source:
        actual = file_digest(source, "sha256").hexdigest()
    if actual != expected:
        raise ValueError(f"SHA-256 mismatch for {path}: {actual}")


def rebuild(side, stop, list_only):
    stages = [row for row in read_table("signed-seven-stages.tsv")
              if int(row["sign"]) == side and int(row["stage"]) <= stop]
    if not stages:
        raise ValueError("No requested stages")
    needed = int(stages[-1]["sources"])
    selected = []
    with (Path("../../classification/certificates/L112.15/records") / stages[-1]["receipt"]).open() as stream:
        for line in stream:
            if line.startswith("Exact input verified "):
                selected.append(line.split()[3])
    sources = {row["file"]: row for row in read_table("signed-seven-sources.tsv")}
    for file in selected[:needed]:
        row = sources[file]
        path = Path(file)
        args = shlex.split(row["sage_python_arguments"])
        if list_only:
            print(shlex.join(args) if args else f"Packaged seed: {file}")
            continue
        if not path.exists() and args:
            subprocess.run([sys.executable, *args], check=True)
        check_hash(path, row["sha256"])

    previous = None
    for row in stages:
        stem = Path("involutive-neighbors") / f"signed-seven-export-{side}-stage{row['stage']}"
        receipt = Path("../../classification/certificates/L112.15/records") / row["receipt"]
        args = ["export_signed_seven.py", str(side), str(receipt), str(stem),
                "--limit-files", row["sources"]]
        if previous:
            args.extend(["--prefix", str(previous[0]), "--prefix-receipt", str(previous[1]), "--suffix-only"])
        if list_only:
            print(shlex.join(args))
        else:
            array = stem.with_suffix(".npy")
            if not array.exists():
                subprocess.run([sys.executable, *args], check=True)
            check_hash(array, row["sha256"])
        previous = stem, receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("side", type=int, choices=(0, 1))
    parser.add_argument("--through-stage", type=int, choices=range(1, 5), default=4)
    parser.add_argument("--list", action="store_true")
    args = parser.parse_args()
    rebuild(args.side, args.through_stage, args.list)
