"""Check archived shell identities against the recorded counts and hashes."""

import argparse
import csv
from hashlib import file_digest
import json
from pathlib import Path


def verify(selected):
    with Path("shell-data.tsv").open(newline="") as source:
        rows = list(csv.DictReader(source, delimiter="\t"))
    names = {row["file"] for row in rows}
    if selected - names:
        raise ValueError(f"Unknown files: {sorted(selected - names)}")
    for row in rows:
        name = row["file"]
        if selected and name not in selected:
            continue
        path = Path(name)
        if path.stat().st_size != int(row["bytes"]):
            raise ValueError(f"Unexpected size for {path}")
        with path.open("rb") as content:
            if file_digest(content, "sha256").hexdigest() != row["sha256"]:
                raise ValueError(f"SHA-256 mismatch for {path}")
        if path.suffix == ".npy":
            import numpy as np
            meta = json.loads(path.with_suffix(".json").read_text())
            arr = np.load(path, mmap_mode="r", allow_pickle=False)
            count = meta["rows"]
            if (arr.ndim != 2 or arr.shape[1] != 56 or not 0 < count <= len(arr)
                    or arr[count:].any() or meta["array_sha256"] != row["sha256"]):
                raise ValueError(f"Wrong row count or metadata for {path}")
        print(f"{path}: verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("files", nargs="*", help="Check selected manifest entries, or every entry if omitted.")
    args = parser.parse_args()
    verify(set(args.files))
