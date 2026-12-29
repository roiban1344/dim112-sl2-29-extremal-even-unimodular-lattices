"""Verify the archived shell inputs by streaming a decompressed tar on stdin."""

import csv
from hashlib import sha256
from pathlib import Path
import sys
import tarfile

CERT = Path(__file__).resolve().parent.parent


def verify_intervals(files):
    receipt = CERT / "records/U15-Q8-ORDER29-TRIANGLE-COMPLETION.txt"
    recorded = []
    for line in receipt.read_text().splitlines():
        if line.startswith("Verified residue interval "):
            recorded.append(tuple(line.split()[3:]))
    matching = []
    with (CERT / "recorded-intervals.tsv").open(newline="") as ledger:
        for row in csv.DictReader(ledger, delimiter="\t"):
            matching.append((row["side"], row["difference"], files[row["left_data"]][1],
                             files[row["right_data"]][1], row["first_bucket"],
                             row["stop_exclusive"], row["log_sha256"], row["log"]))
    if len(matching) != 56 or matching != recorded:
        raise ValueError("Interval index differs from the completion record")
    print(f"Matched all {len(matching)} residue intervals to their stored input hashes.")


def verify(stream):
    with (CERT / "shell-data.tsv").open(newline="") as manifest:
        rows = list(csv.DictReader(manifest, delimiter="\t"))
    remaining = {row["file"]: (int(row["bytes"]), row["sha256"]) for row in rows}
    if len(remaining) != len(rows):
        raise ValueError("Duplicate file in the shell inventory")
    verify_intervals(remaining)
    with tarfile.open(fileobj=stream, mode="r|") as archive:
        for member in archive:
            expected = remaining.pop(member.name, None)
            if expected is None or not member.isfile():
                raise ValueError(f"Unexpected archive member: {member.name}")
            if (member.uid, member.gid, member.mtime, member.uname, member.gname) != (0, 0, 0, "", ""):
                raise ValueError(f"Unexpected metadata: {member.name}")
            content = sha256()
            with archive.extractfile(member) as source:
                for block in iter(lambda: source.read(1024 * 1024), b""):
                    content.update(block)
            if (member.size, content.hexdigest()) != expected:
                raise ValueError(f"Size or digest mismatch: {member.name}")
    if remaining:
        raise ValueError(f"Missing archive members: {', '.join(sorted(remaining))}")
    print(f"Verified all {len(rows)} shell inputs ({sum(int(row['bytes']) for row in rows):,} bytes).")


if __name__ == "__main__":
    verify(sys.stdin.buffer)
