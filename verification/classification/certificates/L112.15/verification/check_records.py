"""Reconcile the distributed L112.15 records. This script reads logs and metadata."""

from contextlib import redirect_stdout
from hashlib import file_digest
from io import StringIO
from pathlib import Path
import re

from verify_order29_reflection_completion import main as reflection
from verify_order29_triangle_coverage import verify as triangle


def compare_transcript(root, name, check):
    transcript = StringIO()
    with redirect_stdout(transcript):
        check()
    if transcript.getvalue() != (root / name).read_text():
        raise ValueError(f"Recomputed transcript differs from {name}")


def norm_six_digests(root):
    receipt = (root / "U15-NORM-SIX-FINAL-RECHECK.txt").read_text()
    patterns = (
        (r"^([0-9a-f]{64}) ([A-Z0-9.-]+\.txt)$", False),
        (r"^\d+ ([A-Z0-9.-]+\.txt) ([0-9a-f]{64})$", True),
    )
    count = 0
    for pattern, reverse in patterns:
        for a, b in re.findall(pattern, receipt, re.M):
            expected, name = (b, a) if reverse else (a, b)
            with (root / name).open("rb") as stream:
                if file_digest(stream, "sha256").hexdigest() != expected:
                    raise ValueError(f"Digest differs for {name}")
            count += 1
    if count != 30:
        raise ValueError(f"Expected 30 norm-six log digests, verified {count}")
    return count


def main():
    if not __debug__:
        raise SystemExit("Run without Python optimization. The inherited verifiers use assertions.")
    root = Path(__file__).resolve().parent.parent / "records"
    compare_transcript(root, "U15-Q8-ORDER29-REFLECTION-FINAL-RECHECK.txt",
                       lambda: reflection(root, records_only=True))

    def nonreflection():
        if not triangle(root, check_arrays=False, records_only=True):
            raise ValueError("The nonreflection coverage is incomplete.")

    compare_transcript(root, "U15-Q8-ORDER29-TRIANGLE-COMPLETION.txt", nonreflection)
    count = norm_six_digests(root)
    print(f"Matched the two norm-eight coverage transcripts and {count} norm-six log digests.")
    print("Checked distributed records and interval coverage. Search inputs and enumeration are outside this check.")


if __name__ == "__main__":
    main()
