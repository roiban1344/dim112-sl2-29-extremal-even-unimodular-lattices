"""Check that the norm-8 logs of L112.15 cover every case. This script reads logs and metadata."""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path

from verify_order29_reflection_completion import main as reflection
from verify_order29_triangle_coverage import verify as triangle


def compare_transcript(root, name, check):
    transcript = StringIO()
    with redirect_stdout(transcript):
        check()
    if transcript.getvalue() != (root / name).read_text():
        raise ValueError(f"Recomputed transcript differs from {name}")


def main():
    if not __debug__:
        raise SystemExit("Run without Python optimization. The checks use assertions.")
    root = Path(__file__).resolve().parent.parent / "records"
    compare_transcript(root, "REFLECTION-COVERAGE.txt",
                       lambda: reflection(root, records_only=True))

    def nonreflection():
        if not triangle(root, check_arrays=False, records_only=True):
            raise ValueError("The nonreflection coverage is incomplete.")

    compare_transcript(root, "TRIANGLE-COVERAGE.txt", nonreflection)
    print("Matched the two norm-eight coverage transcripts.")
    print("Checked distributed records and interval coverage. Search inputs and enumeration are outside this check.")


if __name__ == "__main__":
    main()
