"""Check the distributed SHA-256 column of REDACTIONS.tsv against the files in this directory."""
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
bad = 0
rows = [l.rstrip('\n').split('\t') for l in (HERE / 'REDACTIONS.tsv').read_text().splitlines()
        if l and not l.startswith('#')][1:]
for path, runtime, distributed, change in rows:
    got = hashlib.sha256((HERE / path).read_bytes()).hexdigest()
    if got != distributed:
        print('MISMATCH', path); bad += 1
print(f'{len(rows)} redacted files, {bad} mismatches')
raise SystemExit(1 if bad else 0)
