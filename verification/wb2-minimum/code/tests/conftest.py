"""Make code/ importable from the tests."""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
CODE = REPO / 'code'
sys.path.insert(0, str(CODE))
sys.path.insert(0, str(Path(__file__).resolve().parent))


def not_distributed(directory, names):
    """For shutil.copytree: leave out what is not part of the release (git data, records of runs, caches, the fetched
    release assets, the Lean build directory and the Lean data generated from the assets)."""
    here = Path(directory).resolve()
    rel = here.relative_to(REPO).parts if here.is_relative_to(REPO) else ()
    skip = {n for n in names if n in {'.git', 'out', '__pycache__', '.pytest_cache', '.venv'}}
    if len(rel) == 2 and rel[0] == 'certificates':
        skip |= {'assets'} & set(names)
    if rel == ('lean',):
        skip |= {'.lake'} & set(names)
    if rel == ('lean', 'EEULFastData'):
        skip |= {n for n in names if n.startswith(('SL29Lat', 'SL29Tau')) and n[7:8] in 'CDEFGHIJKLMN' and len(n) == 13}
    return skip
