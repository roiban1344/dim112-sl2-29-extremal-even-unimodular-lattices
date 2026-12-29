"""v5_wb2_links fails when one of the files it links is changed. Needs the release assets (code/verify/fetch.sh).

Each test changes one file in a copy of the tree, runs one part of v5_wb2_links and expects exit status 1 with
the named check failing. The part `tables` takes about a minute per run and is tested only with V5_TABLES=1.
"""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pytest

from conftest import REPO, not_distributed

ASSETS = REPO / 'certificates' / 'Wb2' / 'assets'
pytestmark = pytest.mark.skipif(not (ASSETS / 'enum' / 'enum').exists(),
                                reason='release assets not fetched (code/verify/fetch.sh)')


@pytest.fixture
def tree():
    """A copy of the tree under out/ (same file system, so the 109 MB of assets are hard links), removed afterwards."""
    (REPO / 'out').mkdir(exist_ok=True)
    base = Path(tempfile.mkdtemp(prefix='test-v5-', dir=REPO / 'out'))
    root = base / 'tree'
    shutil.copytree(REPO, root, ignore=not_distributed)

    def link(src, dst):
        try:
            os.link(src, dst)
        except OSError:
            shutil.copy2(src, dst)
    shutil.copytree(ASSETS, root / 'certificates' / 'Wb2' / 'assets', copy_function=link)
    yield root
    shutil.rmtree(base)


def run(root, part):
    return subprocess.run([sys.executable, '-I', str(root / 'code' / 'verify' / 'v5_wb2_links.py'), '--part', part,
                           '--out-dir', str(root / 'out')], capture_output=True, text=True)


def edit(path, old, new, count=1):
    text = path.read_text()
    assert old in text
    path.write_text(text.replace(old, new, count))


def first_number_line(path):
    lines = path.read_text().splitlines()
    return next(i for i, line in enumerate(lines) if line.strip() and not line.startswith('#')), lines


def test_unchanged_tree_passes_the_inputs_and_bounds(tree):
    for part in ('inputs', 'bounds'):
        result = run(tree, part)
        assert result.returncode == 2, result.stdout + result.stderr   # one part only: incomplete, nothing failed
        assert '[FAIL]' not in result.stdout
        record = json.loads((tree / 'out' / 'v5_wb2_links.json').read_text())
        assert record['incomplete'] and not record['passed']


def change_gram_entry(root):
    path = root / 'certificates' / 'Wb2' / 'inputs' / 'T116.in'
    tok = path.read_text().split()
    tok[2] = str(int(tok[2]) + 1)                       # G[0][1]
    path.write_text(' '.join(tok) + '\n')


def change_b_entry(root):
    path = root / 'certificates' / 'Wb2' / 'inputs' / 'Mprime.in'
    tok = path.read_text().split()
    k = 1 + 2 * 56 * 56                                 # b[0][0]
    tok[k] = str(int(tok[k]) + 2)
    path.write_text(' '.join(tok) + '\n')


def change_gso(root):
    path = root / 'certificates' / 'Wb2' / 'inputs' / 'gso-T116.txt'
    text = path.read_text()
    m = list(re.finditer(r'[0-9a-f]p', text))[5]
    digit = '1' if text[m.start()] != '1' else '2'
    path.write_text(text[:m.start()] + digit + text[m.start() + 1:])


def add_hit(root):
    path = root / 'certificates' / 'Wb2' / 'recorded' / 'cvp' / 'L112.05.out'
    lines = path.read_text().splitlines()
    f = lines[7].split()
    f[2] = '130'
    lines[7] = ' '.join(f)
    path.write_text('\n'.join(lines) + '\n')


def drop_gso_line(root):
    path = root / 'certificates' / 'Wb2' / 'recorded' / 'T116' / 'T116-2-job.log'
    path.write_text('\n'.join(line for line in path.read_text().splitlines() if 'gso-T116.txt' not in line) + '\n')


def change_num_json(root):
    path = root / 'certificates' / 'Wb2' / 'num' / 'num.json'
    num = json.loads(path.read_text())
    num['GT'][3][3] += 2
    path.write_text(json.dumps(num))


def change_public_gram(root):
    path = root / 'lattices' / 'L112.07' / 'gram.txt'
    i, lines = first_number_line(path)
    row = lines[i].split()
    row[5] = str(int(row[5]) + 1)
    lines[i] = ' '.join(row)
    path.write_text('\n'.join(lines) + '\n')


def change_lean_data(root):
    path = root / 'lean' / 'EEUL' / 'SL29' / 'B0Data.lean'
    text = path.read_text()
    start = text.index('def NNL : List (List Int) :=')
    m = re.compile(r'\(\.ofNat (\d+)\)').search(text, start)
    path.write_text(text[:m.start(1)] + str(int(m[1]) + 1) + text[m.end(1):])


@pytest.mark.parametrize('change, check', [
    (change_gram_entry, 'L1'), (change_b_entry, 'L2'), (change_gso, 'L3'), (add_hit, 'L5'),
    (drop_gso_line, 'L6'), (change_num_json, 'L7'), (change_public_gram, 'L8'), (change_lean_data, 'L2'),
], ids=lambda x: getattr(x, '__name__', x))
def test_a_changed_input_fails_its_check(tree, change, check):
    change(tree)
    result = run(tree, 'inputs')
    assert result.returncode == 1, result.stdout + result.stderr
    assert re.search(r'^\[FAIL\] ' + check + ':', result.stdout, re.M), result.stdout


def test_a_missing_asset_stops_with_the_fetch_hint(tree):
    shutil.rmtree(tree / 'certificates' / 'Wb2' / 'assets')
    result = run(tree, 'inputs')
    assert result.returncode == 1 and 'fetch.sh' in result.stderr


@pytest.mark.skipif(os.environ.get('V5_TABLES') != '1', reason='about a minute per run; set V5_TABLES=1')
@pytest.mark.parametrize('field, check', [(0, 'K2'), (1, 'K2')])
def test_a_changed_representative_fails_the_tables(tree, field, check):
    path = tree / 'certificates' / 'Wb2' / 'tables' / 'reps.json'
    reps = json.loads(path.read_text())
    if field == 0:
        reps[100][0] += 2                               # a stored minimum
    else:
        reps[100][1][0] = (reps[100][1][0] + 1) % 29    # a representative's class
    path.write_text(json.dumps(reps))
    result = run(tree, 'tables')
    assert result.returncode == 1
    assert re.search(r'^\[FAIL\] ' + check + ':', result.stdout, re.M), result.stdout
