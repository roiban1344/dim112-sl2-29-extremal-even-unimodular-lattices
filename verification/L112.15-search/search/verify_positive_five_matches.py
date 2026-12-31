"""Verify the completed partition of the positive signed norm-five tests."""

from hashlib import sha256
from pathlib import Path
import re

from sage.all import load


def main():
    inv = Path('../logs/shells-0.log')
    transcript = inv.read_text()
    assert 'Exact B4, A5 = 140 58688' in transcript
    assert 'Complete norm-five shell recovered.\n' in transcript
    total = 0
    for number,(stem,suffix) in enumerate([('candidates',''),('more',''),('more','-2'),('more','-3')]):
        data = Path(f'involutive-neighbors/signed-five-{stem}-0{suffix}.sobj')
        digest = sha256(data.read_bytes()).hexdigest()
        assert any(line.startswith(data.name+' ') and line.endswith(digest)
                   for line in transcript.splitlines())
        log = Path(f'../logs/partners-positive-five-{number}.log')
        text = log.read_text()
        assert text.endswith('All listed source orbits excluded.\n')
        count = int(re.search(r'^Source orbits modulo sign and torus: (\d+)$',
                              text,re.M)[1])
        assert f'Checked {count}/{count} residues;' in text
        assert len(load(str(data))) == count*14
        total += count
        print(count,log.name)
    assert total*28 == 58688
    print('All 2096 positive signed norm-five orbits were checked, with no lift of norm six.')


if __name__ == '__main__':
    main()
