"""Combine the certified signed shells and gluing receipts for all even profiles."""
from hashlib import file_digest
from pathlib import Path
import re

import sys
if not __debug__:
    sys.exit("assertions are needed: run without -O")


def contents(path):
    with path.open('rb') as stream:
        digest=file_digest(stream,'sha256').hexdigest()
    return path.read_text(),digest


def main(root, *, records_only=False):
    final,digest=contents(root/'FIXED-ORDER29-PARITY-NORM8-GEN-GLUE-UNION-CHECK.txt')
    previous,old_digest=contents(root/'FIXED-ORDER29-PARITY-NORM8-GEN-GLUE-CHECK.txt')
    assert previous.endswith('No match between the checked candidate inventories.\n')
    pattern=r'^Checked every exact orbit of the candidate inventory (\S+) total norm eight (\d+) SHA-256 ([0-9a-f]{64})$'
    revised=re.findall(pattern,final,re.M)
    earlier=re.findall(pattern,previous,re.M)
    assert revised==earlier and len(revised)==2
    for side,(name,count,digest_data) in enumerate(revised):
        if not records_only:
            with (root/'involutive-neighbors'/name).open('rb') as stream:
                assert file_digest(stream,'sha256').hexdigest()==digest_data
        source_n=1064 if side==0 else 812
        assert int(count)==2232720+24*source_n
        assert f'Norm-eight count interval from the exact theta formula {side} {count} {count}\n' in final
        expected_total=7802368 if side==0 else 7827456
        assert f'Checked parity count from signed six inventory {side} {source_n} full signed coverage {expected_total} of {expected_total} SHA-256 ' in final
        path=root/f'FIXED-ORDER29-EVEN-SIX-MATCH-{side}.txt'
        text,match_digest=contents(path)
        total=source_n//28
        assert f'Known parity-six source orbits {side} {total} of signed theta count {expected_total} ' in text
        assert text.endswith('All listed parity-six source orbits were excluded with even orbit parities.\n')
        checked=re.findall(r'^Excluded parity-six orbit (\d+) completed (\d+) of (\d+) nodes (\d+)$',text,re.M)
        assert [int(i) for _,i,_,_ in checked]==list(range(1,total+1))
        assert len({int(k) for k,_,_,_ in checked})==total
        assert all(int(j)==total for _,_,j,_ in checked)
        union,union_digest=contents(root/f'FIXED-ORDER29-EVEN-SIX-MATCH-UNION-{side}.txt')
        actual=re.search(rf'^Known parity-six source orbits {side} {total} of signed theta count {expected_total} inventory SHA-256 ([0-9a-f]{{64}})$',union,re.M)
        assert actual and f'full signed coverage {expected_total} of {expected_total} SHA-256 {actual[1]}' in final
        assert f'Previous verified orbits retained {total} new orbits 0 previous log SHA-256 {match_digest}\n' in union
        assert union.endswith('The current parity-six source inventory is covered by the previous receipt.\n')
        print('Sign',side,'complete parity-six size',source_n,'complete parity-eight size',count,
              'norm-six gluing SHA-256',match_digest,'exact orbit coverage SHA-256',union_digest,
              'norm-eight vectors SHA-256',digest_data)
    print('Full-count verification record SHA-256',digest)
    print('Original exact gluing record SHA-256',old_digest)
    print('Every norm-eight vector with all even order-29 signed parities is excluded.')
