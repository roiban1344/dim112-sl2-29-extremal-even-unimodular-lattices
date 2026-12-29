"""Count the norm-four shell of one specified L112.15 involutive projection."""
from collections import Counter
from pathlib import Path
import hashlib
import json
import os
import re
import struct
import subprocess
import sys

from sage.all import QQ, ZZ, load, matrix, save

from involutive_neighbor_check import reduce
from lib.exact import ldl_exact

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'final-audit'))
from verify_wb2_envelope import check_input


def stable(path, text):
    if path.is_file():
        assert path.read_text() == text, path
    else:
        path.write_text(text)


def read_matrix_shell(source, F, change):
    listed = load(str(HERE/'involutive-neighbors'/f'sign-0-{source}-four-candidates.sobj'))
    assert all(v.nrows()==1 and (v*F*v.transpose())[0,0]==4 for v in listed)
    inverse = change.inverse().change_ring(ZZ)
    canonical = set()
    for v in listed:
        data = tuple((v*inverse).row(0))
        if next(x for x in reversed(data) if x)<0:
            data = tuple(-x for x in data)
        assert data not in canonical
        canonical.add(data)
    return listed, Counter(4 + 256*sum((v[j]%29)*29**j for j in range(8)) for v in canonical)


def canonical_gso_hash(path):
    def c_hexa(word):
        mantissa, exponent = word.split('p')
        return mantissa.rstrip('0').rstrip('.') + 'p' + exponent

    values = path.read_text().split()
    n = int(values[0])
    lines = [values[0], *map(c_hexa, values[1:n+1])]
    pos = n+1
    for i in range(n):
        lines.append(''.join(c_hexa(x)+' ' for x in values[pos:pos+i]))
        pos += i
    assert pos == len(values)
    return hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest()


def main(source):
    assert source in (0,1)
    data = HERE/'involutive-neighbors'
    directory = data/f'exact-four-{source}'
    directory.mkdir(exist_ok=True)
    F, W = load(str(data/f'sign-0-{source}.sobj'))
    U_path = directory/'change.sobj'
    if U_path.is_file():
        U = load(str(U_path))
        D = U*F*U.transpose()
    elif source == 1:
        D, V = load(str(data/'sign-0-1-bkz40.sobj'))
        U = W.solve_left(V).change_ring(ZZ)
        save(U,str(U_path))
    else:
        U, D = reduce(F,38)
        save(U,str(U_path))
    assert abs(U.det())==1 and D==U*F*U.transpose()

    n = D.nrows()
    diag, upper = ldl_exact([[int(v) for v in row] for row in D.rows()])
    dh = [float(v).hex() for v in diag]
    mh = [[float(upper[j][i]).hex() for j in range(i)] for i in range(n)]
    approximation = lambda hex: QQ(float.fromhex(hex).as_integer_ratio())
    lower = matrix(QQ,n,n,lambda i,j: approximation(mh[i][j]) if j<i else int(i==j))
    check_input('L112.15-T',D,lower,list(map(approximation,dh)),(4,QQ(0),QQ(0),0))
    sequence = [str(n),*dh,*(' '.join(row) for row in mh if row)]
    gso = directory/'gso.txt'
    stable(gso,'\n'.join(sequence)+'\n')
    input_file = directory/'T.in'
    encoding = [' '.join(str(int(i==j)) for j in range(8)) for i in range(n)]
    sequence = [str(n),*(' '.join(map(str,row)) for row in D.rows()),*encoding]
    stable(input_file,'\n'.join(sequence)+'\n')

    enumerator = HERE.parent.parent/'wb2-enumerator/certificates/Wb2/enum-v2/enum.c'
    exe = directory/'enum'
    assert hashlib.sha256(enumerator.read_bytes()).hexdigest()==           'e9dd65f5d3a4f5fa586c1f702e210e9e60d406d79d6f923be40455e9ce89c190'
    subprocess.run(['gcc','-O3','-march=native','-fno-fast-math','-ffp-contract=off',
                    '-o',str(exe),str(enumerator),'-lm'],check=True)
    assembly = subprocess.check_output(['objdump','-d',exe],text=True)
    assert not re.search(r'\bvfn?m(?:add|sub)',assembly)
    record = directory/'record.bin'
    progress = directory/'progress.json'
    checkpoint = directory/'checkpoint.txt'
    env = dict(os.environ,EEUL_GSO=str(gso),EEUL_CKPT_INTERVAL='15')
    if '--verify-only' not in sys.argv:
        subprocess.run([exe,'T',input_file,record,progress,checkpoint,'4','8','0','1','-'],
                       env=env,check=True)
    meta = json.loads(progress.read_text())
    assert meta['state']=='finished' and meta['done_prefix_index']==meta['total_prefixes']
    assert meta['input_sha256']==hashlib.sha256(input_file.read_bytes()).hexdigest()
    assert meta['gso_sha256']==canonical_gso_hash(gso)
    actual = Counter(z for z, in struct.iter_unpack('<Q',record.read_bytes()))
    print('All exact counts up to sign:',Counter({q:sum(v for k,v in actual.items()
           if k%256==q) for q in sorted({x%256 for x in actual})}),flush=True)
    listed, expected = read_matrix_shell(source,F,U)
    assert actual==expected, (actual - expected, expected - actual)
    print('Listed vectors match the completed exact norm-four shell:',len(listed),flush=True)
    stable(directory/'verified.txt',f'{hashlib.sha256(record.read_bytes()).hexdigest()}\n{len(listed)}\n')


if __name__=='__main__':
    main(int(sys.argv[1]))
