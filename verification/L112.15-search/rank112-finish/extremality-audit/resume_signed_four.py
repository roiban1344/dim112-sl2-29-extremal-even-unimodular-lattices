"""Resume only the unchecked subtrees of the two fixed L112.15 norm-four shells."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import os
import re
import struct
import subprocess
import sys

from sage.all import QQ, ZZ, load, matrix

from verify_signed_four import canonical_gso_hash, read_matrix_shell, stable
from verify_t116_prefixes import prefixes
from verify_wb2_envelope import check_input

HERE = Path(__file__).resolve().parent
VERSION = 'enum-v2 L112.15 margin-2^-20'


def check_metric(path, F):
    words=path.read_text().split()
    n=int(words[0])
    assert n==56 and len(words)==1+56*57//2
    diag=[QQ(float.fromhex(v).as_integer_ratio()) for v in words[1:n+1]]
    coeff=iter(QQ(float.fromhex(v).as_integer_ratio()) for v in words[n+1:])
    lower=matrix(QQ,n,n,lambda i,j:next(coeff) if j<i else int(i==j))
    assert check_input('L112.15-T',F,lower,diag,(4,QQ(0),QQ(0),0)) < QQ(1)/2**20


def transport(old, new, source, input_hash, gso_hash):
    lines=(old/'checkpoint.txt').read_text().splitlines()
    old_done,off,nsol,nfloat,old_nodes,old_total=map(int,lines[0].split())
    assert 0<old_done<old_total and off==8*nsol and nfloat==0
    assert 'mode=T n=56 R=4 K=8 j=0 J=1' in lines[1]
    assert f'input_sha256={input_hash} gso_sha256={gso_hash}' in lines[1]
    tree,new_tree = prefixes(old/'gso.txt',4.5,completed=old_done,narrower=4+2.0**-20)
    assert tree[0]==old_total and f'prefix_sha256={tree[2]}' in lines[1]
    n_new,completed,new_sha = new_tree
    assert 0<completed<n_new
    with (old/'record.bin').open('rb') as stream:
        retained=stream.read(off)
    assert len(retained)==off
    assert all(v%256==4 for v, in struct.iter_unpack('<Q',retained))
    identifier=(f'id {VERSION} mode=T n=56 R=4 K=8 j=0 J=1 '
                f'input_sha256={input_hash} gso_sha256={gso_hash} '
                f'prefixes={n_new} prefix_sha256={new_sha}')
    (new/'old-prefix.bin').write_bytes(retained)
    (new/'old-checkpoint.txt').write_text('\n'.join(lines)+'\n')
    (new/'record.bin').write_bytes(retained)
    (new/'checkpoint.txt').write_text(f'{completed} {off} {nsol} 0 0 {n_new}\n{identifier}\n')
    meta=dict(sign=source,old_completed=old_done,old_total=old_total,old_nodes=old_nodes,
              old_prefix_sha256=tree[2],retained_sha256=sha256(retained).hexdigest(),
              new_completed=completed,new_total=n_new,new_prefix_sha256=new_sha,
              input_sha256=input_hash,gso_sha256=gso_hash)
    (new/'transport.json').write_text(json.dumps(meta,sort_keys=True,indent=2)+'\n')
    return meta


def main(source):
    assert source in (0,1)
    data=HERE/'involutive-neighbors'
    old=data/f'exact-four-{source}'
    new=old/'small-margin'
    new.mkdir(exist_ok=True)
    readonly=old/'T.in'
    gso=old/'gso.txt'
    original,_=load(str(data/f'sign-0-{source}.sobj'))
    U=load(str(old/'change.sobj'))
    assert abs(U.det())==1
    G=U*original*U.transpose()
    numbers=list(map(int,readonly.read_text().split()))
    assert numbers[0]==56 and numbers[1:1+56**2]==G.list()
    assert numbers[1+56**2:]==[int(i==j) for i in range(56) for j in range(8)]
    check_metric(gso,G)
    input_hash=sha256(readonly.read_bytes()).hexdigest()
    gso_hash=canonical_gso_hash(gso)
    meta_path=new/'transport.json'
    if meta_path.is_file():
        meta=json.loads(meta_path.read_text())
        assert meta['input_sha256']==input_hash and meta['gso_sha256']==gso_hash
        assert meta['retained_sha256']==sha256((new/'old-prefix.bin').read_bytes()).hexdigest()
    else:
        meta=transport(old,new,source,input_hash,gso_hash)
    print('Validated transfer of completed subtrees:',json.dumps(meta,sort_keys=True),flush=True)

    upstream=HERE.parent.parent/'wb2-enumerator/certificates/Wb2/enum-v2/enum.c'
    assert sha256(upstream.read_bytes()).hexdigest()==           'e9dd65f5d3a4f5fa586c1f702e210e9e60d406d79d6f923be40455e9ce89c190'
    c=upstream.read_text()
    line='run_enum((double)Rbound + 0.5, 1, visit_T);'
    assert c.count(line)==2
    c=c.replace(line,'run_enum((double)Rbound + 0x1p-20, 1, visit_T);')
    c=c.replace('#define VERSION "enum-v2 2026-10-25"',f'#define VERSION "{VERSION}"')
    source_file=new/'enum.c'
    stable(source_file,c)
    exe=new/'enum'
    subprocess.run(['gcc','-O3','-march=native','-fno-fast-math','-ffp-contract=off',
                    '-o',str(exe),str(source_file),'-lm'],check=True)
    assert not re.search(r'\bvfn?m(?:add|sub)',subprocess.check_output(['objdump','-d',exe],text=True))
    record=new/'record.bin'
    progress=new/'progress.json'
    if not progress.exists() or json.loads(progress.read_text())['state']!='finished':
        subprocess.run([exe,'T',readonly,record,progress,new/'checkpoint.txt','4','8','0','1','-'],
                       env=dict(os.environ,EEUL_GSO=str(gso),EEUL_CKPT_INTERVAL='15'),check=True)
    p=json.loads(progress.read_text())
    assert p['state']=='finished' and p['done_prefix_index']==p['total_prefixes']==meta['new_total']
    assert p['prefix_sha256']==meta['new_prefix_sha256']
    assert p['input_sha256']==input_hash and p['gso_sha256']==gso_hash
    finished=record.read_bytes()
    assert finished.startswith((new/'old-prefix.bin').read_bytes())
    result=Counter(v for v, in struct.iter_unpack('<Q',finished))
    listed,expected=read_matrix_shell(source,original,U)
    assert result==expected
    assert p['solutions']==sum(result.values())==len(listed)
    print('All listed coordinates are exactly the completed norm-four shell:',len(listed),flush=True)
    stable(new/'verified.txt',f'{sha256(finished).hexdigest()}\n{len(listed)}\n')


if __name__=='__main__':
    main(int(sys.argv[1]))
