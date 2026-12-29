"""Stream the two fixed 32-dimensional shells in certified group-orbit order."""
from argparse import ArgumentParser
from pathlib import Path
import hashlib
import os
import subprocess

from sage.all import ZZ, block_matrix, identity_matrix, load, save
from involutive_neighbor_check import reduce
from involutive_order3_fibers import left_coordinates
from lib.enumerate import c_compiler, enumerator_input

HERE=Path(__file__).resolve().parent
DECLARE=r'''
static long long marks[3][MAXN][MAXN];
static FILE *table;
static unsigned long long representatives;
static void mark_orbit(void) {
    for (int g=0; g<3; g++) {
        long long y[MAXN];
        int sign=0;
        for (int j=n-1; j>=0; j--) {
            __int128 value=0;
            for (int i=0; i<n; i++) value+=(__int128)x[i]*marks[g][i][j];
            if (value>INT64_MAX || value<-INT64_MAX) exit(71);
            y[j]=(long long)value;
            if (sign==0 && value!=0) sign=value>0 ? 1 : -1;
        }
        for (int j=n-1; j>=0; j--) {
            if (sign*y[j] < x[j]) return;
            if (sign*y[j] > x[j]) break;
        }
    }
    int16_t row[MAXN];
    for (int i=0; i<n; i++) {
        if (x[i]>INT16_MAX || x[i]<INT16_MIN) exit(72);
        row[i]=(int16_t)x[i];
    }
    if (fwrite(row,sizeof(int16_t),(size_t)n,table)!=(size_t)n) exit(73);
    representatives++;
}
'''

def compile_shell():
    file=HERE.parent/'wa2-source/code/verify/enum_interval.c'
    src='#include <stdint.h>\n'+file.read_text()
    fixes=[
        ('static void leaf(void) {',DECLARE+'\nstatic void leaf(void) {'),
        ('if (q >= 0 && q < QMAX) found[(int)q]++;',
         'if (q >= 0 && q < QMAX) { found[(int)q]++; if (q==R && q!=0) mark_orbit(); }'),
        ('if (argc > 1) maxprint = atoll(argv[1]);',
         'if (argc!=2) return 74;\n    table=fopen(argv[1],"wb");\n    if (!table) return 75;\n    maxprint=0;'),
        ('    memset(x, 0, sizeof x);',
         '    for (int g=0; g<3; g++) for (int i=0; i<n; i++) for (int j=0; j<n; j++)\n'
         '       if (scanf("%lld",&marks[g][i][j])!=1) return 76;\n    memset(x, 0, sizeof x);'),
        ('    printf("done\\n");',
         '    if (fclose(table)!=0) return 77;\n'
         '    printf("orbit representatives: %llu\\n",representatives);\n    printf("done\\n");'),
    ]
    for old,new in fixes:
        assert src.count(old)==1,old
        src=src.replace(old,new)
    sig=hashlib.sha256(src.encode()).hexdigest()[:16]
    code=HERE/'build-orbit'/f'fixed-shell-{sig}.c'
    exe=code.with_suffix('')
    if not exe.exists():
        code.write_text(src)
        out=code.with_suffix('.tmp')
        subprocess.run([c_compiler(),'-O2','-std=c11','-fno-fast-math','-ffp-contract=off',
                        '-o',str(out),str(code),'-lm'],check=True)
        out.replace(exe)
    return exe

def main():
    args=ArgumentParser()
    args.add_argument('rep',type=int,choices=(0,1))
    args.add_argument('m',type=int,choices=(4,6))
    opts=args.parse_args()
    r,m=opts.rep,opts.m
    N,GN,_,H=load('involutive-neighbors/neighbor-0.sobj')
    _,_,W0,W1,_,_,_,A=load('involutive-neighbors/glue.sobj')
    T=load('involutive-neighbors/order3.sobj')[r][0]
    fixed=(T-3*identity_matrix(ZZ,112)).left_kernel().basis_matrix()
    Z=W0.stack(W1)
    U=Z.inverse()
    A7=(U*block_matrix(ZZ,[[A[0]**7,0],[0,A[1]**7]])*Z).change_ring(ZZ)
    J=(U*block_matrix(ZZ,[[identity_matrix(ZZ,56),0],[0,-identity_matrix(ZZ,56)]])*Z).change_ring(ZZ)
    F=(fixed*GN*fixed.transpose()/3).change_ring(ZZ)
    U,F=reduce(F,24)
    B=U*fixed
    R,Q=[left_coordinates(B)(B*x).change_ring(ZZ) for x in (A7,J)]
    assert R*B==B*A7 and Q*B==B*J and R**2==-1 and Q**2==1 and R*Q==Q*R
    assert R*F*R.transpose()==F and Q*F*Q.transpose()==F
    data=enumerator_input(F.rows(),m)
    data+='\n'.join(' '.join(map(str,row)) for M in (R,Q,R*Q) for row in M.rows())+'\n'
    dst=HERE/'involutive-neighbors'/f'fixed-coordinates-{r}-{m}'
    tmp=dst.with_suffix('.partial')
    result=subprocess.run([str(compile_shell()),str(tmp)],input=data,text=True,stdout=subprocess.PIPE,check=True)
    print(result.stdout,end='',flush=True)
    raw=result.stdout.splitlines()
    assert raw[-1]=='done' and raw[-3].endswith(': 0')
    count=int(raw[-2].split()[-1])
    assert tmp.stat().st_size==64*count
    assert f'nonzero vectors of norm {m}: '+str({4:146880,6:64757760}[m]) in raw
    assert count=={4:18416,6:8095744}[m]
    save((B,R,Q,count,hashlib.file_digest(tmp.open('rb'),'sha256').hexdigest()),str(dst.with_suffix('.basis.sobj')))
    os.replace(tmp,dst.with_suffix('.bin'))

if __name__=='__main__':
    main()
