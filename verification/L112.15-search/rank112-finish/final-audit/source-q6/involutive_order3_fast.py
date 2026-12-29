"""Use the published Wb2 visitor, with a fixed affine top coordinate."""
from pathlib import Path
import hashlib
import subprocess

from sage.all import QQ
from lib.enumerate import c_compiler

HERE = Path(__file__).resolve().parent
DRIVER = r'''
static unsigned long long count[65];
static long long limit;
static int visit_fiber(int k, double lk) {
    (void)lk;
    if (k == n-1) return y[k] == 1;
    if (y[k] < -64 || y[k] > 64) return 0;
    if (k > 0) return 1;
    i128 q = 0;
    for (int i=0; i<n; i++) {
        i128 row = 0;
        for (int j=0; j<n; j++) row += (i128)G[i][j]*y[j];
        q += row*y[i];
    }
    if (q < 1 || q > limit) return 0;
    count[q]++;
    printf("vector of norm %lld:",(long long)q);
    for (int i=0; i<n; i++) printf(" %lld",y[i]);
    printf("\n");
    return 0;
}
static void report_fiber(void) {
    nodes = 0;
    memset(count,0,sizeof(count));
    run_enum((double)limit+0.5,0,visit_fiber);
    printf("nodes %llu leaves 0\n",(unsigned long long)nodes);
    for (int q=1; q<=limit; q++)
        if (count[q]) printf("nonzero vectors of norm %d: %llu\n",q,2*count[q]);
    printf("untabulated vectors of norm >= 65: 0\ndone\n");
    if (fflush(stdout) != 0) die("fiber output");
}
int main(void) {
    n = 41;
    read_mat(stdin,G,n-1,n-1);
    rr[n-1] = 1;
    for (int i=0; i<n-1; i++)
        if (scanf("%la",&rr[i])!=1 || !(0<rr[i] && rr[i]<=4096)) die("fiber diagonal");
    for (int i=0; i<n-1; i++)
        for (int j=i+1; j<n-1; j++)
            if (scanf("%la",&mu[j][i])!=1 || !(fabs(mu[j][i])<=64)) die("fiber coefficient");
    int parsed;
    while ((parsed=scanf("%lld",&limit))==1) {
        if (limit<1 || limit>64) die("fiber bound");
        for (int i=0; i<n; i++) {
            if (scanf("%lld",&G[n-1][i])!=1) die("fiber last Gram row");
            G[i][n-1]=G[n-1][i];
        }
        for (int i=0; i<n-1; i++)
            if (scanf("%la",&mu[n-1][i])!=1 || !(fabs(mu[n-1][i])<=64)) die("fiber last coefficient");
        report_fiber();
    }
    if (parsed!=EOF || ferror(stdin)) die("fiber input");
    return 0;
}
'''

def compile_fast():
    original = HERE.parent.parent/'wb2-enumerator/certificates/Wb2/enum-v2/enum.c'
    source = '#define main enum_v2_main\n' + original.read_text() + '\n#undef main\n' + DRIVER
    signature = hashlib.sha256(source.encode()).hexdigest()[:16]
    directory = HERE/'build-orbit'
    path = directory/f'fiber-wb2-{signature}.c'
    exe = directory/f'fiber-wb2-{signature}'
    if not exe.exists():
        path.write_text(source)
        out = path.with_suffix('.tmp')
        subprocess.run([c_compiler(),'-O3','-fno-fast-math',
                        '-ffp-contract=off','-o',str(out),str(path),'-lm'], check=True)
        out.replace(exe)
    return exe

class FastInput:
    def __init__(self, gram, diag, upper):
        assert gram.nrows() == 40
        assert max(64*x for x in gram.inverse().diagonal()) <= QQ(127)**2/4
        assert all(0<r<=4096 for r in diag)
        row_bounds = [sum(abs(upper[i,j]) for j in range(40))/2 for i in range(40)]
        assert max(row_bounds)<=64 and max(abs(x) for x in upper.list())<=64
        self.prefix = [' '.join(map(str,row)) for row in gram.rows()]
        self.prefix += [float(r).hex() for r in diag[:40]]
        self.prefix += [float(upper[i,j]).hex() for i in range(40) for j in range(i+1,40)]

    def lines(self, bound, col, d, extra):
        return [str(bound), ' '.join(map(str,list(col)+[d])),
                ' '.join(float(x).hex() for x in extra)]
