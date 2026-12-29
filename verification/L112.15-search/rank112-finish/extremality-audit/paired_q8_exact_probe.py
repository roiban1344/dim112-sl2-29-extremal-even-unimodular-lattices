"""Audit exact two-embedding pruning in the fixed marked q8 affine fibers."""

from argparse import ArgumentParser
from hashlib import sha256
import os
from pathlib import Path
import subprocess
from time import monotonic

from sage.all import ZZ, identity_matrix, load

from involutive_order3_fibers import Fiber, HERE, compile_fiber, left_coordinates
from involutive_order3_fast import DRIVER, compile_fast
from lib.enumerate import c_compiler


TAIL = r'''
static long long ordinary_target, second_target;
static double second_block[40][3], second_part[41], last_t[40];

static int two_budgets(int k, double weighted) {
    if (k < 32) return 1;
    last_t[k] = (double)y[k] - ctr[k];
    if (k % 2) return 1;
    const double *M = second_block[k];
    const double a = last_t[k], b = last_t[k+1];
    second_part[k] = second_part[k+2] + M[0]*a*a + 2*M[1]*a*b + M[2]*b*b;
    const double w = (double)limit - weighted;
    const double h = (double)second_target - second_part[k];
    const double root = 0x1.1e3779b97f4a8p+1;
    return w + (1-root)*h >= -0.25 && w + (1+root)*h >= -0.25;
}
'''


def compile_paired(ordinary=False, depth=8):
    original = HERE.parent.parent/'wb2-enumerator/certificates/Wb2/enum-v2/enum.c'
    driver=DRIVER.replace('count[65]','count[193]').replace('norm >= 65','norm >= 193')
    begin = 40-depth
    coefficient_cap = 256 if ordinary and depth==38 else 64
    tail = TAIL.replace('k < 32',f'k < {begin}')
    if ordinary:
        driver = driver.replace('y[k] < -64 || y[k] > 64','y[k] < -256 || y[k] > 256')
        tail = tail.replace('    const double h = (double)second_target - second_part[k];\n','')
        tail = tail.replace('    return w + (1-root)*h >= -0.25 && w + (1+root)*h >= -0.25;', '''
    const double width = root*fmax(w,0.0)+0.25;
    const double low = second_part[k]-width, high = second_part[k]+width;
    const double first = fmax(ceil((low-(double)second_target)/24.0),0.0);
    return first<=4 && (double)second_target+24*first<=high;''')
    driver=driver.replace('static int visit_fiber(int k, double lk) {',
                          tail+'\nstatic int visit_fiber(int k, double lk) {')
    driver=driver.replace('    (void)lk;\n','')
    driver=driver.replace('    if (k > 0) return 1;',
                          '    if (k > 0) return two_budgets(k,lk);')
    driver=driver.replace('    int parsed;',r'''
    for (int i=32;i<40;i+=2)
        for (int j=0;j<3;j++)
            if (scanf("%la",&second_block[i][j])!=1 || !(fabs(second_block[i][j])<=64))
                die("second form matrix");
    int parsed;
'''.replace('i=32',f'i={begin}').replace('fabs(second_block[i][j])<=64',
                                       f'fabs(second_block[i][j])<={coefficient_cap}'))
    driver=driver.replace('while ((parsed=scanf("%lld",&limit))==1)',
                          'while ((parsed=scanf("%lld%lld%lld",&limit,&ordinary_target,&second_target))==3)')
    constraint = (' || llabs(second_target)>256 || limit!=1+ordinary_target'
                  if ordinary else
                  ' || llabs(second_target)>108 || limit!=1+5*ordinary_target-second_target')
    driver=driver.replace('if (limit<1 || limit>64) die("fiber bound");',
                          'if (limit<1 || limit>192 || ordinary_target<0 || ordinary_target>48'
                          +constraint+') die("paired fiber bounds");')
    source = '#define main enum_v2_main\n'+original.read_text()+'\n#undef main\n'+driver
    digest = sha256(source.encode()).hexdigest()[:16]
    target=HERE/'build-orbit'/f'paired-q8-fiber-{digest}'
    if not target.exists():
        file=target.with_suffix(f'.{os.getpid()}.c')
        file.write_text(source)
        temporary=target.with_suffix(f'.{os.getpid()}.tmp')
        subprocess.run([c_compiler(),'-O3','-fno-fast-math','-ffp-contract=off',
                        '-o',str(temporary),str(file),'-lm'],check=True)
        file.replace(target.with_suffix('.c'))
        temporary.replace(target)
    return target


class PairedFiber(Fiber):
    def __init__(self, basis, metric, second, ordinary=False, depth=8):
        super().__init__(compile_paired(ordinary,depth),metric,basis,True,
                         64 if ordinary else 192,256 if ordinary else 64)
        self.ordinary = ordinary
        begin = 40-depth
        assert min(self.diag[begin:40]) >= 3
        assert all(second[i:i+2,:i].is_zero() and second[i:i+2,i+2:].is_zero()
                   for i in range(begin,40,2))
        coefficients = [second[i,j] for i in range(begin,40,2)
                        for j in (i,i+1)]+[second[i+1,i+1] for i in range(begin,40,2)]
        coefficient_cap = 256 if ordinary and depth==38 else 64
        assert max(map(abs,coefficients))<=coefficient_cap
        for i in range(begin,40,2):
            self.worker.stdin.write(' '.join(float(second[a,b]).hex()
                                           for a,b in ((i,i),(i,i+1),(i+1,i+1)))+'\n')

    def search_pair(self, affine, p, h):
        assert 0<=p<=48 and p.denominator()==h.denominator()==1 and h*h<=5*p*p
        self.budgets = int(p),int(h)
        return self.search(affine,int(5*p-h))

    def search_ordinary(self, affine, p, lower):
        assert self.ordinary and p.denominator()==lower.denominator()==1
        self.budgets = int(p),int(lower)
        return self.search(affine,int(p))

    def fast_output(self, bound, col, d, extra):
        p,h = self.budgets
        assert bound==(p if self.ordinary else 5*p-h)
        records = self.fast.lines(bound+1,col,d,extra)
        records[0] = f'{bound+1} {p} {h}'
        self.worker.stdin.write('\n'.join(records)+'\n')
        self.worker.stdin.flush()
        raw=[]
        while True:
            row=self.worker.stdout.readline()
            if not row:
                raise RuntimeError('Paired visitor stopped without a completion marker')
            raw.append(row.rstrip('\n'))
            if raw[-1]=='done':
                return raw


def main(index, ordinary_mode=False, depth=20):
    root=Path('involutive-neighbors')
    name = ('ordinary' if depth==20 else f'ordinary{depth}') if ordinary_mode else 'depth8'
    depth = depth if ordinary_mode else 8
    basis,X,G0,GS,G,_,grams = load(str(root/f'paired-q8-target-r0-s1-{name}.sobj'))
    # Express each affine point in this verified forty-dimensional target basis.
    coordinate=left_coordinates(basis)
    norm=X*G0*X.transpose()
    second=X*GS*X.transpose()
    weighted=(X*G*X.transpose())/3
    identity=identity_matrix(ZZ,40)
    limit = 64 if ordinary_mode else 192
    unpruned=(Fiber(compile_fiber(),weighted,identity)
              if depth==38 else Fiber(compile_fast(limit),weighted,identity,True,limit))
    pruned=PairedFiber(identity,weighted,grams[1],ordinary_mode,depth)

    def retained(hits,p,h):
        result=[]
        second_forms = [h-24*i for i in range(5)] if ordinary_mode else [h]
        for y,_ in hits:
            if (y*norm*y.transpose())[0,0]==p and (y*second*y.transpose())[0,0] in second_forms:
                result.append(tuple(y.list()))
        return sorted(result)

    for n,(_,affine,p,h) in enumerate(load(str(root/f'paired-q8-probes-orbit-{index}.sobj'))):
        fixed=coordinate(affine)
        assert fixed*basis==affine
        stamp=monotonic()
        ordinary, plain_nodes=unpruned.search(fixed,int(p if ordinary_mode else 5*p-h))
        time_plain=monotonic()-stamp
        stamp=monotonic()
        bounded, pair_nodes=(pruned.search_ordinary(fixed,p,h-96) if ordinary_mode
                             else pruned.search_pair(fixed,p,h))
        time_pair=monotonic()-stamp
        a,b=retained(ordinary,p,h),retained(bounded,p,h)
        assert a==b
        print(index,n,'exact hits',len(a),'nodes',plain_nodes,pair_nodes,'seconds',
              round(time_plain,3),round(time_pair,3),flush=True)


if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('index',type=int)
    ap.add_argument('--ordinary',action='store_true')
    ap.add_argument('--depth',type=int,choices=(20,38),default=20)
    args = ap.parse_args()
    main(args.index,args.ordinary,args.depth)
