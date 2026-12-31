"""Search the affine fibers of the two splits of L112.15 in interval arithmetic."""
from argparse import ArgumentParser
from atexit import register
from collections import Counter
from pathlib import Path
import hashlib
import subprocess
from threading import Thread
from time import monotonic

import numpy as np
from sage.all import GF, QQ, ZZ, block_matrix, identity_matrix, load, matrix, save, vector
from check_inputs import load_matrix
from involutive_neighbor_check import reduce, compile_enumerator, run_enumerator
from lib.enumerate import c_compiler, interval
from lib.exact import ldl_exact

HERE = Path(__file__).resolve().parent


def save_short_witness(x, norm):
    assert x.denominator()==1 and norm in (2,4,6,8)
    with (HERE/'L112.15-short-witness.txt').open('a') as output:
        print(f'# Public Gram basis, squared norm {norm}',file=output)
        print(' '.join(map(str,x.list())),file=output)


def left_coordinates(B):
    pivots = list(B.pivots())
    R = B[:,pivots].inverse()
    return lambda x: x[:,pivots]*R

def compile_fiber():
    base = HERE.parents[1]/'L112.01/code/verify/enum_interval.c'
    source = base.read_text()
    marker = '    for (long long k = a; k <= b; k++) {'
    assert source.count(marker) == 1
    source = source.replace(marker, '''    if (i == n - 1) {
        if (a > 1 || b < 1) return;
        a = b = 1;
    }
''' + marker)
    signature = hashlib.sha256(source.encode()).hexdigest()[:16]
    directory = HERE/'build-orbit'
    path = directory/f'fiber-{signature}.c'
    exe = directory/f'fiber-{signature}'
    if not exe.exists():
        path.write_text(source)
        subprocess.run([c_compiler(),'-O2','-std=c11','-fno-fast-math',
                        '-ffp-contract=off','-o',str(exe),str(path),'-lm'], check=True)
    return exe

class Fiber:
    """Coordinates use rows of a known moving lattice. The last coordinate is 1."""
    def __init__(self, exe, F, K, fast=False, max_bound=64):
        self.exe, self.F, self.K = exe,F,K
        self.metric = 3*F
        self.n = K.nrows()
        self.gram = (K*self.metric*K.transpose()).change_ring(ZZ)
        self.Kdual = self.metric*K.transpose()
        self.coordinates = left_coordinates(K)
        diag,upper = ldl_exact(self.gram.rows())
        self.diag = (vector(QQ,diag).list()+[1])
        self.upper = matrix(QQ,upper)
        self.base_rows = [' '.join(map(str,row)) for row in self.gram.rows()]
        self.base_intervals = [[self.format_pair(interval(self.upper[i,j]))
                                for j in range(i+1,self.n)] for i in range(self.n)]
        self.diag_intervals = [self.format_pair(interval(x)) for x in self.diag]
        self.fast = None
        if fast:
            from fiber_driver import FastInput
            self.fast = FastInput(self.gram,self.diag,self.upper,max_bound)
            self.worker = subprocess.Popen([str(exe)],text=True,stdin=subprocess.PIPE,
                                           stdout=subprocess.PIPE)
            self.worker.stdin.write('\n'.join(self.fast.prefix)+'\n')
            register(self.close)

    def close(self):
        self.worker.stdin.close()
        if self.worker.wait()!=0:
            raise RuntimeError('Fiber visitor failed')

    def fast_output(self, bound, col, d, extra):
        self.worker.stdin.write('\n'.join(self.fast.lines(bound+1,col,d,extra))+'\n')
        self.worker.stdin.flush()
        return self.read_fast_record()

    def read_fast_record(self):
        raw = []
        while True:
            line = self.worker.stdout.readline()
            if not line:
                raise RuntimeError('Fiber visitor stopped before the completion marker')
            raw.append(line.rstrip('\n'))
            if raw[-1]=='done':
                return raw

    def fast_output_many(self, jobs):
        """Send an ordered batch while consuming the same complete visitor records."""
        jobs=list(jobs)
        if not jobs:
            return []
        payload='\n'.join(line for bound,col,d,extra in jobs
                          for line in self.fast.lines(bound+1,col,d,extra))+'\n'
        errors=[]

        def write():
            try:
                self.worker.stdin.write(payload)
                self.worker.stdin.flush()
            except (OSError,ValueError) as exc:
                errors.append(exc)
                self.worker.stdin.close()

        writer=Thread(target=write)
        writer.start()
        try:
            results=[self.read_fast_record() for _ in jobs]
        finally:
            writer.join()
        if errors:
            raise RuntimeError('Fiber batch write failed') from errors[0]
        return results

    @staticmethod
    def format_pair(x):
        return ' '.join(map(repr,x))

    def search(self, y, bound):
        n = self.n
        coeff = self.coordinates(y)
        assert coeff*self.K == y
        coeff -= matrix(ZZ,[[ZZ(a.round()) for a in coeff.row(0)]])
        col = (coeff*self.gram).change_ring(ZZ).row(0)
        d = ZZ(coeff.row(0)*col)+1
        extra = (coeff*self.upper.transpose()).row(0)
        assert sum(di*ai**2 for di,ai in zip(self.diag,extra))+1==d
        if self.fast:
            raw = self.fast_output(bound,col,d,extra)
        else:
            lines = [f'{n+1} {bound+1}']
            lines.extend(row+' '+str(c) for row,c in zip(self.base_rows,col))
            lines.append(' '.join(map(str,list(col)+[d])))
            lines.extend(self.diag_intervals)
            for i in range(n):
                lines.extend(self.base_intervals[i])
                lines.append(self.format_pair(interval(extra[i])))
            proc = subprocess.run([str(self.exe),'100000'], input='\n'.join(lines)+'\n',
                                  text=True,stdout=subprocess.PIPE,check=True)
            raw = proc.stdout.splitlines()
        return self.decode(raw,coeff,bound)

    def decode(self, raw, coeff, bound):
        assert raw[-1]=='done' and raw[-2].startswith('untabulated ')
        assert raw[-2].endswith(': 0')
        found = []
        counts = Counter()
        for line in raw:
            if line.startswith('vector of norm '):
                head,values = line.split(':')
                coords = [ZZ(c) for c in values.split()]
                assert coords[-1]==1
                move = (coeff+matrix(ZZ,[coords[:-1]]))*self.K
                p = int(head.split()[-1])-1
                assert (move*self.metric*move.transpose())[0,0]==p and p<=bound
                found.append((move,p))
            elif line.startswith('nonzero vectors of norm '):
                norm,number = line.rsplit(' ',2)[-2:]
                counts[int(norm[:-1])-1] += int(number)//2
            elif line.startswith('nodes '):
                nodes = int(line.split()[1])
        assert Counter(p for _,p in found) == counts
        return found,nodes

class SignedPart:
    def __init__(self, exe, F, W, T, alpha):
        self.F,self.W,self.alpha = F,W,alpha
        self.coordinates = left_coordinates(W)
        self.T = T = (self.coordinates(W*T)).change_ring(ZZ)
        harmonized,transform = T.hermite_form(transformation=True)
        rank = 16
        standard = harmonized[:rank,:]
        lifts = transform[:rank,:]
        K = transform[rank:,:]
        assert K.nrows()==40 and K*T==0 and lifts*T==standard
        standard_coordinates = left_coordinates(standard)
        self.particular = lambda f: (standard_coordinates(f)*lifts).change_ring(ZZ)
        U,_ = reduce(K*F*K.transpose(),24)
        K = U*K
        self.K = K
        self.source = Fiber(exe,F,K,True)
        Kmod2=K.change_ring(GF(2))
        self.coordinates2 = left_coordinates(Kmod2)
        self.pivots2 = list(Kmod2.pivots())
        self.inverse2 = np.array(Kmod2[:,self.pivots2].inverse().change_ring(ZZ).rows(),dtype=np.int64)
        self.row2 = np.array((K%2).rows(),dtype=np.int64)
        scalar = (K*alpha).column(0)
        j = next(i for i in range(40) if scalar[i]%29)
        inverse = scalar[j].inverse_mod(29)
        self.index,self.inverse,self.scalar = j,inverse,scalar
        H = 2*identity_matrix(ZZ,40)
        for i in range(40):
            H[i,j] = 58 if i==j else -2*((scalar[i]*inverse)%29)
        assert abs(H.det())==29*2**40 and all(x%29==0 for x in H*scalar)
        K2 = H*K
        U,_ = reduce(K2*F*K2.transpose(),24)
        target_basis = U*K2
        target_transform = U*H
        self.target = Fiber(exe,F,target_basis,True)
        self.quotient = np.array(((58*target_transform.inverse()).change_ring(ZZ)%174).rows(),
                                 dtype=np.int64)
        self.gmod = np.array(self.target.gram.rows(),dtype=np.int64)
        assert 40**2*87**2*int(max(map(abs,self.gmod.flat))) < 2**63

    def exact_center(self, item, col, d):
        """The centre c V^T/174 as rationals, checked against the integers col and d sent with it."""
        if not hasattr(self,'center_rows'):
            upper = self.target.upper
            self.center_denominators = [ZZ(upper[i:i+1,:].denominator()) for i in range(40)]
            self.center_rows = matrix(ZZ,[[ZZ(self.center_denominators[i]*x) for x in upper.row(i)] for i in range(40)]).transpose()
        c = matrix(ZZ,[list(map(int,item))])
        assert (c*self.target.gram).list()==[174*int(x) for x in col]
        values = [x/(174*q) for x,q in zip((c*self.center_rows).list(),self.center_denominators)]
        assert 1+sum(r*x**2 for r,x in zip(self.target.diag,values))==d
        return values

    def fast_targets(self, v, fixed, desired2, desired29, budgets):
        """Center a batch of opposite-sign fibers in the fixed rank-40 basis."""
        d2 = (desired2-np.array((v%2).row(0),dtype=np.int64))%2
        beta = d2[:,self.pivots2]@self.inverse2%2
        valid = np.all((beta@self.row2)%2==d2,axis=1)
        base = (3*self.source.coordinates(v-fixed)).change_ring(ZZ)
        delta = np.array(base.row(0)%174,dtype=np.int64)+3*beta
        rhs = (desired29-int((v*self.alpha)[0,0]%29)
               -beta@np.array(self.scalar%29,dtype=np.int64))%29
        delta[:,self.index] += 6*rhs*int(self.inverse*15%29)
        c = ((delta%174)@self.quotient+87)%174-87
        c = c[valid]
        cols = c@self.gmod
        lengths = (cols*c).sum(axis=1)
        assert np.all(cols%174==0) and np.all(lengths%174**2==0)
        indices = np.flatnonzero(valid)
        nodes = 0
        for original,item,col,d in zip(indices,c,cols//174,lengths//174**2+1):
            bound = budgets[original]
            raw = self.target.fast_output(bound,col,int(d),self.exact_center(item,col,int(d)))
            if any(s.startswith('vector of norm ') for s in raw):
                coeff = matrix(QQ,[list(map(int,item))])/174
                hits,n = self.target.decode(raw,coeff,bound)
                assert hits
                yield original,hits
            else:
                assert len(raw)==3 and raw[0].startswith('nodes ') and raw[1].endswith(': 0')
                n = int(raw[0].split()[1])
            nodes += n
        self.target_nodes = nodes


def normalized(v):
    v = tuple(map(int,v))
    return min(v,tuple(-x for x in v))

def zero_vectors(part, bound):
    raw = part.source.fast_output(bound,[0]*40,1,[0]*40)
    assert raw[-1]=='done' and raw[-2].endswith(': 0')
    nodes = next(int(line.split()[1]) for line in raw if line.startswith('nodes '))
    counts = {}
    for line in raw:
        if line.startswith('nonzero vectors of norm '):
            norm,amount = line.rsplit(' ',2)[-2:]
            counts[int(norm[:-1])-1] = int(amount)//2
    printed, norms = [], []
    for line in raw:
        if line.startswith('vector of norm '):
            head, coords = line.split(':')
            p = int(head.split()[-1])-1
            if p>0:
                printed.append(coords)
                norms.append(p)
    assert Counter(norms)=={q:n for q,n in counts.items() if q>0}
    coords = np.fromstring(' '.join(printed),dtype=np.int64,sep=' ').reshape(-1,41)
    assert np.all(coords[:,-1]==1) and np.max(np.abs(coords))<=64
    return coords[:,:40],np.array(norms,dtype=np.int64),nodes

def load_shell(rep, m, fixed, NG, A7, JN):
    dst = HERE/'involutive-neighbors'/f'fixed-signed-coordinates-{rep}-{m}.sobj'
    gram = (fixed*NG*fixed.transpose()/3).change_ring(ZZ)
    if m==0:
        return fixed, [(0,)*32]
    if dst.exists():
        return load(str(dst))
    reduced,gram = reduce(gram,24)
    fixed = reduced*fixed
    count = 146880
    result = run_enumerator(compile_enumerator(str(HERE/'build-orbit')), gram.rows(),m,max_print=count//2)
    assert result['counts']=={m:count} and len(result['vectors'])==count//2
    shell = {normalized(v) for v,q in result['vectors'] if q==m}
    assert len(shell)==count//2
    rot = left_coordinates(fixed)(fixed*A7).change_ring(ZZ)
    reflection = left_coordinates(fixed)(fixed*JN).change_ring(ZZ)
    assert rot*fixed==fixed*A7 and rot**2==-identity_matrix(ZZ,32)
    assert reflection*fixed==fixed*JN and reflection**2==1 and reflection*rot==rot*reflection
    orbits = []
    for key in sorted(shell):
        if key in shell:
            v = vector(ZZ,key)
            orbit = {normalized(v),normalized(v*rot),normalized(v*reflection),
                     normalized(v*rot*reflection)}
            assert orbit <= shell
            shell -= orbit
            orbits.append(key)
    assert not shell
    save((fixed,orbits),str(dst))
    print(f'Exact fixed shell: {count} vectors, {result["nodes"]} nodes',flush=True)
    return fixed,orbits

def main():
    args=ArgumentParser()
    args.add_argument('rep',type=int,choices=(0,1))
    args.add_argument('q',type=int,choices=(6,8))
    args.add_argument('m',type=int,choices=(0,4))
    args.add_argument('--start',type=int,default=0)
    args.add_argument('--stop',type=int,default=0)
    args.add_argument('--side',type=int,choices=(0,1))
    args.add_argument('--fixed-pplus',type=int)
    args.add_argument('--zero-band',choices=('unbalanced',))
    args.add_argument('--progress-every',type=int,default=20)
    opts=args.parse_args()
    assert opts.progress_every>0
    rep,q,m = opts.rep,opts.q,opts.m
    assert not opts.zero_band or (q==8 and m==0)
    N,NG,_,H = load('involutive-neighbors/neighbor-0.sobj')
    F0,F1,W0,W1,glue,A0,A1,As = load('involutive-neighbors/glue.sobj')
    T,TH,_ = load('involutive-neighbors/order3.sobj')[rep]
    from fiber_driver import compile_fast
    exe = compile_fast()
    part = [SignedPart(exe,F,W,T,alpha)
            for F,W,alpha in zip((F0,F1),(W0,W1),(A0,A1))]
    Z = W0.stack(W1)
    invZ = Z.inverse()
    assert abs(Z.det())==2**56
    U = block_matrix(ZZ,[[As[0]**7,0],[0,As[1]**7]])
    A7 = (invZ*U*Z).change_ring(ZZ)
    JN = (invZ*block_matrix(ZZ,[[identity_matrix(ZZ,56),0],
                              [0,-identity_matrix(ZZ,56)]])*Z).change_ring(ZZ)
    assert A7*T==T*A7 and A7*NG*A7.transpose()==NG
    assert JN*T==T*JN and JN*NG*JN.transpose()==NG
    assert (H*N.inverse()*A7*N*H.inverse()).denominator()==1
    fixed = (T-3*identity_matrix(ZZ,112)).left_kernel().basis_matrix()
    fixed,orbit_reps = load_shell(rep,m,fixed,NG,A7,JN)
    print('Fixed projection orbits:',len(orbit_reps),flush=True)
    ids = range(len(orbit_reps))
    if opts.fixed_pplus is not None:
        E = (2*fixed*invZ).change_ring(ZZ)[:,:56]
        fixed_plus = (E*F0*E.transpose()/3).change_ring(ZZ)
        M = max(abs(x) for x in fixed_plus.list())
        L = max(abs(x) for row in orbit_reps for x in row)
        assert 32**2 * L**2 * M < 2**63
        rows = np.array(orbit_reps,dtype=np.int64)
        p = ((rows @ np.array(fixed_plus.rows(),dtype=np.int64))*rows).sum(axis=1)
        ids = [i for i in ids if p[i]==opts.fixed_pplus]
        print('Fixed projection orbits in selected signed shell:',len(ids),flush=True)
    if opts.side is not None:
        s = opts.side
        D = (2*fixed*invZ).change_ring(ZZ)[:,s*56:(s+1)*56]
        residues = (np.array(orbit_reps,dtype=np.int64)%3) @ np.array((D%3).rows(),dtype=np.int64) % 3
        keys = [row.astype(np.uint8).tobytes() for row in residues]
        ids = sorted(ids,key=keys.__getitem__)
        print(f'Sign {s}, moving cosets: {len(set(keys))}',flush=True)
    lo = opts.start
    hi = opts.stop or len(ids)
    assert 0<=lo<=hi<=len(ids)
    phi = [glue,glue.change_ring(GF(2)).inverse().change_ring(ZZ)]
    GRAM = N.inverse()*NG*N.inverse().transpose()
    hh = H.inverse()
    Jpublic = N.inverse()*JN*N
    if opts.zero_band=='unbalanced':
        zero = matrix(ZZ,1,56,0)
        for s,p in enumerate(part):
            r=part[1-s]
            coords,lengths,nodes=zero_vectors(p,21)
            nz=np.argmax(coords!=0,axis=1)
            sign=coords[np.arange(len(coords)),nz]>0
            coords,lengths = coords[sign],lengths[sign]
            assert 40*64*int(max(abs(x) for x in p.K.list()))<2**63
            print('Unbalanced zero projection, sign',s,len(coords),'source vectors,',nodes,'nodes',
                  flush=True)
            qs = np.array((p.K*phi[s]%2).rows(),dtype=np.int64)
            scalars = np.array((p.K*p.alpha%29).column(0),dtype=np.int64)
            for lo in range(0,len(coords),512):
                hi=min(lo+512,len(coords))
                v=coords[lo:hi]
                d2=(v%2)@qs%2
                d29=v@scalars%29
                bounds=48-lengths[lo:hi]
                for flip in (1,-1):
                    for index,hits in r.fast_targets(zero,zero,d2,flip*d29%29,bounds):
                        x0=matrix(ZZ,[v[index].tolist()])*p.K*p.W
                        for y,py in hits:
                            x=(x0+y.change_ring(ZZ)*r.W)*N/2
                            if x==0:
                                continue
                            if (x*hh).denominator()!=1:
                                x*=Jpublic
                            norm = (x*GRAM*x.transpose())[0,0]
                            assert (x*hh).denominator()==1 and 0<norm<=8
                            save_short_witness(x,norm)
                            print('Found short vector in L112.15:',x.list(),flush=True)
                            raise RuntimeError('A short vector was found')
                if hi==len(coords) or hi%4096==0:
                    print(f'Unbalanced sign {s}: {hi}/{len(coords)} excluded',flush=True)
        print('Unbalanced zero projection fully excluded.',flush=True)
        return
    source_count,target_count,nodes = 0,0,0
    clock = monotonic()
    previous = None
    for i in range(lo,hi):
        z = matrix(ZZ,[list(map(int,orbit_reps[ids[i]]))])*fixed
        assert (z*NG*z.transpose())[0,0]==3*m
        bound = 6*q-2*m
        f = (2*z*invZ).change_ring(ZZ)
        fs = [f[:,:56],f[:,56:]]
        vs = [p.particular(a) for p,a in zip(part,fs)]
        fixed_signed = [a/3 for a in fs]
        assert all(v*p.T==a for v,p,a in zip(vs,part,fs))
        for s,p in enumerate(part):
            if opts.side is not None and opts.side!=s:
                continue
            other = 1-s
            r = part[other]
            p_fixed = ZZ(3*(fixed_signed[s]*p.F*fixed_signed[s].transpose())[0,0])
            p_limit = (bound-s)//2
            p_limit -= (p_limit+p_fixed)%3
            key = (p_limit,tuple((fs[s]%3).row(0)))
            if previous is not None and previous[0]==key and previous[1]==s:
                left = previous[2]
            else:
                left,n = p.source.search(vs[s]-fixed_signed[s],p_limit)
                nodes += n
                previous = (key,s,left)
            source_count += len(left)
            if left:
                # Only the target's binary and 29 residues enter the affine center.
                values,desired2s,desired29s,budgets = [],[],[],[]
                for y,py in left:
                    v = (y+fixed_signed[s]).change_ring(ZZ)
                    scalar = (v*p.alpha)[0,0]%29
                    desired2 = (v*phi[s])%2
                    for desired29 in sorted({scalar,(-scalar)%29}):
                        values.append((v,py))
                        desired2s.append(tuple(desired2.row(0)))
                        desired29s.append(desired29)
                        budgets.append(bound-py)
                hits = r.fast_targets(vs[other],fixed_signed[other],np.array(desired2s,dtype=np.int64),
                                      np.array(desired29s,dtype=np.int64),budgets)
                for index,right in hits:
                    v,py = values[index]
                    target_count += len(right)
                    for y2,pz in right:
                        w = (y2+fixed_signed[other]).change_ring(ZZ)
                        assert tuple((w%2).row(0))==desired2s[index]
                        assert (w*r.alpha)[0,0]%29==desired29s[index]
                        x = (v*p.W+w*r.W)*N/2
                        if x==0:
                            continue
                        if (x*hh).denominator()!=1:
                            x = x*Jpublic
                        assert (x*hh).denominator()==1
                        qx = (x*GRAM*x.transpose())[0,0]
                        assert qx==(py+pz+2*m)/6
                        save_short_witness(x,qx)
                        print('Found vector in L112.15:',x.list(),flush=True)
                        raise RuntimeError('A short vector was found')
                nodes += r.target_nodes
        if (i-lo+1)%opts.progress_every==0 or i+1==hi:
            print(f'{i+1}/{hi} no match; source {source_count}, target {target_count}, '
                  f'nodes {nodes}, elapsed {monotonic()-clock:.2f}s',flush=True)
    print('Requested fixed projection interval fully excluded.',flush=True)

if __name__=='__main__':
    main()
