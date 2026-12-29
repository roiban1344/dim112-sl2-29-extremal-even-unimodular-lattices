"""Use the published interval verifier on affine fibers of the two L112.15 splits."""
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

def compile_fiber(leaf_cap=None):
    base = HERE.parent/'wa2-source/code/verify/enum_interval.c'
    source = base.read_text()
    marker = '    for (long long k = a; k <= b; k++) {'
    assert source.count(marker) == 1
    source = source.replace(marker, '''    if (i == n - 1) {
        if (a > 1 || b < 1) return;
        a = b = 1;
    }
''' + marker)
    if leaf_cap is not None:
        assert leaf_cap==2**20
        marker='static void leaf(void) {'
        assert source.count(marker)==1
        source=source.replace(marker,marker+f'''
    for (int i=0; i<n; i++)
        if (x[i] < -{leaf_cap} || x[i] > {leaf_cap}) return;
''')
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
    def __init__(self, exe, F, K, fast=False, max_bound=64, coordinate_cap=64):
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
            from involutive_order3_fast import FastInput
            self.fast = FastInput(self.gram,self.diag,self.upper,max_bound,coordinate_cap)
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

    def integral_source_rows(self, y, fixed, bound):
        """Decode a full affine visitor stream in packed exact arithmetic."""
        assert self.fast and self.n==40
        coeff = self.coordinates(y)
        assert coeff*self.K == y
        coeff -= matrix(ZZ,[[ZZ(a.round()) for a in coeff.row(0)]])
        center = (coeff*self.K+fixed).change_ring(ZZ)
        col = (coeff*self.gram).change_ring(ZZ).row(0)
        d = ZZ(coeff.row(0)*col)+1
        extra = (coeff*self.upper.transpose()).row(0)
        assert sum(di*ai**2 for di,ai in zip(self.diag,extra))+1==d
        raw = self.fast_output(bound,col,d,extra)
        assert raw[-1]=='done' and raw[-2].endswith(': 0')
        data, norms, totals = [],[],{}
        nodes = None
        for line in raw:
            if line.startswith('vector of norm '):
                head, coords = line.split(':')
                norms.append(int(head.split()[-1])-1)
                data.append(coords)
            elif line.startswith('nonzero vectors of norm '):
                after, count = line.rsplit(' ',2)[-2:]
                totals[int(after[:-1])-1] = int(count)//2
            elif line.startswith('nodes '):
                assert nodes is None
                nodes = int(line.split()[1])
        assert Counter(norms)==totals and nodes is not None
        if not data:
            return np.empty((0,self.K.ncols()),dtype=np.int64),np.empty(0,dtype=np.int64),nodes
        coords = np.fromstring(' '.join(data),sep=' ',dtype=np.int64).reshape(len(data),self.n+1)
        assert np.all(coords[:,-1]==1) and np.max(np.abs(coords))<=64
        kmax = int(max(map(abs,self.K.list())))
        cmax = int(max(map(abs,center.list())))
        assert self.n*64*kmax+cmax<2**61
        full = coords[:,:-1]@np.array(self.K.rows(),dtype=np.int64)
        full += np.array(center.row(0),dtype=np.int64)
        numerator = (3*fixed).change_ring(ZZ)
        assert 3*int(np.max(np.abs(full)))+int(max(map(abs,numerator.list())))<2**61
        mov = 3*full-np.array(numerator.row(0),dtype=np.int64)
        gram = np.array(self.F.change_ring(ZZ).rows(),dtype=np.int64)
        width = int(np.max(np.abs(mov)))
        assert gram.shape[0]**2*width**2*int(np.max(np.abs(gram)))<2**63
        norms = np.array(norms,dtype=np.int64)
        assert np.all(((mov@gram)*mov).sum(axis=1)==3*norms)
        return full,norms,nodes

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
    def __init__(self, exe, F, W, T, alpha, fast=False, max_bound=64, paired=None):
        self.F,self.W,self.alpha = F,W,alpha
        self.order5 = None
        self.exact_order5 = None
        self.split_order5 = False
        self.dual_frame = None
        self.joint_order5 = None
        self.joint_order5_complement = False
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
        self.source = Fiber(exe,F,K,fast,max_bound)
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
        if paired is None:
            U,_ = reduce(K2*F*K2.transpose(),24)
            target_basis = U*K2
            target_transform = U*H
            self.target = Fiber(exe,F,target_basis,fast,max_bound)
        else:
            from paired_q8_exact_probe import PairedFiber
            target_basis,second,ordinary,depth = paired
            assert fast and max_bound==(64 if ordinary else 192)
            completion = left_coordinates(K2)(target_basis).change_ring(ZZ)
            assert completion*K2==target_basis and abs(completion.det())==1
            target_transform = completion*H
            self.target = PairedFiber(target_basis,F,second,ordinary,depth)
        if fast:
            self.quotient = np.array(((58*target_transform.inverse()).change_ring(ZZ)%174).rows(),
                                     dtype=np.int64)
            self.gmod = np.array(self.target.gram.rows(),dtype=np.int64)
            self.dyadic = np.array([[(u*2**40).round() for u in line]
                                    for line in self.target.upper.rows()],dtype=np.int64)
            assert 40*87*int(max(map(abs,self.dyadic.flat))) < 2**63
            assert 40**2*87**2*int(max(map(abs,self.gmod.flat))) < 2**63

    def prepare_residue_source(self,rep,side,exe,max_bound):
        local=(self.K*self.alpha).column(0)
        j=self.index
        inverse=self.inverse
        kernel=identity_matrix(ZZ,40)
        for i in range(40):
            kernel[i,j]=29 if i==j else -ZZ((local[i]*inverse)%29)
        assert abs(kernel.det())==29 and all(x%29==0 for x in kernel*local)
        original=kernel*self.K
        gram=3*original*self.F*original.transpose()
        path=HERE/'involutive-neighbors'/f'order3-source-mod29-r{rep}-s{side}.sobj'
        if path.exists():
            change,reduced=load(str(path))
        else:
            change,reduced=reduce(gram,28)
            if max_bound*max(reduced.inverse().diagonal())>QQ(127)**2/4:
                from involutive_neighbor_check import reduce_dual_ordered
                change,reduced=reduce_dual_ordered(gram,28)
            save((change,reduced),str(path))
        assert abs(change.det())==1 and change*gram*change.transpose()==reduced
        basis=change*original
        assert (basis*self.alpha%29).is_zero()
        self.residue_source=Fiber(exe,self.F,basis,True,max_bound)
        self.source_lift=inverse*self.K[j:j+1,:]
        assert (self.source_lift*self.alpha)[0,0]%29==1

    def source_residue_rows(self,lift,fixed,limit,residues):
        base=(lift*self.alpha)[0,0]%29
        alpha=np.asarray((self.alpha%29).column(0),dtype=np.int64)
        rows,norms,nodes=[],[],0
        for value in residues:
            origin=lift+((value-base)%29)*self.source_lift
            points,energies,count=self.residue_source.integral_source_rows(origin-fixed,fixed,limit)
            assert np.all(((points%29)@alpha)%29==value)
            rows.append(points)
            norms.append(energies)
            nodes+=count
        return np.concatenate(rows),np.concatenate(norms),nodes

    def fast_targets(self, v, fixed, desired2, desired29, budgets, spectral=None, joint=None,
                     flat_order7=None, balanced_order29=None, tetrahedral=None, exact_second=False):
        """Center a batch of opposite-sign fibers in the fixed rank-40 basis."""
        d2 = (desired2-np.array((v%2).row(0),dtype=np.int64))%2
        beta = d2[:,self.pivots2]@self.inverse2%2
        valid = np.all((beta@self.row2)%2==d2,axis=1)
        base = (3*self.source.coordinates(v-fixed)).change_ring(ZZ)
        delta = np.array(base.row(0)%174,dtype=np.int64)+3*beta
        rhs = (desired29-int((v*self.alpha)[0,0]%29)
               -beta@np.array(self.scalar%29,dtype=np.int64))%29
        delta[:,self.index] += 6*rhs*int(self.inverse*15%29)
        if self.order5 is not None:
            valid &= self.order5.keep(delta,budgets)
        if joint is not None:
            if self.joint_order5_complement:
                valid &= self.joint_order5.keep_joint_complement(delta,joint,budgets)
            else:
                valid &= self.joint_order5.keep_joint(delta,joint)
        if spectral is not None:
            left,right = spectral
            if self.target.ordinary:
                assert np.all(left==budgets)
                near = right if exact_second else right+24*np.clip(np.floor_divide(-right+12,24),0,4)
            else:
                assert np.all(5*left-right==budgets)
                near = right
            valid &= (left>=0)&(near*near<=5*left*left)
        if self.split_order5:
            previous=self.exact_order5.match_nodes
            indices=np.flatnonzero(valid)
            allowed,minima=self.exact_order5.minima(delta[indices],np.asarray(budgets)[indices])
            for i,low in zip(indices[allowed],minima[allowed]):
                budget=int(budgets[i])
                match=self.exact_order5.match(delta[i],budget,low)
                if match is not None:
                    yield i,[(match,budget)]
            self.target_nodes=self.exact_order5.match_nodes-previous
            return
        if self.exact_order5 is not None:
            part = np.flatnonzero(valid)
            valid[part] = self.exact_order5.keep(delta[part],np.asarray(budgets)[part])
        c = ((delta%174)@self.quotient+87)%174-87
        if self.dual_frame is not None:
            valid[valid] = self.dual_frame.keep(c[valid],np.asarray(budgets)[valid])
        c = c[valid]
        cols = c@self.gmod
        lengths = (cols*c).sum(axis=1)
        assert np.all(cols%174==0) and np.all(lengths%174**2==0)
        extras = (c@self.dyadic.T)/(174*2**40)
        indices = np.flatnonzero(valid)
        if tetrahedral is not None:
            rows, plans = tetrahedral
            tetrahedral_modes = [plan.eligible(rows[indices],c,fixed,budgets[indices]) for plan in plans]
        nodes = 0
        for position,(original,item,col,d,e) in enumerate(zip(indices,c,cols//174,lengths//174**2+1,extras)):
            bound = budgets[original]
            if tetrahedral is not None:
                candidates = [(plan,mask[position]) for plan,mask in zip(plans,tetrahedral_modes)
                              if mask[position].any()]
                if not candidates:
                    continue
                known = matrix(ZZ,[rows[original].tolist()])
                moving = matrix(ZZ,[item.tolist()])*self.target.K/174
                fallback = False
                for plan,right_sides in candidates:
                    matches, visits = plan.search(known,moving,fixed,int(bound),right_sides)
                    nodes += visits
                    if matches is None:
                        fallback = True
                    elif matches:
                        yield original,matches
                if not fallback:
                    continue
            if balanced_order29 is not None:
                rows, solver = balanced_order29
                known = matrix(ZZ,[rows[original].tolist()])
                moving = matrix(ZZ,[item.tolist()])*self.target.K/174
                matches = solver.search(known,moving,fixed,int(bound))
                if matches is not None:
                    if matches:
                        yield original,matches
                    continue
            if flat_order7 is not None:
                from order7_flat_pair_constraints import affine_intersection
                rows,forms,diagonal,stats = flat_order7
                known = matrix(ZZ,[rows[original].tolist()])
                equations = matrix(ZZ,[(known*M).list() for M in forms]).transpose()
                moving = matrix(ZZ,[item.tolist()])*self.target.K/174
                amounts = [(known*pair[0]*known.transpose())[0,0] for pair in diagonal]
                k = max(range(len(amounts)),key=amounts.__getitem__)
                matches,outcome = affine_intersection(
                    self.target.K,moving,fixed,self.target.metric,equations,int(bound),
                    extra_form=diagonal[k][1],extra_lengths=(32-amounts[k],))
                stats[outcome] += 1
                if matches is not None:
                    if matches:
                        yield original,matches
                    continue
            if spectral is not None:
                self.target.budgets = int(left[original]),int(right[original])
            raw = self.target.fast_output(bound,col,int(d),e)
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

    def target_move(self, v, desired2, desired29, fixed):
        d2 = (desired2-v).change_ring(GF(2))
        beta = self.coordinates2(d2)
        beta = matrix(ZZ,beta)
        if (beta*self.K).change_ring(GF(2))!=d2:
            return None
        v = v+beta*self.K
        mod = (desired29-(v*self.alpha)[0,0])%29
        v = v+((mod*self.inverse*15)%29)*2*self.K[self.index:self.index+1]
        assert v%2==desired2 and (v*self.alpha)[0,0]%29==desired29 and v*self.T==3*fixed
        return v-fixed

def normalized(v):
    v = tuple(map(int,v))
    return min(v,tuple(-x for x in v))

def zero_vectors(part, bound, balanced):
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
            if (balanced and p==24) or (not balanced and p>0):
                printed.append(coords)
                norms.append(p)
    assert Counter(norms)=={q:n for q,n in counts.items()
                            if (balanced and q==24) or (not balanced and q>0)}
    coords = np.fromstring(' '.join(printed),dtype=np.int64,sep=' ').reshape(-1,41)
    assert np.all(coords[:,-1]==1) and np.max(np.abs(coords))<=64
    return coords[:,:40],np.array(norms,dtype=np.int64),nodes

def load_shell(rep, m, fixed, NG, A7, JN):
    dst = HERE/'involutive-neighbors'/f'fixed-signed-coordinates-{rep}-{m}.sobj'
    gram = (fixed*NG*fixed.transpose()/3).change_ring(ZZ)
    if m==0:
        return fixed, [(0,)*32]
    if m==6:
        dst = HERE/'involutive-neighbors'/f'fixed-coordinates-{rep}-{m}'
        from hashlib import file_digest
        B,R,Q,count,checksum = load(str(dst.with_suffix('.basis.sobj')))
        path=dst.with_suffix('.bin')
        with path.open('rb') as stream:
            assert file_digest(stream,'sha256').hexdigest()==checksum
        assert path.stat().st_size==64*count
        assert B*A7==R*B and B*JN==Q*B
        return B,np.memmap(path,dtype=np.int16,mode='r',shape=(count,32))
    if dst.exists():
        return load(str(dst))
    reduced,gram = reduce(gram,24)
    fixed = reduced*fixed
    count = {4:146880,6:64757760}[m]
    assert m==4, 'For m=6 stream the fixed shell, to keep witnesses on disk'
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
    args.add_argument('m',type=int,choices=(0,4,6))
    args.add_argument('--start',type=int,default=0)
    args.add_argument('--stop',type=int,default=0)
    args.add_argument('--fast',action='store_true')
    args.add_argument('--side',type=int,choices=(0,1))
    args.add_argument('--fixed-pplus',type=int)
    args.add_argument('--zero-band',choices=('unbalanced','balanced'))
    args.add_argument('--second',type=int,choices=(-8,8))
    args.add_argument('--projected-second',type=int)
    args.add_argument('--package',type=Path)
    args.add_argument('--packed-source',action='store_true')
    args.add_argument('--order5-bound',action='store_true')
    args.add_argument('--exact-order5-bound',action='store_true')
    args.add_argument('--split-order5-target',action='store_true')
    args.add_argument('--residue-filter',type=int,nargs='+')
    args.add_argument('--flat-order7',action='store_true')
    args.add_argument('--flat-order7-boundary',action='store_true')
    args.add_argument('--balanced-order29',action='store_true')
    args.add_argument('--source-by-residue',action='store_true')
    args.add_argument('--tetrahedral-minimum',action='store_true')
    args.add_argument('--tetrahedral-boundary',action='store_true')
    args.add_argument('--icosahedral-minimum',action='store_true')
    args.add_argument('--dual-frame-bound',action='store_true')
    args.add_argument('--joint-order5',action='store_true')
    args.add_argument('--joint-order5-complement',action='store_true')
    args.add_argument('--bilateral-band',type=int,choices=range(18,25))
    args.add_argument('--progress-every',type=int,default=20)
    args.add_argument('--paired-target',action='store_true')
    args.add_argument('--ordinary-paired',action='store_true')
    args.add_argument('--ordinary-paired-depth',type=int,choices=(20,38),default=20)
    opts=args.parse_args()
    assert opts.progress_every>0
    rep,q,m = opts.rep,opts.q,opts.m
    assert not opts.zero_band or (q==8 and m==0)
    weighted = opts.second is not None
    assert opts.projected_second is None or weighted
    assert not weighted or (q==8 and m in (4,6) and opts.package and opts.fast and opts.side is None)
    assert not opts.packed_source or (opts.fast and m>0 and q==8)
    assert not opts.flat_order7_boundary or opts.flat_order7
    if opts.balanced_order29:
        assert opts.packed_source and opts.ordinary_paired and opts.residue_filter is not None
        assert not (opts.flat_order7 or opts.joint_order5 or opts.bilateral_band or opts.split_order5_target)
        assert opts.side is None
        print('Order-three search restricted to balanced order-29 signed orbits.',flush=True)
    if opts.source_by_residue:
        assert opts.packed_source and opts.residue_filter is not None
        assert not (opts.balanced_order29 or opts.bilateral_band or opts.joint_order5)
    assert not opts.tetrahedral_boundary or (opts.tetrahedral_minimum and m==6)
    affine_minimum = opts.tetrahedral_minimum or opts.icosahedral_minimum
    if affine_minimum:
        assert opts.packed_source and opts.ordinary_paired and opts.side is None
        assert not (opts.flat_order7 or opts.balanced_order29 or opts.bilateral_band or opts.joint_order5
                    or opts.split_order5_target or opts.residue_filter is not None)
        from tetrahedral_affine_plan import TetrahedralAffinePlan, boundary_patterns
        tetra_counts = Counter()
    if opts.icosahedral_minimum:
        assert m==6 and opts.package and not opts.tetrahedral_minimum
        from icosahedral_affine_plan import IcosahedralLinearScreen, columns_and_targets, marked_records
        print('Order-three search for the marked icosahedral score at most 108.',flush=True)
    if opts.tetrahedral_minimum:
        records, pattern_table = load(str(HERE/'involutive-neighbors/tetrahedral-order3-pair-forms.sobj'))
        tetrahedra = records[rep]
        tetra_patterns = {sign: boundary_patterns(sign) for sign in (-1,1)} if opts.tetrahedral_boundary else pattern_table[m]
        print('Order-three search for the paired boundary tetrahedral projection profiles.'
              if opts.tetrahedral_boundary else
              'Order-three search for the tetrahedral projection profiles of sum at most 26.',flush=True)
    if opts.flat_order7:
        assert opts.ordinary_paired and opts.residue_filter is not None
        assert not opts.joint_order5 and not opts.bilateral_band and opts.side is None
        assert not opts.split_order5_target
        root = HERE/'involutive-neighbors'
        mixed = load(str(root/'order7-flat-pair-forms.sobj'))
        shape = load(str(root/'order7-pair-norm-forms.sobj'))
        assert len(mixed)==len(shape)==14
        if opts.flat_order7_boundary:
            golden = load(str(root/'order7-flat-golden-forms.sobj'))
            assert len(golden)==14
            mixed += golden
        flat_forms = (mixed,[x.transpose() for x in mixed])
        flat_norms = ([tuple(x) for x in shape],[tuple(reversed(x)) for x in shape])
        flat_filter = [
            ([np.array(first.rows(),dtype=np.int64) for first,_ in pairs],
             max(int(max(map(abs,first.list()))) for first,_ in pairs)) for pairs in flat_norms]
        flat_counts = Counter()
        print('Order-three search restricted to flat order-seven orbits, boundary'
              if opts.flat_order7_boundary else 'Order-three search restricted to flat order-seven orbits.',
              flush=True)
    assert not opts.order5_bound or opts.packed_source
    assert not opts.exact_order5_bound or opts.ordinary_paired
    assert not opts.split_order5_target or opts.ordinary_paired
    assert not (opts.split_order5_target and opts.exact_order5_bound)
    if opts.residue_filter is not None:
        assert opts.ordinary_paired and not opts.joint_order5
        residues=set(opts.residue_filter)
        assert 0 in residues and residues=={-x%29 for x in residues}
        assert all(0<=x<29 for x in residues)
        permitted29=np.zeros(29,dtype=bool)
        permitted29[sorted(residues)]=True
        print('Restricted signed source residues modulo 29:',sorted(residues),flush=True)
    assert not opts.dual_frame_bound or opts.packed_source
    assert not opts.joint_order5 or (m==6 and opts.ordinary_paired and not opts.bilateral_band)
    assert not opts.joint_order5_complement or opts.joint_order5
    assert not opts.bilateral_band or (
        opts.ordinary_paired and opts.side is None and opts.bilateral_band>=3*q-m)
    assert not opts.paired_target or (opts.packed_source and weighted and opts.second==8)
    assert not opts.ordinary_paired or (opts.packed_source and not weighted)
    N,NG,_,H = load('involutive-neighbors/neighbor-0.sobj')
    F0,F1,W0,W1,glue,A0,A1,As = load('involutive-neighbors/glue.sobj')
    T,TH,_ = load('involutive-neighbors/order3.sobj')[rep]
    if opts.icosahedral_minimum:
        generator = load_matrix(opts.package/'lattices/L112.15/generators.txt')[:112,:]
        ico_records = marked_records(rep,N,NG,generator)
        assert ico_records
        print('Marked icosahedral classes and anchors',
              [(which,anchor,len(sides)) for which,anchor,_,sides in ico_records],flush=True)
    max_bound = 192 if opts.paired_target else 164 if weighted else 64
    if weighted or opts.ordinary_paired:
        S = load_matrix(opts.package/'lattices/L112.15/sqrt5.txt')
        SN = (N*S*N.inverse()).change_ring(ZZ)
        assert SN**2==5 and SN*NG==NG*SN.transpose() and SN*T==T*SN
        slopes = []
        signed_second = []
        direction = opts.second//8 if weighted else 0
        for F,W in ((F0,W0),(F1,W1)):
            s = left_coordinates(W)(W*SN).change_ring(ZZ)
            assert s*W==W*SN and s*s==5 and s*F==F*s.transpose()
            signed_second.append(s*F)
            slopes.append(5*F-direction*signed_second[-1] if weighted else F)
    else:
        slopes = [F0,F1]
    if opts.fast:
        from involutive_order3_fast import compile_fast
        exe = compile_fast(max_bound)
    else:
        exe = compile_fiber()
    pairs = [None,None]
    if opts.paired_target or opts.ordinary_paired:
        depth = opts.ordinary_paired_depth if opts.ordinary_paired else 8
        name = ('ordinary' if depth==20 else f'ordinary{depth}') if opts.ordinary_paired else 'depth8'
        for i in (0,1):
            path = HERE/'involutive-neighbors'/f'paired-q8-target-r{rep}-s{i}-{name}.sobj'
            B,_,_,_,_,_,grams = load(str(path))
            diag,upper = ldl_exact((3*B*slopes[i]*B.transpose()).rows())
            inverse = matrix(QQ,upper).inverse()
            second = inverse.transpose()*(3*B*signed_second[i]*B.transpose())*inverse
            assert second==grams[1]
            pairs[i] = B,second,opts.ordinary_paired,depth
    part = [SignedPart(exe,F,W,T,alpha,opts.fast,max_bound,pair)
            for F,W,alpha,pair in zip(slopes,(W0,W1),(A0,A1),pairs)]
    if opts.source_by_residue:
        for i,p in enumerate(part):
            p.prepare_residue_source(rep,i,exe,max_bound)
        print('Enumerating the source in lattice cosets of index 29.',flush=True)
    if opts.balanced_order29:
        from involutive_six_equal import CyclicParitySource
        from order29_balanced import BalancedTarget
        parity,mixed = load(str(HERE/'involutive-neighbors/order29-balanced.sobj'))
        correlations=load(str(HERE/'involutive-neighbors/order29-autocorrelation.sobj'))
        assert parity.rank()==28 and len(mixed)==14
        sources = [CyclicParitySource(exe,i,p) for i,p in enumerate(part)]
        balance_targets = [BalancedTarget(part[0],part[1],parity,[x.transpose() for x in mixed],correlations),
                           BalancedTarget(part[1],part[0],parity,mixed,[(b,a) for a,b in correlations])]
    if opts.joint_order5:
        from moving5_bound import MovingFiveLowerBound
        P5 = load('involutive-neighbors/order35-full.sobj')[rep][1][0]
        T5 = (5*P5).change_ring(ZZ)
        assert T5*T==T*T5 and T5*NG==NG*T5.transpose()
        order5_grams = []
        for side,p in enumerate(part):
            R = left_coordinates(p.W)(p.W*T5).change_ring(ZZ)
            assert R*p.W==p.W*T5 and R*R==5*R and R*p.F==p.F*R.transpose()
            order5_grams.append(np.array((R*p.F).rows(),dtype=np.int64))
            p.joint_order5=MovingFiveLowerBound(rep,side,p)
            p.joint_order5_complement=opts.joint_order5_complement
        score_filter='greater than 62' if opts.joint_order5_complement else 'at most 62'
        print(f'Joint order-three/order-five score {score_filter}.',flush=True)
    if opts.order5_bound:
        from moving5_bound import MovingFiveLowerBound
        for side,p in enumerate(part):
            p.order5 = MovingFiveLowerBound(rep,side,p)
    if opts.exact_order5_bound or opts.split_order5_target:
        from moving_order5_exact_lower import ExactMovingFiveLowerBound
        for side,p in enumerate(part):
            p.exact_order5 = ExactMovingFiveLowerBound(rep,side,p)
            p.split_order5 = opts.split_order5_target
    if opts.dual_frame_bound:
        from moving_dual_frame_bound import MovingDualFrameBound
        for p in part:
            p.dual_frame = MovingDualFrameBound(p.target.gram)
    Z = W0.stack(W1)
    invZ = Z.inverse()
    assert abs(Z.det())==2**56
    U = block_matrix(ZZ,[[As[0]**7,0],[0,As[1]**7]])
    A7 = (invZ*U*Z).change_ring(ZZ)
    JN = (invZ*block_matrix(ZZ,[[identity_matrix(ZZ,56),0],
                              [0,-identity_matrix(ZZ,56)]])*Z).change_ring(ZZ)
    if opts.icosahedral_minimum:
        ico_screen = IcosahedralLinearScreen(T,N,NG,H,JN)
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
    if opts.side is not None and m<6:
        s = opts.side
        D = (2*fixed*invZ).change_ring(ZZ)[:,s*56:(s+1)*56]
        residues = (np.array(orbit_reps,dtype=np.int64)%3) @ np.array((D%3).rows(),dtype=np.int64) % 3
        keys = [row.astype(np.uint8).tobytes() for row in residues]
        ids = sorted(ids,key=keys.__getitem__)
        print(f'Sign {s}, moving cosets: {len(set(keys))}',flush=True)
    lo = opts.start
    hi = opts.stop or len(ids)
    assert 0<=lo<=hi<=len(ids)
    if weighted:
        print('Exact target squared norm and second form:',q,opts.second,
              'projected second-form filter:',opts.projected_second,flush=True)
        if opts.paired_target:
            print('Paired exact target budgets, with a verified eight-coordinate flag.',flush=True)
    if opts.ordinary_paired:
        print('Exact combined second-form budgets, with a verified flag through',
              opts.ordinary_paired_depth,'coordinates.',flush=True)
    phi = [glue,glue.change_ring(GF(2)).inverse().change_ring(ZZ)]
    GRAM = N.inverse()*NG*N.inverse().transpose()
    hh = H.inverse()
    Jpublic = N.inverse()*JN*N
    if opts.zero_band=='balanced':
        assert opts.fast
        tables = []
        for s,p in enumerate(part):
            coords,_,nodes=zero_vectors(p,24,True)
            B = (p.K*phi[0] if s==0 else p.K)%2
            r2 = ((coords%2)@np.array(B.rows(),dtype=np.int64)%2) @ (1<<np.arange(56,dtype=np.int64))
            residue = (coords@np.array((p.K*p.alpha%29).column(0),dtype=np.int64))%29
            tables.append((coords,r2,residue))
            print(f'Balanced zero projection, sign {s}: {len(coords)} vectors, {nodes} nodes',flush=True)
        v,vs,vr=tables[0]
        w,ws,wr=tables[1]
        key = vs | (vr<<56)
        for sign in (1,-1):
            other = ws | ((sign*wr%29)<<56)
            shared,i,j = np.intersect1d(key,other,return_indices=True)
            if shared.size:
                x = (matrix(ZZ,[v[i[0]].tolist()])*part[0].K*W0
                     + matrix(ZZ,[w[j[0]].tolist()])*part[1].K*W1)*N/2
                if (x*hh).denominator()!=1:
                    x*=Jpublic
                assert (x*hh).denominator()==1 and (x*GRAM*x.transpose())[0,0]==8
                save_short_witness(x,8)
                print('Found norm-eight vector in L112.15:',x.list(),flush=True)
                raise RuntimeError('A short vector was found')
        print('Balanced zero projection fully excluded.',flush=True)
        return
    if opts.zero_band=='unbalanced':
        assert opts.fast
        zero = matrix(ZZ,1,56,0)
        for s,p in enumerate(part):
            r=part[1-s]
            coords,lengths,nodes=zero_vectors(p,21,False)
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
    selected = 0
    clock = monotonic()
    previous = None
    packed_keys = {}
    bilateral_counts = [0,0]
    joint_rejections = [0,0]
    for i in range(lo,hi):
        z = matrix(ZZ,[list(map(int,orbit_reps[ids[i]]))])*fixed
        assert (z*NG*z.transpose())[0,0]==3*m
        if opts.joint_order5:
            joint_room=18*(62-8*m)-6*ZZ((z*T5*NG*z.transpose())[0,0]/3)
            assert joint_room>=0
        if weighted or opts.ordinary_paired:
            t = ZZ((z*SN*NG*z.transpose())[0,0]/3)
        if opts.tetrahedral_boundary and abs(t)!=6:
            tetra_counts['fixed-second']+=1
            if (i-lo+1)%opts.progress_every==0 or i+1==hi:
                print(f'{i+1}/{hi} no match; source {source_count}, target {target_count}, '
                      f'nodes {nodes}, elapsed {monotonic()-clock:.2f}s',flush=True)
            continue
        if weighted:
            if opts.projected_second is not None and t!=opts.projected_second:
                continue
            bound = 5*(6*q-2*m)-direction*(6*opts.second-2*t)
            assert 0<bound<max_bound
        else:
            bound = 6*q-2*m
        selected += 1
        f = (2*z*invZ).change_ring(ZZ)
        fs = [f[:,:56],f[:,56:]]
        vs = [p.particular(a) for p,a in zip(part,fs)]
        fixed_signed = [a/3 for a in fs]
        assert all(v*p.T==a for v,p,a in zip(vs,part,fs))
        if opts.tetrahedral_minimum:
            columns = [matrix(ZZ,[(z*F*NG).list() for F in
                                   (record[2]+[SN*F for F in record[2]]
                                    if opts.tetrahedral_boundary else record[2])]).transpose()
                       for record in tetrahedra]
            patterns=tetra_patterns[int(t//6)] if opts.tetrahedral_boundary else tetra_patterns
            tetra_plans = [[TetrahedralAffinePlan(part[s],part[1-s],column,patterns)
                            for column in columns] for s in (0,1)]
        elif opts.icosahedral_minimum:
            affine_data = []
            for _,_,forms,rhs in ico_records:
                columns,targets = columns_and_targets(z,NG,forms,rhs)
                targets = ico_screen.screen(z,columns,targets,ZZ(q)-ZZ(m)/3)
                if targets:
                    affine_data.append((columns,targets))
            if not affine_data:
                tetra_counts['ambient-linear'] += 1
                if (i-lo+1)%opts.progress_every==0 or i+1==hi:
                    print(f'{i+1}/{hi} rejected by ambient linear conditions; source {source_count}, '
                          f'nodes {nodes}, elapsed {monotonic()-clock:.2f}s',flush=True)
                continue
            tetra_plans = [[TetrahedralAffinePlan(part[s],part[1-s],column,patterns)
                            for column,patterns in affine_data] for s in (0,1)]
        bilateral_rows = []
        if opts.bilateral_band:
            from moving_bilateral_match import binary_keys, first_match
            keys = []
            for s,p in enumerate(part):
                fixed_norm = ZZ(3*(fixed_signed[s]*p.F*fixed_signed[s].transpose())[0,0])
                radius = opts.bilateral_band
                radius -= (radius+fixed_norm)%3
                vals,pnorms,n = p.source.integral_source_rows(
                    vs[s]-fixed_signed[s],fixed_signed[s],radius)
                bilateral_counts[s] += len(vals)
                nodes += n
                bilateral_rows.append((vals,pnorms,radius))
                transform = phi[0]%2 if s==0 else identity_matrix(ZZ,56)
                bits = binary_keys(vals,np.array(transform.rows(),dtype=np.int64))
                alpha_mod = np.array((p.alpha%29).column(0),dtype=np.int64)
                residue = ((vals%29)@alpha_mod)%29
                keys.append((bits,residue,pnorms))
            pair = first_match(*keys,bound)
            if pair is not None:
                v,w = [matrix(ZZ,[bilateral_rows[s][0][j].tolist()])
                       for s,j in enumerate(pair)]
                x = (v*W0+w*W1)*N/2
                if (x*hh).denominator()!=1:
                    x *= Jpublic
                assert (x*hh).denominator()==1 and (x*GRAM*x.transpose())[0,0]==q
                save_short_witness(x,q)
                print('Found vector in L112.15:',x.list(),flush=True)
                raise RuntimeError('A short vector was found')
        for s,p in enumerate(part):
            if opts.side is not None and opts.side!=s:
                continue
            other = 1-s
            r = part[other]
            p_fixed = ZZ(3*(fixed_signed[s]*p.F*fixed_signed[s].transpose())[0,0])
            p_limit = (bound-s)//2
            p_limit -= (p_limit+p_fixed)%3
            key = (p_limit,tuple((fs[s]%3).row(0)))
            if opts.source_by_residue:
                key += ((fs[s]*p.alpha)[0,0]%29,)
            if opts.packed_source:
                current = packed_keys.get(s)
                if opts.balanced_order29:
                    wanted = 24-p_fixed
                    if not 0<=wanted<=p_limit:
                        continue
                    found,n = sources[s].search(vs[s],fixed_signed[s],wanted)
                    exact = [(move+fixed_signed[s]).change_ring(ZZ).row(0) for move,pn in found if pn==wanted]
                    vals = np.array(exact,dtype=np.int64).reshape(-1,56)
                    pnorms = np.full(len(vals),wanted,dtype=np.int64)
                    nodes += n
                elif bilateral_rows:
                    vals,pnorms,radius = bilateral_rows[s]
                    assert p_limit<=radius
                    keep = (pnorms<=p_limit)&(bound-pnorms>bilateral_rows[other][2])
                    vals,pnorms = vals[keep],pnorms[keep]
                elif current is not None and current[0]==key:
                    vals, pnorms, old_fixed = current[1:]
                    shift = (fixed_signed[s]-old_fixed).change_ring(ZZ)
                    assert (shift*p.T==3*shift)
                    vals = vals+np.array(shift.row(0),dtype=np.int64)
                else:
                    if opts.source_by_residue:
                        vals,pnorms,n = p.source_residue_rows(vs[s],fixed_signed[s],p_limit,
                                                            sorted(set(opts.residue_filter)))
                    else:
                        vals,pnorms,n = p.source.integral_source_rows(
                            vs[s]-fixed_signed[s],fixed_signed[s],p_limit)
                    nodes += n
                    packed_keys[s] = (key,vals,pnorms,fixed_signed[s])
                if not len(vals):
                    continue
                F = (F0,F1)[s]
                width = int(np.max(np.abs(vals)))
                assert F.nrows()**2*width**2*int(max(map(abs,F.list())))<2**63
                full_q = ((vals@np.array(F.rows(),dtype=np.int64))*vals).sum(axis=1)
                keep = (5<=full_q)&(full_q<=11)
                if opts.residue_filter is not None:
                    scalar=np.array((p.alpha%29).column(0),dtype=np.int64)
                    keep &= permitted29[((vals%29)@scalar)%29]
                vals,pnorms = vals[keep],pnorms[keep]
                if opts.flat_order7 and len(vals):
                    shapes,largest = flat_filter[s]
                    assert 56**2*int(np.max(np.abs(vals)))**2*largest<2**63
                    for shape in shapes:
                        keep = ((vals@shape)*vals).sum(axis=1)<=32
                        vals,pnorms = vals[keep],pnorms[keep]
                if opts.joint_order5 and len(vals):
                    shifted=3*vals-np.array(fs[s].row(0),dtype=np.int64)
                    assert F.nrows()**2*int(np.max(np.abs(shifted)))**2*int(
                        np.max(np.abs(order5_grams[s])))<2**62
                    c=((shifted@order5_grams[s])*shifted).sum(axis=1)
                    assert np.all(c>=0)
                    if opts.joint_order5_complement:
                        keep=c+15*(bound-pnorms)>joint_room
                    else:
                        keep=c<=joint_room
                    joint_rejections[s]+=int(np.count_nonzero(~keep))
                    joint_budget=int(joint_room)-c[keep]
                    vals,pnorms=vals[keep],pnorms[keep]
                source_count += len(vals)
                if not len(vals):
                    continue
                map2 = np.array((phi[s]%2).rows(),dtype=np.int64)
                r2 = (vals%2)@map2%2
                mod = np.array((p.alpha%29).column(0),dtype=np.int64)
                r29 = ((vals%29)@mod)%29
                if opts.paired_target or opts.ordinary_paired:
                    a = 3*vals-np.array(fs[s].row(0),dtype=np.int64)
                    hform = signed_second[s]
                    width = int(np.max(np.abs(a)))
                    assert F.nrows()**2*width**2*max(abs(x) for x in F.list()+hform.list())<2**62
                    pv = ((a@np.array(F.rows(),dtype=np.int64))*a).sum(axis=1)
                    hv = ((a@np.array(hform.rows(),dtype=np.int64))*a).sum(axis=1)
                    assert np.all(pv%3==0) and np.all(hv%3==0)
                    ptarget = (6*q-2*m)-pv//3
                    second_min = (8 if opts.flat_order7_boundary else -8) if opts.ordinary_paired else opts.second
                    if opts.tetrahedral_boundary:
                        second_min = 8*(t//6)
                    htarget = (6*second_min-2*t)-hv//3
                for sign in (1,-1):
                    use = np.arange(len(vals)) if sign==1 else np.flatnonzero(r29)
                    if opts.flat_order7_boundary:
                        use=use[htarget[use]**2<=5*ptarget[use]**2]
                    if not len(use):
                        continue
                    spectral = (ptarget[use],htarget[use]) if pairs[other] is not None else None
                    joint = joint_budget[use] if opts.joint_order5 else None
                    flat = (vals[use],flat_forms[s],flat_norms[s],flat_counts) if opts.flat_order7 else None
                    balanced = (vals[use],balance_targets[other]) if opts.balanced_order29 else None
                    tetrahedral = (vals[use],tetra_plans[other]) if affine_minimum else None
                    hit = r.fast_targets(vs[other],fixed_signed[other],r2[use],
                                         sign*r29[use]%29,bound-pnorms[use],spectral,joint,flat,balanced,tetrahedral,
                                         exact_second=opts.tetrahedral_boundary)
                    for index,right in hit:
                        k = use[index]
                        v = matrix(ZZ,[vals[k].tolist()])
                        target_count += len(right)
                        for y2,pz in right:
                            w = (y2+fixed_signed[other]).change_ring(ZZ)
                            assert tuple((w%2).row(0))==tuple(r2[k])
                            assert (w*r.alpha)[0,0]%29 == sign*r29[k]%29
                            x = (v*p.W+w*r.W)*N/2
                            if (x*hh).denominator()!=1:
                                x *= Jpublic
                            assert (x*hh).denominator()==1
                            norm = (x*GRAM*x.transpose())[0,0]
                            if weighted:
                                bx = (x*S*GRAM*x.transpose())[0,0]
                                assert pnorms[k]+pz==5*(6*norm-2*m)-direction*(6*bx-2*t)
                                if norm>q:
                                    continue
                            else:
                                assert 6*norm==pnorms[k]+pz+2*m
                            save_short_witness(x,norm)
                            print('Found vector in L112.15:',x.list(),flush=True)
                            raise RuntimeError('A short vector was found')
                    nodes += r.target_nodes
                continue
            if previous is not None and previous[0]==key and previous[1]==s:
                left = previous[2]
            else:
                left,n = p.source.search(vs[s]-fixed_signed[s],p_limit)
                nodes += n
                previous = (key,s,left)
            source_count += len(left)
            if opts.fast and left:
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
                        if weighted:
                            bx = (x*S*GRAM*x.transpose())[0,0]
                            assert py+pz == 5*(6*qx-2*m)-direction*(6*bx-2*t)
                            if qx>q:
                                continue
                        else:
                            assert qx==(py+pz+2*m)/6
                        save_short_witness(x,qx)
                        print('Found vector in L112.15:',x.list(),flush=True)
                        raise RuntimeError('A short vector was found')
                nodes += r.target_nodes
                continue
            for y,py in left:
                v = (y+fixed_signed[s]).change_ring(ZZ)
                if py==0:
                    assert y==0
                desired2 = (v*phi[s])%2
                scalar = (v*p.alpha)[0,0]%29
                for desired29 in sorted({scalar,(-scalar)%29}):
                    y0 = r.target_move(vs[other],desired2,desired29,fixed_signed[other])
                    if y0 is None:
                        continue
                    right,n = r.target.search(y0,bound-py)
                    nodes += n
                    target_count += len(right)
                    for y2,pz in right:
                        w = (y2+fixed_signed[other]).change_ring(ZZ)
                        assert w%2==desired2 and (w*r.alpha)[0,0]%29==desired29
                        x = (v*p.W+w*r.W)*N/2
                        if x==0:
                            continue
                        if (x*hh).denominator()!=1:
                            x = x*Jpublic
                        assert (x*hh).denominator()==1
                        norm = (x*GRAM*x.transpose())[0,0]
                        assert norm == (py+pz+2*m)/6
                        save_short_witness(x,norm)
                        print('Found vector in L112.15:',x.list(),flush=True)
                        raise RuntimeError('A short vector was found')
        if affine_minimum:
            for group in tetra_plans:
                for plan in group:
                    tetra_counts.update(plan.counts)
                    plan.close()
        if (i-lo+1)%opts.progress_every==0 or i+1==hi:
            print(f'{i+1}/{hi} no match; source {source_count}, target {target_count}, '
                  f'nodes {nodes}, elapsed {monotonic()-clock:.2f}s',flush=True)
    if opts.order5_bound:
        print('Order-five lower bounds, rejected and tried per target:',
              [(p.order5.rejected,p.order5.total) for p in part],flush=True)
    if opts.exact_order5_bound:
        print('Exact order-five lower bounds, rejected and tried per target:',
              [(p.exact_order5.rejected,p.exact_order5.total) for p in part],flush=True)
        print('Projected closest searches, nodes and cache hits:',
              [[(b.queries,b.nodes,b.cached) for b in p.exact_order5.blocks] for p in part],
              flush=True)
    if opts.split_order5_target:
        print('Split order-five target queries, rejected by minima, shell nodes and pair comparisons:',
              [(p.exact_order5.total,p.exact_order5.rejected,
                p.exact_order5.match_nodes,p.exact_order5.match_products)
               for p in part],flush=True)
    if opts.dual_frame_bound:
        print('Dual-frame lower bounds, rejected, tried, and max bound per target:',
              [(p.dual_frame.rejected,p.dual_frame.total,p.dual_frame.maximum)
               for p in part],flush=True)
    if opts.bilateral_band:
        print('Bilateral radius and examined entries:',opts.bilateral_band,bilateral_counts,
              flush=True)
    if opts.joint_order5:
        print('Joint budget rejections at the source:',joint_rejections,
              'at the target:',[(p.joint_order5.joint_rejected,p.joint_order5.joint_total)
                                 for p in part],flush=True)
        print(f'Joint interval [{lo},{hi}) excluded for order-three/order-five score {score_filter}.',
              flush=True)
        return
    if weighted:
        print('Selected fixed orbits',selected,'source vectors',source_count,
              'weighted leaves',target_count,'nodes',nodes,'seconds',round(monotonic()-clock,2),flush=True)
        print(f'Weighted interval [{lo},{hi}) excluded for the stated second-form filters.',flush=True)
    elif opts.flat_order7:
        print('Order-seven exact affine disposition counts:',dict(flat_counts),flush=True)
        label='Boundary flat' if opts.flat_order7_boundary else 'Flat'
        print(f'{label} order-seven fixed order-three interval [{lo},{hi}) fully excluded.',flush=True)
    elif opts.balanced_order29:
        print('Order-29 balance exact affine disposition counts:',[dict(s.counts) for s in balance_targets],flush=True)
        print(f'Balanced order-29 fixed order-three interval [{lo},{hi}) fully excluded.',flush=True)
    elif opts.tetrahedral_minimum:
        print('Tetrahedral exact affine disposition counts:',dict(tetra_counts),flush=True)
        shape='Tetrahedral paired boundary' if opts.tetrahedral_boundary else 'Tetrahedral low-profile'
        print(f'{shape} fixed order-three interval [{lo},{hi}) fully excluded.',flush=True)
    elif opts.icosahedral_minimum:
        print('Icosahedral exact affine disposition counts:',dict(tetra_counts),flush=True)
        print(f'Icosahedral marked fixed order-three interval [{lo},{hi}) fully excluded.',flush=True)
    elif opts.residue_filter is not None:
        print(f'Residue-filtered fixed projection interval [{lo},{hi}) fully excluded.',flush=True)
    else:
        print('Requested fixed projection interval fully excluded.',flush=True)

if __name__=='__main__':
    main()
