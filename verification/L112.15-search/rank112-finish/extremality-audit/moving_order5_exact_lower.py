"""Exact projected lower bounds in the three fixed order-five blocks of L112.15."""
from atexit import register
from hashlib import sha256
from pathlib import Path
import os
import subprocess

import numpy as np
from sage.all import GF, QQ, ZZ, identity_matrix, load, matrix

from involutive_neighbor_check import reduce
from involutive_order3_fibers import left_coordinates
from lib.enumerate import c_compiler
from lib.exact import ldl_exact


HERE=Path(__file__).resolve().parent
DRIVER=r'''
static long long limit;
static int list_mode;
static unsigned long long found;
static int visit_projected(int k, double lk) {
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
    if (q >= 1 && q <= limit) {
        if (list_mode) {
            found++;
            printf("%lld",(long long)(q-1));
            for (int i=0; i<n-1; i++) printf(" %lld",y[i]);
            printf("\n");
        } else if (q < projected_best) projected_best = (long long)q;
    }
    return 0;
}
int main(void) {
    if (scanf("%d%d",&n,&list_mode)!=2 || (n!=5 && n!=9 && n!=13 && n!=17 && n!=21 && n!=25) || (list_mode!=0 && list_mode!=1))
        die("projected dimension or mode");
    read_mat(stdin,G,n-1,n-1);
    rr[n-1] = 1;
    for (int i=0; i<n-1; i++)
        if (scanf("%la",&rr[i])!=1 || !(0<rr[i] && rr[i]<=4096)) die("projected diagonal");
    for (int i=0; i<n-1; i++)
        for (int j=i+1; j<n-1; j++)
            if (scanf("%la",&mu[j][i])!=1 || !(fabs(mu[j][i])<=64)) die("projected coefficient");
    int parsed;
    while ((parsed=scanf("%lld",&limit))==1) {
        if (limit<1 || limit>65537) die("projected bound");
        for (int i=0; i<n; i++) {
            if (scanf("%lld",&G[n-1][i])!=1) die("projected last Gram row");
            G[i][n-1]=G[n-1][i];
        }
        for (int i=0; i<n-1; i++)
            if (scanf("%la",&mu[n-1][i])!=1 || !(fabs(mu[n-1][i])<=64)) die("projected last coefficient");
        projected_best=limit+1;
        nodes=0;
        found=0;
        run_enum((double)limit+0.5,0,visit_projected);
        if (list_mode) printf("done %llu %llu\n",found,(unsigned long long)nodes);
        else printf("%lld %llu\n",projected_best-1,(unsigned long long)nodes);
        if (fflush(stdout)!=0) die("projected output");
    }
    if (parsed!=EOF || ferror(stdin)) die("projected input");
    return 0;
}
'''


def executable():
    base=(HERE.parent.parent/'wb2-enumerator/certificates/Wb2/enum-v2/enum.c').read_text()
    marker='static void run_enum(double bound, int symm, visit_fn visit) {'
    leaf='                visit(0, lk);\n'
    assert base.count(marker)==base.count(leaf)==1
    base=base.replace(marker,'static long long projected_best;\n'+marker)
    base=base.replace(leaf, leaf+'                if (projected_best>0 && (double)projected_best+0.5<bound)\n'
                      '                    bound=(double)projected_best+0.5;\n')
    source='#define main installed_enumerator_main\n'+base+'\n#undef main\n'+DRIVER
    key=sha256(source.encode()).hexdigest()[:16]
    out=HERE/'build-orbit'/f'projected-closest-{key}'
    if not out.exists():
        inp=out.with_suffix(f'.{os.getpid()}.c')
        exe=out.with_suffix(f'.{os.getpid()}.tmp')
        inp.write_text(source)
        subprocess.run([c_compiler(),'-O3','-std=gnu11','-fno-fast-math','-ffp-contract=off',
                        '-o',str(exe),str(inp),'-lm'],check=True)
        inp.replace(out.with_suffix('.c'))
        exe.replace(out)
    return out


class Block:
    def __init__(self,exe,projection,metric,transport,phase=3,projection_scale=5,
                 congruence_modulus=None,limit=None):
        scaled=(projection_scale*projection).change_ring(ZZ)
        raw=scaled.hermite_form(include_zero_rows=False)
        change,D=reduce((raw*metric*raw.transpose()/projection_scale).change_ring(ZZ),min(16,raw.nrows()))
        B=change*raw
        assert phase in (3,5)
        self.denominator=2*phase if congruence_modulus is None else congruence_modulus
        self.limit=(640 if phase==3 else 2048) if limit is None else limit
        assert 0<self.limit<=65536
        self.gram=self.denominator**2*D
        self.projected_basis=(B*transport.inverse()).change_ring(ZZ)
        op=left_coordinates(B)(scaled).change_ring(ZZ)
        assert op*B==scaled
        self.mapping=np.asarray((transport*op%self.denominator).rows(),dtype=np.int64)
        n=D.nrows()
        assert n in (4,8,12,16,20,24)
        assert self.limit*max(self.gram.inverse().diagonal())<=QQ(127)**2/4
        d,u=ldl_exact(self.gram.rows())
        assert all(0<r<=4096 for r in d)
        assert max(abs(x) for row in u for x in row)<=64
        assert max(sum(abs(x) for x in row)/2 for row in u)<=64
        self.diag=d
        self.upper=matrix(QQ,u)
        self.g=np.asarray(self.gram.rows(),dtype=np.int64)
        self.dyadic=np.asarray([[round(a*2**40) for a in row] for row in u],dtype=np.int64)
        half=self.denominator//2
        assert n*half*int(np.abs(self.dyadic).max())<2**63
        assert n*n*half**2*int(np.abs(self.g).max())<2**63
        # The affine column uses centred fractions with denominator 2*phase.
        assert QQ(n)/2**42+QQ(1)/2**39<QQ(1)/2**35
        # Rounded-centre propagation uses at most 25 summands, each of
        # square-root magnitude at most sqrt(4096*(limit+1)).
        from math import isqrt
        largest=isqrt(4096*(self.limit+1))+1
        assert (n+1)*(2*largest*QQ(1)/2**22+4096*QQ(1)/2**44+QQ(1)/2**30)<QQ(1)/2
        self.exe=exe
        self.dimension=n
        self.prefix=[*[' '.join(map(str,row)) for row in self.gram.rows()],
               *[float(x).hex() for x in d],
               *[float(u[i][j]).hex() for i in range(n) for j in range(i+1,n)]]
        self.worker=self.open(0)
        self.listing=None
        self.cache={}
        self.shell_cache={}
        self.shell_cache_bytes=0
        self.keys=(self.denominator**np.arange(n,dtype=np.int64)
                   if self.denominator**n<2**63 else None)
        self.nodes=0
        self.queries=0
        self.cached=0

    def open(self,mode):
        worker=subprocess.Popen([str(self.exe)],text=True,stdin=subprocess.PIPE,stdout=subprocess.PIPE)
        worker.stdin.write('\n'.join([f'{self.dimension+1} {mode}',*self.prefix])+'\n')
        register(self.close,worker)
        return worker

    @staticmethod
    def close(worker):
        worker.stdin.close()
        if worker.wait()!=0:
            raise RuntimeError('Projected closest-point visitor failed')

    def input(self,digit,cap):
        den=self.denominator
        col=digit@self.g
        p=(digit*col).sum(axis=1)
        assert np.all(col%den==0) and np.all(p%den**2==0)
        last=(digit@self.dyadic.T)/(den*2**40)
        lines=[]
        for b,c,q,v in zip(cap,col//den,p//den**2+1,last):
            lines.extend((str(int(b)+1),' '.join(map(str,[*c,q])),
                          ' '.join(float(x).hex() for x in v)))
        return '\n'.join(lines)+'\n'

    def raw(self, digit, cap):
        self.worker.stdin.write(self.input(digit,cap))
        self.worker.stdin.flush()
        out=[]
        for bound in cap:
            row=self.worker.stdout.readline()
            if not row:
                raise RuntimeError('Projected closest-point visitor stopped')
            result,nodes=map(int,row.split())
            assert 0<=result<=bound+1 and nodes>0
            self.nodes+=nodes
            self.queries+=1
            out.append(result)
        return out

    def lower(self,delta,cap):
        den=self.denominator
        centres=(delta%den)@self.mapping%den
        keys=(list(map(int,centres@self.keys)) if self.keys is not None
              else [r.tobytes() for r in centres.astype(np.int8)])
        digits=(centres+den//2)%den-den//2
        values=np.empty(len(cap),dtype=np.int64)
        pending={}
        for k,(key,bound) in enumerate(zip(keys,cap)):
            stored=self.cache.get(key)
            if stored is not None and (stored[1] or stored[0]>bound):
                values[k]=stored[0]
                self.cached+=1
            else:
                pending.setdefault(key,[]).append(k)
        indices=[max(group,key=lambda k: cap[k]) for group in pending.values()]
        for lo in range(0,len(indices),32):
            jobs=np.asarray(indices[lo:lo+32],dtype=np.int64)
            results=self.raw(digits[jobs],cap[jobs])
            for k,result in zip(jobs,results):
                key=keys[k]
                values[pending[key]]=result
                if len(self.cache)<2**20:
                    self.cache[key]=(result,result<=cap[k])
        return values

    def shell(self,delta,cap):
        den=self.denominator
        digit=((delta%den)@self.mapping+den//2)%den-den//2
        key=int((digit%den)@self.keys) if self.keys is not None else (digit%den).astype(np.int8).tobytes()
        record=self.shell_cache.get(key)
        if record is not None and record[0]>=cap:
            _,byte_count,coefficients,energies=record
            keep=energies<=cap
            return coefficients[keep],energies[keep],0
        radius=min(self.limit,(cap+den-1)//den*den)
        coefficients,energies,nodes=self.shell_center(digit,radius)
        byte_count=coefficients.nbytes+energies.nbytes
        previous=record[1] if record is not None else 0
        if byte_count<=65536 and self.shell_cache_bytes-previous+byte_count<=32*2**20:
            self.shell_cache[key]=(radius,byte_count,coefficients,energies)
            self.shell_cache_bytes+=byte_count-previous
        keep=energies<=cap
        return coefficients[keep],energies[keep],nodes

    def shell_center(self,digit,cap):
        if self.listing is None:
            self.listing=self.open(1)
        self.listing.stdin.write(self.input(digit.reshape(1,-1),[cap]))
        self.listing.stdin.flush()
        rows=[]
        while True:
            line=self.listing.stdout.readline()
            if not line:
                raise RuntimeError('Projected shell visitor stopped')
            if line.startswith('done '):
                _,count,nodes=line.split()
                assert int(count)==len(rows)
                break
            rows.append(line)
        raw=np.fromstring(' '.join(rows),sep=' ',dtype=np.int64).reshape(-1,self.dimension+1)
        coefficients=digit+self.denominator*raw[:,1:]
        norm=raw[:,0]
        assert np.all((0<=norm)&(norm<=cap))
        assert np.array_equal(((coefficients@self.g)*coefficients).sum(axis=1),self.denominator**2*norm)
        return coefficients,norm,int(nodes)


class ExactMovingFiveLowerBound:
    def __init__(self,representative,side,part,phase=3):
        cache=HERE/'involutive-neighbors/order35.sobj'
        if phase==3:
            orig,_,_,projections=load(str(cache))[representative][side]
            _,_,old_signs,_=load(str(cache.with_name('neighbor-0.sobj')))
            physical=orig*old_signs[side][1]
            old=left_coordinates(part.W)(physical).change_ring(ZZ)
            assert old*part.W==physical
        else:
            assert phase==5
            old,_,records=load(str(cache.with_name('order5-moving-split.sobj')))[representative][side]
            projections=[r[0] for r in records]
        change=left_coordinates(old)(part.K).change_ring(ZZ)
        assert change*old==part.K and abs(change.det())==1
        M=old*part.F*old.transpose()
        assert sum(projections)==identity_matrix(ZZ,old.nrows())
        assert all(P*P==P and P*M==M*P.transpose() for P in projections)
        assert all((P*Q).is_zero() for P in projections for Q in projections if P!=Q)
        exe=executable()
        self.phase=phase
        self.scale=5*phase
        self.blocks=[Block(exe,P,M,change,phase) for P in projections]
        self.total=0
        self.rejected=0
        self.part=part
        self.alpha=np.asarray((part.K*part.alpha%29).column(0),dtype=np.int64)
        self.match_queries=0
        self.match_nodes=0
        self.match_products=0
        self.bases=[np.asarray(b.projected_basis.rows(),dtype=np.int64) for b in self.blocks]
        if self.phase == 3:
            field=GF(5)
            images=[b.projected_basis.change_ring(field).row_space() for b in self.blocks]
            span=sum(images[1:],images[0])
            self.glue_columns=list(span.basis_matrix().pivots())
            self.glue_powers=5**np.arange(len(self.glue_columns),dtype=np.int64)
            self.glue_quotients=[]
            for image in images:
                basis=image.basis_matrix()[:,self.glue_columns]
                map_to_quotient=basis.right_kernel().basis_matrix().transpose()
                assert basis.rank()==image.dimension() and (basis*map_to_quotient).is_zero()
                assert map_to_quotient.rank()==len(self.glue_columns)-image.dimension()
                powers=5**np.arange(map_to_quotient.ncols(),dtype=np.int64)
                self.glue_quotients.append((np.asarray(map_to_quotient.change_ring(ZZ).rows(),
                                                       dtype=np.int64),powers))
            assert 5**len(self.glue_columns)*29*(self.blocks[0].limit+1)<2**63

    def minima(self,delta,budget):
        room=self.scale*np.asarray(budget,dtype=np.int64)
        assert np.all((0<=room)&(room<=self.blocks[0].limit))
        allowed=np.ones(len(room),dtype=bool)
        distances=np.zeros((len(room),len(self.blocks)),dtype=np.int64)
        for j,block in enumerate(self.blocks):
            idx=np.flatnonzero(allowed)
            if not len(idx):
                break
            distances[idx,j]=block.lower(delta[idx],room[idx])
            room[idx]-=distances[idx,j]
            allowed[idx]=room[idx]>=0
        self.total+=len(allowed)
        self.rejected+=int(np.count_nonzero(~allowed))
        return allowed,distances

    def keep(self,delta,budget):
        return self.minima(delta,budget)[0]

    def recover(self,numerator,d,budget):
        change=numerator-5*d
        assert np.all(change%(2*self.scale)==0) and int((change%29)@self.alpha)%29==0
        y=matrix(ZZ,[numerator.tolist()])*self.part.K/self.scale
        assert (self.phase*y*self.part.F*y.transpose())[0,0]==budget
        return y

    def match_three(self,tables,d,budget,goal,wanted29):
        """First match modulo the residue image of the third projection."""
        (num1,q1,r1,s1,_),(num2,q2,r2,s2,_),(num3,q3,r3,s3,j3)=tables
        quotient,powers=self.glue_quotients[j3]
        wanted=((-r1.astype(np.int64)@quotient)%5)@powers
        offered=((r2.astype(np.int64)@quotient)%5)@powers
        order=np.argsort(offered,kind='stable')
        keys=offered[order]
        low=np.searchsorted(keys,wanted,side='left')
        high=np.searchsorted(keys,wanted,side='right')
        norm_radix=self.blocks[0].limit+1
        codes=((r3@self.glue_powers)*29+s3)*norm_radix+q3
        table={}
        for j,key in enumerate(codes.tolist()):
            table.setdefault(key,j)
        minimum=int(q3.min())
        for i in np.flatnonzero(high>low):
            candidates=order[low[i]:high[i]]
            required=goal-q1[i]-q2[candidates]
            keep=required>=minimum
            candidates= candidates[keep]
            required=required[keep]
            self.match_products+=len(candidates)
            residue5=(10-r1[i]-r2[candidates])%5
            residue29=(wanted29-s1[i]-s2[candidates])%29
            codes=((residue5@self.glue_powers)*29+residue29)*norm_radix+required
            for j,key in zip(candidates,codes.tolist()):
                k=table.get(key)
                if k is not None:
                    return self.recover(num1[i]+num2[j]+num3[k],d,budget)
        return None

    def match(self,delta,budget,distances=None):
        """Search exactly the marked target class; block norms add in the scale fifteen."""
        goal=self.scale*int(budget)
        d=np.asarray(delta,dtype=np.int64)
        self.match_queries+=1
        if distances is None:
            allowed,near=self.minima(d.reshape(1,-1),[budget])
            if not allowed[0]:
                return None
            distances=near[0]
        remaining=goal-int(sum(distances))
        assert remaining>=0
        tables=[]
        glue_modulus=5 if self.phase==3 else 25
        desired_glue=(5*d%glue_modulus).astype(np.int64)
        for index,(block,B,qmin) in enumerate(zip(self.blocks,self.bases,distances)):
            coeff,energy,nodes=block.shell(d,qmin+remaining)
            self.match_nodes+=nodes
            assert len(energy)>0
            assert block.dimension*int(np.abs(coeff).max())*int(np.abs(B).max())<2**60
            num=coeff@B
            mod5=(num%glue_modulus).astype(np.uint8)
            mod29=(num%29)@self.alpha%29
            if self.phase==3:
                mod5=mod5[:,self.glue_columns]
            tables.append((num,energy,mod5,mod29,index))
        tables.sort(key=lambda r: len(r[1]))
        wanted29=int((5*(d%29)@self.alpha)%29)
        if self.phase==3:
            assert not np.any(desired_glue)
            return self.match_three(tables,d,budget,goal,wanted29)
        num3,q3,r3,s3,_=tables[-1]
        table={}
        for j,(p,r,s) in enumerate(zip(q3,r3,s3)):
            table.setdefault((int(p),r.tobytes(),int(s)),j)
        assert len(tables)==2
        num1,q1,r1,s1,_=tables[0]
        self.match_products+=len(q1)
        required=(desired_glue-r1)%glue_modulus
        for i,(p,glue5,glue29) in enumerate(zip(goal-q1,required.astype(np.uint8),(wanted29-s1)%29)):
            found=table.get((int(p),glue5.tobytes(),int(glue29)))
            if found is not None:
                return self.recover(num1[i]+num3[found],d,budget)
        return None
