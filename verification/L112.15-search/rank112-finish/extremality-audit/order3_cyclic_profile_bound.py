"""Certify residue-normalized projection bounds for the fixed L112.15 action."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from sage.all import RealIntervalField, load


ROOT=Path('involutive-neighbors')


def product_unit(k):
    return {-2:(Q(3,2),Q(-1,2)), -1:(Q(-1,2),Q(1,2)),
            0:(Q(1),Q(0)), 1:(Q(1,2),Q(1,2)), 2:(Q(3,2),Q(1,2))}[k]


def best_norm(b,t):
    return {-1:(24-b)//2,0:8,1:(24+b)//2}[t]


def local_profiles(b):
    result=[]
    for f,g in product(range(-4,5),range(-17,18)):
        if (f-g)%2:
            continue
        # (8-f) + (b-g)/sqrt(5) and (8+f) + (b+g)/sqrt(5)
        # must both obey their corresponding two real positivity inequalities.
        if any((b+s*g)**2>5*(8+s*f)**2 for s in (1,-1)):
            continue
        valid=True
        for i,j in product((-1,0,1),repeat=2):
            a,c=product_unit(i+j)
            if best_norm(b,i)+best_norm(b,j)-2*abs(a*f+c*g)<8:
                valid=False
                break
        if valid:
            result.append((f,g))
    return result


def distance(r):
    r%=29
    return min(r,29-r)-1


def rational_fourier(b):
    field=RealIntervalField(100)
    den=2**24
    inv=1/field(5).sqrt()
    def centre(interval):
        n=int((interval.center()*den).round())
        v=Q(n,den)
        assert (interval*den-n).lower()>=-1 and (interval*den-n).upper()<=1
        return v
    inverse_sqrt=centre(inv)
    rows=[]
    for r,s in product(range(1,15),(-1,1)):
        values=[2*(2*field.pi()*r*k/29).cos() for k in range(1,15)]
        first=[-centre(x) for x in values]
        second=[-s*centre(x*inv) for x in values]
        rhs=8+s*b*inverse_sqrt+Q(14*(4+17)+abs(b),den)
        rows.append((first+second,rhs))
    return rows


def cyclic_inequalities(b):
    rows=[]
    seen=set()
    for j in range(1,29):
        for k in range(j+1,29):
            indices=[distance(x) for x in (j,k,k-j)]
            for s,t in product((-1,1),repeat=2):
                for levels in ((0,0,0),(-1,0,0),(1,0,0)):
                    row=[Q(0)]*28
                    i0,i1,i2=levels
                    for index,sign,unit in zip(indices,(s,t,s*t),(i0+i1,i0+i2,i1+i2)):
                        a,c=product_unit(unit)
                        row[index]-=2*sign*a
                        row[index+14]-=2*sign*c
                    rhs=sum(best_norm(b,i) for i in levels)-8
                    key=tuple(row)+(rhs,)
                    if key not in seen:
                        rows.append((row,Q(rhs)))
                        seen.add(key)
    return rows


def rational(value):
    return Q(float(value)).limit_denominator(2**20)


def recover_forms():
    stored=load(str(ROOT/'order3-borel-trace-forms.sobj'))
    out={}
    for r,j,raw in stored:
        val=[Q(int(c.numerator()),int(c.denominator())) for c in raw]
        out[r,j]=((val[0],val[14]),[2*x for x in val[1:14]]+[Q(0)]
                  +[2*x for x in val[15:28]]+[Q(0)])
    return out


def optimize(b,forms,groups,conditions,return_relaxation=False,threshold=232):
    allowed=local_profiles(b)
    assert allowed
    options=len(allowed)
    size=14*options+1
    eq=np.zeros((16,size))
    f=np.array([a for a,_ in allowed])
    g=np.array([a for _,a in allowed])
    for k in range(14):
        sl=slice(k*options,(k+1)*options)
        eq[k,sl]=1
        eq[14,sl]=f
        eq[15,sl]=g
    eq_rhs=np.r_[np.ones(14),-4,-b/2]
    objective=np.zeros(size)
    objective[-1]=-1
    def expanded(rows):
        result=[]
        for coeff in rows:
            vec=np.asarray(list(map(float,coeff)))
            result.append(np.r_[(vec[:14,None]*f+vec[14:,None]*g).reshape(-1),0])
        return np.asarray(result)
    condition_rows=expanded([v for v,_ in conditions])
    conditions_rhs=np.asarray([float(q) for _,q in conditions])
    best=None
    for group in groups:
        selected=[forms[p] for p in group]
        constants=[c[0]*8+c[1]*b for c,_ in selected]
        inequality=expanded([[-v for v in coeff] for _,coeff in selected])
        inequality[:,-1]=1
        result=linprog(objective,A_eq=csr_matrix(eq),b_eq=eq_rhs,
                       A_ub=csr_matrix(np.vstack((inequality,condition_rows))),
                       b_ub=np.r_[[float(v) for v in constants],conditions_rhs],
                       bounds=[(0,None)]*(size-1)+[(None,None)],method='highs')
        if not result.success:
            print('Numerical solver status',b,group,result.status,flush=True)
            continue
        weights=[max(Q(0),rational(-v)) for v in result.ineqlin.marginals]
        balance=sum(weights[:len(group)])
        assert balance>0
        weights=[w/balance for w in weights]
        alpha,beta=map(lambda x:rational(-x),result.eqlin.marginals[-2:])
        bound=sum(w*c for w,c in zip(weights,constants))-4*alpha-b*beta/2
        coeff=[sum(weights[i]*row[1][k] for i,row in enumerate(selected)) for k in range(28)]
        for w,(row,rhs) in zip(weights[len(group):],conditions):
            if w:
                bound+=w*rhs
                coeff=[a-w*v for a,v in zip(coeff,row)]
        for k in range(14):
            bound+=max((coeff[k]-alpha)*a+(coeff[k+14]-beta)*z for a,z in allowed)
        descriptor={'b':b,'group':group,'bound':str(bound),'alpha':str(alpha),'beta':str(beta),
                    'group_weights':[str(w) for w in weights[:len(group)]],
                    'condition_weights':[(i,str(w)) for i,w in enumerate(weights[len(group):]) if w]}
        if best is None or bound<best[0]:
            best=(bound,group,descriptor)
        if bound<threshold:
            print('Exact cyclic profile cover',b,group,'upper sum',bound,float(bound),flush=True)
            return descriptor
    if best is not None:
        print('Best exact upper sum tested',b,best[1],float(best[0]),flush=True)
        if return_relaxation:
            return best[2]
    return None


def main(three):
    forms=recover_forms()
    if three:
        groups=[((0,0),(0,2),(1,5)),((0,0),(0,2),(0,4)),((1,0),(1,2),(1,4)),
                ((1,0),(1,2),(0,5)),((0,0),(0,2),(1,6)),((0,0),(1,5),(1,6))]
    else:
        groups=[((0,0),(0,2)),((1,0),(1,2))]
        groups.extend(((r,0),(r,j)) for r in (0,1) for j in range(1,7)
                      if ((r,0),(r,j)) not in groups)
        groups.extend(((0,0),(1,j)) for j in range(7))
    certificates=[]
    for b in (-4,0,4,8):
        conditions=rational_fourier(b)+cyclic_inequalities(b)
        print('Second form',b,'allowed cyclic pair types',len(local_profiles(b)),
              'rational inequalities',len(conditions),flush=True)
        certificate=optimize(b,forms,groups,conditions)
        if certificate is not None:
            certificates.append(certificate)
    label='three' if three else 'two'
    (ROOT/f'order3-cyclic-profile-{label}-certificates.json').write_text(json.dumps(certificates,indent=2)+'\n')
    print('Recorded exact',label,'orbit covers:',[v['b'] for v in certificates],flush=True)


if __name__=='__main__':
    flags=ArgumentParser()
    flags.add_argument('--three',action='store_true')
    main(flags.parse_args().three)
