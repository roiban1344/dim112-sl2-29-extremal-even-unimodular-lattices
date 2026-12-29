"""Compare short signed shells using 29^3 exact buckets and dense integer products."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from math import isqrt
from os import getpid
from pathlib import Path
from time import monotonic

import numpy as np
from sage.all import GF, ZZ, load, matrix
from scipy.linalg import eigh

from order29_odd_center_select import accepted
from order29_same_sign_join import Join
from order29_tag_tree import TaggedTree, TriangleJoin
from involutive_order3_fibers import save_short_witness
from signed_eight_four_six_match import checksum
from signed_orbit_keys import compile_parity_masks, compile_scatter
from signed_seven_inventory_phase import sources


ROOT = Path('involutive-neighbors')
TAGS = 29**3
POWERS = np.array([1,29,29**2],dtype=np.int64)


def odd_sources(rows,side,torus,cover):
    path = ROOT/f'order29-odd-center-syndrome-{side}.sobj'
    binary = load(str(path))
    allowed,_ = accepted(cover,binary,torus.change_ring(GF(2)))
    L = np.asarray(binary.change_ring(ZZ).rows(),dtype=np.int64)
    active = np.zeros(1 << 14,dtype=bool)
    active[list(allowed)] = True
    result = []
    for lo in range(0,len(rows),65536):
        current = rows[lo:lo+65536].astype(np.int64)
        masks = ((current%2)@L%2)@(1 << np.arange(14,dtype=np.int64))
        result.append(np.flatnonzero(active[masks]).astype(np.int64)+lo)
    print('Odd-center permitted source orbits',sum(map(len,result)),'of',len(rows),
          'cover SHA-256',checksum(cover),'syndrome SHA-256',checksum(path),flush=True)
    return np.concatenate(result)


class SignedShell:
    def __init__(self,rows,torus,selector=None):
        self.rows,self.selected = rows,selector
        self.size = len(rows) if selector is None else len(selector)
        self.rotations = [np.asarray((torus**j).rows(),dtype=np.int64) for j in range(14)]
        self.bound = max(int(rows.max()),-int(rows.min()),1)
        self.rotated_bound = self.bound*max(int(np.abs(R).sum(axis=0).max()) for R in self.rotations)
        assert 14*self.size < 2**32

    def unrotated(self,indices):
        return self.rows[indices if self.selected is None else self.selected[indices]]

    def set_parity(self,triangles):
        columns = triangles.columns
        primitive = compile_parity_masks(columns)
        result = np.empty(self.size,dtype=np.uint16)
        for lo in range(0,self.size,65536):
            hi = min(lo+65536,self.size)
            result[lo:hi] = primitive(self.unrotated(slice(lo,hi)))
        powers = np.arange(1 << 14,dtype=np.uint16)
        chart = np.zeros((14,1 << 14),dtype=np.uint16)
        members = [tuple(c) for c in columns.T]
        assert len(set(members)) == 14
        for k,R in enumerate(self.rotations):
            induced = ((R%2)@columns%2).T
            perm = [members.index(tuple(c)) for c in induced]
            assert len(set(perm)) == 14
            for j,p in enumerate(perm):
                chart[k] |= ((powers>>p)&1)<<j
            control = np.arange(min(self.size,37),dtype=np.int64)
            actual = self.unrotated(control).astype(np.int64)@R
            assert np.array_equal(primitive(actual),chart[k,result[control]])
        assert np.array_equal(chart[0],powers)
        self.parity = result
        self.parity_chart = chart
        self.parity_active = triangles.offsets[1:] > triangles.offsets[:-1]

    def index(self,columns,cache,source_hash,row_scope=None):
        field = GF(29)
        original = matrix(field,columns.tolist())
        basis = original.transpose().echelon_form().transpose()
        chart = basis.solve_right(original)
        assert basis*chart == original and chart.rank() == 3
        columns = np.asarray(basis.change_ring(ZZ).rows(),dtype=np.int64)
        raw_tags = np.arange(TAGS,dtype=np.int64)
        digits = (raw_tags[:,None]//POWERS)%29
        self.translate = (digits@np.asarray(chart.inverse().change_ring(ZZ).rows(),dtype=np.int64)%29)@POWERS
        signature = sha256(columns.tobytes()).hexdigest()
        meta = {'source_sha256':source_hash,'rows':self.size,
                'row_scope':row_scope,'tag_matrix_sha256':signature,
                'torus_sha256':sha256(np.asarray(self.rotations,dtype=np.int64).tobytes()).hexdigest(),
                'selector_sha256':sha256(self.selected.tobytes()).hexdigest()
                if self.selected is not None else None}
        if cache is not None:
            assert self.selected is None
            marker = sha256(str(row_scope).encode()).hexdigest()[:12]
            cache = cache/f'{source_hash[:16]}-{signature[:16]}-{marker}'
            cache.parent.mkdir(parents=True,exist_ok=True)
            manifest = cache.with_name(cache.name+'.json')
            data = cache.with_name(cache.name+'.npy')
            breaks = cache.with_name(cache.name+'.offsets.npy')
            if manifest.exists():
                saved = json.loads(manifest.read_text())
                assert all(saved[k] == v for k,v in meta.items())
                assert checksum(data) == saved['references_sha256']
                assert checksum(breaks) == saved['offsets_sha256']
                self.references = np.load(data,mmap_mode='r')
                self.offset = np.load(breaks)
                assert self.offset.shape == (TAGS+1,) and self.offset[0] == 0
                assert self.references.shape == (14*self.size,) and self.offset[-1] == 14*self.size
                assert np.all(self.offset[1:] >= self.offset[:-1])
                print('Loaded verified tagged index',cache,len(self.references),flush=True)
                return
        labels = np.empty((14,self.size),dtype=np.uint16)
        counts = np.zeros(TAGS,dtype=np.uint64)
        for phase,R in enumerate(self.rotations):
            transform = ((R%29)@columns%29).astype(float)
            assert 56*self.bound*28 < 2**53
            for start in range(0,self.size,65536):
                stop = min(start+65536,self.size)
                raw = self.unrotated(slice(start,stop)).astype(float)
                value = (raw@transform).astype(np.int64)
                keys = ((value%29)@POWERS).astype(np.uint16)
                labels[phase,start:stop] = keys
                counts += np.bincount(keys,minlength=TAGS).astype(np.uint64)
        self.offset = np.r_[np.uint64(0),np.cumsum(counts)]
        assert int(self.offset[-1]) == 14*self.size
        cursor = self.offset[:-1].copy()
        if cache is None:
            self.references = np.empty(int(self.offset[-1]),dtype=np.uint32)
        else:
            stage = cache.with_name(cache.name+f'.{getpid()}.next.npy')
            self.references = np.lib.format.open_memmap(stage,mode='w+',dtype=np.uint32,
                                                       shape=(int(self.offset[-1]),))
        scatter = compile_scatter()
        for phase in range(14):
            scatter(labels[phase],cursor,phase*self.size,self.references)
        assert np.array_equal(cursor,self.offset[1:])
        if cache is not None:
            self.references.flush()
            stage.replace(data)
            np.save(breaks,self.offset)
            meta.update(references_sha256=checksum(data),offsets_sha256=checksum(breaks))
            staged_manifest = manifest.with_suffix(f'.{getpid()}.next.json')
            staged_manifest.write_text(json.dumps(meta,indent=2)+'\n')
            staged_manifest.replace(manifest)
        print('Tagged physical representatives',int(self.offset[-1]),
              'minimum and maximum occupancy',int(counts.min()),int(counts.max()),flush=True)

    def bucket(self,tag,columns,without=None,sparse=None,triangle=False,admissible=None):
        index = int(self.translate[tag])
        first,last = map(int,self.offset[index:index+2])
        ref = self.references[first:last].astype(np.int64)
        if without is not None:
            ref = ref[~without[ref%self.size]]
        if not len(ref):
            empty = np.empty((0,56),dtype=np.float64)
            if triangle:
                return empty,np.empty(0,dtype=np.uint16)
            return (empty,0) if sparse else empty
        phase = ref//self.size
        rows = ref%self.size
        if triangle:
            masks = self.parity_chart[phase,self.parity[rows]]
            keep = (self.parity_active if admissible is None else admissible)[masks]
            rows,phase,masks = rows[keep],phase[keep],masks[keep]
        data = self.unrotated(rows).astype(float)
        candidates = len(ref)
        if sparse:
            left,transformed,sign,bound = sparse
            relevant = np.zeros(len(ref),dtype=bool)
            for j,C in enumerate(transformed):
                mask = np.flatnonzero(phase == j)
                if not len(mask):
                    continue
                value = (data[mask]@C).astype(np.int64)
                cap = int(np.abs(value).max())+int(np.abs(left).max())
                assert value.shape[1]*cap**2 < 2**62
                # The first shell contributes only a few points per tag here.
                difference = left[:,None,:]+sign*value[None,:,:]
                possible = (difference*difference).sum(axis=2) <= bound
                relevant[mask] = np.any(possible,axis=0)
            phase,data = phase[relevant],data[relevant]
        assert self.rotated_bound < 2**53
        for j,rotation in enumerate(self.rotations):
            mask = phase == j
            data[mask] = data[mask]@rotation.astype(float)
        assert np.all(((data.astype(np.int64)%29)@columns%29)@POWERS == tag)
        if triangle:
            return data,masks
        return (data,candidates) if sparse else data


def value_rows(norm,side,seven,partial,scope):
    if norm in (5,6):
        five,six,_,torus,digests = sources(side)
        assert scope is None
        return (five,six)[norm-5],torus,digests[norm-5],True
    *_,actions = load(str(ROOT/'glue.sobj'))
    meta = json.loads(seven.with_suffix('.json').read_text())
    path = seven.with_suffix('.npy')
    assert meta['sign'] == side and checksum(path) == meta['array_sha256']
    assert meta['expected_long_orbits'] == ((502142720,502178560)[side]-16)//28
    complete = meta['rows'] == meta['expected_long_orbits']
    assert complete or partial
    data = np.load(path,mmap_mode='r')
    start,stop = scope if scope is not None else (0,meta['rows'])
    assert 0 <= start < stop <= meta['rows']
    return data[start:stop],actions[side],meta['array_sha256'],complete and scope is None


def negate(tag):
    digits = [(tag//29**i)%29 for i in range(3)]
    return sum((-d%29)*29**i for i,d in enumerate(digits))


def marked_reversal(plan,T):
    binary = GF(29)
    first,second = [matrix(binary,C.tolist()) for C in plan.tags]
    action = (T**7).change_ring(binary)
    change = second.solve_right(action*first)
    assert change.nrows() == change.ncols() == change.rank() == 3
    assert second*change == action*first and change**2 == -1
    values = np.arange(TAGS,dtype=np.int64)
    digits = (values[:,None]//POWERS)%29
    result = (digits@np.asarray(change.change_ring(ZZ).rows(),dtype=np.int64)%29)@POWERS
    assert np.array_equal(result[result],np.asarray([negate(t) for t in range(TAGS)]))
    print('Verified the marked reversal action on all signed residue buckets.',flush=True)
    return result


class Screen:
    """Fixed dual functionals with a rational bound from the other signed norm."""

    def __init__(self,plan,source_norm,axes,target_norm=8):
        mapper = plan.other_map
        inverse = plan.other_form.inverse()
        F = plan.form.inverse()
        Q = mapper[:56].transpose()*F*mapper[:56]+mapper[56:].transpose()*F*mapper[56:]
        e, basis = eigh(np.asarray(Q.rows(),dtype=float),np.asarray(inverse.rows(),dtype=float),
                        subset_by_index=(56-axes,55))
        target = matrix(ZZ,np.rint(basis[:,::-1]*1024).astype(np.int64).tolist())
        gram = target.transpose()*inverse*target
        norm = max(sum(map(abs,row)) for row in gram.rows())
        assert norm > 0
        assert target.rank() == axes
        projected = mapper*target
        scale = int(projected.denominator())
        columns = (scale*projected).change_ring(ZZ)
        self.columns = [np.asarray(block.rows(),dtype=np.int64)
                        for block in (columns[:56],columns[56:])]
        self.radius_squared = int((2*target_norm-source_norm)*scale**2*norm)
        self.radius = isqrt(self.radius_squared)
        self.axes = axes
        print('Verified signed dual screen Gram row bound',norm,'scale',scale,'integer radius',self.radius,
              'variance eigenvalues for choosing the functionals',e.tolist(),flush=True)

    def coordinates(self,rows,which):
        assert 56*int(np.abs(rows).max(initial=0))*int(np.abs(self.columns[which]).max()) < 2**53
        return (rows@self.columns[which].astype(float)).astype(np.int64)

    def sort(self,rows,which):
        value = self.coordinates(rows,which)
        if self.axes == 1:
            order = np.argsort(value[:,0])
            return rows[order],value[order,0],[(0,len(rows),0,0)]
        assert self.axes == 2
        bins = value[:,1]//max(1,self.radius//4)
        order = np.lexsort((value[:,0],bins))
        bins = bins[order]
        ordered = value[order]
        cuts = np.r_[0,np.flatnonzero(bins[1:]!=bins[:-1])+1,len(bins)]
        blocks = [(int(start),int(stop),int(ordered[start:stop,1].min()),int(ordered[start:stop,1].max()))
                  for start,stop in zip(cuts,cuts[1:])]
        return rows[order],ordered[:,0],blocks


def scan(plan,source,right,start,stop,control=None,screen=None,reversal=None,excluded=None,
         tree=None,sparse=False,triangles=None):
    L,K,R = [M.astype(float) for M in plan.blocks]
    form_bound = max(int(np.abs(M).max()) for M in plan.blocks)
    norm = 8 if control is None else 10
    goal = plan.scale * norm
    used = 0
    tested = 0
    visits = 0
    now = monotonic()
    sparse_transforms = None
    if sparse:
        assert screen is not None
        M = screen.columns[1]
        assert 56*int(np.abs(M).max())*max(int(np.abs(R).max()) for R in right.rotations) < 2**62
        integer_transforms = [R@M for R in right.rotations]
        assert 56*right.bound*max(int(np.abs(P).max()) for P in integer_transforms) < 2**53
        sparse_transforms = [P.astype(float) for P in integer_transforms]
    for tag in range(start,stop):
        if triangles is not None and reversal is not None and excluded is None:
            marked = int(reversal[0][tag])
            if min(marked,negate(marked)) < min(tag,negate(tag)):
                print('Completed signed residue bucket',tag,'of',TAGS,
                      'compatible pairs',used,'tested pairs',tested,'seconds',round(monotonic()-now,4),flush=True)
                continue
        group = source.bucket(tag,plan.tags[0],without=excluded,triangle=triangles is not None)
        left,left_masks = group if triangles else (group,None)
        if len(left):
            if screen and tree is None and not sparse:
                left,a_values,left_blocks = screen.sort(left,0)
            else:
                left_blocks = [(0,len(left),0,0)]
            h = int(np.abs(left).max())
            assert 3*56**2*h**2*form_bound < 2**53
            cross = left@K
            first = ((left@L)*left).sum(axis=1)
            maxcross = int(np.abs(cross).sum(axis=1).max())
            maxfirst = int(np.abs(first).max())
            skip = None
            masks = left_masks
            admissible = triangles.admissible(masks) if triangles is not None and len(masks) <= 32 else None
            if reversal is not None:
                other_bucket,admitted = reversal
                reversed_tag = int(other_bucket[tag])
                if min(reversed_tag,negate(reversed_tag)) < min(tag,negate(tag)):
                    skip = admitted
            for right_tag,sign in ((tag,1),(negate(tag),-1)):
                selector = None
                if sparse_transforms is not None:
                    selector = (screen.coordinates(left,0),sparse_transforms,sign,screen.radius_squared)
                group = right.bucket(right_tag,plan.tags[1],without=skip,sparse=selector,
                                     triangle=triangles is not None,admissible=admissible)
                right_masks = None
                if sparse:
                    other,unfiltered = group
                    used += len(left)*unfiltered
                elif triangles:
                    other,right_masks = group
                else:
                    other = group
                other = sign*other
                if not len(other):
                    continue
                if screen and tree is None and not sparse:
                    other,b_values,right_blocks = screen.sort(other,1)
                else:
                    right_blocks = [(0,len(other),0,0)]
                right_h = int(np.abs(other).max())
                assert 3*56**2*max(h,right_h)**2*form_bound < 2**53
                second = ((other@R)*other).sum(axis=1)
                incumbent = goal-second
                if tree is not None:
                    check = (screen.coordinates(left,0),screen.coordinates(other,1),
                             first.astype(np.int64),second.astype(np.int64),
                             cross.astype(np.int64),other.astype(np.int64),screen.radius_squared,goal)
                    if triangles is not None:
                        hit,stats = triangles.match(masks,right_masks,*check)
                    else:
                        hit,stats = tree.search(*check)
                    visits += stats[0]
                    tested += stats[-1]
                    used += len(left)*len(other)
                    if hit is not None:
                        a,b = hit
                        x = plan.recover(left[a].astype(np.int64),other[b].astype(np.int64))
                        assert (x*plan.public*x.transpose())[0,0] == norm
                        save_short_witness(x,8)
                        raise RuntimeError('Found an exact norm-eight pair in the marked Gram')
                    continue
                if maxcross*right_h+maxfirst+int(np.abs(incumbent).max()) < 2**24:
                    left_dot = cross.astype(np.float32)
                    other_dot = other.astype(np.float32)
                    add = first.astype(np.float32)
                    compare = incumbent.astype(np.float32)
                else:
                    left_dot,other_dot,add,compare = cross,other,first,incumbent
                for lo_a,hi_a,a_min,a_max in left_blocks:
                    for lo_b,hi_b,b_min,b_max in right_blocks:
                        if screen and not sparse:
                            gap = max(0,a_min+b_min,-a_max-b_max)
                            if gap > screen.radius:
                                continue
                            bound = isqrt(screen.radius_squared-gap**2)
                        for i in range(lo_a,hi_a,192):
                            finish = min(i+192,hi_a)
                            j0,j1 = lo_b,hi_b
                            if screen and not sparse:
                                slab = b_values[lo_b:hi_b]
                                j0 += np.searchsorted(slab,-bound-a_values[finish-1],side='left')
                                j1 = lo_b+np.searchsorted(slab,bound-a_values[i],side='right')
                            for j in range(j0,j1,4096):
                                last = min(j+4096,j1)
                                tested += (finish-i)*(last-j)
                                total = left_dot[i:finish]@other_dot[j:last].T
                                total += add[i:finish,None]
                                hit = np.argwhere(total == compare[None,j:last])
                                for a,b in hit:
                                    x = plan.recover(left[i+a].astype(np.int64),other[j+b].astype(np.int64))
                                    assert (x*plan.public*x.transpose())[0,0] == norm
                                    if control is not None:
                                        if x == control or x == -control:
                                            print('Tagged traversal reconstructed the fixed norm-ten control.',flush=True)
                                            return
                                        continue
                                    save_short_witness(x,8)
                                    raise RuntimeError('Found an exact norm-eight pair in the marked Gram')
                if not sparse:
                    used += len(left)*len(other)
        print('Completed signed residue bucket',tag,'of',TAGS,
              'compatible pairs',used,'tested pairs',tested,'seconds',round(monotonic()-now,4),flush=True)
    if tree is not None:
        print('Parity-compatible pairs' if triangles else 'Tree nodes checked',visits,flush=True)
    print('Exact complete tagged interval',start,stop,'compatible pairs',used,'tested pairs',tested,flush=True)
    assert control is None


def main(args):
    plan = Join(args.package,args.side,args.difference)
    witness,control_a,control_b = plan.control()
    first,T,digest1,complete1 = value_rows(args.first,args.side,args.seven,args.allow_partial,args.first_slice)
    other = args.second_seven or args.seven
    if args.first == args.second and args.seven == other and args.first_slice == args.second_slice:
        second,digest2,complete2 = first,digest1,complete1
    else:
        second,T2,digest2,complete2 = value_rows(args.second,args.side,other,args.allow_partial,args.second_slice)
        assert T == T2
    check_source = SignedShell(control_a,T)
    check_right = SignedShell(control_b,T)
    check_source.index(plan.tags[0],None,digest1)
    check_right.index(plan.tags[1],None,digest2)
    check_tag = int(plan.key(control_a,0)[0])
    scan(plan,check_source,check_right,check_tag,check_tag+1,witness)
    file = args.cover if args.first in (5,7) else None
    select = odd_sources(first,args.side,T,file) if file else None
    admitted = None
    if select is not None:
        admitted = np.zeros(len(first),dtype=bool)
        admitted[select] = True
    a = SignedShell(first,T)
    b = SignedShell(second,T)
    print('Exact tagged scope',args.side,args.difference,args.first,args.second,
          args.start,args.stop,'input SHA-256',digest1,digest2,
          'complete sources',complete1,complete2,'row slices',args.first_slice,args.second_slice,
          'reversal',args.reverse,'dual screen',args.dual_screen,'dual axes',args.dual_axes,
          'integer tree',args.integer_tree,'sparse left',args.sparse_left,
          'triangle',checksum(args.triangle) if args.triangle else None,
          'packed triangle',args.packed_triangle,flush=True)
    a.index(plan.tags[0],args.index,digest1,args.first_slice)
    b.index(plan.tags[1],args.index,digest2,args.second_slice)
    # Only the rational Cauchy-Schwarz check is used for pruning.
    screen = Screen(plan,args.first,args.dual_axes) if args.dual_screen else None
    tree = None
    triangles = TriangleJoin(args.triangle,args.side,args.packed_triangle) if args.triangle else None
    if triangles:
        a.set_parity(triangles)
        if first is second:
            b.parity,b.parity_chart,b.parity_active = a.parity,a.parity_chart,a.parity_active
        else:
            b.set_parity(triangles)
        print('Precomputed exact orbit parity signatures from the marked torus action.',flush=True)
    if args.integer_tree:
        tree = triangles if triangles else TaggedTree(args.dual_tree)
        actual_length = int(((control_a@np.asarray(plan.form.rows(),dtype=np.int64))*control_a).sum())
        prove = Screen(plan,actual_length,args.dual_axes,target_norm=10)
        L,K,R = plan.blocks
        hit,_ = tree.search(prove.coordinates(control_a,0),prove.coordinates(control_b,1),
                            ((control_a@L)*control_a).sum(axis=1),((control_b@R)*control_b).sum(axis=1),
                            control_a@K,control_b,prove.radius_squared,10*plan.scale)
        assert hit == (0,0)
        print('The exact integer tree recovered the fixed norm-ten pair. Two trees:',args.dual_tree,flush=True)
    reversal = None
    if args.reverse and args.first == args.second == 7 and first is second and (select is not None or triangles):
        all_admitted = np.ones(len(second),dtype=bool) if triangles and select is None else admitted
        reversal = marked_reversal(plan,T),all_admitted
    else:
        assert not args.reverse
    scan(plan,a,b,args.start,args.stop,screen=screen,reversal=reversal,
         excluded=None if admitted is None else ~admitted,tree=tree,sparse=args.sparse_left,triangles=triangles)


if __name__ == '__main__':
    p = ArgumentParser()
    p.add_argument('package',type=Path)
    p.add_argument('side',type=int,choices=(0,1))
    p.add_argument('difference',type=int,choices=(1,2))
    p.add_argument('first',type=int,choices=(5,6,7))
    p.add_argument('second',type=int,choices=(5,6,7))
    p.add_argument('--seven',type=Path)
    p.add_argument('--second-seven',type=Path)
    p.add_argument('--first-slice',type=int,nargs=2,metavar=('START','STOP'))
    p.add_argument('--second-slice',type=int,nargs=2,metavar=('START','STOP'))
    p.add_argument('--cover',type=Path)
    p.add_argument('--allow-partial',action='store_true')
    p.add_argument('--index',type=Path)
    p.add_argument('--dual-screen',action='store_true')
    p.add_argument('--dual-axes',type=int,choices=range(1,9),default=1)
    p.add_argument('--integer-tree',action='store_true')
    p.add_argument('--dual-tree',action='store_true')
    p.add_argument('--sparse-left',action='store_true')
    p.add_argument('--triangle',type=Path)
    p.add_argument('--reverse',action='store_true')
    p.add_argument('--packed-triangle',action='store_true')
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=TAGS)
    args = p.parse_args()
    assert 0 <= args.start < args.stop <= TAGS
    assert args.seven is not None or 7 not in (args.first,args.second)
    assert not args.integer_tree or args.dual_screen
    assert not args.dual_tree or args.integer_tree
    assert not args.packed_triangle or (args.triangle and args.integer_tree and args.dual_axes == 6)
    assert not args.triangle or (args.integer_tree and not args.cover and args.first in (5,7) and args.second in (5,7))
    assert not (args.triangle and args.sparse_left)
    assert not args.sparse_left or (args.first == 5 and args.dual_screen and not args.integer_tree)
    assert args.integer_tree or args.sparse_left or args.dual_axes in (1,2)
    main(args)
