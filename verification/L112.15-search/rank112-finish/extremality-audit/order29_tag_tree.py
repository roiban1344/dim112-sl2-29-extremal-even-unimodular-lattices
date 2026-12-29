"""Run the fixed signed-pair dual constraint with exact integer node bounds."""
import ctypes
from math import isqrt
from os import getpid
from pathlib import Path
import subprocess

import numpy as np
from sage.all import ZZ, load

from signed_eight_four_six_match import checksum


class TaggedTree:
    def __init__(self,both=False):
        self.both = both
        source = Path(__file__).with_suffix('.c')
        built = source.parent/'build-orbit'/f'order29-tag-tree-{checksum(source)[:16]}.so'
        if not built.exists():
            temporary = built.with_suffix(f'.{getpid()}.so')
            subprocess.run(['cc','-std=c11','-O3','-march=native','-Wall','-Wextra','-Werror',
                            '-shared','-fPIC',str(source),'-o',str(temporary)],check=True)
            temporary.replace(built)
        lib = self.lib = ctypes.CDLL(str(built))
        self._scan = lib.order29_pairs
        i64 = np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
        u64 = np.ctypeslib.ndpointer(dtype=np.uint64,flags='C_CONTIGUOUS')
        self._scan.argtypes = [ctypes.c_size_t]*3+[i64]*6+[ctypes.c_int64]*2+[ctypes.c_int,u64]
        self._scan.restype = ctypes.c_int
        self.control()

    @staticmethod
    def bounds(left,right,ln,rn,products,rows,radius,target):
        na,axes = left.shape
        nb = len(right)
        assert 1<=axes<=8 and na>0 and nb>0 and right.shape == (nb,axes)
        assert ln.shape == (na,) and rn.shape == (nb,) and products.shape == (na,56) and rows.shape == (nb,56)
        mag = int(np.abs(left).max())+int(np.abs(right).max())
        assert axes*mag**2 < 2**62 and 0 <= radius < 2**62
        assert (int(np.abs(ln).max())+int(np.abs(rn).max())+abs(target)
                +56*int(np.abs(products).max())*int(np.abs(rows).max()) < 2**62)
        return na,nb,axes

    def search(self,left,right,ln,rn,products,rows,radius,target):
        na,nb,axes = self.bounds(left,right,ln,rn,products,rows,radius,target)
        data = np.zeros(5,dtype=np.uint64)
        args = (np.ascontiguousarray(x,dtype=np.int64) for x in (left,right,ln,rn,products,rows))
        found = self._scan(na,nb,axes,*args,radius,target,int(self.both),data)
        assert found in (0,1)
        hit = (int(data[3]),int(data[4])) if found else None
        return hit,tuple(map(int,data[:3]))

    def control(self):
        rng = np.random.default_rng(20261222)
        for size in (1,24,25,122):
            left = rng.integers(-3,4,(17,4),dtype=np.int64)
            right = rng.integers(-3,4,(size,4),dtype=np.int64)
            ln = rng.integers(-20,21,len(left),dtype=np.int64)
            rn = rng.integers(-20,21,size,dtype=np.int64)
            products = rng.integers(-30,31,(len(left),56),dtype=np.int64)
            points = rng.integers(-10,11,(size,56),dtype=np.int64)
            exact = products@points.T+ln[:,None]+rn[None,:]
            outside = ((left[:,None,:]+right[None,:,:])**2).sum(axis=2)
            for radius,target in ((0,0),(100,10000),(10000,int(exact[0,0])),(20,int(exact[0,0]))):
                hit,_ = self.search(left,right,ln,rn,products,points,radius,target)
                expected = (exact==target)&(outside<=radius)
                assert bool(np.any(expected))==(hit is not None)
                if hit is not None:
                    assert expected[hit]


class TriangleJoin(TaggedTree):
    def __init__(self,path,side,packed=False):
        super().__init__()
        self.packed = packed
        self.digest = checksum(path)
        bits = np.memmap(path,mode='r',dtype=np.uint8,shape=(1 << 14,1 << 11))
        assert path.stat().st_size == (1 << 25)
        right = []
        count = np.zeros(1 << 14,dtype=np.uint32)
        for lo in range(0,1 << 14,128):
            decoded = np.unpackbits(bits[lo:lo+128],axis=1,bitorder='little')
            row,col = np.nonzero(decoded)
            assert np.all((bits[col,(row+lo)//8]>>((row+lo)%8))&1)
            count[lo:lo+128] = np.bincount(row,minlength=128)
            right.append(col.astype(np.uint16))
        self.edges = np.concatenate(right)
        self.offsets = np.r_[np.uint32(0),np.cumsum(count,dtype=np.uint32)]
        assert len(self.edges) == self.offsets[-1] < 2**32 and len(self.edges) > 0
        path = Path('involutive-neighbors')/f'order29-odd-center-syndrome-{side}.sobj'
        syndrome = load(str(path))
        assert syndrome.ncols() == syndrome.rank() == 14
        self.columns = np.asarray(syndrome.change_ring(ZZ).rows(),dtype=np.int64)
        self.weights = (1 << np.arange(14,dtype=np.int64))
        self._triangles = self.lib.order29_signature_pairs
        i64 = np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
        u64 = np.ctypeslib.ndpointer(dtype=np.uint64,flags='C_CONTIGUOUS')
        u32 = np.ctypeslib.ndpointer(dtype=np.uint32,flags='C_CONTIGUOUS')
        u16 = np.ctypeslib.ndpointer(dtype=np.uint16,flags='C_CONTIGUOUS')
        self._triangles.argtypes = ([ctypes.c_size_t]*2+[u16,u32,u32,u32,u16]
                                    +[i64]*6+[ctypes.c_int64]*2+[u64])
        self._triangles.restype = ctypes.c_int
        self._packed = self.lib.order29_signature_pairs_packed
        i32 = np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
        self._packed.argtypes = ([ctypes.c_size_t]*2+[u16,u32,u32,u32,u16,i32,i32]
                                 +[i64]*4+[ctypes.c_int32]*2+[ctypes.c_int64,u64])
        self._packed.restype = ctypes.c_int
        left = int(np.flatnonzero(count)[0])
        right = int(self.edges[self.offsets[left]])
        zero_projection = np.zeros((1,2),dtype=np.int64)
        zero_row = np.zeros((1,56),dtype=np.int64)
        zero_length = np.zeros(1,dtype=np.int64)
        values = (zero_projection,zero_projection,zero_length,zero_length,zero_row,zero_row,0,0)
        hit,_ = self.match(np.array([left],dtype=np.uint16),np.array([right],dtype=np.uint16),*values)
        assert hit == (0,0)
        forbidden = int(np.flatnonzero(np.unpackbits(bits[left],bitorder='little') == 0)[0])
        hit,_ = self.match(np.array([left],dtype=np.uint16),np.array([forbidden],dtype=np.uint16),*values)
        assert hit is None
        if self.packed:
            self.packed_control(left,right)
        print('Verified exact triangle table symmetry and both native controls. SHA-256',self.digest,
              'allowed signature pairs',len(self.edges),'syndrome SHA-256',checksum(path),flush=True)

    def masks(self,rows):
        result = ((rows.astype(np.int64)%2)@self.columns%2)@self.weights
        return result.astype(np.uint16)

    def admissible(self,left):
        result = np.zeros(1 << 14,dtype=bool)
        for mask in np.unique(left):
            lo,hi = self.offsets[mask:mask+2]
            result[self.edges[lo:hi]] = True
        return result

    def match(self,left_codes,right_codes,left,right,ln,rn,products,rows,radius,target):
        na,nb,axes = self.bounds(left,right,ln,rn,products,rows,radius,target)
        assert left_codes.dtype == right_codes.dtype == np.uint16 and left_codes.shape == (na,)
        assert right_codes.shape == (nb,) and nb < 2**32
        order = np.argsort(right_codes).astype(np.uint32)
        counts = np.bincount(right_codes,minlength=1 << 14)
        assert len(counts) == 1 << 14 and int(np.max(left_codes)) < 1 << 14
        offsets = np.r_[np.uint32(0),np.cumsum(counts,dtype=np.uint32)]
        stats = np.zeros(4,dtype=np.uint64)
        args = (np.ascontiguousarray(x,dtype=np.int64) for x in (left,right,ln,rn,products,rows))
        if self.packed and axes == 6:
            bound = radius//(32*32)
            clip = isqrt(bound)+1
            assert 6*clip**2 < 2**31 and nb < 2**31 and int(np.max(np.abs(left)))+int(np.max(np.abs(right))) < 2**35
            wires = (np.ascontiguousarray(left//32,dtype=np.int32),
                     np.ascontiguousarray((right[order]//32).T,dtype=np.int32))
            exact = (np.ascontiguousarray(x,dtype=np.int64) for x in (ln,rn,products,rows))
            found = self._packed(na,nb,left_codes,order,offsets,self.offsets,self.edges,*wires,*exact,bound,clip,target,stats)
        else:
            found = self._triangles(na,axes,left_codes,order,offsets,self.offsets,self.edges,*args,radius,target,stats)
        assert found in (0,1)
        return (int(stats[2]),int(stats[3])) if found else None,tuple(map(int,stats[:2]))

    def packed_control(self,left_tag,right_tag):
        rng = np.random.default_rng(511215)
        left = rng.integers(-200000,200001,(12,6),dtype=np.int64)
        right = rng.integers(-200000,200001,(87,6),dtype=np.int64)
        left_codes = np.full(len(left),left_tag,dtype=np.uint16)
        right_codes = np.full(len(right),right_tag,dtype=np.uint16)
        ln = rng.integers(-19,20,len(left),dtype=np.int64)
        rn = rng.integers(-20,21,len(right),dtype=np.int64)
        columns = rng.integers(-12,13,(len(left),56),dtype=np.int64)
        rows = rng.integers(-36,37,(len(right),56),dtype=np.int64)
        exact = columns@rows.T+ln[:,None]+rn[None,:]
        projected = ((left[:,None,:]+right[None,:,:])**2).sum(axis=2)
        floored = left[:,None,:]//32+right[None,:,:]//32+1
        lower = (np.maximum(0,np.abs(floored)-1)**2).sum(axis=2)
        assert np.all(1024*lower <= projected)
        for a,b in ((0,0),(1,15),(2,16),(3,72),(4,86)):
            for radius,target in ((int(projected[a,b]),int(exact[a,b])),(10**10,int(exact[a,b])),
                                  (10**10,10**7),(0,0)):
                hit,stats = self.match(left_codes,right_codes,left,right,ln,rn,columns,rows,radius,target)
                expected = (exact == target)&(lower <= radius//1024)
                assert bool(np.any(expected)) == (hit is not None)
                if hit is not None:
                    assert expected[hit]
                else:
                    assert stats == (len(left)*len(right),int(np.count_nonzero(lower <= radius//1024)))
        print('The packed fixed-triangle kernel passed exact arithmetic controls.',flush=True)
