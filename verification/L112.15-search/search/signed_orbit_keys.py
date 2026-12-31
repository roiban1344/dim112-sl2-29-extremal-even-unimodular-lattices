"""Canonicalize the fixed signed torus keys with an independent byte visitor."""
import ctypes
from hashlib import file_digest
import os
from pathlib import Path
import subprocess

import numpy as np

from signed_six_from_five import canon, packed, permutation


def library():
    source = Path(__file__).resolve().with_suffix('.c')
    with source.open('rb') as stream:
        digest = file_digest(stream,'sha256').hexdigest()
    target = source.parent/'build-orbit'/f'signed-orbit-keys-{digest[:16]}.so'
    if not target.exists():
        staged = target.with_suffix(f'.{os.getpid()}.so')
        subprocess.run(['cc','-O3','-shared','-fPIC','-o',str(staged),str(source)],check=True)
        staged.replace(target)
    return ctypes.CDLL(str(target))


def table_for(matrix):
    assert matrix.shape == (56,56) and np.all((matrix == 0) | (matrix == 1))
    action = permutation(matrix)
    basis = np.uint64(1) << np.arange(56,dtype=np.uint64)
    current = basis
    for _ in range(14):
        current = action(current)
    assert np.array_equal(current,basis)
    rows = packed(matrix)
    table = np.zeros((7,256),dtype=np.uint64)
    indices = np.arange(256,dtype=np.uint64)
    for j in range(7):
        table[j] = action(indices << np.uint64(8*j))
    assert np.array_equal(np.asarray([table[j,1<<k] for j in range(7) for k in range(8)]),rows)
    return table,basis,action


def compile_keys(matrix):
    table,basis,action = table_for(matrix)
    visitor = library().orbit_keys
    array = np.ctypeslib.ndpointer(dtype=np.uint64,flags='C_CONTIGUOUS')
    visitor.argtypes = [ctypes.c_size_t,array,array,array]
    visitor.restype = None

    def visit(keys):
        keys = np.ascontiguousarray(keys,dtype=np.uint64)
        assert keys.ndim == 1 and np.all(keys < 2**56)
        result = np.empty_like(keys)
        visitor(len(keys),keys,result,table)
        return result

    sample = np.r_[basis,np.random.default_rng(14729).integers(0,2**56,8192,dtype=np.uint64)]
    assert np.array_equal(visit(sample),canon(sample,action))
    return visit


def compile_provenance(matrix,gram_fives,five_keys):
    table,_,_ = table_for(matrix)
    gram_fives = np.ascontiguousarray(gram_fives,dtype=np.int64)
    assert gram_fives.shape == (len(five_keys),56)
    checked = library().verify_seven_codes
    u64 = np.ctypeslib.ndpointer(dtype=np.uint64,flags='C_CONTIGUOUS')
    i64 = np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
    size = ctypes.c_size_t
    checked.argtypes = [size,u64,u64,size,size,size,i64,i64,u64,u64,u64]
    checked.restype = size

    def verify(codes,keys,first,last,rotated,six_keys):
        assert len(codes)==len(keys) and 0<=first<last<=len(six_keys)
        assert rotated.shape == (len(six_keys),56)
        assert np.max(five_keys,initial=0) < 2**56 and np.max(six_keys,initial=0) < 2**56
        done = checked(len(codes),codes,keys,len(five_keys),first,last,gram_fives,
                       rotated,five_keys,six_keys,table)
        assert done == len(codes), done

    return verify


def compile_union():
    merge = library().merge_orbit_keys
    array = np.ctypeslib.ndpointer(dtype=np.uint64,flags='C_CONTIGUOUS')
    merge.argtypes = [ctypes.c_size_t,array,ctypes.c_size_t,array,array]
    merge.restype = ctypes.c_size_t

    def union(first,second):
        assert np.all(first[:-1] < first[1:]) and np.all(second[:-1] < second[1:])
        result = np.empty(len(first)+len(second),dtype=np.uint64)
        size = merge(len(first),first,len(second),second,result)
        assert max(len(first),len(second)) <= size <= len(result)
        return result[:size].copy()

    a,b = np.arange(0,4000,3,dtype=np.uint64),np.arange(0,4000,5,dtype=np.uint64)
    assert np.array_equal(union(a,b),np.union1d(a,b))
    assert np.array_equal(union(a[:0],b),b)
    return union


def compile_fresh_union():
    merge = library().merge_fresh_orbit_keys
    u64 = np.ctypeslib.ndpointer(dtype=np.uint64,flags='C_CONTIGUOUS')
    u8 = np.ctypeslib.ndpointer(dtype=np.uint8,flags='C_CONTIGUOUS')
    merge.argtypes = [ctypes.c_size_t,u64,ctypes.c_size_t,u64,u64,u8]
    merge.restype = ctypes.c_size_t

    def union(first,second):
        assert np.all(first[:-1] < first[1:]) and np.all(second[:-1] < second[1:])
        result = np.empty(len(first)+len(second),dtype=np.uint64)
        fresh = np.empty(len(second),dtype=np.uint8)
        size = merge(len(first),first,len(second),second,result,fresh)
        assert size == len(first)+np.count_nonzero(fresh)
        return result[:size],fresh.view(np.bool_)

    a,b = np.arange(0,4000,3,dtype=np.uint64),np.arange(0,4000,5,dtype=np.uint64)
    result,fresh = union(a,b)
    assert np.array_equal(result,np.union1d(a,b)) and np.array_equal(b[fresh],np.setdiff1d(b,a))
    return union


def compile_scatter():
    scatter = library().scatter_orbit_reference
    u16 = np.ctypeslib.ndpointer(dtype=np.uint16,flags='C_CONTIGUOUS')
    u64 = np.ctypeslib.ndpointer(dtype=np.uint64,flags='C_CONTIGUOUS')
    u32 = np.ctypeslib.ndpointer(dtype=np.uint32,flags='C_CONTIGUOUS')
    scatter.argtypes = [ctypes.c_size_t,u16,u64,ctypes.c_uint32,u32]
    scatter.restype = None

    def checked(keys,cursor,first,result):
        assert first+len(keys) <= 2**32 and np.max(keys,initial=0)<len(cursor)
        counts = np.bincount(keys,minlength=len(cursor))
        old = cursor.copy()
        assert np.all(cursor+counts < len(result)+1)
        scatter(len(keys),keys,cursor,first,result)
        assert np.array_equal(cursor,old+counts)

    keys = np.asarray([1,0,2,0,2],dtype=np.uint16)
    start = np.asarray([0,2,3],dtype=np.uint64)
    outcome = np.zeros(5,dtype=np.uint32)
    checked(keys,start,11,outcome)
    assert outcome.tolist() == [12,14,11,13,15]
    return checked


def compile_parity_masks(columns):
    binary = np.ascontiguousarray(columns,dtype=np.int64)
    assert binary.shape == (56,14) and np.all((binary == 0)|(binary == 1))
    bits = packed(binary.T)
    visitor = library().order29_parity_masks
    u64 = np.ctypeslib.ndpointer(dtype=np.uint64,flags='C_CONTIGUOUS')
    u16 = np.ctypeslib.ndpointer(dtype=np.uint16,flags='C_CONTIGUOUS')
    visitor.argtypes = [ctypes.c_size_t,u64,u64,u16]
    visitor.restype = None

    def masks(rows):
        assert rows.ndim == 2 and rows.shape[1] == 56 and rows.dtype.kind in ('i','u')
        encoded = np.zeros((len(rows),8),dtype=np.uint8)
        encoded[:,:7] = np.packbits(rows&1,axis=1,bitorder='little')
        keys = np.ascontiguousarray(encoded.view('<u8').ravel(),dtype=np.uint64)
        result = np.empty(len(rows),dtype=np.uint16)
        visitor(len(rows),keys,bits,result)
        return result

    sample = np.eye(56,dtype=np.int64)
    assert np.array_equal(masks(sample),(binary@(1 << np.arange(14))).astype(np.uint16))
    sample = np.random.default_rng(20261222).integers(-128,128,(512,56),dtype=np.int8)
    expected = ((sample.astype(np.int64)%2)@binary%2)@(1 << np.arange(14))
    assert np.array_equal(masks(sample),expected)
    return masks
