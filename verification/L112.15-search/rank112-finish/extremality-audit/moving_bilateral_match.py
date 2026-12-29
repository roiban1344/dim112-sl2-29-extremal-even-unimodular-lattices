"""Exact paired short-shell lookup inside a fixed L112.15 moving fiber."""

import numpy as np


def binary_keys(rows, transform):
    assert rows.shape[1] == 56 and transform.shape == (56, 56)
    bits = (rows % 2) @ transform % 2
    return bits @ (1 << np.arange(56, dtype=np.int64))


def first_match(left, right, required):
    """Find either permitted modulo-29 sign and the exact total norm."""
    left_bits, left_residue, left_norm = left
    right_bits, right_residue, right_norm = right
    for p in np.unique(left_norm):
        first = np.flatnonzero(left_norm == p)
        second = np.flatnonzero(right_norm == required - p)
        if not len(second):
            continue
        left_key = left_bits[first] | (left_residue[first] << 56)
        for sign in (1, -1):
            right_key = right_bits[second] | ((sign*right_residue[second] % 29) << 56)
            shared, i, j = np.intersect1d(left_key, right_key, return_indices=True)
            if len(shared):
                return first[i[0]], second[j[0]]
    return None
