"""Reading the defining matrices of L112.01 (called L_112 here): the Gram matrix G of the 56-dimensional lattice L, two
isometries g1, g2 of L generating SL_2(29), the endomorphism tau of L with tau^2 = -5, all in construction/, and the
reduced Gram matrix lattices/L112.01/gram.txt with the basis change construction/reduction.txt.
The SHA-256 of every file is checked before it is parsed.
"""
import hashlib
import os

import numpy as np

from . import CheckError

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))        # verification/L112.01
DEFAULT_DIR = os.path.join(ROOT, "construction")
LATTICE_DIR = os.path.join(ROOT, "..", "..", "lattices", "L112.01")

SHA256 = {
    "L56_gram.txt": "06a99252a8de9f1ac72fdd897087ca7251039979b2400826b6a8a9eb87e4ecbe",
    "L56_generators.txt": "d064a3fbda6e4d34ad79784aee8bab9bac313c12c69575ad0ff2250d9b8e05fd",
    "tau.txt": "23ae4a98638785680d0f28ff1e3686fbc4bbf62815e706159b4fd15e1c83eab0",
    "reduction.txt": "607ef75f09d55fb86ab3a25097a7412723ec0fd70ffcefc269c0d0ee0a424d4d",
    "gram.txt": "a9fe1e1d243506ac4574c5d2bcb5edd9fff21c09cb4b879d2b4b437a8b19c812",
}

N = 56

# The input files whose SHA-256 has been checked in this run, {"construction/<name>", "lattices/L112.01/gram.txt" or "certificates/<name>": SHA-256};
# report.Report records them in out/<step>.json as "inputs".
CHECKED_INPUTS = {}


def sha256_file(path):
    """SHA-256 of a file, as a hex string."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_integers(path, expected_sha256=None):
    """All integers of a text file, ignoring lines that start with '#'.
    """
    if expected_sha256 is not None:
        got = sha256_file(path)
        if got != expected_sha256:
            raise CheckError(f"{path}: SHA-256 {got} differs from the published {expected_sha256}")
        CHECKED_INPUTS[("lattices/L112.01/" if os.path.basename(path) == "gram.txt" else "construction/") + os.path.basename(path)] = got
    values = []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            values.extend(int(t) for t in line.split())
    return np.array(values, dtype=np.int64)


def _matrices(name, n, count, directory):
    v = read_integers(os.path.join(directory or DEFAULT_DIR, name), SHA256[name])
    if v.size != count * n * n:
        raise ValueError(f"{name}: expected {count} matrices of size {n} x {n}, found {v.size} integers")
    return v.reshape(count, n, n)


def gram(directory=None):
    """Gram matrix G of L, int64 (56, 56)."""
    return _matrices("L56_gram.txt", N, 1, directory)[0]


def generators(directory=None):
    """The two generators g1, g2 of SL_2(29), int64 (2, 56, 56)."""
    return _matrices("L56_generators.txt", N, 2, directory)


def tau(directory=None):
    """The matrix tau, int64 (56, 56)."""
    return _matrices("tau.txt", N, 1, directory)[0]


def gram_112_reduced(directory=None):
    """The distributed reduced Gram matrix of L_112, int64 (112, 112)."""
    return _matrices("gram.txt", 2 * N, 1, directory or LATTICE_DIR)[0]


def reduction_112(directory=None):
    """The unimodular U with U G_112 U^T = the reduced Gram matrix, int64 (112, 112)."""
    return _matrices("reduction.txt", 2 * N, 1, directory)[0]


def gram_112(G, t):
    """Gram matrix G_112 of L_112 in the basis (e_i, e_i tau)/sqrt2, (0, 2 e_i)/sqrt2:
        [[3G, tau G], [(tau G)^T, 2G]].

    Derivation: with B = [[I, tau], [0, 2I]] the Gram matrix is B diag(G, G) B^T / 2
    = [[(G + tau G tau^T)/2, tau G], [G tau^T, 2G]], and tau G tau^T = 5G gives 3G.
    (This formula is checked against B diag(G, G) B^T / 2 in verify/v0_inputs.py.)
    """
    tG = t @ G
    return np.block([[3 * G, tG], [tG.T, 2 * G]])
