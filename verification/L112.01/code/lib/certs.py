"""Reading the verification data of certificates/ (described in certificates/README.md). Every file is checked against
certificates/SHA256SUMS, also when it is read from another directory (--certificates DIR); another list is used only
with --hashes FILE (tests on modified data). .npz files are read with allow_pickle=False.
"""
import argparse
import os
import sys

import numpy as np

from . import CheckError, require
from .data import CHECKED_INPUTS, read_integers, sha256_file

DEFAULT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "certificates")

# The certificate files that determine the table K_8 written by verify/v4 (out/K8.npy).
K8_INPUTS = ("norm8_reps.npz", "centralizer.npz")


# The list of hashes the files are checked against; --hashes replaces it for the whole run (a script
# parses its arguments once).
DEFAULT_HASHES = os.path.join(DEFAULT_DIR, "SHA256SUMS")
HASHES_FILE = DEFAULT_HASHES


def _use_hashes(path):
    global HASHES_FILE
    if not os.path.isfile(path):
        raise argparse.ArgumentTypeError(f"{path} is not a file")
    HASHES_FILE = os.path.abspath(path)
    print(f"[warning] certificate hashes are read from {HASHES_FILE} (--hashes)",
          file=sys.stderr)
    return HASHES_FILE


def add_arguments(ap, help="directory of the certificate files (default: certificates/)"):
    """Add --certificates DIR and --hashes FILE to an argparse parser.
    """
    ap.add_argument("--certificates", default=None, metavar="DIR", help=help)
    ap.add_argument("--hashes", default=None, metavar="FILE", type=_use_hashes,
                    help="check the certificate files against FILE instead of certificates/SHA256SUMS "
                         "(for tests on modified data)")


def expected_hashes(path=None):
    """Parse a SHA256SUMS file ("<hash>  <file>" per line; default: the one in use, see HASHES_FILE).
    """
    path = path or HASHES_FILE
    out = {}
    if os.path.exists(path):
        with open(path) as f:
            for line in f:
                if line.strip():
                    h, name = line.split()
                    out[name.lstrip("*")] = h
    return out


def path_checked(name, directory=None, require_hash=True):
    """Path of a certificate file after checking its SHA-256 against SHA256SUMS.
    """
    directory = directory or DEFAULT_DIR
    path = os.path.join(directory, name)
    hashes = expected_hashes()
    if name in hashes:
        if not os.path.isfile(path):
            raise CheckError(f"{path} is missing: copy it from verification.zip (see README.md)")
        got = sha256_file(path)
        if got != hashes[name]:
            raise CheckError(f"{path}: SHA-256 {got} differs from {hashes[name]} in {HASHES_FILE} "
                             "(copy the published file from verification.zip)")
        CHECKED_INPUTS["certificates/" + name] = got
    elif require_hash:
        raise CheckError(f"{name} is not listed in {HASHES_FILE}")
    return path


def file_hashes(names, directory=None):
    """{name: SHA-256} of certificate files, after checking them against SHA256SUMS.
    """
    return {name: sha256_file(path_checked(name, directory)) for name in names}


def load(name, key, directory=None, require_hash=True):
    """One array from a certificate .npz file."""
    with np.load(path_checked(name, directory, require_hash), allow_pickle=False) as z:
        return z[key]


def load_matrix(name, n, directory=None, require_hash=True):
    """An n x n integer matrix from a text certificate."""
    v = read_integers(path_checked(name, directory, require_hash))
    require(v.size == n * n, f"{name}: expected {n * n} integers, found {v.size}")
    return v.reshape(n, n)


def save_npz(path, **arrays):
    """Write an .npz atomically (temporary file, then rename)."""
    tmp = path + ".tmp.npz"
    np.savez_compressed(tmp, **arrays)
    os.replace(tmp, path)


def save_matrix(path, M, header):
    """Write an integer matrix as text, one row per line, after '#' header lines.
    """
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        for line in header.splitlines():
            f.write("# " + line + "\n")
        for row in np.asarray(M):
            f.write(" ".join(str(int(v)) for v in row) + "\n")
    os.replace(tmp, path)
