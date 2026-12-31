"""Read integer matrices from text files."""
from sage.all import ZZ, matrix


def rows(path):
    return [list(map(int, line.split())) for line in path.read_text().splitlines()
            if line.strip() and not line.startswith("#")]


def load_matrix(path):
    return matrix(ZZ, rows(path))
