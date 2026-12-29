# Entry format

Each lattice has a directory `lattices/<id>/` with an `entry.toml`.

## `[catalogue]`: the fields of the Nebe–Sloane Catalogue of Lattices

Names and meanings follow the [Catalogue of Lattices](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/),
so that an entry can be read side by side with theirs. Required:

| field | meaning |
|---|---|
| `NAME` | name as written in formulas, in the catalogue's ASCII style (`L_112^(3)` is $L_{112}^{(3)}$) |
| `DIMENSION` | rank n |
| `DET` | determinant of the Gram matrix |
| `GRAM` | file with the Gram matrix (integers; lines starting with `#` are comments) |
| `DIVISORS` | elementary divisors of the Gram matrix, as in the catalogue (`1^112`) |
| `MINIMAL_NORM` | minimal norm (x, x) of a nonzero vector |
| `KISSING_NUMBER` | number of vectors of minimal norm |
| `HERMITE_NUMBER` | MINIMAL_NORM / DET^(1/n) |
| `GROUP_ORDER`, `GROUP_NAME`, `GROUP_GENERATORS` | order, structure and generators (file) of the full automorphism group; when only a subgroup is known, `SUBGROUP_ORDER`, `SUBGROUP_NAME`, `SUBGROUP_GENERATORS` instead |
| `PROPERTIES` | table of booleans: `even`, `unimodular`, `extremal`, ... |
| `REFERENCES` | list of strings |
| `NOTES` | free text |

Matrices act on row vectors: x -> x g, and g is an isometry when g G g^T = G.

## `[collection]`: what we add

| field | meaning |
|---|---|
| `id` | directory name (the ASCII name: `L112.03`) |
| `aliases` | other names in papers and notes, including the provisional name the lattice had before it was numbered |
| `discovered` | date of the first computation showing the property that made it a find |
| `construction` | file describing how the lattice is built and how its properties were established |
| `theta_series` | numbers of vectors of given norms (`norm_10 = ...`), checked against the extremal theta series when applicable |
| `status` | one sentence per claim (`minimal_norm`, `automorphism_group`, ...) saying how it is known, starting with a label of [../STATUS.md](../STATUS.md) where one applies (`Label: computed …`; *computer-assisted proof*, *proof*, *open*), naming the routes, and saying whether it has been peer reviewed |
| `provenance` | where each file comes from (repository, tag, file), so that the data can be traced to its source; file names of the source are quoted as they are there |
| `minimal_vector` | file with one nonzero vector of norm `MINIMAL_NORM` (coordinates in the basis of `GRAM`); shows that the minimum is at most `MINIMAL_NORM`; checked by `check/check.py` |
| `isometries` | list of `{file, from, to}`: a matrix M with M G_from M^T = G_to between two Gram matrices of the entry (for example the published basis and the basis used in computations); checked by `check/check.py` |
| `sha256` | SHA-256 of each data file; `check/check.py` compares them |

`lattices/index.json` is generated from the entries by `python3 check/index.py` (and compared with them by
`check/index.py --check`).

Fields may be added as more becomes known (for example `design_strength`, `genus`, `related`); `check/check.py`
ignores fields it does not know.

## Names

The lattices of this repository are numbered: the ASCII name is `L<dimension>.<k>` with `k` zero-padded to two digits
(`L112.01`, `L112.02`, ...; used for directory names, file names and plain text), and the name in formulas is
$L_{112}^{(k)}$, written `L_112^(k)` in `NAME`. The order of the numbers is fixed by the rule in
[../lattices/NAMES.md](../lattices/NAMES.md) (module type of SL₂(29), then |Aut| descending, then |C_Aut(SL₂(29))|
descending, then the 29-adic class index ascending). Once assigned, a number is never changed or reused; a lattice that
later gets a better name keeps its number, and the new name goes to `aliases`, as do the provisional letter names
used before the numbering (listed in `lattices/NAMES.md`).
