# Verification data for L112.01

Vectors are integer row vectors in the basis of `construction/L56_gram.txt`; L is the lattice L₅₆ and L_m its set of
vectors of norm m. `SHA256SUMS` lists every file; the programs compare the hash before they read a file. The `.npz` files
are plain NumPy arrays (read with `allow_pickle=False`); they are in `verification.zip` of the Zenodo record and not in git.

| file | content | used by |
|---|---|---|
| `reduction_L.txt` | a BKZ-40 basis change of L for the enumeration (F1) | `verify/v1` |
| `min_reps.npz` | `reps` (656, 56): representatives r_j of the S-orbits on L₆ (F2) | `verify/v3`, `v5`–`v7` |
| `centralizer.npz` | `units` (6, 56, 56): the u_k, representatives of C/{±1} | `verify/v4`, `v6`, `v7` |
| `norm8_reps.npz` | `reps` (254664, 56): the x_i; the x_i u_k represent all S-orbits on L₈ (F3) | `verify/v4`, `v6`, `v7` |
| `odd_bounding.npz` | `w0` (656, 56): row j is a certificate for the coset of r_j τ (F5a) | `verify/v5` |
| `even_bounding.npz` | `w0` (1527984, 56): row 6i + k is a certificate for the coset of x_i u_k τ (F5b) | `verify/v7` |
| `commutant.npz` | `basis` (8, 56, 56): a ℤ-basis of End_S(L) | `automorphisms/`, `genus/` |
| `outer_automorphism_L112.txt` | an automorphism of L112.01 that induces the outer automorphism of SL₂(29) | `automorphisms/` |
| `genus_classes.txt` | the 8 classes Λ_j of type W_a²: j, \|U(Λ_j)\| and numbers of short vectors | `genus/genus.py` |
| `genus_class_<j>.txt`, `genus_basis_<j>.txt` | a Gram matrix of X_j, and its basis in the coordinates of L ⊕ L | `genus/genus.py check` |
| `genus_witnesses.txt` | vectors of norm 8 in the classes 3, 4, 5 | `genus/genus.py check` |
| `genus_isometry_7_L112.txt` | an isometry of class 7 with L112.01 | `genus/genus.py check` |
