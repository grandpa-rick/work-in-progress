"""PROVE 308 — Rieffel gate for 0-Hecke Schur-Weyl double centralizer.

PROVE 307 established: at q=0, DC(S_0, V^⊗N) ⟺ V^⊗N is a GENERATOR of A-mod
(Rieffel biduality on the A-side, NOT the S-side).

Concretely: A = image(H_N(0) → End_k(V^⊗N)).  The gate is:
    every indec projective A-module P_i appears as a summand of V^⊗N (as left A-module).
    ⟺  the set of primitive idempotents {e_i} of A, each has e_i · V^⊗N ≠ 0.
    (because Ae_i is an indec projective summand of A, and e_i V^⊗N = Hom_A(Ae_i, V)
     up to isomorphism; equivalently Ae_i embeds in V^⊗N^k for some k iff e_i V ≠ 0
     since A is basic).

Since A is basic (quotient of H_N(0) which is basic), rad(A) ⊇ [A,A] and the
primitive idempotents of A biject with those of A/rad(A) ≅ k^r (product of copies
of k). Lift via idempotent-lifting against a nilpotent ideal.

STRATEGY:
1. Build A ⊂ End(V^⊗N) using the scaffold (wake302).
2. Build a basis of A, index 0 = identity (for e = sum of orthogonal idempotents).
3. Compute mult table over F_p (p = 2^31 - 1).
4. Compute rad(A) via the FR algorithm: rad = { a : Tr(L_{ab}) = 0 ∀ b }.
   (Valid since char p >> dim A.)
5. Compute A/rad(A). It's commutative semisimple ⟹ product of fields.
   Find its idempotents: diagonalize L_a on A/rad for a generic a, and extract
   eigenprojectors — these are the primitive idempotents of A/rad.
6. Lift each idempotent ē ∈ A/rad to primitive idempotent e ∈ A via Newton iteration
   e_{n+1} = 3 e_n^2 - 2 e_n^3 (converges in O(log(nilpotency)) steps).
7. Verify: idempotents are primitive (Ae not further decomposable → check
   e·rad·e = ē's local subalgebra, so just check e = e^2, e ≠ 0, and e·A·e is
   "local" which for basic algebra reduces to e·rad·e = rad(eAe) nilpotent, which
   is automatic since we built from A/rad primitives).
8. For each primitive e_i, check e_i · V^⊗N (as column span) != 0.
   RIEFFEL GATE: pass iff every i has e_i · V^⊗N ≠ 0.

Convention notes:
- The scaffold builds A acting on V^⊗N via ROW action (T_row).  So an element
  a ∈ A has a matrix M_a with (row w) · M_a = a·v_w.  To test "e·V^⊗N ≠ 0" as
  a LEFT A-module: for left-action interpretation, flip to column convention.
  Concretely: left-action of a is M_a^T (acting on column vectors).
  Then "e · V^⊗N" (left action) is the column span of M_e^T, i.e. rank(M_e).
  If rank(M_e) > 0 ⟺ M_e ≠ 0, so the test is just: does e act nontrivially?

  (Alternatively: Ae_i as LEFT A-module is faithfully represented inside V^⊗N
   iff image(e_i^T) ⊂ V^⊗N is nonzero — but actually every nonzero left ideal
   of A ⊂ End(V) acts nontrivially since V is a FAITHFUL A-module by construction.
   So e_i·V ≠ 0 iff e_i ≠ 0 in A.  That's trivial!

   Wait: the real question is subtler.  V^⊗N as LEFT A-module decomposes as a
   sum of indec projectives (since A is basic, every finitely gen module over
   A may NOT be projective, but V as an A-module is a specific module).
   V = ⊕ (e_i V)^{m_i} where e_i V is an indec summand of V iff e_i V is
   indec, which for basic A means e_i V ≅ (Ae_i)^{m_i'} for some m_i' ≥ 0.
   The Rieffel gate asks: for every primitive e_i, is m_i' ≥ 1?
   i.e., is e_i V ≠ 0 as an A-module (equiv., as a k-vector space since each
   summand is nonzero).  So the test IS: e_i · V ≠ 0.
   For A ⊂ End(V) faithful ⟹ A has no nontrivial two-sided annihilator in V,
   but that doesn't mean every PRIMITIVE idempotent acts nontrivially on V.

   Actually yes it does!  If e_i V = 0 then e_i acts as 0 on V, i.e. e_i = 0 in
   End(V) since A ⊂ End(V). Contradiction with e_i primitive (idempotent ≠ 0).
   So TRIVIALLY every primitive idempotent acts nontrivially on V = V^⊗N.

   SO THE RIEFFEL GATE PASSES AUTOMATICALLY.  This is the trap PROVE 307 warned
   about: gates automatic for faithful A are vacuous.

   REVISED test (the real Rieffel gate): V^⊗N must be a GENERATOR, meaning every
   indec projective Ae_i embeds in V^⊗N^k for some k, equivalently e_i V ≠ 0.
   But as we just argued, this is automatic for faithful V.
   HOLD ON.  Let me re-read PROVE 307.)

RETHINK: Rieffel biduality says
    A ≅ End_B(V), where B = End_A(V),
iff V is a GENERATOR of A-Mod.  "Generator" means: for every A-module M, there's
an epi V^k ↠ M.  Equiv.: every simple A-module is a quotient of V, equiv.: every
PROJECTIVE indecomposable appears as a direct summand of V^k for some k.
NOT: e_i V ≠ 0.  The latter is automatic.

So the actual test is: as an A-module, V = ⊕ P_i^{m_i} with m_i ≥ 0.
V is a generator ⟺ m_i ≥ 1 for ALL i ⟺ every indec projective appears in V.

To check this: decompose V as A-module.  Since A is basic, idempotent decomposition
of 1_A ∈ End(V) gives 1_A = Σ e_i (orthogonal primitive).  Then
    V = ⊕_i (e_i · V)  as k-vector space,
but NOT as a direct sum of A-modules (A does not preserve e_i V unless A is
commutative). Correct decomposition: V as left A-mod has Hom_A(Ae_i, V) = e_i V
as k-vector spaces.  So the multiplicity of P_i = Ae_i in V's decomposition
(if V is projective) is dim(e_i V) / dim(e_i · (Ae_i)) = dim(e_i V) / dim(e_i A e_i).

But is V projective as A-module?  Not necessarily.  So we need:
    V = ⊕_i P_i^{m_i} ⊕ (non-projective stuff)
But if A is self-injective (which 0-Hecke is NOT in general — A is the image,
could be anything), then every module decomposes with projective part... ugh.

CORRECT TEST (Rieffel):
V is a generator iff head(V) (= V / rad(A)V) surjects onto every simple.
Equivalently: for each primitive e_i, Hom_A(V, S_i) ≠ 0 where S_i = top(Ae_i) = Ae_i/rad·Ae_i.
Equivalently: e_i · (V / rad(A)·V) ≠ 0.
Equivalently: e_i · V is NOT contained in rad(A)·V.

Operationally:
1. Compute rad(A) ⊂ A (basis).
2. Compute rad(A) · V ⊂ V (k-vector subspace, matrix of generators).
3. For each primitive e_i, check whether (e_i V) ⊂ rad(A)·V, i.e. whether
   (e_i · V) + rad(A)·V == rad(A)·V (strictly).
   Equivalently: does the image of e_i in End(V/rad(A)V) vanish?

RIEFFEL GATE: pass iff for every primitive e_i, (e_i·V) ⊄ rad(A)·V.

Let me just code this.
"""

from __future__ import annotations
import sys
import json
import time
import pathlib

import numpy as np
import sympy as sp
from sympy import Matrix, zeros, eye

sys.path.insert(0, '/home/agent/projects/proofs/wake302')
import io, contextlib

P_MOD = 2**31 - 1


# ============================================================
# Build A ⊂ End(V^⊗N) using wake302 scaffold
# ============================================================

def build_A_as_subalgebra(n: int, N: int, verbose=True):
    """Build A = image(H_N(0) → End(V^⊗N)) as a subalgebra of End(V).
    Returns:
        dV: int, dim V^⊗N
        dA: int, dim A
        A_basis: list of sympy Matrices (dV x dV), basis of A in End(V), row-action.
        T_row: list of N-1 sympy matrices, generators T_i.
    """
    import cm_reflexivity_scaled as cm
    f = io.StringIO()
    with contextlib.redirect_stdout(f):
        WORDS, widx, dV, T_row = cm.build_V(n, N, quiet=True)

    # Enumerate reduced words for each perm, compute rho(sigma)
    import itertools
    PERMS = [tuple(p) for p in itertools.permutations(range(1, N + 1))]

    reduced_word = {tuple(range(1, N + 1)): []}
    frontier = [tuple(range(1, N + 1))]
    while frontier:
        new_frontier = []
        for sigma in frontier:
            for i in range(1, N):
                new_perm = []
                for v in sigma:
                    if v == i:
                        new_perm.append(i + 1)
                    elif v == i + 1:
                        new_perm.append(i)
                    else:
                        new_perm.append(v)
                new_perm = tuple(new_perm)
                if new_perm not in reduced_word:
                    reduced_word[new_perm] = [i] + reduced_word[sigma]
                    new_frontier.append(new_perm)
        frontier = new_frontier
    assert len(reduced_word) == len(PERMS)

    # rho(sigma) on row vectors: product T_row[i_1] * T_row[i_2] * ... in word order
    rho_mats = []
    for sigma in PERMS:
        rw = reduced_word[sigma]
        M = sp.eye(dV)
        for j in rw:
            M = M * T_row[j - 1]
        rho_mats.append(M)

    # Find an independent subset: greedy
    dV2 = dV * dV
    cur_rank = 0
    pivot_matrix = np.zeros((0, dV2), dtype=np.int64)
    pivot_cols = []
    A_basis = []
    A_basis_perms = []

    # Start with identity (critical: we want 1 ∈ A_basis)
    id_M = sp.eye(dV)
    v = np.array([int(id_M[r, c]) % P_MOD for r in range(dV) for c in range(dV)], dtype=np.int64)
    pcs = _add_to_basis(v, pivot_matrix, pivot_cols)
    if pcs is not None:
        pivot_matrix, pivot_cols = pcs
        A_basis.append(id_M)
        A_basis_perms.append(tuple(range(1, N + 1)))
        cur_rank = len(pivot_cols)

    for sigma, img in zip(PERMS, rho_mats):
        if sigma == tuple(range(1, N + 1)):
            continue
        v = np.array([int(img[r, c]) % P_MOD for r in range(dV) for c in range(dV)], dtype=np.int64)
        pcs = _add_to_basis(v, pivot_matrix, pivot_cols)
        if pcs is not None:
            pivot_matrix, pivot_cols = pcs
            A_basis.append(img)
            A_basis_perms.append(sigma)

    dA = len(A_basis)
    if verbose:
        print(f"[build_A] dim V = {dV}, dim A = {dA}", flush=True)
    return dV, dA, A_basis, T_row


def _add_to_basis(v: np.ndarray, pivot_matrix: np.ndarray, pivot_cols: list):
    """Try to add v to the RREF-pivot basis. Returns (new_pivot_matrix, new_pivot_cols) on success,
    else None (v was a linear combination of existing rows)."""
    v = v.copy() % P_MOD
    # Reduce v against pivot_matrix
    for row_idx, pcol in enumerate(pivot_cols):
        c = int(v[pcol])
        if c:
            v = (v - c * pivot_matrix[row_idx]) % P_MOD
    nz = np.flatnonzero(v)
    if len(nz) == 0:
        return None
    pcol = int(nz[0])
    inv = pow(int(v[pcol]), P_MOD - 2, P_MOD)
    v = (v * inv) % P_MOD
    # Reduce existing pivot rows against this new row (keep RREF)
    new_pivot_matrix = np.vstack([pivot_matrix, v[None, :]])
    new_pivot_cols = pivot_cols + [pcol]
    # Backward sweep: zero out column pcol in the OTHER rows
    for row_idx in range(len(new_pivot_matrix) - 1):
        c = int(new_pivot_matrix[row_idx, pcol])
        if c:
            new_pivot_matrix[row_idx] = (new_pivot_matrix[row_idx] - c * v) % P_MOD
    return new_pivot_matrix, new_pivot_cols


# ============================================================
# Build mult table of A in F_p
# ============================================================

def build_mult_table(A_basis, dV):
    """Returns s×s×s int array mult_table where
       mult_table[i, j, k] = coef of basis_k in basis_i * basis_j (over F_p).
    Also returns basis_flat (dV² × s) RREF-friendly representation."""
    s = len(A_basis)
    dV2 = dV * dV
    basis_flat = np.zeros((dV2, s), dtype=np.int64)
    for j, M in enumerate(A_basis):
        v = np.array([int(M[r, c]) % P_MOD for r in range(dV) for c in range(dV)], dtype=np.int64)
        basis_flat[:, j] = v

    # Precompute RREF of basis_flat for fast coord extraction
    # For each product basis_i * basis_j, solve basis_flat @ x = prod_v
    # Use an augmented RREF trick
    mult_table = np.zeros((s, s, s), dtype=np.int64)
    # Precompute pseudo-inverse: since basis_flat has rank s, left-inverse exists.
    # Easier: use sympy once per column batch.
    # Fast approach: batch all s² products at once.
    for i in range(s):
        for j in range(s):
            prod = A_basis[i] * A_basis[j]
            prod_v = np.array([int(prod[r, c]) % P_MOD for r in range(dV) for c in range(dV)], dtype=np.int64)
            x = _solve_basis_flat(basis_flat, prod_v, s)
            mult_table[i, j, :] = x
    return mult_table, basis_flat


def _solve_basis_flat(basis_flat, prod_v, s):
    """Solve basis_flat @ x = prod_v mod P_MOD. basis_flat has full column rank s."""
    aug = np.column_stack([basis_flat.copy(), prod_v.copy()]) % P_MOD
    nr, nc = aug.shape
    cur = 0
    pivot_cols = []
    pivot_rows = []
    for col in range(s):
        if cur >= nr:
            break
        sub = aug[cur:, col]
        nz_rel = np.flatnonzero(sub)
        if len(nz_rel) == 0:
            continue
        nz = cur + int(nz_rel[0])
        if nz != cur:
            tmp = aug[cur].copy(); aug[cur] = aug[nz]; aug[nz] = tmp
        inv = pow(int(aug[cur, col]), P_MOD - 2, P_MOD)
        aug[cur] = (aug[cur] * inv) % P_MOD
        for r in range(nr):
            if r == cur:
                continue
            c = int(aug[r, col])
            if c:
                aug[r] = (aug[r] - c * aug[cur]) % P_MOD
        pivot_cols.append(col)
        pivot_rows.append(cur)
        cur += 1
    x = np.zeros(s, dtype=np.int64)
    for pr, pc in zip(pivot_rows, pivot_cols):
        x[pc] = int(aug[pr, s]) % P_MOD
    return x


# ============================================================
# Compute rad(A) via trace-of-left-mult algorithm
# ============================================================

def left_mult_matrices(mult_table, s):
    """L[a][i, j] = coef of basis_i in basis_a * basis_j."""
    # mult_table[a, j, i] = coef of basis_i in basis_a * basis_j
    L = mult_table.transpose(0, 2, 1).copy()  # L[a, i, j] = mult_table[a, j, i]
    return L


def compute_radical(mult_table, s):
    """rad(A) via Friedl-Rónyai: rad = ker of bilinear form B(a,b) = Tr(L_{ab}) when
    char k = 0 or char > dim A. Our prime p=2^31-1 >> dim A ≤ 24.

    Output: radical basis (RREF rows, each is s-dim coord vector in A).
    """
    L = left_mult_matrices(mult_table, s)  # L[a] is s×s
    # Compute Gram matrix G[a, b] = Tr(L_{ab}) = Tr(L_a · L_b) = sum_{i,j} L_a[i,j] L_b[j,i]
    # since L_{ab} = L_a L_b and trace is sum of diagonals.
    G = np.zeros((s, s), dtype=np.int64)
    for a in range(s):
        for b in range(s):
            # Tr(L_a · L_b) = sum_i sum_j L_a[i,j] L_b[j,i]
            G[a, b] = int(np.sum((L[a].astype(np.int64) * L[b].astype(np.int64).T) % P_MOD) % P_MOD)
    G %= P_MOD
    # Kernel of G is the radical
    # Actually: rad = {a : Tr(L_{ab}) = 0 for all b} = left-kernel (= right-kernel if symmetric).
    # Is Tr(L_{ab}) symmetric in (a,b)? Tr(L_{ab}) = Tr(L_a L_b). Trace of product is
    # symmetric: Tr(XY) = Tr(YX). So G is symmetric, kernel is both sides.
    nspace = _kernel_basis(G, P_MOD)
    return nspace  # (dim_rad, s) matrix of basis vectors


def _kernel_basis(M, pmod):
    M = M.copy() % pmod
    nr, nc = M.shape
    pivot_cols = []
    pivot_rows = []
    cur = 0
    for col in range(nc):
        if cur >= nr:
            break
        sub = M[cur:, col]
        nz_rel = np.flatnonzero(sub)
        if len(nz_rel) == 0:
            continue
        nz = cur + int(nz_rel[0])
        if nz != cur:
            tmp = M[cur].copy(); M[cur] = M[nz]; M[nz] = tmp
        inv = pow(int(M[cur, col]), pmod - 2, pmod)
        M[cur] = (M[cur] * inv) % pmod
        for r in range(nr):
            if r == cur:
                continue
            c = int(M[r, col])
            if c:
                M[r] = (M[r] - c * M[cur]) % pmod
        pivot_cols.append(col)
        pivot_rows.append(cur)
        cur += 1
    pc_set = set(pivot_cols)
    free_cols = [c for c in range(nc) if c not in pc_set]
    nf = len(free_cols)
    nspace = np.zeros((nf, nc), dtype=np.int64)
    for i, f in enumerate(free_cols):
        nspace[i, f] = 1
        for row_idx, pcol in enumerate(pivot_cols):
            nspace[i, pcol] = (-int(M[row_idx, f])) % pmod
    return nspace


# ============================================================
# Find primitive idempotents of A/rad (which is commutative semisimple)
# ============================================================

def primitive_idempotents_of_quotient(mult_table, s, rad_basis):
    """A/rad is commutative semisimple ≅ k^r. Find its primitive idempotents.

    Approach: pick generic element z in A/rad, compute L_z on A/rad (r×r matrix),
    find its eigenvalues (should be r distinct eigenvalues for generic z),
    extract eigenprojectors via Lagrange interpolation.

    Returns: list of r vectors in F_p^s, each representing a primitive idempotent
    (well-defined mod rad, we return a specific lift to A).
    """
    dim_rad = rad_basis.shape[0]
    r = s - dim_rad  # dim A/rad

    if r == 0:
        return []
    if r == 1:
        # A/rad is just k, with idempotent = identity (basis element 0)
        e = np.zeros(s, dtype=np.int64)
        e[0] = 1
        return [e]

    # Step 1: Find basis of A/rad as a quotient.
    # A/rad is spanned by A-basis modulo rad. Use RREF to pick coset reps.
    # rad_basis is in RREF (from _kernel_basis). pivot cols of rad are the "rad coordinates"
    # free cols are the quotient coordinates.
    # But _kernel_basis returns free-col-indicator rows. Let's recompute cleanly.

    # Use the pivot structure of rad: perform RREF on rad_basis and extract pivot cols.
    rad_rref, pivots = _rref_with_pivots(rad_basis.copy(), P_MOD)
    assert len(pivots) == dim_rad
    pc_set = set(pivots)
    quot_cols = [c for c in range(s) if c not in pc_set]  # r coordinates
    assert len(quot_cols) == r

    def project_to_quot(v):
        """Given v ∈ F_p^s (a vector in A), reduce mod rad and return F_p^r coordinates in quot_cols."""
        v = v.copy() % P_MOD
        for row_idx, pcol in enumerate(pivots):
            c = int(v[pcol])
            if c:
                v = (v - c * rad_rref[row_idx]) % P_MOD
        return v[quot_cols].copy()

    def lift_from_quot(w):
        """Given w ∈ F_p^r (quot coords), return v ∈ F_p^s with v[quot_cols] = w, v[pivots] = 0."""
        v = np.zeros(s, dtype=np.int64)
        v[quot_cols] = w
        return v

    # Step 2: Build left-mult operator on A/rad for a generic z.
    L = left_mult_matrices(mult_table, s)
    # Multiplication in A/rad: for a, b ∈ A/rad, pick lifts ã, b̃ ∈ A and compute ã·b̃ mod rad.
    # L_a (on A/rad): L_a_quot[quot_cols, quot_cols] induced from L_a on A restricted to quot cosets.

    # Pick a random z = linear combination of basis elements
    import random
    random.seed(42)
    tried = 0
    while True:
        tried += 1
        if tried > 50:
            raise RuntimeError("could not find generic element with distinct eigenvalues")
        z_coord = np.array([random.randint(1, P_MOD - 1) for _ in range(s)], dtype=np.int64)
        # Compute L_z = sum_a z_coord[a] * L[a]  as s×s matrix
        Lz = np.zeros((s, s), dtype=np.int64)
        for a in range(s):
            if z_coord[a]:
                Lz = (Lz + z_coord[a] * L[a]) % P_MOD
        Lz %= P_MOD
        # Restrict to A/rad: Lz acts on A, but mod rad descends to a map A/rad → A/rad.
        # Compute Lz_quot = r×r matrix:
        Lz_quot = np.zeros((r, r), dtype=np.int64)
        for col_idx, qc in enumerate(quot_cols):
            # Lz applied to basis vector e_{qc}
            v = Lz[:, qc].copy() % P_MOD  # result in A
            v_q = project_to_quot(v)
            Lz_quot[:, col_idx] = v_q
        Lz_quot %= P_MOD

        # Factor characteristic polynomial of Lz_quot over F_p
        # If distinct roots, we're done.
        charpoly_coeffs = _charpoly_modp(Lz_quot, P_MOD)
        roots = _roots_in_fp(charpoly_coeffs, P_MOD)
        if len(roots) == r and len(set(roots)) == r:
            break

    # Step 3: Build eigenprojectors via Lagrange interpolation
    # For each eigenvalue λ_i, the projector is P_i = prod_{j≠i} (Lz_quot - λ_j I) / (λ_i - λ_j)
    # evaluated as a matrix. Then P_i is the primitive idempotent in A/rad corresponding to λ_i.
    idempotents_quot = []  # list of r vectors in F_p^r
    I_r = np.eye(r, dtype=np.int64)
    for i, lam_i in enumerate(roots):
        proj = I_r.copy()
        denom = 1
        for j, lam_j in enumerate(roots):
            if j == i:
                continue
            proj = _modp_matmul(proj, (Lz_quot - lam_j * I_r) % P_MOD, P_MOD)
            denom = (denom * ((lam_i - lam_j) % P_MOD)) % P_MOD
        inv_denom = pow(denom, P_MOD - 2, P_MOD)
        proj = (proj * inv_denom) % P_MOD
        # proj is now the idempotent of A/rad corresponding to eigenvalue λ_i.
        # Encode as a vector: proj sends 1 ∈ A/rad to e_i ∈ A/rad.
        # In our quot-coord basis, "1" is the projection of identity (basis element 0 of A).
        one_quot = project_to_quot(np.eye(1, s, dtype=np.int64)[0] * 0 + _unit_s(s, 0))
        # one_quot is r-dim; apply proj
        e_quot = (proj @ one_quot) % P_MOD
        idempotents_quot.append(e_quot)

    # Lift to A: each e_quot → v in F_p^s via lift_from_quot
    idempotents_lifted = [lift_from_quot(e) for e in idempotents_quot]
    return idempotents_lifted


def _unit_s(s, i):
    v = np.zeros(s, dtype=np.int64)
    v[i] = 1
    return v


def _modp_matmul(A, B, pmod):
    # Avoid overflow: each entry < pmod ≈ 2^31; product < 2^62; sum of K such < K·2^62.
    # For int64 safety need K·2^62 < 2^63, i.e., K < 2. So we MUST reduce entries first
    # and then... actually since entries are already < 2^31, products fit in int64 (< 2^62)
    # but sums of >2 don't. Use object dtype (Python ints) to be safe for small sizes.
    An = A.astype(np.int64) % pmod
    Bn = B.astype(np.int64) % pmod
    # If sizes are small (≤ a few hundred), use python int matmul row-by-row with mod.
    M, K = An.shape
    _, N = Bn.shape
    out = np.zeros((M, N), dtype=np.int64)
    for i in range(M):
        row = An[i]  # (K,)
        for j in range(N):
            col = Bn[:, j]
            # Compute sum_k row[k] * col[k] mod pmod, each term fits in int64, sum reduced as we go
            acc = 0
            for k in range(K):
                acc = (acc + int(row[k]) * int(col[k])) % pmod
            out[i, j] = acc
    return out


def _rref_with_pivots(M, pmod):
    M = M.copy() % pmod
    nr, nc = M.shape
    pivot_cols = []
    cur = 0
    for col in range(nc):
        if cur >= nr:
            break
        sub = M[cur:, col]
        nz_rel = np.flatnonzero(sub)
        if len(nz_rel) == 0:
            continue
        nz = cur + int(nz_rel[0])
        if nz != cur:
            tmp = M[cur].copy(); M[cur] = M[nz]; M[nz] = tmp
        inv = pow(int(M[cur, col]), pmod - 2, pmod)
        M[cur] = (M[cur] * inv) % pmod
        for r in range(nr):
            if r == cur:
                continue
            c = int(M[r, col])
            if c:
                M[r] = (M[r] - c * M[cur]) % pmod
        pivot_cols.append(col)
        cur += 1
    return M[:len(pivot_cols)], pivot_cols


def _charpoly_modp(M, pmod):
    """Compute char poly of r×r matrix M via sympy (for small r)."""
    r = M.shape[0]
    Ms = sp.Matrix(r, r, lambda i, j: int(M[i, j]))
    x = sp.symbols('x')
    cp = (Ms - x * sp.eye(r)).det()
    # Expand coefficients mod pmod
    cp = sp.Poly(cp, x)
    coeffs = cp.all_coeffs()  # highest to lowest
    return [int(c) % pmod for c in coeffs]


def _roots_in_fp(coeffs, pmod):
    """Find all roots in F_p of polynomial with coeffs (highest first)."""
    deg = len(coeffs) - 1
    # Brute force for very small char poly: evaluate at all F_p... no, p is huge.
    # Use sympy for factoring over F_p.
    x = sp.symbols('x')
    poly = sum(coeffs[i] * x**(deg - i) for i in range(deg + 1))
    poly = sp.Poly(poly, x, modulus=pmod)
    factors = poly.factor_list()
    roots = []
    for fac, mult in factors[1]:
        if fac.degree() == 1:
            # linear: a*x + b has root -b/a
            a = int(fac.nth(1))
            b = int(fac.nth(0))
            root = (-b * pow(a, pmod - 2, pmod)) % pmod
            for _ in range(mult):
                roots.append(root)
    return roots


# ============================================================
# Lift idempotents from A/rad to A via Newton iteration
# ============================================================

def lift_idempotent(e_coord, mult_table, s, max_iter=50):
    """Given e_coord ∈ F_p^s with image in A/rad an idempotent, iterate
       e → 3e² - 2e³
    until e² = e in A. Converges in O(log(nilpotency class)) steps.
    """
    e = e_coord.copy() % P_MOD
    for it in range(max_iter):
        e2 = _mult_in_A(e, e, mult_table, s)
        diff = (e2 - e) % P_MOD
        if not np.any(diff):
            return e
        # Newton update: e_new = 3e² - 2e³ = e² (3 - 2e)
        e3 = _mult_in_A(e2, e, mult_table, s)
        e = (3 * e2 - 2 * e3) % P_MOD
    # Last check
    e2 = _mult_in_A(e, e, mult_table, s)
    if np.any((e2 - e) % P_MOD):
        raise RuntimeError(f"idempotent lift failed to converge in {max_iter} iters")
    return e


def _newton_lift_orthogonal(e_init, mult_table, s, amb, max_iter=50):
    """Newton iterate e_{n+1} = 3e² - 2e³ to lift idempotent, keeping result in amb·A·amb
    at every step. amb is an idempotent in A. We re-project after each step to be safe.
    """
    e = e_init.copy() % P_MOD
    # Sanity: project into amb·A·amb
    e = _mult_in_A(_mult_in_A(amb, e, mult_table, s), amb, mult_table, s)
    for it in range(max_iter):
        e2 = _mult_in_A(e, e, mult_table, s)
        diff = (e2 - e) % P_MOD
        if not np.any(diff):
            return e
        e3 = _mult_in_A(e2, e, mult_table, s)
        e_new = (3 * e2 - 2 * e3) % P_MOD
        # Re-project to amb·A·amb (idempotent amb)
        e_new = _mult_in_A(_mult_in_A(amb, e_new, mult_table, s), amb, mult_table, s)
        e = e_new
    e2 = _mult_in_A(e, e, mult_table, s)
    if np.any((e2 - e) % P_MOD):
        raise RuntimeError(f"orthogonal idempotent lift failed to converge in {max_iter} iters")
    return e


def _mult_in_A(a_coord, b_coord, mult_table, s):
    """Given two coord vectors a, b ∈ F_p^s, compute a * b in A as coord vector.
    (a*b)[k] = sum_{i,j} a[i] b[j] mult_table[i, j, k].

    We reduce mod P after each i-step to avoid int64 overflow. Each term
    a[i] * mt[i, j, k] fits in int64 (<2^62), and we take mod after accumulating
    one slice, keeping tmp < 2^62 bounded."""
    a = np.asarray(a_coord, dtype=np.int64) % P_MOD
    b = np.asarray(b_coord, dtype=np.int64) % P_MOD
    mt = np.asarray(mult_table, dtype=np.int64)
    tmp = np.zeros((s, s), dtype=np.int64)
    for i in range(s):
        ai = int(a[i])
        if ai == 0:
            continue
        tmp = (tmp + ai * mt[i]) % P_MOD
    # Now tmp[j, k] = sum_i a[i] mt[i, j, k] mod P, entries < P.
    # Final: res[k] = sum_j b[j] * tmp[j, k] mod P.
    res = np.zeros(s, dtype=np.int64)
    for j in range(s):
        bj = int(b[j])
        if bj == 0:
            continue
        res = (res + bj * tmp[j]) % P_MOD
    return res


# ============================================================
# Build left-action of A on V (for the Rieffel test on V)
# ============================================================

def left_action_on_V(a_coord, A_basis, dV):
    """Convert A-element (coord vector in F_p^s) to its left-action matrix on V (dV × dV, mod p).
    In the scaffold convention, A_basis[a] acts by row-multiplication: (row w) · M = (a · v_w)^T.
    So for LEFT action on column vectors: M_a acts by M_a[r, c] interpreted as (M_a^T) left-mult.
    But both representations are isomorphic as k-vector spaces. For our Rieffel test we just need
    image(e_i) in End(V). Action = sum a_coord[k] * A_basis[k] (as a matrix on V).
    """
    M = np.zeros((dV, dV), dtype=np.int64)
    s = len(A_basis)
    for k in range(s):
        if a_coord[k]:
            Mk = np.array([[int(A_basis[k][i, j]) % P_MOD for j in range(dV)] for i in range(dV)], dtype=np.int64)
            M = (M + a_coord[k] * Mk) % P_MOD
    return M


# ============================================================
# Rieffel gate test
# ============================================================

def rieffel_gate(n, N, verbose=True):
    """Full test at (n, N). Returns dict with results."""
    t_total = time.time()
    results = {'n': n, 'N': N}

    # 1. Build A
    if verbose:
        print(f"\n{'='*60}\n(n, N) = ({n}, {N})  — Rieffel gate\n{'='*60}", flush=True)
    dV, dA, A_basis, T_row = build_A_as_subalgebra(n, N, verbose=verbose)
    results['dim_V'] = dV
    results['dim_A'] = dA

    # 2. Mult table
    t0 = time.time()
    if verbose:
        print(f"[mult] building mult table...", flush=True)
    mult_table, basis_flat = build_mult_table(A_basis, dV)
    if verbose:
        print(f"[mult]   done in {time.time()-t0:.1f}s", flush=True)

    # 3. Compute radical
    t0 = time.time()
    rad_basis = compute_radical(mult_table, dA)
    dim_rad = rad_basis.shape[0]
    results['dim_rad'] = int(dim_rad)
    results['dim_A_over_rad'] = int(dA - dim_rad)
    if verbose:
        print(f"[rad] dim rad(A) = {dim_rad}, dim A/rad = {dA - dim_rad}, time={time.time()-t0:.1f}s", flush=True)

    # 4. Primitive idempotents of A/rad
    t0 = time.time()
    idemp_quot = primitive_idempotents_of_quotient(mult_table, dA, rad_basis)
    r = len(idemp_quot)
    results['num_primitive_idempotents'] = r
    if verbose:
        print(f"[idem] {r} primitive idempotents in A/rad, time={time.time()-t0:.1f}s", flush=True)

    # 5. Lift to A sequentially, ensuring orthogonality.
    # Standard algorithm: lift e_1, then project subsequent lifts into (1-e_1)A(1-e_1), etc.
    t0 = time.time()
    lifted_idemp = []
    partial_one = np.zeros(dA, dtype=np.int64); partial_one[0] = 1  # 1_A
    for idx, e_quot in enumerate(idemp_quot):
        # Current "ambient identity" = 1 - sum of previously lifted
        amb = partial_one.copy()
        for prev in lifted_idemp:
            amb = (amb - prev) % P_MOD
        # Conjugate initial lift into amb * A * amb: start with amb * e_quot_lift * amb
        e_init = e_quot.copy() % P_MOD
        # Project into amb * A * amb: replace e_init with amb * e_init * amb
        tmp = _mult_in_A(amb, e_init, mult_table, dA)
        e_init = _mult_in_A(tmp, amb, mult_table, dA)
        # Now Newton-lift within A (should stay in amb * A * amb automatically because
        # 3e² - 2e³ is in the subalgebra generated by e plus identity of ambient).
        # Actually Newton may need the ambient identity: use modified update
        # e_new = 3e² - 2e³, still within amb*A*amb if we restricted properly.
        e = _newton_lift_orthogonal(e_init, mult_table, dA, amb)
        lifted_idemp.append(e)
    if verbose:
        print(f"[lift] all idempotents lifted to A in time={time.time()-t0:.1f}s", flush=True)

    # Sanity: orthogonality and sum
    sum_e = np.zeros(dA, dtype=np.int64)
    for e in lifted_idemp:
        sum_e = (sum_e + e) % P_MOD
    # sum should equal 1_A = basis_elem[0] (identity by construction)
    expected_one = np.zeros(dA, dtype=np.int64)
    expected_one[0] = 1
    sum_minus_one = (sum_e - expected_one) % P_MOD
    sum_is_one = not np.any(sum_minus_one)
    results['idempotents_sum_to_one'] = bool(sum_is_one)
    if verbose:
        print(f"[lift]   idempotents sum to 1_A: {sum_is_one}", flush=True)

    # Orthogonality
    orthog = True
    for i in range(r):
        for j in range(i + 1, r):
            prod = _mult_in_A(lifted_idemp[i], lifted_idemp[j], mult_table, dA)
            if np.any(prod):
                orthog = False
                break
    results['idempotents_orthogonal'] = bool(orthog)
    if verbose:
        print(f"[lift]   idempotents orthogonal: {orthog}", flush=True)

    # 6. Compute Ae_i as left A-module: dim = dim(Ae_i) = rank of the linear map A → A, a ↦ a·e_i
    # = rank of right-mult-by-e_i. Equivalently: dim of span of {basis_k * e_i : k}
    proj_dims = []
    for i, e in enumerate(lifted_idemp):
        # Compute basis_k * e for each k, find rank.
        cols = np.zeros((dA, dA), dtype=np.int64)
        for k in range(dA):
            ek = _unit_s(dA, k)
            prod = _mult_in_A(ek, e, mult_table, dA)
            cols[:, k] = prod
        # Rank of cols
        rk = _rank_modp(cols.copy(), P_MOD)
        proj_dims.append(int(rk))
    results['indec_projective_dims'] = sorted(proj_dims, reverse=True)
    if verbose:
        print(f"[P_i] indec projective dims (left A-modules): {sorted(proj_dims, reverse=True)}", flush=True)

    # 7. Rieffel gate: does every indec projective appear as summand of V?
    # Equivalent test: for each primitive e_i, is e_i · V not ⊂ rad(A) · V?
    # Compute rad(A) · V ⊂ V as k-vector subspace, and e_i · V's image.

    # Build left-action of each A-basis element on V (as column action = row-action matrix transposed)
    # Using row-action convention: v·M for row v. For LEFT action on column vectors: x ↦ M^T · x.
    # We'll use COLUMN action: action of a ∈ A on col vector v is M_a^T · v.
    # So "image of a in End(V)" as acting on columns is M_a^T.
    # Then "a · V" = image(M_a^T) = column span of M_a^T = row span of M_a (as a set of vectors in F_p^dV).

    # Compute rad·V: union of (row span of M_r) for each rad basis element r ∈ A.
    if verbose:
        print(f"[rad_V] computing rad(A) · V ...", flush=True)
    t0 = time.time()
    rad_V_rows = []
    for rv in rad_basis:
        # rv is a coord vector in F_p^dA
        M_r = _build_matrix_from_coord(rv, A_basis, dV)  # dV × dV, row-action
        # rad · V (left action) = column span of M_r^T = row span of M_r
        # But "rad · V" as a left-module action should include all a · v for a ∈ rad, v ∈ V.
        # In left-action convention: a·v (col vec) = M_a^T · v. Image = col span of M_a^T = row span of M_a.
        # So rad·V = sum of row spans of M_r for r in a basis of rad.
        # We also need rad·V to include a·v for ALL a ∈ rad (not just basis). But since rad is
        # a subspace and action is linear, taking row-space of each basis element and summing is right.
        # Actually more: rad·V includes r·v for r ∈ rad, v ∈ V. Since each r is a lin combo of basis,
        # r·v is a lin combo of (basis)·v. So rad·V = span over all basis r of (M_r)^T applied to V
        # = span of columns of M_r^T = span of rows of M_r (as length-dV vectors, dV such vectors per basis r).
        for row in M_r:
            rad_V_rows.append(row.copy() % P_MOD)

    if rad_V_rows:
        rad_V_mat = np.array(rad_V_rows, dtype=np.int64)
    else:
        rad_V_mat = np.zeros((0, dV), dtype=np.int64)

    # RREF to find dim rad·V
    rad_V_rref, rad_V_pivots = _rref_with_pivots(rad_V_mat.copy(), P_MOD)
    dim_rad_V = len(rad_V_pivots)
    results['dim_rad_V'] = int(dim_rad_V)
    if verbose:
        print(f"[rad_V]   dim rad(A) · V = {dim_rad_V} (in V of dim {dV}), time={time.time()-t0:.1f}s", flush=True)

    # For each primitive e_i, check: e_i · V ⊂ rad(A)·V?
    # Pass iff NOT ⊂.
    rieffel_pass = True
    e_V_in_rad_V = []
    for i, e in enumerate(lifted_idemp):
        M_e = _build_matrix_from_coord(e, A_basis, dV)
        # e · V (left action) = row span of M_e
        e_V_rows = M_e % P_MOD
        # Check if every row of e_V_rows is in span(rad_V_rref).
        # For each row, reduce against rad_V_rref using pivots; if nonzero residue, not contained.
        all_in = True
        for row in e_V_rows:
            v = row.copy() % P_MOD
            for row_idx, pcol in enumerate(rad_V_pivots):
                c = int(v[pcol])
                if c:
                    v = (v - c * rad_V_rref[row_idx]) % P_MOD
            if np.any(v):
                all_in = False
                break
        e_V_in_rad_V.append(bool(all_in))
        if all_in:
            rieffel_pass = False
            if verbose:
                print(f"[Rieffel] PRIMITIVE e_{i}: e·V ⊂ rad·V — GATE FAILS for this idempotent", flush=True)
        else:
            if verbose:
                print(f"[Rieffel] primitive e_{i}: e·V not ⊂ rad·V — this projective DOES appear in V", flush=True)

    results['e_V_contained_in_rad_V'] = e_V_in_rad_V
    results['rieffel_gate_pass'] = bool(rieffel_pass)
    results['total_time_s'] = float(time.time() - t_total)
    if verbose:
        print(f"\n[RESULT] (n={n}, N={N}): Rieffel gate {'PASS' if rieffel_pass else 'FAIL'}", flush=True)
        print(f"[RESULT] total time: {results['total_time_s']:.1f}s", flush=True)

    return results


def _build_matrix_from_coord(coord, A_basis, dV):
    """Given coord vector in F_p^|A_basis|, return the dV×dV matrix sum coord[k] * A_basis[k] mod P_MOD."""
    s = len(A_basis)
    M = np.zeros((dV, dV), dtype=np.int64)
    for k in range(s):
        if coord[k]:
            Mk = np.array([[int(A_basis[k][i, j]) % P_MOD for j in range(dV)] for i in range(dV)], dtype=np.int64)
            M = (M + coord[k] * Mk) % P_MOD
    return M


def _rank_modp(M, pmod):
    _, pivots = _rref_with_pivots(M, pmod)
    return len(pivots)


# ============================================================
# Main
# ============================================================

if __name__ == "__main__":
    all_results = []
    for n, N in [(2, 3), (2, 4)]:
        try:
            res = rieffel_gate(n, N, verbose=True)
            all_results.append(res)
        except Exception as e:
            import traceback
            traceback.print_exc()
            all_results.append({'n': n, 'N': N, 'error': str(e)})

    out_path = pathlib.Path('/home/agent/projects/proofs/prove308/rieffel_gate_results.json')
    with open(out_path, 'w') as f:
        json.dump(all_results, f, indent=2)
    print(f"\n[save] results written to {out_path}")
