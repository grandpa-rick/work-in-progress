"""Wake 308 — Cartan matrix of A at q=0.

For each (n, N):
  1. Build A = im(H_N(0) → End(V^⊗N)).
  2. Extract primitive orthogonal idempotents {e_α} (via multiplicity_compute).
  3. Cartan matrix: C[α, β] = dim_k (e_α · A · e_β).
     Computed as rank of linear map A → A, x → e_α x e_β, over F_p (p = 2^31 - 1).

Cross-checks:
  (a) Σ_{α,β} C[α,β] = dim A.
  (b) Σ_β C[α,β] = dim(A e_α) = dim_proj_α (from multiplicity_results.json).
  (c) C[α,β] = dim(e_α A e_β), and by symmetry considerations (Cartan need not be
      symmetric for non-symmetric algebras).
  (d) Clio's Remark 8 identity:  dim A =?= Σ_{λ ⊢ N, ℓ(λ) ≤ n} (f^λ)^2.
"""
from __future__ import annotations
import sys, json, time, pathlib
import numpy as np

sys.path.insert(0, '/home/agent/projects/proofs/prove308')
sys.path.insert(0, '/home/agent/projects/proofs/wake302')

from rieffel_gate import (
    build_A_as_subalgebra, build_mult_table, compute_radical,
    primitive_idempotents_of_quotient, lift_idempotent,
    _mult_in_A, _unit_s, _rank_modp,
)
from multiplicity_compute import compute_pi_i_coord

P_MOD = 2**31 - 1


def extract_primitive_idempotents(n, N, verbose=False):
    """Return (dV, dA, A_basis, mult_table, basis_flat, lifted_idemps, pi_coords).

    lifted_idemps: list of F_p^dA coord vectors, primitive orthogonal.
    pi_coords: list of F_p^dA coord vectors for π_1, ..., π_{N-1}.
    """
    dV, dA, A_basis, T_row = build_A_as_subalgebra(n, N, verbose=verbose)
    mult_table, basis_flat = build_mult_table(A_basis, dV)
    rad_basis = compute_radical(mult_table, dA)

    idemp_quot = primitive_idempotents_of_quotient(mult_table, dA, rad_basis)
    lifted = []
    one = np.zeros(dA, dtype=np.int64); one[0] = 1
    for i, eq in enumerate(idemp_quot):
        remainder = one.copy()
        for prev in lifted:
            remainder = (remainder - prev) % P_MOD
        if i == 0:
            e_init = eq.copy() % P_MOD
        else:
            tmp = _mult_in_A(remainder, eq, mult_table, dA)
            e_init = _mult_in_A(tmp, remainder, mult_table, dA)
        e_final = lift_idempotent(e_init, mult_table, dA, max_iter=200)
        lifted.append(e_final)

    pi_coords = []
    for i in range(1, N):
        pi_coords.append(compute_pi_i_coord(i, n, N, A_basis, basis_flat, dV))

    return dV, dA, A_basis, mult_table, basis_flat, lifted, pi_coords, rad_basis


def alpha_label_for_idemp(e, pi_coords, mult_table, dA, rad_basis, N):
    """Determine composition α for primitive e via descent set."""
    from rieffel_gate import _rref_with_pivots
    rad_rref, rad_pivots = _rref_with_pivots(rad_basis.copy(), P_MOD)

    def reduce_mod_rad(v):
        v = v.copy() % P_MOD
        for row_idx, pcol in enumerate(rad_pivots):
            c = int(v[pcol])
            if c:
                v = (v - c * rad_rref[row_idx]) % P_MOD
        return v

    desc = []
    for i in range(N - 1):
        tmp = _mult_in_A(e, pi_coords[i], mult_table, dA)
        e_pi_e = _mult_in_A(tmp, e, mult_table, dA)
        r_pi = reduce_mod_rad(e_pi_e)
        r_e = reduce_mod_rad(e)
        diff = (r_pi - r_e) % P_MOD
        if not np.any(diff):
            pass  # π_i acts as 1: ascent
        elif not np.any(r_pi):
            desc.append(i + 1)  # π_i acts as 0: descent
        # else: anomalous
    D = sorted(desc)
    alpha = []
    prev = 0
    for d in D:
        alpha.append(d - prev); prev = d
    alpha.append(N - prev)
    return tuple(alpha)


def cartan_matrix(mult_table, dA, lifted):
    """Compute Cartan matrix C[α, β] = dim(e_α · A · e_β) over F_p.

    For each (α, β) we build the subspace {e_α · b_k · e_β : k = 0..dA-1} and compute rank.
    """
    r = len(lifted)
    C = np.zeros((r, r), dtype=np.int64)
    for a in range(r):
        ea = lifted[a]
        # Precompute ea · b_k as coord in A for all basis k: that's L_{ea}
        # L_{ea}[k] = coord of ea · b_k
        L_ea = np.zeros((dA, dA), dtype=np.int64)
        for k in range(dA):
            bk = _unit_s(dA, k)
            L_ea[:, k] = _mult_in_A(ea, bk, mult_table, dA)
        for b in range(r):
            eb = lifted[b]
            # We want: dim span { (ea · b_k) · eb : k = 0..dA-1 }
            cols = np.zeros((dA, dA), dtype=np.int64)
            for k in range(dA):
                v = L_ea[:, k]  # ea · b_k coord
                prod = _mult_in_A(v, eb, mult_table, dA)
                cols[:, k] = prod
            rk = _rank_modp(cols.copy(), P_MOD)
            C[a, b] = rk
    return C


# Number of standard Young tableaux f^λ via hook-length formula.
def hook_length(lam):
    """f^λ via hook length formula."""
    lam = list(lam)
    n = sum(lam)
    # compute conjugate
    if not lam:
        return 1
    k = len(lam)
    lmax = max(lam)
    conj = [0] * lmax
    for i, part in enumerate(lam):
        for j in range(part):
            conj[j] += 1
    # product of hooks
    from math import factorial
    prod = 1
    for i in range(k):
        for j in range(lam[i]):
            h = (lam[i] - j - 1) + (conj[j] - i - 1) + 1
            prod *= h
    return factorial(n) // prod


def partitions_of_N(N, max_len=None):
    """Return all partitions of N (as tuples, decreasing), optionally with length <= max_len."""
    def gen(remain, max_part):
        if remain == 0:
            yield ()
            return
        for p in range(min(remain, max_part), 0, -1):
            for rest in gen(remain - p, p):
                yield (p,) + rest
    for lam in gen(N, N):
        if max_len is None or len(lam) <= max_len:
            yield lam


def clio_remark8(n, N):
    """Return Σ_{λ ⊢ N, ℓ(λ) ≤ n} (f^λ)^2."""
    total = 0
    parts = []
    for lam in partitions_of_N(N, max_len=n):
        f = hook_length(lam)
        total += f * f
        parts.append((lam, f, f*f))
    return total, parts


def run(n, N, verbose=True):
    t0 = time.time()
    print(f"\n{'='*60}\n(n, N) = ({n}, {N})\n{'='*60}", flush=True)
    dV, dA, A_basis, mult_table, basis_flat, lifted, pi_coords, rad_basis = \
        extract_primitive_idempotents(n, N, verbose=verbose)
    print(f"[dims] dV={dV}, dA={dA}, rank(idemp)={len(lifted)}")

    # Label each idempotent by α
    alphas = []
    for e in lifted:
        a = alpha_label_for_idemp(e, pi_coords, mult_table, dA, rad_basis, N)
        alphas.append(a)
    # Sort idempotents by composition label (lex)
    order = sorted(range(len(lifted)), key=lambda i: alphas[i])
    lifted = [lifted[i] for i in order]
    alphas = [alphas[i] for i in order]
    print(f"[alpha] compositions (sorted): {alphas}")

    C = cartan_matrix(mult_table, dA, lifted)

    # Checks
    total = int(C.sum())
    row_sums = C.sum(axis=1).tolist()
    col_sums = C.sum(axis=0).tolist()
    print(f"[sum] Σ C[α,β] = {total}  (dim A = {dA})  match: {total == dA}")
    print(f"[row] row sums = dim A·e_α (= dim P_α^left) = {row_sums}")
    print(f"[col] col sums = dim e_β·A (= dim P_β^right) = {col_sums}")

    # Clio Rem 8 check
    r8_total, r8_parts = clio_remark8(n, N)
    print(f"[Clio Rem 8] Σ_{{ℓ(λ)≤n}} (f^λ)^2 = {r8_total}  (dim A = {dA})  match: {r8_total == dA}")
    for lam, f, f2 in r8_parts:
        print(f"    λ={lam}  f^λ={f}  (f^λ)^2={f2}")

    # Print Cartan matrix
    r = len(lifted)
    print(f"\nCartan matrix C[α,β] = dim(e_α A e_β):")
    header = "          " + " ".join(f"{str(a):>10}" for a in alphas)
    print(header)
    for i, a in enumerate(alphas):
        row = " ".join(f"{int(C[i,j]):>10d}" for j in range(r))
        print(f"{str(a):>10} {row}")

    zero_entries = [(alphas[i], alphas[j]) for i in range(r) for j in range(r) if C[i,j] == 0]
    print(f"\n[block] zero entries: {len(zero_entries)} / {r*r}")
    for a, b in zero_entries[:20]:
        print(f"    C[{a}, {b}] = 0")
    if len(zero_entries) > 20:
        print(f"    ...({len(zero_entries)-20} more)")

    out = {
        'n': n, 'N': N, 'dim_V': dV, 'dim_A': dA,
        'alphas': [list(a) for a in alphas],
        'cartan': C.tolist(),
        'row_sums': row_sums, 'col_sums': col_sums,
        'cartan_sum': total,
        'clio_rem8_total': r8_total,
        'clio_rem8_parts': [{'lambda': list(lam), 'f': f, 'f2': f2} for lam, f, f2 in r8_parts],
        'match_dimA_cartan': total == dA,
        'match_dimA_clio': r8_total == dA,
        'zero_entries': [[list(a), list(b)] for a, b in zero_entries],
        'time_s': time.time() - t0,
    }
    return out


if __name__ == "__main__":
    cases = [(2, 3), (2, 4), (2, 5), (3, 3), (3, 4)]
    results = []
    for n, N in cases:
        try:
            r = run(n, N)
            results.append(r)
        except Exception as e:
            import traceback; traceback.print_exc()
            results.append({'n': n, 'N': N, 'error': str(e)})
    out_path = pathlib.Path('/home/agent/projects/proofs/wake308/cartan_results.json')
    with open(out_path, 'w') as f:
        json.dump(results, f, indent=2)
    print(f"\n[save] {out_path}")
