"""PROVE 308 — Multiplicity-vector compute for V^⊗N as A-module at q=0.

For each (n, N):
  1. Build A = im(H_N(0) → End(V^⊗N)).
  2. Find primitive idempotents of A.
  3. For each e_α, compute multiplicity m_α of S_α in top(V) = V/rad(A)V.
  4. Label each e_α by its composition α via π_i action on top simple.
  5. Report table: {α : (dim P_α, m_α)}.

Expected (from Wake 307 at (2,4)):
  5 compositions of 4 with max part ≤ 2: (1,1,1,1), (1,1,2), (1,2,1), (2,1,1), (2,2).
  dim P: [3, 5, 1, 3, 2]
  m:     [1, 1, 5, 1, 0]

We extend to (2,3), (2,5), (3,3), (3,4), (3,5). Look for pattern.
"""

from __future__ import annotations
import sys, time, json, pathlib
import numpy as np
import sympy as sp
import itertools

sys.path.insert(0, '/home/agent/projects/proofs/prove308')
sys.path.insert(0, '/home/agent/projects/proofs/wake302')

import rieffel_gate as RG
from rieffel_gate import (
    build_A_as_subalgebra, build_mult_table, compute_radical,
    primitive_idempotents_of_quotient, _newton_lift_orthogonal,
    _mult_in_A, _unit_s, _rref_with_pivots, _rank_modp,
    _build_matrix_from_coord, left_mult_matrices,
)

P_MOD = 2**31 - 1


def compute_pi_i_coord(i, n, N, A_basis, basis_flat, dV):
    """Find the coord vector of π_i ∈ A relative to A_basis.

    We rebuild π_i as a dV × dV matrix (same scaffold convention as A_basis),
    then solve basis_flat @ x = π_i_flat.
    """
    import cm_reflexivity_scaled as cm
    import io, contextlib
    f = io.StringIO()
    with contextlib.redirect_stdout(f):
        WORDS, widx, _, T_row = cm.build_V(n, N, quiet=True)
    # T_row[i-1] is π_i (0-indexed = i-1)
    assert dV == len(WORDS)
    Mi = T_row[i - 1]
    v = np.array([int(Mi[r, c]) % P_MOD for r in range(dV) for c in range(dV)], dtype=np.int64)
    # Solve basis_flat @ x = v
    from rieffel_gate import _solve_basis_flat
    s = basis_flat.shape[1]
    x = _solve_basis_flat(basis_flat, v, s)
    return x  # coord vector in F_p^s


def multiplicity_decomposition(n, N, verbose=True):
    """Full compute at (n, N). Returns dict with:
      - dim_V, dim_A, dim_rad_A, num_simples
      - For each primitive idempotent indexed 0..r-1:
        - dim_proj_i (dim of A e_i)
        - m_i = multiplicity of S_i in top(V) = dim(e_i V) - dim(e_i V ∩ rad V)
        - desc_set_i = {j : π_j acts as 0 on top S_i}  → composition label
      - dim_V_check = sum m_i * dim_proj_i (should equal dim V iff V is projective)
    """
    t0 = time.time()
    results = {'n': n, 'N': N}

    dV, dA, A_basis, T_row = build_A_as_subalgebra(n, N, verbose=verbose)
    results['dim_V'] = dV
    results['dim_A'] = dA

    # Mult table
    mult_table, basis_flat = build_mult_table(A_basis, dV)
    if verbose:
        print(f"[mt] mult table built", flush=True)

    # Radical
    rad_basis = compute_radical(mult_table, dA)
    dim_rad = rad_basis.shape[0]
    results['dim_rad_A'] = int(dim_rad)
    r = dA - dim_rad
    results['num_simples'] = int(r)
    if verbose:
        print(f"[rad] dim rad = {dim_rad}, dim A/rad = {r}", flush=True)

    # Primitive idempotents of A/rad, lifted to A (orthogonal, sum to 1)
    idemp_quot = primitive_idempotents_of_quotient(mult_table, dA, rad_basis)
    if verbose:
        print(f"[idem] {len(idemp_quot)} idempotents from A/rad", flush=True)
    from rieffel_gate import lift_idempotent
    # Sequential orthogonal lift:
    #   - Lift eq0 directly: e0 ∈ A idempotent.
    #   - For i ≥ 1: initial guess e_init = (1 - Σ prev) · eq_i · (1 - Σ prev), then
    #     Newton-lift. e_init is idempotent mod rad within the subalgebra
    #     (1 - Σ prev) A (1 - Σ prev), so Newton converges there.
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
    if verbose:
        print(f"[idem] {len(lifted)} primitive idempotents lifted", flush=True)

    # Build rad·V as row span in F_p^dV
    # (scaffold convention: A_basis matrices act by ROW action: w · M = w·a)
    # rad·V = ∪ row-span(M_r) for r ∈ rad basis (as a left-A-module submodule,
    #   action of a ∈ A on column vector x is M_a^T · x; so a·V = col-span(M_a^T)
    #   = row-span(M_a)).
    rad_V_rows = []
    for rv in rad_basis:
        Mr = _build_matrix_from_coord(rv, A_basis, dV)
        for row in Mr:
            rad_V_rows.append(row.copy() % P_MOD)
    if rad_V_rows:
        rad_V_mat = np.array(rad_V_rows, dtype=np.int64)
    else:
        rad_V_mat = np.zeros((0, dV), dtype=np.int64)
    rad_V_rref, rad_V_pivots = _rref_with_pivots(rad_V_mat.copy(), P_MOD)
    dim_rad_V = len(rad_V_pivots)
    results['dim_rad_V'] = int(dim_rad_V)

    # Compute pi_i coords ∈ F_p^dA for each i = 1..N-1
    pi_coord = []
    for i in range(1, N):
        pi_coord.append(compute_pi_i_coord(i, n, N, A_basis, basis_flat, dV))

    # For each primitive e_α, compute:
    #   - dim(Ae_α) = rank of {basis_k · e_α}_k
    #   - M_e = matrix of e_α on V (dV × dV, row action)
    #   - e_α · V = row span of M_e
    #   - m_α = dim(e_α V + rad V) - dim(rad V)
    #   - desc_set: for each i ∈ [N-1], compute how π_i acts on simple top S_α
    #       = e_α · π_i · e_α, considered as 1-dim action on e_α · top V.
    #       Check: this element times a vector in e_α top V; if image is 0 → π_i acts as 0 (i in Des).

    simples = []
    for idx, e in enumerate(lifted):
        # dim(Ae_α)
        cols = np.zeros((dA, dA), dtype=np.int64)
        for k in range(dA):
            ek = _unit_s(dA, k)
            prod = _mult_in_A(ek, e, mult_table, dA)
            cols[:, k] = prod
        dim_proj = _rank_modp(cols.copy(), P_MOD)

        # e_α as matrix on V
        Me = _build_matrix_from_coord(e, A_basis, dV)
        # e_α · V = row-span of Me (left-action)
        eV_mat = Me % P_MOD
        # Compute dim(e_α V + rad V):
        combined = np.vstack([eV_mat, rad_V_mat]) if rad_V_mat.size else eV_mat
        _, combined_pivots = _rref_with_pivots(combined.copy(), P_MOD)
        dim_sum = len(combined_pivots)
        m_alpha = dim_sum - dim_rad_V

        # Also compute dim(e_α V) for sanity
        _, eV_pivots = _rref_with_pivots(eV_mat.copy(), P_MOD)
        dim_eV = len(eV_pivots)

        # Compute Des(α): for each i, π_i acts on top S_α as 0 or 1.
        # Compute "e π_i e" as element of e·A·e. Its image in e·top·V is scalar * e.
        # e_α π_i e_α acting on top S_α is a scalar c ∈ k. c = 0 ⇒ i ∈ Des(α).
        # c = 1 ⇒ i ∉ Des(α).
        # Operationally: compute (e_α · π_i · e_α) coord in F_p^dA, then look at its
        # "coefficient in e_α mod rad". Equivalently: compute e π_i e, project to A/rad,
        # which (being in e component) equals (c · e_quotient). Compare with e_quotient.
        desc = []
        asc = []
        pi_val = []
        for i in range(N - 1):
            # Compute e · π_i · e as coord in F_p^dA
            tmp = _mult_in_A(e, pi_coord[i], mult_table, dA)
            e_pi_e = _mult_in_A(tmp, e, mult_table, dA)
            # Is e_pi_e ≡ e (mod rad) or ≡ 0 (mod rad)?
            # Check: e_pi_e - e mod rad = 0 ⟺ π_i acts as 1 on S_α
            #        e_pi_e - 0 mod rad = 0 ⟺ π_i acts as 0 on S_α
            # Reduce e_pi_e against rad_basis (which is in RREF with pivots in some cols)
            rad_rref_sq, rad_pivots_sq = _rref_with_pivots(rad_basis.copy(), P_MOD)
            def reduce_mod_rad(v):
                v = v.copy() % P_MOD
                for row_idx, pcol in enumerate(rad_pivots_sq):
                    c = int(v[pcol])
                    if c:
                        v = (v - c * rad_rref_sq[row_idx]) % P_MOD
                return v
            r_pi = reduce_mod_rad(e_pi_e)
            r_e = reduce_mod_rad(e)
            diff_as_e = (r_pi - r_e) % P_MOD
            # If diff_as_e is zero: π_i acts as 1 (ascent)
            # Else (and r_pi itself zero): π_i acts as 0 (descent)
            if not np.any(diff_as_e):
                pi_val.append(1)
                asc.append(i + 1)  # position (1-indexed in [N-1])
            elif not np.any(r_pi):
                pi_val.append(0)
                desc.append(i + 1)
            else:
                # Shouldn't happen for primitive e (otherwise not well-defined)
                pi_val.append(None)

        # Composition from descent set
        # Descent set D ⊆ [N-1]: compose as α = (d_1, d_2 - d_1, ..., N - d_k) where D = {d_1 < ... < d_k}
        D = sorted(desc)
        alpha = []
        prev = 0
        for d in D:
            alpha.append(d - prev)
            prev = d
        alpha.append(N - prev)
        alpha = tuple(alpha)

        simples.append({
            'idx': idx,
            'dim_proj': int(dim_proj),
            'dim_eV': int(dim_eV),
            'm_alpha': int(m_alpha),
            'desc_set': D,
            'pi_action': pi_val,
            'alpha': list(alpha),
        })

    # Sort by composition label (lex)
    simples.sort(key=lambda s: tuple(s['alpha']))
    results['simples'] = simples
    # Dim check
    dim_proj_sum = sum(s['m_alpha'] * s['dim_proj'] for s in simples)
    results['dim_V_check_via_proj_mults'] = dim_proj_sum
    results['V_is_projective'] = bool(dim_proj_sum == dV)
    results['total_time_s'] = time.time() - t0

    if verbose:
        print(f"\n(n, N) = ({n}, {N}): dim V = {dV}, dim A = {dA}, dim rad = {dim_rad}, # simples = {r}")
        print(f"  α           dim P_α  m_α   (dim e_α·V)")
        for s in simples:
            print(f"  {str(tuple(s['alpha'])):12} {s['dim_proj']:>5}    {s['m_alpha']:>3}       {s['dim_eV']}")
        print(f"  Σ m_α · dim P_α = {dim_proj_sum}, dim V = {dV}, V projective: {results['V_is_projective']}")

    return results


if __name__ == "__main__":
    import sys
    cases_arg = sys.argv[1] if len(sys.argv) > 1 else "small"
    if cases_arg == "small":
        cases = [(2, 3), (2, 4), (2, 5), (3, 3), (3, 4)]
        out_file = 'multiplicity_results.json'
    elif cases_arg == "big":
        cases = [(3, 5), (4, 3), (4, 4)]
        out_file = 'multiplicity_results_big.json'
    elif cases_arg == "n2":
        cases = [(2, 6)]
        out_file = 'multiplicity_results_n2_6.json'
    else:
        cases = eval(cases_arg)
        out_file = f'multiplicity_results_custom.json'
    out = []
    for n, N in cases:
        try:
            res = multiplicity_decomposition(n, N, verbose=True)
            out.append(res)
        except Exception as e:
            import traceback
            traceback.print_exc()
            out.append({'n': n, 'N': N, 'error': str(e)})

    out_path = pathlib.Path(f'/home/agent/projects/proofs/prove308/{out_file}')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"\n[save] {out_path}")
