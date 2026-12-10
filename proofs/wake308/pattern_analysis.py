"""Pattern analysis for Cartan matrices computed in cartan_compute.py.

Tests several closed-form hypotheses:
  H1 (diagonal): C[α,α] = 1 + #{commutable adjacent pairs in α}?
  H2 (symmetric): C[α,β] = C[β,α]?
  H3 (support): C[α,β] > 0 iff α and β have same "descent class" (= same composition order?).
       Observed: (1,1,...,1) is isolated. For N=5, (1,1,1,2),(1,1,2,1),(1,2,1,1),(2,1,1,1) form block.
  H4 (0-Hecke Cartan of H_N(0)): Known formula (Norton 1979 / Krob–Thibon):
       For H_N(0), Cartan of H_N(0) itself is C^H[α, β] = #{σ ∈ S_N : Des(σ) = D(β), Des(σ^{-1}) = D(α)}
       Ribbon ↔ fundamental quasi-symmetric.
  H5: Since A = im(H → End(V)), we likely get C^A as a quotient of C^H restricted to "eligible" compositions
       (those with ℓ(α) ≤ n, since m_α > 0 iff ℓ ≥ N-n+1 ... wait check).

For each (n,N) we check:
  (a) Symmetry of C^A.
  (b) C^A[α, β] =?= #{σ ∈ S_N : Des(σ) = D(β), Des(σ^{-1}) = D(α), and SOME condition related to n}.
  (c) Connection to RSK: #{σ : Des(σ)=D(β), Des(σ⁻¹)=D(α)} = Σ_λ d(α,λ) · d(β,λ)
      where d(α,λ) = #{SYT(λ) with descent set = D(α)}, summed over λ with ℓ(λ) ≤ n.
"""
from __future__ import annotations
import json, itertools
from pathlib import Path

data_path = Path('/home/agent/projects/proofs/wake308/cartan_results.json')
results = json.loads(data_path.read_text())


def comp_to_descent(alpha, N):
    D = []
    s = 0
    for a in alpha[:-1]:
        s += a
        D.append(s)
    return tuple(D)


def descent_set_perm(sigma):
    """Des(σ) = {i : σ(i) > σ(i+1)}, 1-indexed."""
    return tuple(i+1 for i in range(len(sigma)-1) if sigma[i] > sigma[i+1])


def h0_cartan_entry(D_alpha, D_beta, N):
    """Norton's formula: C^{H_N(0)}[α, β] = #{σ ∈ S_N : Des(σ)=D(β), Des(σ^{-1})=D(α)}."""
    count = 0
    for sigma in itertools.permutations(range(1, N+1)):
        # Des(σ): positions i where σ(i) > σ(i+1)
        D_sig = descent_set_perm(sigma)
        if D_sig != D_beta:
            continue
        # σ^{-1} in one-line
        inv = [0]*N
        for idx, v in enumerate(sigma):
            inv[v-1] = idx+1
        D_inv = descent_set_perm(inv)
        if D_inv == D_alpha:
            count += 1
    return count


# For SYT-descent-count calc, use hook on each λ and build set of SYT.
def tableaux(lam):
    """Enumerate SYT of shape λ (as tuples) by row-filling. Return list of SYT (list of lists)."""
    n = sum(lam)
    if n == 0:
        return [[]]
    # Use backtracking: place 1..n into cells, must be row-inc and col-inc.
    # Rows: lam[i] cells each.
    rows = [[] for _ in lam]
    results = []
    def check(i, j):
        # Check that placing a new max value at (i, j) is valid: left and above are smaller.
        return True  # row-fill ensures row-inc; need col-inc too.
    def place(k):
        if k == n+1:
            results.append([r[:] for r in rows])
            return
        for i in range(len(lam)):
            if len(rows[i]) < lam[i]:
                # To place k here at column j = len(rows[i]):
                j = len(rows[i])
                # Above cell: if i > 0 then rows[i-1][j] must exist and < k (always since k is largest so far)
                if i > 0 and len(rows[i-1]) <= j:
                    continue
                rows[i].append(k)
                place(k+1)
                rows[i].pop()
    place(1)
    return results


def descent_set_syt(T, lam):
    """Des(T) = {i : i+1 is in a strictly lower row than i in T}."""
    pos = {}
    for r, row in enumerate(T):
        for c, v in enumerate(row):
            pos[v] = r
    N = sum(lam)
    D = []
    for i in range(1, N):
        if pos[i+1] > pos[i]:
            D.append(i)
    return tuple(D)


def syt_cartan_decomp(n, N, D_alpha, D_beta):
    """Σ_{λ ⊢ N, ℓ(λ) ≤ n} d(α, λ) · d(β, λ) where d(α, λ) = #SYT(λ) with Des = D(α)."""
    # Enumerate partitions of N with ℓ ≤ n
    def gen(remain, mx):
        if remain == 0: yield (); return
        for p in range(min(remain, mx), 0, -1):
            for rest in gen(remain-p, p): yield (p,) + rest
    total = 0
    for lam in gen(N, N):
        if len(lam) > n: continue
        Ts = tableaux(lam)
        d_a = sum(1 for T in Ts if descent_set_syt(T, lam) == D_alpha)
        d_b = sum(1 for T in Ts if descent_set_syt(T, lam) == D_beta)
        total += d_a * d_b
    return total


for res in results:
    if 'error' in res: continue
    n, N = res['n'], res['N']
    alphas = [tuple(a) for a in res['alphas']]
    C = res['cartan']
    r = len(alphas)
    D = [comp_to_descent(a, N) for a in alphas]

    print(f"\n{'='*60}\n(n,N) = ({n},{N}),  dim A = {res['dim_A']}\n{'='*60}")

    # Check symmetry
    sym = all(C[i][j] == C[j][i] for i in range(r) for j in range(r))
    print(f"Symmetric? {sym}")

    # Compare C[α,β] with Σ_{λ ℓ≤n} d(α,λ) d(β,λ)
    match_syt = True
    for i in range(r):
        for j in range(r):
            predicted = syt_cartan_decomp(n, N, D[i], D[j])
            if predicted != C[i][j]:
                match_syt = False
                print(f"  MISMATCH C[{alphas[i]},{alphas[j]}] = {C[i][j]} vs SYT-pred {predicted}")
    print(f"C[α,β] = Σ_{{ℓ(λ)≤n}} d(α,λ)·d(β,λ) ?  {match_syt}")

    # Also check vs H_N(0) Cartan restricted
    match_norton = True
    for i in range(r):
        for j in range(r):
            predicted = h0_cartan_entry(D[i], D[j], N)
            if predicted != C[i][j]:
                match_norton = False
    print(f"C[α,β] = #{{σ : Des(σ)=D(β), Des(σ⁻¹)=D(α)}} (Norton H_N(0) Cartan, no n-restriction)?  {match_norton}")

    # Partial Cartan: restricted so ℓ(λ) ≤ n gives the match (Clio Rem 8 IS the diagonal sum).
    # Trace = Σ_α C[α,α] should equal #{(α, λ) with ℓ(λ) ≤ n, d(α,λ) > 0}·... actually
    # Σ_α C[α,α] = Σ_α Σ_λ d(α,λ)^2 = Σ_λ Σ_α d(α,λ)^2.
    # Since for each λ, Σ_α d(α,λ) = f^λ (each SYT has a unique descent set),
    # we have Σ_α d(α,λ)^2 ≠ (f^λ)^2 in general.
    tr = sum(C[i][i] for i in range(r))
    print(f"trace(C) = {tr}")
