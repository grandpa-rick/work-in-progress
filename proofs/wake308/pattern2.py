"""More pattern analysis — try refined hypotheses.

Observation: Full Norton H_N(0) Cartan agrees at (3,3), (3,4), (2,3) but FAILS at (2,4), (2,5).
Those are precisely cases where SOME compositions α of N with ℓ(α) > n (equivalently, max part > ... wait)
actually with max part > n ... no.
At (2,3): compositions of 3: (1,1,1), (1,2), (2,1), (3). We saw only (1,1,1), (1,2), (2,1).
  So (3) is missing — max part 3 > n=2. The idempotents produced only 3 of the 4.
  The Norton Cartan of H_3(0) gives a 4x4 matrix.
  Maybe C^A = sub-matrix of Norton Cartan on the surviving indices? But we got (2,3) match!
At (2,4): compositions of 4: (1,1,1,1),(1,1,2),(1,2,1),(2,1,1),(2,2),(1,3),(3,1),(4). We saw 5.
  Missing: (1,3), (3,1), (4) — all with max part > n=2.
  C^A is 5x5. Is it the sub-matrix of Norton 8x8? Let's test.
At (3,4): compositions of 4 with max part ≤ 3 = (1,1,1,1),(1,1,2),(1,2,1),(2,1,1),(2,2),(1,3),(3,1).
  Missing: (4). All with max part ≤ 3 appear. C^A matches Norton on restriction!

So hypothesis: C^A[α,β] = #{σ ∈ S_N : Des(σ)=D(β), Des(σ⁻¹)=D(α)}    (unrestricted sum)
    for α, β with max(α) ≤ n  (equivalently, m_α > 0 or at least α is in the simple set).
But this FAILS at (2,4): we have α, β all with max ≤ 2, yet mismatch.

Different hypothesis: C^A[α,β] = Σ_{σ ∈ S_N : Des(σ)=D(β), Des(σ⁻¹)=D(α), condition_on_σ}.
   What's the extra condition when n is small?
"""
from __future__ import annotations
import json, itertools
from pathlib import Path

results = json.loads(Path('/home/agent/projects/proofs/wake308/cartan_results.json').read_text())

def comp_to_descent(alpha, N):
    s = 0; D = []
    for a in alpha[:-1]:
        s += a; D.append(s)
    return tuple(D)

def descent_perm(sigma):
    return tuple(i+1 for i in range(len(sigma)-1) if sigma[i] > sigma[i+1])


# Enumerate σ by Des(σ), Des(σ⁻¹) — count permutations with each pair of descent sets.
def norton_pair_counts(N):
    """Dict (D_sig, D_inv) -> count."""
    d = {}
    for sigma in itertools.permutations(range(1, N+1)):
        inv = [0]*N
        for idx, v in enumerate(sigma):
            inv[v-1] = idx+1
        key = (descent_perm(sigma), descent_perm(tuple(inv)))
        d[key] = d.get(key, 0) + 1
    return d


# For each case, test an ADDITIONAL hypothesis: restrict σ to those whose RSK insertion
# tableau shape has ≤ n rows. Known: RSK bijection. Des(σ⁻¹) = Des(P), Des(σ) = Des(Q)
# where (P, Q) = RSK(σ). So #{σ : Des(σ)=D(β), Des(σ⁻¹)=D(α)}
#   = Σ_λ d(α,λ) d(β,λ)  (this is the standard formula, no n restriction)
# But if we restrict to σ whose RSK shape has ≤ n rows: = Σ_{ℓ(λ)≤n} d(α,λ) d(β,λ).
# That's hypothesis H3 which FAILED at (2,4) with (1,1,1,1) diagonal =1 not 0.
# Problem: for shape λ=(1,1,1,1), f^λ=1 and that SYT has all descents at positions {1,2,3}.
# But λ has ℓ=4 > n=2, so it's excluded. Yet C^A[(1,1,1,1),(1,1,1,1)] = 1.
#
# Observation: C^A[(1^N), (1^N)] = 1 in all cases.  Meaning the simple S_{(1^N)} is projective of dim 1.
# This is the "k = A/rad = ... × k × ..." lowest 1D block.
# Scaffolding: top-of-V is V = sym^1 + ... + sym^N parts. The simple indexed by α=(1^N) is the
#  trivial character (π_i acts as 0 for all i), which corresponds to the fully-descending word
#  N, N-1, ..., 1 — but requires n ≥ N. When N > n, this word doesn't exist! Yet the idempotent does exist.
#
# Let's test one more precise hypothesis:
# H6:  C^A = C^{H_N(0)} restricted to compositions α with max(α) ≤ n ⊕ (1^N) if it's in
#        the listed set.
# Actually (1^N) has max = 1 ≤ n always, so this is in the "restricted" set.
# So H6 just says: take the sub-matrix of Norton Cartan on indices α with max(α) ≤ n. Is this = C^A?

print("H6 test: C^A =?= Norton Cartan sub-matrix on {α : max(α) ≤ n}")
for res in results:
    if 'error' in res: continue
    n, N = res['n'], res['N']
    alphas = [tuple(a) for a in res['alphas']]
    C_obs = res['cartan']
    r = len(alphas)
    D = [comp_to_descent(a, N) for a in alphas]
    norton = norton_pair_counts(N)
    # Build Norton sub-matrix on these indices.
    ok = True
    diffs = []
    for i in range(r):
        for j in range(r):
            predicted = norton.get((D[j], D[i]), 0)
            # Note our convention: C[α,β] = #{σ : Des(σ)=D(β), Des(σ⁻¹)=D(α)}
            # So (D_sig, D_inv) = (D(β), D(α)) = (D[j], D[i]).
            obs = C_obs[i][j]
            if predicted != obs:
                ok = False
                diffs.append((alphas[i], alphas[j], obs, predicted))
    print(f"  (n,N)=({n},{N}): {'MATCH' if ok else 'MISMATCH'}")
    if diffs and len(diffs) < 15:
        for d in diffs:
            print(f"     C[{d[0]},{d[1]}] = {d[2]} but Norton = {d[3]}")

print()
# Hypothesis H7: refined Norton-like formula with "no runs of >n ascents" condition.
# Think: V = k^n as A-module.  Simple S_α appears in top(V) iff α has max ≤ n (else m_α = 0 by PROVE 308).
# Wait no, PROVE 308 says m_α = C(n+ℓ-1, N) which depends on ℓ, not max.
# Let's double-check: m_α > 0 iff ℓ(α) ≥ N - n + 1.
#    N=4, n=2: ℓ ≥ 3 iff α is one of (1,1,1,1),(1,1,2),(1,2,1),(2,1,1) — length 3 or 4.
#    Observed α's: (1,1,1,1),(1,1,2),(1,2,1),(2,1,1),(2,2). Note (2,2) has ℓ=2. So (2,2) appears
#    in the simples (m_{(2,2)} = 0!) yes it does: multiplicity_results shows m_(2,2) = 0.
# So the set of idempotents we see are simples of A — all simples, regardless of whether they appear in top(V).
# Set of simples of A:
#    Observed at (2,4): 5 simples {(1,1,1,1),(1,1,2),(1,2,1),(2,1,1),(2,2)}. Size 5.
#    At (2,5): 8 simples. These are compositions of 5 with "something".
# For n=2: (1,1,1,1,1),(1,1,1,2),(1,1,2,1),(1,2,1,1),(1,2,2),(2,1,1,1),(2,1,2),(2,2,1).
#    Those are compositions of 5 with max part ≤ 2. #comp with max ≤ 2 of N = Fibonacci.
#    N=3: max≤2 count = 3 (not 4, which is all comps). Good — we see 3.
#    N=4: max≤2 count = 5.  ✓
#    N=5: max≤2 count = 8. ✓
# So simples of A at (n=2, N) are exactly compositions of N with max part ≤ 2 (Fibonacci).
# At n=3, N=4: max part ≤ 3 count = 7.  Matches!
#
# So INDEX SET of simples of A = compositions α of N with max(α) ≤ n.

# This matches a known result: simples of im(H_N(0) → End(V^⊗N)) are indexed by compositions with max ≤ n.

print("Index set check: simples ↔ compositions α of N with max(α) ≤ n?")
def compositions(N):
    """All compositions of N."""
    if N == 0: yield (); return
    for first in range(1, N+1):
        if first == N: yield (first,); continue
        for rest in compositions(N - first):
            yield (first,) + rest

for res in results:
    if 'error' in res: continue
    n, N = res['n'], res['N']
    expected = [c for c in compositions(N) if max(c) <= n]
    observed = sorted(tuple(a) for a in res['alphas'])
    expected_sorted = sorted(expected)
    print(f"  (n,N)=({n},{N}): expected {len(expected)}, observed {len(observed)}, match: {observed == expected_sorted}")

print()
# Final hypothesis H8 (from Deng-Yang / Huang / Krob-Thibon type):
# C^A[α, β] = #{σ ∈ S_N : Des(σ)=D(β), Des(σ⁻¹)=D(α), and σ has NO ascending run of length > n}
# Or equivalently: Des_c(σ) has complementary runs ≤ n-1 after inversion? Need to think.
#
# Let's just enumerate and look at what's "extra" in Norton minus observed.
print("H8 scan: Delta = Norton[α,β] - C^A[α,β], see if there's a pattern.")
for res in results:
    if 'error' in res: continue
    n, N = res['n'], res['N']
    alphas = [tuple(a) for a in res['alphas']]
    C_obs = res['cartan']
    D = [comp_to_descent(a, N) for a in alphas]
    r = len(alphas)
    norton = norton_pair_counts(N)
    print(f"\n(n,N)=({n},{N}) — Delta = Norton − C^A:")
    bad = False
    for i in range(r):
        row_diff = []
        for j in range(r):
            delta = norton.get((D[j], D[i]), 0) - C_obs[i][j]
            row_diff.append(delta)
        if any(d != 0 for d in row_diff):
            bad = True
            print(f"  α={alphas[i]}: {row_diff}")
    if not bad:
        print(f"  (all zero — H6/Norton holds)")
