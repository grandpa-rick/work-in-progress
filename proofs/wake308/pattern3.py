"""Test H9: C^A = Norton restricted to {max(α) ≤ n}, with correction on the m_α=0 submatrix.

Specifically compute: Delta[α,β] vs predictions.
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

def norton_pair_counts(N):
    d = {}
    for sigma in itertools.permutations(range(1, N+1)):
        inv = [0]*N
        for idx, v in enumerate(sigma):
            inv[v-1] = idx+1
        key = (descent_perm(sigma), descent_perm(tuple(inv)))
        d[key] = d.get(key, 0) + 1
    return d


# From PROVE 308: m_α(n,N) = C(n+ℓ(α)-1, N). m_α > 0 iff ℓ(α) ≥ N-n+1.
def m_alpha(n, N, alpha):
    from math import comb
    ell = len(alpha)
    return comb(n + ell - 1, N)


# Comp check: Delta nonzero ONLY when m_α = m_β = 0?
for res in results:
    if 'error' in res: continue
    n, N = res['n'], res['N']
    alphas = [tuple(a) for a in res['alphas']]
    C_obs = res['cartan']
    D = [comp_to_descent(a, N) for a in alphas]
    r = len(alphas)
    norton = norton_pair_counts(N)
    print(f"\n(n,N)=({n},{N}):")
    all_ok = True
    for i in range(r):
        for j in range(r):
            delta = norton.get((D[j], D[i]), 0) - C_obs[i][j]
            ma = m_alpha(n, N, alphas[i])
            mb = m_alpha(n, N, alphas[j])
            if delta != 0:
                predicted_zero = (ma == 0 and mb == 0)
                tag = "OK" if predicted_zero else "BAD"
                if not predicted_zero:
                    all_ok = False
                print(f"  α={alphas[i]} (m={ma}), β={alphas[j]} (m={mb}): Δ = {delta}  [{tag}]")
    if all_ok:
        print(f"  H9 holds: Δ nonzero ⟹ m_α = m_β = 0  ✓")

# Also: compute ratio Delta / (m_α=0 and m_β=0) expected to be something simple
# like dim(injective_hull - P_α) or similar.
# For (2,4) exception: C[(2,2),(2,2)] = 1, Norton = 2. So Delta = 1.
#   dim P_{(2,2)} = 2 (from row sum). Norton diagonal = 2 would mean P_(2,2)^{Norton} dim 2.
#   For A, the proj has dim 2, Cartan diagonal = 1 means e_α A e_α = k · e_α (so a scalar algebra).
#   But row sum = 2 = dim P_(2,2). So P_(2,2) = ... = 1D e_α · A e_(2,2) + 1D e_α · A · e_{(1,2,1)}.
#   Row of (2,2): [0, 0, 1, 0, 1] in Cartan. So P_(2,2) has composition factors S_(1,2,1) + S_(2,2).
#   Norton Cartan at (2,2),(2,2) = 2 means the H_N(0) projective has S_(2,2) multiplicity 2;
#   but in A it's only 1. So A collapses one copy of S_(2,2). This is a quotient of H_N(0) projective.

# Final analysis: print Cartan matrices as a clean summary
print("\n" + "="*60)
print("FINAL SUMMARY: Cartan matrices C^A")
print("="*60)
for res in results:
    if 'error' in res: continue
    n, N = res['n'], res['N']
    alphas = [tuple(a) for a in res['alphas']]
    C_obs = res['cartan']
    r = len(alphas)
    print(f"\n(n,N)=({n},{N}), dim A = {res['dim_A']}, #simples = {r}")
    print(f"  rows/cols labeled by α (in lex order):")
    hdr = " "*12 + " ".join(f"{str(a):>10}" for a in alphas)
    print(hdr)
    for i in range(r):
        row = " ".join(f"{C_obs[i][j]:>10d}" for j in range(r))
        print(f"  {str(alphas[i]):>10} {row}")
    # Compute trace, max entry, etc.
    trace = sum(C_obs[i][i] for i in range(r))
    maxent = max(C_obs[i][j] for i in range(r) for j in range(r))
    nnz = sum(1 for i in range(r) for j in range(r) if C_obs[i][j] > 0)
    print(f"  trace = {trace}, max entry = {maxent}, nnz = {nnz}/{r*r}")

# Block structure check
print("\n" + "="*60)
print("BLOCK STRUCTURE (connected components in C graph, ignoring diagonal)")
print("="*60)
for res in results:
    if 'error' in res: continue
    n, N = res['n'], res['N']
    alphas = [tuple(a) for a in res['alphas']]
    C_obs = res['cartan']
    r = len(alphas)
    # graph: i-j edge iff C[i,j] > 0 (symmetric since Cartan is symmetric)
    parent = list(range(r))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb: parent[ra] = rb
    for i in range(r):
        for j in range(r):
            if C_obs[i][j] > 0:
                union(i, j)
    comps = {}
    for i in range(r):
        comps.setdefault(find(i), []).append(alphas[i])
    print(f"\n(n,N)=({n},{N}): {len(comps)} blocks")
    for root, mem in comps.items():
        ells = sorted({len(a) for a in mem})
        print(f"  block (size {len(mem)}), ℓ values {ells}: {mem}")
