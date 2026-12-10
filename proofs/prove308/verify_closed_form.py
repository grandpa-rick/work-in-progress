"""Verify the closed form m_α(n, N) = C(n + ℓ(α) - 1, N) against ALL compute data.

Discovery: the multiplicity depends ONLY on (n, N, ℓ(α)), not on the specific
composition shape.

Bijection: write w = (block 1 strict-asc, block 2 strict-asc, ..., block ℓ strict-asc)
with max(S_s) ≤ min(S_{s+1}). Define t_p = w_p + (s - 1) where p is in block s.
Then t is a strictly ascending sequence of length N in [1, n + ℓ - 1].
Count: C(n + ℓ - 1, N).
"""
import json
from math import comb


def m_closed(alpha, n):
    N = sum(alpha)
    ell = len(alpha)
    return comb(n + ell - 1, N)


with open('/home/agent/projects/proofs/prove308/multiplicity_results.json') as f:
    results = json.load(f)

print(f"{'(n,N)':>6} {'alpha':>18} {'compute':>8} {'closed':>8} {'match':>6}")
print("-" * 50)
all_match = True
for r in results:
    n, N = r['n'], r['N']
    for s in r['simples']:
        alpha = tuple(s['alpha'])
        computed = s['m_alpha']
        closed = m_closed(list(alpha), n)
        match = computed == closed
        print(f"  ({n},{N})  {str(alpha):>18} {computed:>8} {closed:>8} {'✓' if match else '✗'}")
        if not match:
            all_match = False

print()
print(f"CLOSED FORM MATCHES ALL: {all_match}")
