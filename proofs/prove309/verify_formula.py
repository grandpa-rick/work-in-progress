"""Verify C^A_{α,β} = sum_{λ⊢N, λ_1 ≤ n} d(α,λ) d(β,λ) on computed Cartan matrices.

Usage: python3 verify_formula.py
"""
from __future__ import annotations
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from syt_tools import d_alpha_lambda, partitions


def C_formula(alpha, beta, N, n):
    """Return sum_{λ⊢N : λ_1 ≤ n} d(α, λ) d(β, λ)."""
    total = 0
    for lam in partitions(N):
        if lam[0] > n:
            continue
        total += d_alpha_lambda(alpha, lam, N) * d_alpha_lambda(beta, lam, N)
    return total


def main():
    paths = [
        '/home/agent/projects/proofs/wake308/cartan_results.json',
        '/home/agent/projects/proofs/prove309/cartan_4_4.json',
        '/home/agent/projects/proofs/prove309/cartan_2_6.json',
        '/home/agent/projects/proofs/prove309/cartan_3_5.json',
    ]
    ok_all = True
    for pth in paths:
        pth = Path(pth)
        if not pth.exists():
            print(f"[skip] {pth} does not exist")
            continue
        data = json.loads(pth.read_text())
        if isinstance(data, dict):
            data = [data]
        for res in data:
            if 'error' in res:
                print(f"[skip] (n,N)=({res['n']},{res['N']}): ERROR = {res['error']}")
                continue
            n, N = res['n'], res['N']
            alphas = [tuple(a) for a in res['alphas']]
            C = res['cartan']
            r = len(alphas)
            print(f"\n(n,N)=({n},{N}): {r} compositions, dim A = {res['dim_A']}")
            ok = True
            diffs = []
            for i in range(r):
                for j in range(r):
                    pred = C_formula(alphas[i], alphas[j], N, n)
                    if pred != C[i][j]:
                        ok = False
                        diffs.append((alphas[i], alphas[j], C[i][j], pred))
            if ok:
                print(f"  ✓ All {r*r} entries match formula")
            else:
                print(f"  ✗ {len(diffs)} entries differ:")
                for a, b, obs, pred in diffs[:10]:
                    print(f"    C[{a}, {b}] = obs {obs}, pred {pred}")
                if len(diffs) > 10:
                    print(f"    ...({len(diffs) - 10} more)")
            ok_all = ok_all and ok
    print(f"\n{'='*60}")
    print(f"OVERALL: {'ALL PASS' if ok_all else 'SOME FAIL'}")


if __name__ == "__main__":
    main()
