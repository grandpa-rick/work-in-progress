"""PROVE 310 — Verify m_α(n, N) = binomial(n + ℓ(α) - 1, N) at (3, 6) and (4, 6).

Direct compute via idempotent decomposition (as in PROVE 308
`multiplicity_compute.py`), then compare to the conjectural closed form.

For each (n, N) in {(3, 6), (4, 6)}:
  1. Call multiplicity_decomposition(n, N) to get {α : m_α} directly.
  2. For every composition α of N with max(α) ≤ n, compute predicted
     m_α^pred = C(n + ℓ(α) - 1, N).
  3. Tabulate directly-computed vs predicted, and flag mismatches.
  4. Dim check Σ m_α · dim P_α = n^N.

Writes JSON to results_malpha_36_46.json with per-case tables.
"""

from __future__ import annotations
import sys, time, json, pathlib
from math import comb
import itertools

sys.path.insert(0, '/home/agent/projects/proofs/prove308')
sys.path.insert(0, '/home/agent/projects/proofs/prove310')

from multiplicity_compute import multiplicity_decomposition


def all_compositions(N, max_part):
    """Yield all compositions of N whose parts lie in {1, ..., max_part}."""
    # DFS
    def rec(remaining, prefix):
        if remaining == 0:
            yield tuple(prefix)
            return
        for p in range(1, min(max_part, remaining) + 1):
            prefix.append(p)
            yield from rec(remaining - p, prefix)
            prefix.pop()
    yield from rec(N, [])


def predicted_m(n, N, alpha):
    return comb(n + len(alpha) - 1, N)


def verify_case(n, N, verbose=True):
    print(f"\n{'='*72}", flush=True)
    print(f"[verify] (n, N) = ({n}, {N})", flush=True)
    print(f"{'='*72}", flush=True)
    t0 = time.time()
    res = multiplicity_decomposition(n, N, verbose=verbose)
    t_compute = time.time() - t0

    # Build dict {alpha_tuple: (dim_proj, m_alpha)} from direct compute
    direct = {}
    for s in res['simples']:
        alpha = tuple(s['alpha'])
        direct[alpha] = (s['dim_proj'], s['m_alpha'])

    # Enumerate all compositions of N with max part <= n
    all_alphas = sorted(all_compositions(N, n))

    rows = []
    mismatches = []
    live = []
    dead = []
    for alpha in all_alphas:
        m_pred = predicted_m(n, N, alpha)
        if alpha in direct:
            dim_P, m_direct = direct[alpha]
        else:
            dim_P, m_direct = None, None
        match = (m_direct == m_pred)
        if not match:
            mismatches.append({
                'alpha': list(alpha),
                'ell': len(alpha),
                'm_direct': m_direct,
                'm_pred': m_pred,
                'dim_P': dim_P,
            })
        if m_direct is not None:
            if m_direct > 0:
                live.append((alpha, m_direct, dim_P))
            else:
                dead.append((alpha, m_direct, dim_P))
        rows.append({
            'alpha': list(alpha),
            'ell': len(alpha),
            'dim_P': dim_P,
            'm_direct': m_direct,
            'm_pred': m_pred,
            'match': match,
        })

    # Dim check
    dim_V = n ** N
    dim_sum_direct = sum(r['m_direct'] * r['dim_P'] for r in rows
                         if r['m_direct'] is not None and r['dim_P'] is not None)
    dim_check_pass = (dim_sum_direct == dim_V)

    # Sanity: did the direct compute produce exactly the expected set of α?
    direct_keys = set(direct.keys())
    expected_keys = set(all_alphas)
    missing_in_direct = sorted(expected_keys - direct_keys)
    extra_in_direct = sorted(direct_keys - expected_keys)

    out = {
        'n': n,
        'N': N,
        'dim_V': dim_V,
        'dim_A': res['dim_A'],
        'num_simples': res['num_simples'],
        'num_alphas': len(all_alphas),
        'rows': rows,
        'num_mismatches': len(mismatches),
        'mismatches': mismatches,
        'num_live': len(live),
        'num_dead': len(dead),
        'live': [{'alpha': list(a), 'm': m, 'dim_P': d} for a, m, d in live],
        'dead': [{'alpha': list(a), 'm': m, 'dim_P': d} for a, m, d in dead],
        'dim_sum_direct': dim_sum_direct,
        'dim_check_pass': dim_check_pass,
        'missing_in_direct': [list(a) for a in missing_in_direct],
        'extra_in_direct': [list(a) for a in extra_in_direct],
        'time_s': t_compute,
    }

    # Pretty print
    print(f"\n  α                          ℓ   dim P_α   m_direct   m_pred   match")
    print(f"  " + "-" * 70)
    for r in rows:
        alpha_s = str(tuple(r['alpha']))
        dp = r['dim_P'] if r['dim_P'] is not None else '-'
        md = r['m_direct'] if r['m_direct'] is not None else '-'
        mark = 'OK' if r['match'] else '*** MISMATCH ***'
        print(f"  {alpha_s:26} {r['ell']:>2}  {str(dp):>7}   {str(md):>8}   {r['m_pred']:>6}   {mark}")
    print(f"\n  #compositions = {len(all_alphas)}, #live = {len(live)}, #dead = {len(dead)}")
    print(f"  Σ m_α · dim P_α = {dim_sum_direct}, dim V = n^N = {dim_V}, "
          f"dim check: {'PASS' if dim_check_pass else 'FAIL'}")
    print(f"  #mismatches = {len(mismatches)}")
    if missing_in_direct:
        print(f"  !! Missing from direct: {missing_in_direct}")
    if extra_in_direct:
        print(f"  !! Extra in direct: {extra_in_direct}")
    print(f"  time = {t_compute:.1f}s")
    return out


def main():
    out = []
    for n, N in [(3, 6), (4, 6)]:
        try:
            r = verify_case(n, N, verbose=True)
            out.append(r)
        except Exception as e:
            import traceback
            traceback.print_exc()
            out.append({'n': n, 'N': N, 'error': str(e)})
        # Save incrementally after each case
        out_path = pathlib.Path(
            '/home/agent/projects/proofs/prove310/results_malpha_36_46.json'
        )
        with open(out_path, 'w') as f:
            json.dump(out, f, indent=2)
        print(f"[save] incremental -> {out_path}")

    # Final summary
    print(f"\n\n{'#'*72}")
    print(f"# SUMMARY")
    print(f"{'#'*72}")
    for r in out:
        if 'error' in r:
            print(f"  (n={r['n']}, N={r['N']}): ERROR {r['error']}")
            continue
        verdict = 'MATCH' if r['num_mismatches'] == 0 else f"{r['num_mismatches']} MISMATCH"
        dim_v = 'DIMOK' if r['dim_check_pass'] else 'DIMFAIL'
        print(f"  (n={r['n']}, N={r['N']}): #α={r['num_alphas']} "
              f"live={r['num_live']} dead={r['num_dead']}  "
              f"formula={verdict}  dim={dim_v}  t={r['time_s']:.1f}s")


if __name__ == "__main__":
    main()
