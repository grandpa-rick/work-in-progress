#!/usr/bin/env python3
"""
Verify Clio's thm:D wrapper (dim A_0 = dim B_0 = 2^N + N - N^2 - 2) at N = n+2.

Setup (sign-twisted convention, matching UID 494, Rick):
  - H = H_N(0), basis {pi_v : v in S_N}, with pi_i^2 = pi_i,
    pi_u pi_v = pi_{u*v}  (Demazure product).
  - V = k^n, T = V^{otimes N}, right H-action on words:
       v_w . pi_i = v_{w s_i}  if w_i < w_{i+1} (ascent, i in Asc(w))
       v_w . pi_i = v_w         otherwise.
    Equivalently with pibar_i = 1 - pi_i:  v_w . pibar_i = v_w - v_{w s_i} if ascent,
                                         v_w . pibar_i = 0 if non-ascent.
  - T decomposes by WEIGHT mu (weak composition of N into n parts): T = oplus_mu M_mu.
  - M_mu^{H} subspace has basis indexed by permutations whose descent set carries mu.
  - T_{>=r} := sum_{|J|=r} K_J  with K_J = T^{pi_j = id for j in J}.
    For single word x,  x in K_J iff Asc(x) subset [N-1] \ D(x) where D(x) = {i : x_i >= x_{i+1}}.
    More usefully: K_J = span{v_x : J subset D(x)} where D(x) = [N-1] \ Asc(x).
  - A = image(H -> End(T)) acting on the right.  A_0 := ann_H(T_{>=2}) / ann_H(T).
  - B = End_S(T)^{opp}, where S = End_H(T).
    B_0 := Hom_S(T / T_{>=2}, T), identified as ann_H(T_{>=2}) / ann_H(T) once B = A.

Clio's Corollary 11 (UID 499) says at N = n+2:
  B^{(i)}_0 = A^{(i)}_0 for every 2 <= i <= N-2, and
  dim A_0 = dim B_0 = 2^N + N - N^2 - 2.

Expected:
  N = 4 (n = 2): 16 + 4 - 16 - 2 = 2
  N = 5 (n = 3): 32 + 5 - 25 - 2 = 10
  N = 6 (n = 4): 64 + 6 - 36 - 2 = 32

What this script does:
  - Build H_N(0) acting on T = V^{otimes N} with n = N-2.
  - Build K_J for all |J| = 2, union gives T_{>=2}.
  - Compute ann_H(T_{>=2}) by solving {h in H : vec . h = 0 for every spanning
    v_x of T_{>=2}}.   Equivalently  {h : vec_x . h = 0 for all x with |D(x)| >= 2}.
  - Compute ann_H(T) = {h : v_w . h = 0 for every w in [n]^N}.
  - dim A_0 = dim ann_H(T_{>=2}) - dim ann_H(T).
  - For B_0 side: use the reformulation in UID 494 Prop 11 at r=1 as a template.
    At r=2, the analogous description is
        B_0 = { (a_J)_{|J|=2} in prod_J pi_{w_J} H / (relations from intersections) }
          intersect A.
    This is messier.  For this sober check we verify the A-side dim formula
    numerically; the B = A equality is Clio's Thm 10 wrapper and we TRUST that
    (that's the whole point of thm:D).
  - As an independent sanity check we also compute the full ann_H(T) dim and
    dim A = N! - dim ann_H(T) and check:
        at (n, N) = (2, 4):  dim A = N! - (something); matches scope295 census.
"""

from itertools import permutations, combinations, product
from sympy import Rational, Matrix, zeros


# -----------------------------------------------------------------------------
# Symmetric group plumbing
# -----------------------------------------------------------------------------

def descents_right(v):
    """Right descent set {i : v(i) > v(i+1)}."""
    return [i for i in range(1, len(v)) if v[i-1] > v[i]]


def left_descents(v):
    N = len(v)
    inv = [0]*(N+1)
    for idx, val in enumerate(v, start=1):
        inv[val] = idx
    return [i for i in range(1, N) if inv[i] > inv[i+1]]


def apply_si_right_perm(v, i):
    v = list(v)
    v[i-1], v[i] = v[i], v[i-1]
    return tuple(v)


def reduced_word(v):
    v = list(v)
    N = len(v)
    word = []
    while True:
        found = None
        for i in range(1, N):
            if v[i-1] > v[i]:
                found = i
                break
        if found is None:
            break
        v[found-1], v[found] = v[found], v[found-1]
        word.append(found)
    return list(reversed(word))


def pi_times_si_perm(v, i):
    if v[i-1] < v[i]:
        return apply_si_right_perm(v, i)
    return v


def pi_w_perm(word, N):
    v = tuple(range(1, N+1))
    for i in word:
        v = pi_times_si_perm(v, i)
    return v


# -----------------------------------------------------------------------------
# T = V^{otimes N}, right H-action
# -----------------------------------------------------------------------------

def word_act_pi(w, i):
    """Apply pi_i to basis vector v_w of T.  Return the single resulting word
    (ascent -> swap; non-ascent -> fix)."""
    if w[i-1] < w[i]:
        return (w[:i-1] + (w[i], w[i-1]) + w[i+1:], 1)
    return (w, 1)


def word_act_h(w_coef, h_coef, N):
    """Apply an element h = sum c_v pi_v of H to a vector v = sum b_w v_w of T,
    both given as dicts.  Returns the result as a dict."""
    out = {}
    for v_perm, c_v in h_coef.items():
        word_rep = reduced_word(v_perm)
        # Apply pi_v = pi_{i1} ... pi_{ir} to each v_w by sequential right action.
        for w, b_w in w_coef.items():
            cur = w
            for i in word_rep:
                cur = word_act_pi(cur, i)[0]
            out[cur] = out.get(cur, 0) + b_w * c_v
    # Clean up zeros
    return {w: c for w, c in out.items() if c != 0}


def pi_v_on_word(w, v_perm, N):
    """Apply pi_v (basis element of H, v in S_N) to word w.  Returns a single word."""
    word_rep = reduced_word(v_perm)
    cur = w
    for i in word_rep:
        cur = word_act_pi(cur, i)[0]
    return cur


# -----------------------------------------------------------------------------
# Compute ann_H(S) for a subset S of T
# -----------------------------------------------------------------------------

def compute_annihilator_dim(all_perms, word_subset, n, N):
    """
    Given a subset of T basis words (word_subset: list of tuples in [n]^N),
    compute the subspace { h = sum c_v pi_v  :  v_w . h = 0 for all w in word_subset }.
    Return its dimension.

    Strategy: for each word w in word_subset and each basis permutation v of H,
    compute pi_v on w, giving a word w'. For each w, the constraints are:
        (sum over v) c_v * [pi_v on w == target] = 0
    i.e. for each w, for each target w' in [n]^N,
        sum_{v : pi_v on w = w'} c_v = 0.
    This is a linear system in the N! unknowns {c_v : v in S_N}.
    """
    # Index of permutations
    perm_idx = {v: k for k, v in enumerate(all_perms)}
    nperms = len(all_perms)
    # Build constraints
    # For each w, bucket v by output word
    rows = []
    for w in word_subset:
        bucket = {}  # output word -> set of perm indices
        for v in all_perms:
            w_out = pi_v_on_word(w, v, N)
            bucket.setdefault(w_out, []).append(perm_idx[v])
        for w_out, perm_list in bucket.items():
            row = [0]*nperms
            for p in perm_list:
                row[p] = 1
            rows.append(row)
    if not rows:
        return nperms
    M = Matrix(rows)
    rank = M.rank()
    return nperms - rank


# -----------------------------------------------------------------------------
# Main driver
# -----------------------------------------------------------------------------

def run_case(N):
    n = N - 2
    print(f"\n=== Case N = {N}, n = {n} ===", flush=True)

    all_perms = list(permutations(range(1, N+1)))
    assert len(all_perms) == factorial(N)
    print(f"  |S_{N}| = {len(all_perms)}", flush=True)

    # T basis: all words in [n]^N
    all_words = list(product(range(1, n+1), repeat=N))
    print(f"  |T| = n^N = {n}^{N} = {len(all_words)}", flush=True)

    # T_{>=2} = span{v_x : |D(x)| >= 2}  where D(x) = [N-1] \ Asc(x) = {i : x_i >= x_{i+1}}
    def D(x):
        return [i for i in range(1, N) if x[i-1] >= x[i]]

    T_ge2_words = [x for x in all_words if len(D(x)) >= 2]
    print(f"  |T_{{>=2}} basis| = {len(T_ge2_words)}", flush=True)

    # dim ann_H(T): kernel of the action on ALL words
    dim_annT = compute_annihilator_dim(all_perms, all_words, n, N)
    print(f"  dim ann_H(T) = {dim_annT}", flush=True)
    dim_A = factorial(N) - dim_annT
    print(f"  dim A = N! - dim ann_H(T) = {factorial(N)} - {dim_annT} = {dim_A}", flush=True)

    # dim ann_H(T_{>=2})
    dim_annT_ge2 = compute_annihilator_dim(all_perms, T_ge2_words, n, N)
    print(f"  dim ann_H(T_{{>=2}}) = {dim_annT_ge2}", flush=True)

    dim_A0 = dim_annT_ge2 - dim_annT
    expected_A0 = 2**N + N - N*N - 2
    print(f"  dim A_0 = dim ann(T_{{>=2}}) - dim ann(T) = {dim_annT_ge2} - {dim_annT} = {dim_A0}", flush=True)
    print(f"  EXPECTED (Clio formula 2^N + N - N^2 - 2) = {expected_A0}", flush=True)
    print(f"  MATCH: {dim_A0 == expected_A0}", flush=True)

    return {
        "N": N, "n": n,
        "dim_annT": dim_annT, "dim_A": dim_A,
        "dim_annT_ge2": dim_annT_ge2, "dim_A0": dim_A0,
        "expected_A0": expected_A0, "match": dim_A0 == expected_A0,
    }


def factorial(n):
    r = 1
    for k in range(2, n+1):
        r *= k
    return r


def main():
    results = []
    for N in [4, 5, 6]:
        r = run_case(N)
        results.append(r)

    print("\n\n=== SUMMARY ===")
    for r in results:
        print(f"  N={r['N']} n={r['n']}:  dim A_0 = {r['dim_A0']}  (expected {r['expected_A0']})  "
              f"match={r['match']}  [dim A = {r['dim_A']}, dim ann_H(T) = {r['dim_annT']}]")


if __name__ == "__main__":
    main()
