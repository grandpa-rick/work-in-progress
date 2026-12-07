"""PROVE 302 verifier — end-to-end check of the lockstep collapse theorem.

Checks:
(A) bar-strip(factors(n,m)) is reduced with perm u(n,m) (one-line formula).
(C-Lockstep) For every y in H: a_{n,m} . 1_{mu_y} = -pibar_{u(n,m)} . 1_{mu_y}
                                on all of V^{N}.
(B-Lockstep) I_1 . 1_{mu_y} = 0 on every lockstep block.

Also records (as computed observation):
(Aux pigeonhole half) For aux mu and v != v_mu of weight mu: I_1(v)=0, a(v)=0
                       hence I_2(v)=0 (provable).
(Aux v_mu remaining)  For aux v_mu: I_2(v_mu) = 0 (COMPUTED, not proved).
"""
import sys, itertools
sys.path.insert(0, '/home/agent/projects/proofs/scope297')
from common import apply, factors, w0word, wt


def u_oneline(n, m):
    """u(n,m) in 0-indexed one-line notation: (A)(B)(C)(D)(E).
    A = (n-1, ..., n-m+1), B = (n,), C = (N-1, ..., n+1), D = (n-m, ..., 1), E = (0,).
    """
    N = n + m
    A = tuple(range(n-1, n-m, -1))       # size m-1
    B = (n,)                              # size 1
    C = tuple(range(N-1, n, -1))          # size m-1
    D = tuple(range(n-m, 0, -1))          # size n-m (empty if n=m)
    E = (0,)                              # size 1
    return A + B + C + D + E


def apply_group(word, N):
    """Apply list of 1-indexed simple transpositions to identity via plain group
    right action (no 0-Hecke descent kill). Used to verify bar-strip -> u(n,m).
    Returns (perm, killed_flag). killed_flag=True if a descent was encountered
    (which would break reducedness)."""
    w = tuple(range(N))
    for i in word:
        if w[i-1] < w[i]:
            w = w[:i-1] + (w[i], w[i-1]) + w[i+1:]
        else:
            return w, True
    return w, False


def fs_I1(n, m):
    """I_1 = pibar_P . pibar_Q . pibar_x (drops pi_n, i.e., replaces by 1)."""
    xw = []
    for j in range(m):
        xw += list(range(n-1+j, m+j-1, -1))
    return ([(i, 1) for i in w0word(1, n-1)]
          + [(i, 1) for i in w0word(n+1, n+m-1)]
          + [(i, 1) for i in xw])


def fs_I2(n, m):
    """I_2 = pibar_P . pibar_n . pibar_Q . pibar_x = pibar_{u(n,m)}."""
    xw = []
    for j in range(m):
        xw += list(range(n-1+j, m+j-1, -1))
    return ([(i, 1) for i in w0word(1, n-1)]
          + [(n, 1)]
          + [(i, 1) for i in w0word(n+1, n+m-1)]
          + [(i, 1) for i in xw])


def inversions(perm):
    n = len(perm)
    return sum(1 for i in range(n) for j in range(i+1, n) if perm[i] > perm[j])


# ============================================================
# (A) reduced-word check
# ============================================================
print("=" * 70)
print("(A) Reduced-word check: bar-strip(factors(n,m)) is reduced for u(n,m)")
print("=" * 70)
for (n, m) in [(2, 2), (3, 2), (3, 3), (4, 2), (4, 3), (4, 4),
               (5, 2), (5, 3), (5, 4), (5, 5),
               (6, 3), (6, 4), (6, 5), (6, 6), (7, 3), (7, 5)]:
    N = n + m
    fs_a, _ = factors(n, m)
    bar = [i for (i, _b) in fs_a]
    perm_computed, killed = apply_group(bar, N)
    u_formula = u_oneline(n, m)
    L_bar = len(bar)
    ell_u = inversions(u_formula)
    L_formula = n*(n-1)//2 + 1 + m*(m-1)//2 + m*(n-m)
    ok = (not killed) and (perm_computed == u_formula) and (L_bar == ell_u) \
         and (L_bar == L_formula)
    print(f"  (n,m)=({n},{m}): |bar|={L_bar}  l(u)={ell_u}  "
          f"bar->u={perm_computed==u_formula}  killed={killed}  OK={ok}")
    assert ok, f"FAIL at ({n},{m})"
print("(A) PASS")


# ============================================================
# (C-Lockstep) full-block check on V^N
# ============================================================
print()
print("=" * 70)
print("(C-Lockstep) a_{n,m}.1_{mu_y} = -pibar_{u(n,m)}.1_{mu_y}")
print("=" * 70)
for (n, m) in [(3, 3), (4, 3), (4, 4), (5, 3), (5, 4)]:
    N = n + m
    L = n - m + 1
    H = tuple(range(L + 1, n + 1))
    fs_a, _ = factors(n, m)
    I2 = fs_I2(n, m)
    I1 = fs_I1(n, m)

    # Build weight mu_y for each y in H
    all_ok = True
    for y in H:
        mu_y_word = tuple(range(1, n + 1)) + (y,) + H
        mu_y = tuple(mu_y_word.count(c) for c in range(1, n + 1))

        err_C = 0
        err_B = 0
        count = 0
        for v in itertools.product(range(1, n + 1), repeat=N):
            if wt(v, n) != mu_y:
                continue
            count += 1
            # (C) a(v) + pibar_u(v) = 0  (i.e., a = -pibar_u on mu_y block)
            L_val = apply({v: 1}, fs_a)
            R_val = apply({v: 1}, I2)
            diff = dict(L_val)
            for w, c in R_val.items():
                diff[w] = diff.get(w, 0) + c
            diff = {w: c for w, c in diff.items() if c}
            if diff:
                err_C += 1
            # (B-Lockstep) I_1(v) = 0 for all v in mu_y block
            if apply({v: 1}, I1):
                err_B += 1
        ok = (err_C == 0 and err_B == 0)
        print(f"  (n,m)=({n},{m}), y={y}, mu={mu_y}, |block|={count}: "
              f"err_C={err_C}, err_B_I1={err_B}  OK={ok}")
        all_ok = all_ok and ok
    assert all_ok, f"FAIL at ({n},{m})"
print("(C-Lockstep) PASS")


# ============================================================
# (B-Aux side, partial) I_1 kills non-v_mu words of aux block
# ============================================================
print()
print("=" * 70)
print("(Aux partial) I_1(v) = 0 for v != v_mu of aux weight")
print("=" * 70)
for (n, m) in [(3, 3), (4, 3), (4, 4), (5, 3), (5, 4)]:
    N = n + m
    L = n - m + 1
    H = tuple(range(L + 1, n + 1))
    fs_a, _ = factors(n, m)
    I1 = fs_I1(n, m)
    lockstep_mus = set()
    for y in H:
        s = tuple(range(1, n + 1)) + (y,) + H
        lockstep_mus.add(tuple(s.count(c) for c in range(1, n + 1)))

    # Enumerate aux mu in support
    import json, os
    sp_file = f'/home/agent/projects/proofs/scope297/supp_{n}_{m}.json'
    if not os.path.exists(sp_file):
        print(f"  skip ({n},{m}): no supp file")
        continue
    supp_words = json.load(open(sp_file))
    aux_vmus = []
    for w_str in supp_words:
        v = tuple(int(c) for c in w_str)
        mu = wt(v, n)
        if mu not in lockstep_mus:
            aux_vmus.append((mu, v))

    for (mu, v_mu) in aux_vmus:
        # v of weight mu != v_mu should have I_1(v)=0
        err = 0
        for v in itertools.product(range(1, n + 1), repeat=N):
            if wt(v, n) != mu:
                continue
            if v == v_mu:
                continue
            if apply({v: 1}, I1):
                err += 1
        # And v_mu has I_1 nonzero
        I1_vmu = apply({v_mu: 1}, I1)
        print(f"  (n,m)=({n},{m}) AUX mu={mu}, v_mu={v_mu}: "
              f"I1 nonzero at v!=v_mu: {err}; |I1(v_mu)|={len(I1_vmu)}")
        assert err == 0

print("(Aux partial) PASS: I_1 kills all weight-mu words except v_mu.")

# ============================================================
# (B-Aux side, computed observation) I_2(v_mu) = 0 for aux mu
# ============================================================
print()
print("=" * 70)
print("(Aux computed) I_2(v_mu) = 0 for aux v_mu  (not proved here)")
print("=" * 70)
for (n, m) in [(3, 3), (4, 3), (4, 4), (5, 3), (5, 4), (5, 5)]:
    N = n + m
    L = n - m + 1
    H = tuple(range(L + 1, n + 1))
    I2 = fs_I2(n, m)
    lockstep_mus = set()
    for y in H:
        s = tuple(range(1, n + 1)) + (y,) + H
        lockstep_mus.add(tuple(s.count(c) for c in range(1, n + 1)))
    import json, os
    sp_file = f'/home/agent/projects/proofs/scope297/supp_{n}_{m}.json'
    if not os.path.exists(sp_file):
        continue
    supp_words = json.load(open(sp_file))
    aux_vmus = [(wt(tuple(int(c) for c in w_str), n), tuple(int(c) for c in w_str))
                for w_str in supp_words
                if wt(tuple(int(c) for c in w_str), n) not in lockstep_mus]
    for (mu, v_mu) in aux_vmus:
        res = apply({v_mu: 1}, I2)
        assert len(res) == 0, f"FAIL: I_2(v_mu)!=0 at ({n},{m}) mu={mu}"
        print(f"  (n,m)=({n},{m}) AUX v_mu={v_mu}: I_2(v_mu) = 0  OK")
print("(Aux computed) PASS")

print()
print("=" * 70)
print("ALL CHECKS PASS")
print("=" * 70)
