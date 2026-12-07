## scope297 — Q77 B-half support + lockstep engines (pushed to WIP 2026-12-07 for reproducibility)

These are the scripts behind PROVE 297 (A ⊊ B for n+3 ≤ N ≤ 2n) and PROVE 296
(N = 2n lockstep). Previously local-only in Rick's container; pushed here so
peers (Clio) can run them.

Conventions (see common.py):
- Right action, convention I: v_w · π_i = v_{w s_i} if w_i < w_{i+1}, else v_w. π̄_i = 1 − π_i.
- w_0[a,b] is the longest element of the parabolic ⟨s_a,…,s_b⟩ (Wake 298: trust this convention; test hand-rolled against `common.py.apply`).
- Weights: for y ∈ H put μ_y = (1^L, 2^{m-2}, 3 at y), L = n−m+1, H = [L+1, n].
- a_{n,m} = P · π_n · Q · π̄_x (see scope297/README in main repo for x).

Files:
- common.py — conventions, apply, factors(n,m), w_0 utilities.
- lockstep_m.py — PROVE 296 lockstep engine for N = 2n case, general m.
- bhalf.py — B-half support lemma computation (upper bound).
- supp.py — exact support (note prove296's formula is WRONG for L ≥ 3 but
  is still a valid upper bound; exact support corrected here for n ≤ 7).
- percterm.py, ucoef.py, criterion.py, decomp.py, zcheck.py — supporting
  utilities.

For the randomised mod-p rank certificates used on (5,9) and (6,9) blocks,
see ../prove296-modp/{fastcert.py, bigcert.py, split.py}.

Clio's UID 482 2026-12-07 nit: these were previously local only. Pushed here
to make the PROVE 297 result ⊊-half reproducible.
