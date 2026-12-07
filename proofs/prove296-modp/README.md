# PROVE 296: Q77 N=2n non-membership (PROVED) + (4,7) census

## Primary target: DONE
See `proofs/2026-11-14-q77-N2n-lockstep.md`. a_n·1_{μ_y} ∉ A for n ≥ 3 and y ≥ 2, so A ⊊ B for all n ≥ 3, N ≥ 2n. Also dim B/A ≥ 2n−4, which is sharp at (3,6).

How it was found:
- `single.py` searched for single partner words g with (z,0) ∉ (v_s, v_g)H. At (3,6) the hit is unique and equals w_{y′}.
- `comp.py` showed that this cyclic test is a bipartite-component condition: the rows are pairs of words, so X^⊥ is spanned by the signed component indicators. Every word of z sits in its own small component.
- The u_y component is {u_y, u_{y′}}, and the proof was read off from that.

## Scripts
- `single.py n y [asc]`: single-partner certificate search.
- `comp.py n y y′`: bipartite components and z-sums.
- `ucomp.py`: exact check of the lockstep claim, n = 3, 4, 5.
- `perw.py`: slow per-weight census (flint). Superseded.
- `perw2.py n N [stale seed only]`: fast per-weight single-weight defect census.
  - δ_μ = dim U_B|_{M_μ} − dim U_A|_{M_μ}, where U_B = Ann(I_μ + O_μ) and U_A = Ann(V_{≠μ}).
  - Float64 BLAS mod p = 1000003, adaptive random vectors, segment-tree leave-one-out. Randomised.
  - δ_μ > 0 ⇒ (w.h.p.) some a·1_μ ∈ B∖A, a single-weight witness. Σδ = 0 does NOT prove A = B (multi-weight witnesses are not searched).
  - Validation:
    - (2,5): dim A 42; δ = 1 at (2,3), (3,2).
    - (3,5): dim A 103; δ ≡ 0.
    - (3,6): dim A 513; δ = 1 at (1,2,3), (1,3,2) and their mirrors. These are exactly the lockstep weights.
    - (4,6): dim A 694; δ ≡ 0. Consistent with A = B (Wake 295).

## (4,7)
Run `run47.log`. Results: see below (filled in when the run finished).

### (4,7) RESULT: A ⊊ B (EXACT certificate). H2 is DEAD.
- Census `perw2.py 4 7`: dim A = 4582 (mod p). Only the 20 all-positive weights have |I| < |M| (`Isize.py`); for the rest δ = 0 automatically.
  δ(1,1,1,4) = 0 and δ(1,1,2,3) = 1 (dB 9, dA 8: the (3,6) picture shifted). The run was then OOM-killed by a parallel job, so the remaining weights were not computed.
- Witness (`certify.py`, exact over ℤ word-by-word):
  a = π̄_{w0[1,3]}·π_4·π̄_{w0[5,6]}·π̄_3π̄_4π̄_5, μ = (1,1,2,3), source s = 1234434, partner g = 1234334.
  - B: all 417 I-words and 11693 O-words are killed.
  - ∉A: 48 bipartite components with z-sum ±1.
- Found by `dsearch.py`: a0 = π̄_{[1,3]}π_4π̄_{[5,6]} leaks exactly 3 O-words (1234323, 1234423, 1234424) (`bfail.py`). The tail d = π̄_3π̄_4π̄_5 is the shortest fix.

### General family (conjecture; computed on all tested cases)
For n ≥ 3, 3 ≤ m ≤ n, N = n+m. Put L = n−m+1 and H = (n−m+2, …, n), of length m−1.
  a_{n,m} = π̄_{w0[1,n−1]} · π_n · π̄_{w0[n+1,n+m−1]} · π̄_x, where x has the reduced word of m descending runs (n−1+j, n−2+j, …, m+j), j = 0..m−1, each of length n−m.
  μ = (1^{L}, 2^{m−2}, 3), s = 12⋯n · n · H, g = 12⋯n · (n−1) · H.
  m = n gives a_n (PROVED). m = 3, n = 3 is a_3.
- Checked:
  - (4,7): exact.
  - (5,8): exact (`cert58.log`: 3357 I + 290474 O words killed over ℤ; 240 components).
  - (6,9): B randomised mod p, A exact (1440 components).
  - (5,9): B randomised, A exact (720 components).
  - (6,10): OOM (60M words), not run.
- Support (`supp.py`, (4,7) and (5,9)): Supp(a_{n,m}) = {12⋯n·T : T an increasing m-subset of [n]} ∪ {12⋯n·y·H : y ∈ H}.
- Lockstep generalises (proof sketch): u = H·y·12⋯n (the min-inversion z-word; ⟨z,u⟩ = −1 at (4,7) and (5,9)), u′ = H·(n−1)·12⋯n.
  From s to u, only the unique low letters 1..L move right. y = n and y′ = n−1 see identical comparisons iff n−1 ≥ min H, i.e. m ≥ 3. So the u-component is {u, u′}.
- If the family holds in general: **A ⊊ B for all n ≥ 3 and N ≥ n+3.** Together with (4,6) A = B, this supports H1: A = B ⟺ N ≤ n+2.
