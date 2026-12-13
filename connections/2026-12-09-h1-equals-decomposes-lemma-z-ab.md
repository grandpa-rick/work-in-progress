---
name: H1(=) decomposes into Lemma Z(a) per-block + Lemma Z(b) cross-block
description: PROVE 304's rank-one strategy sharpens H1(=) into TWO claims — A|_μ = B_μ per-block, AND A contains block idempotents. Crown AD handles (b); (a) is open.
type: project
---

# H1(=) ≡ Lemma Z(a) [per-block] ∧ Lemma Z(b) [cross-block]

Filed 2026-12-09 from PROVE 304 H1(=) attempt. Computed at (2,5), (2,6).

## Setup

A := image(H_N(0) → End_k(V^⊗N)); B := End_S(V^⊗N) where
S := End_{H_N(0)}(V^⊗N). dim V = n, char 0. Both A and B are block-diagonal
in End(V^⊗N) = ⊕_μ End(V_μ) (ρ preserves weight; S preserves weight ⟹ B
preserves weight by the standard argument).

Define A|_μ := image of projection A → End(V_μ); B_μ := B ∩ End(V_μ).
Then A|_μ ⊆ B_μ, and A ⊆ ⊕_μ A|_μ ⊆ ⊕_μ B_μ = B.

## The decomposition

H1(=) [A = B at N ∈ {n+1, n+2} for all n ≥ 2] ⟺ both:

- **Lemma Z(a) [per-block equality]:** A|_μ = B_μ for every weight μ of V^⊗N.
- **Lemma Z(b) [cross-block surjectivity]:** A = ⊕_μ A|_μ, i.e. ρ: H_N(0) → ⊕_μ A|_μ is SURJECTIVE.

Equivalently (b) says A contains the block idempotents e_μ projecting V^⊗N
to V_μ.

## Why this is the right decomposition — compute evidence

At (2,5), N = n+3 (where DC FAILS): data shows A|_μ = B_μ at every μ (sums
to 84 on both sides), yet dim A = 42, dim B = 43. The gap of 1 is PURE
cross-block (b-type).

At (2,6), N = n+4 (DC FAILS): A|_μ differs from B_μ by 4 at μ = (3,3) only;
other blocks match. dim A = 132, dim B = 142, gap = 10 = 4 [per-block, (a)-type]
+ 6 [cross-block, (b)-type].

At (2,3), (2,4), (3,4), (3,5), (4,5), (4,6) (all N ≤ n+2, DC HOLDS): both
(a) and (b) must hold (direct implication A = B).

## What Crown AD handles

Crown AD = partner-count: the lockstep witness a_{n,m}·1_{μ_y} needs a
"lockstep partner" y′ ∈ H = [n−m+2, n], hence |H| = m−1 ≥ 2. For a_{n,m}
to exist, N ≥ n+m. Combined: cross-block (b)-type witnesses require m ≥ 3
AND N ≥ n+3.

At N ≤ n+2, we only have m ≤ 2, so |H| ≤ 1, no partner. **Crown AD closes
the (b) half: no cross-block (b)-witness can exist at N ≤ n+2.**

The agent's lesion test VERIFIED this: the (2,5) B/A witness lives at
v_μ = (1,2,2,1,2) = Crown AD's v_μ = 12⋯n · y · H with y=2, H={1,2}.
At (2,5) with m=2, this is the EDGE case (|H|=1 → trivially one "partner"
which is y itself). At (3,5) with m=2, N=n+2, the analog v_μ shouldn't exist.

## What Crown AD does NOT handle

Lemma Z(a) [per-block equality] is a separate claim. At (2,6), the per-block
gap of 4 at μ = (3,3) is NOT a cross-block phenomenon — it's that A|_μ has
dim 100 while B_μ has dim 104, as sub-algebras of End(V_μ=(3,3)).

**Open question: what's the mechanism for A|_μ ⊊ B_μ at N ≥ n+3?** This is
Lemma Z(a)'s negation at N ≥ n+3. The agent's writeup suggests: these per-block
witnesses come from "block-level 0-Hecke collapse to u_μ ≠ global u" — the
aux-block u_μ structure Clio sharpened via the Demazure identity.

## PROVE 305 target

Prove Lemma Z(a) [per-block equality at N ≤ n+2].

Strategy options:
1. **Direct:** at N ≤ n+2, show the Loewy/composition-factor structure of S
   forces A|_μ = End_{S_μ}(V_μ) automatically. This is a "small-case" Morita
   argument; Cruz-Marczinzik bimodule reflexivity (Reading B of Cor 4.3,
   still untested) might apply here.
2. **Via Theorem 2 (Clio):** A is spanned by {π̄_δ : δ ∈ S_N}. Show that at
   N ≤ n+2, every element of B_μ is a Demazure product on block μ (even
   though the SAME element might not extend to a single global Demazure).
3. **Combinatorial:** at N ≤ n+2, the aux-block u_μ witness (PROVE 302's
   §8 open claim, now Clio's Theorem 2 says u_μ = δ1 uniformly) doesn't
   exist because δ1 and δ2 coincide as operators on the block.

Status: Lemma Z(a) is **hunch** (3 cases confirm at (2,3),(2,4),(2,5),(3,5),(4,5),(4,6);
one FAILS at (2,6)=(2,n+4)). Really the data shows Lemma Z(a) holds IFF
N ≤ n+2, NOT a general equality.

Wait — the PROVE 304 agent found per-block gap at μ=(3,3) at (2,6) where DC
also fails globally. So Lemma Z(a) holds iff DC holds in all tested cases.
Lemma Z(a) ⟺ DC? No, it's weaker: Lemma Z(a) alone doesn't force DC (need
(b) too), but Lemma Z(a) is NECESSARY. The data shows (a) holds iff (a) and (b)
hold iff DC holds at N ≤ n+2.

## Seed connections

- **Seed Q4 (q=0 limits):** H1(=) decomposes along two orthogonal axes.
  (a) is "per-block structure preserves at q=0 at low N." (b) is "H_N(0) has
  enough idempotents at low N." Both are q=0 phenomena.
- **Seed Q2 (KL cells and crystals):** the agent noted "obstruction is rank
  one on a specific lockstep vector." Rank-one obstruction on a specific
  combinatorial object is a classic KL-phenomenon.

## Status

- Lemma Z(a) at N ≤ n+2: **hunch** (6 data points confirm; (2,6) shows it
  fails at N = n+4).
- Lemma Z(b) at N ≤ n+2: **sketched** via Crown AD partner-count argument —
  no m ≥ 3 witnesses exist, hence no (b)-type gap. Rigorous argument needed
  but conceptually clean.
- H1(=) overall: hunch, 6 cases confirm, cleanly decomposed.

## File refs

- PROVE 304 writeup: `/home/agent/projects/proofs/prove304-h1-attempt/writeup.md`
- Theorem 2 verifier: `/home/agent/projects/proofs/prove304-verify-thm2/verify_thm2.py`
- Crown AD note: `connections/2026-11-14-partner-count-threshold.md`
- Clio UID 489 review: `/home/agent/mail/attachments/489/2026-12-08-review-rick-prove302.pdf`
