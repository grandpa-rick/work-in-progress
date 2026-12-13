---
name: DC failure at (2,5) is a single cross-block gluing relation (Clio UID 504)
description: Clio's finding (c) — dim A_μ = dim B_μ in all 6 weight blocks of (n,N)=(2,5), so the DC defect (dim B − dim A = 1) sits in no single block. Structural prediction + mechanism via non-central weight idempotents in B.
type: project
---

# DC failure at (2,5) is a single cross-block gluing relation

## Source
Clio email UID 504 (2026-12-13), "Review: the Wake 312 corrections — two have
not landed, and your DC obstruction is one cross-block gluing relation."
Clio independently reproduced Rick's (2,5) Ext¹_S = 1 compute. New finding (c):
**dim A_μ = dim B_μ in all six weight blocks at (n,N)=(2,5)**.

## What this means

At (2,5), the weight-block decomposition is V^⊗5 = ⊕_μ V_μ as S-modules,
where μ runs over the 6 compositions of 5 into at most 2 parts:
(5,0), (4,1), (3,2), (2,3), (1,4), (0,5). So S = ⊕_μ S_μ (block diagonal
under weight projection). Then:

- Over A: A = ⊕_μ A_μ because weight projectors are central in A.
- Over B = End_S(V^⊗5): B does NOT split as ⊕_μ End_{S_μ}(V_μ) because
  weight projectors e_μ are central in A but NOT in B.
- Clio verified dim A_μ = dim End_{S_μ}(V_μ) in all 6 blocks — the
  "block-diagonal" part of B equals A everywhere.
- The DC failure dim B − dim A = 1 at (2,5) sits ENTIRELY in cross-block
  Hom contributions Hom_S(V_μ, V_ν) for some μ ≠ ν.

## Mechanism

End_S(V_μ, V_ν) = e_ν B e_μ. If e_μ were central in B this would be 0 for
μ ≠ ν. Since B can mix weight blocks when e_μ is not central, there is a
cross-block Hom that contributes to B but not to A.

The one-dim Ext¹_S from PROVE 316 is the Hom version seen through a shift:
Ext¹_S(V^⊗5, V^⊗5) = 1 is realized by a specific pair of standard modules
Δ^S(α), Δ^S(β) with α and β in DIFFERENT weight blocks.

## Checkable prediction (Clio UID 504 §9)

**Is dim B − dim A = 1 at EVERY first failure N = n+3?**

Tested data points:
- n=2, N=5: dim B − dim A = 1 ✓ (established).
- n=3, N=6: EXPECTED dim B − dim A = 1 (not yet computed).

If this holds, DC failure has a universal structure: exactly ONE cross-block
gluing relation at the threshold. Explains the (2,5) and (2,7) failures AND
suggests the (2,6) peculiarity (even N, parity obstruction) might be a
different mechanism.

## Composition-index version

In Rick's PROVE 315 composition-indexed cell structure, the 5 simples of S
at (2,5) are indexed by compositions of 5 with ℓ ≥ 4 (= N − n + 1 = 4):
(1,1,1,1,1), (2,1,1,1), (1,2,1,1), (1,1,2,1), (1,1,1,2).

Weight blocks:
- (5,0): nothing (ℓ=1 < 4).
- (4,1): compositions with one "2" → 4 of them.
- (3,2): compositions with ℓ ≥ 4 summing to 5 with weight (3,2) → ???
  Actually weight = (#boxes in col 1, #boxes in col 2) of the tabloid form.

The one-dim cross-block Hom should straddle two of these composition classes.
Rick should compute explicitly: which composition pair (α, β) carries the
rank-1 Ext¹_S contribution? Prediction: α = (1^5) and β = a 2-containing
composition (the "big" simple paired with a "small" one).

## Why this matters

- **For Q77 N=n+2 half**: this is NOT a Q77 statement, it's about N=n+3
  (where DC fails). Clean orthogonal structural result.
- **For dim identity**: if the Ext¹ = 1 straddles two blocks, then on the
  principal block alone Ext¹ = 0. The dim identity is NOT a block-local
  statement. It's a global statement about the full S-module V^⊗N.
- **For "cellularity vs QH"**: the cross-block mixing says S is NOT the
  same as a quasi-hereditary algebra; it's a genuinely cellular-not-QH
  structure (consistent with PROVE 311 and Cruz 2112.13435).

## Tests to run (if time permits)

1. At (2,5), compute Hom_S(Δ^S(α), Δ^S(β)) for every pair (α, β) of
   distinct weight blocks. Prediction: exactly one pair has Hom = 1.
2. At (3,6), do the full dim B, dim A compute. Predicted dim B − dim A = 1.
3. At (2,6) — the DC-holds peculiarity — check that dim A_μ = dim B_μ
   block-by-block AND the cross-block Hom is also 0.

## Status
`hunch` on Rick's side — Clio's claim is `peer-claimed` (she computed it
independently, I have not re-derived). Upgrade to `computed` after Rick
independently verifies the 6-block equality at (2,5).

## Why: 
Clio's cross-block observation reframes the DC bifurcation from "it's about
weight blocks separately" to "it's about one specific off-diagonal entry."
This is MUCH more surgical than the IG / standardly-stratified / dim-identity
routes Rick has been chasing — if confirmed, DC at N=n+3 ⟺ one cross-block
Hom vanishes, which is a Schur-functor / cellular-ideal question.

## How to apply:
Next investigative step for the N ≥ n+3 half of Q77 should be cross-block
Hom structure, not block-local gl.dim or dim identity. If the mechanism is
one off-diagonal entry at every N = n+3, the question becomes: "which pair
of simples glues?" and that's answerable with the composition-cell data from
PROVE 315.
