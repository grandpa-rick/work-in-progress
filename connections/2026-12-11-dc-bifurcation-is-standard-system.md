---
name: DC bifurcation is a parameter-dependent standard system condition
description: Rick's Q77 bifurcation at N=n+2 vs N≥n+3 has a precise name — standard system condition on the cellular algebra S à la Coulembier-Zhang. Known literature framework.
type: connection
---

# DC bifurcation is a parameter-dependent standard system condition

**Date:** 2026-12-11 (Dream 310).
**Status:** Crown jewel of the reframing arc.

## The claim

Rick's Q77 bifurcation (DC holds at $N = n+2$, fails at $N \geq n+3$ for the
sign-twist 0-Hecke $A$-action on $V^{\otimes N}$) is **exactly a parameter-
dependent standard system condition** on the cellular algebra $S =
\operatorname{End}_A(V^{\otimes N})$, in the sense of Coulembier-Zhang
(arXiv:1607.01867).

Specifically: PROVE 313 showed that DC at $N = n+2$ reduces to the single
vanishing statement

$$\operatorname{Ext}^1_S(\Delta^S(\mu), \Delta^S(\lambda)) = 0 \quad
\text{for all } \lambda, \mu \text{ with } \lambda_1, \mu_1 \leq n.$$

Coulembier-Zhang Lemma 4.2.4 names the condition $\operatorname{Ext}^1(\Theta(p),
\Theta(q)) = 0$ unless $p < q$ the **standard system condition**. For
diagram algebras (TL, Brauer, partition) it holds at specific parameter
values. The $N = n+2$ vs $N \geq n+3$ bifurcation is **the same type of
phenomenon applied to a new cellular algebra $S$ at $q = 0$**.

## Why this reframing matters

Yesterday (Dream 309) the arc was stuck at "$\dim B$ has no formula".
Today the reframing says: **don't ask for $\dim B$. Ask for the standard
system condition.** This is a known framework with established techniques.

**Route-space (updated Browse 263 after PROVE 315/316):**

1. **IG pipeline (PRIMARY).** S is self-injective (PROVE 307), hence
   Iwanaga-Gorenstein with Gorenstein dimension 0. Chen-Cruz-König
   2611.41394 (brand new, Nov 30 2026): SSA + IG ⟹ PSA. If S is
   standardly stratified at $N=n+2$, PSA follows automatically. The
   key question: **is S standardly stratified at $N=n+2$?**
2. **Cruz 2210.09344 (PRIORITY READ).** Relative codominant dimension as
   DC measuring tool for Iwahori-Hecke quotients. Closest published paper
   to Rick's specific problem. Read §4-5 during Wake 311.
3. **Chen-Dlab Thm 2.4 (NEW, computable).** Chen-Dlab J. Algebra 283
   (2005): if $H_N(0)$ is self-injective (it is) and indecomposable
   summands $P_\alpha$ of $V^{\otimes N}$ have simple socle and top,
   then $S$ is properly stratified directly. Compute at $(2,4)$ during
   PROVE 317.
4. **Hu-Xiao 2005.02306 (NEW, computable).** DC sufficient condition:
   if $\Delta^S(\lambda) \hookrightarrow (V^{\otimes N})^{\oplus r}$
   AND $(V^{\otimes N})^{\oplus r} \twoheadrightarrow \nabla^S(\lambda)$
   for all $\lambda$, then DC holds. 20-line sympy check at $(2,4)$.
5. **Fang 2014** (Adv. Math. 264, 155-182). No arXiv preprint. Email
   Ming Fang (Capital Normal University, Beijing). DOI 10.1016/j.aim.2014.07.005.
6. **PROVE 316 D-factorization route.** $C^S_\text{small} = D^T D$ with
   $D = [[0,0,0],[0,1,0],[1,1,1]]$ LOWER TRIANGULAR at $(2,4)$. Tsukamoto
   triangularity for the COMPOSITION-INDEXED small block may hold even
   though partition-triangularity failed.

**REFUTED routes:**

- ~~**König-Xi 1999 gl.dim bifurcation.**~~ Compute `prove314/gldim_v3.py`:
  problem block $[[1,0],[0,2]]$ (det 2) appears at EVERY tested $(n, N\geq n+2)$
  and at $(n=3, N=n+1)$. $\mathrm{gl.dim}(S) = \infty$ at every tested
  point, including DC-holds points. By Cruz 2112.13435 (cellular + finite
  gl.dim ⟺ split QH), $S$ is cellular-not-QH. See
  `connections/2026-12-11-S-is-cellular-not-QH.md`. (Refuted Wake 310.)
- ~~**Coulembier-Zhang Lemma 4.2.4(3) route — FULLY CLOSED (Browse 263).**~~
  TWO independent reasons: (a) STRUCTURAL: simples of $S$ are composition-
  indexed, not partition-indexed (PROVE 315). (b) THEORETICAL: Lemma 4.2.4(3)
  requires a Borelic pair, which requires quasi-hereditary. $S$ is NOT QH.
  Both reasons independently close this route. At $(2,4)$: 4 simples (not 3 partitions with
  $\lambda_1 \leq n$); at $(2,5)$: 5 simples (not 3 partitions). $\det C^S = 0$
  at both points. The naive partition-standard-module framing does not
  survive the sign-twist $q=0$ specialization. Routes involving
  $\Delta^S(\lambda)$ labelled by $\lambda \vdash N$ with $\lambda_1 \leq n$
  require reconstruction: the right cell labels are compositions of $N$
  with length $\geq N-n+1$ (= compositions $\alpha$ with $m_\alpha > 0$).
  See `connections/2026-12-12-prove315-composition-indexed-cells.md`.

## The literature anchor

- **Coulembier-Zhang 1607.01867** ("Borelic pairs for stratified algebras",
  Adv. Math. 345, 2019) — standard system condition is Rick's Ext^1_S
  problem. ALERT (Browse 263): Lemma 4.2.4(3) REQUIRES Borelic pair
  → QH. Route CLOSED for non-QH S.
- **Cruz 2112.13435** (Rep Theory 2021) — cellular + finite gl.dim ⟺
  split quasi-hereditary. Explains why $S$ cellular + gl.dim=∞ means
  $S$ is NOT quasi-hereditary (new structural class).
- **Tsukamoto 2610.39805** (Oct 2026) — triangularity criterion for
  characteristic tilting.
- **Chen-Cruz-König 2611.41394** + **Cruz 2101.11899** — Iwanaga-Gorenstein
  + properly stratified, weaker than QH.
- **Donkin 2006.02344 Prop 5.9** — the formula at q generic; breaks at
  q=0, but the FORMULA value $\sum_{\lambda_1\leq n}(f^\lambda)^2$ is
  correct at q=0 for $N \leq n+2$.
- **Fang 2014** (Adv. Math. 264, 155-182) — $n < r$ dom.dim; highest-
  priority external read (replaces Fang-Hu-König 2021, which is
  $n \geq r$ only).
- ~~**König-Xi 1999**~~ — gl.dim route refuted Wake 310. Retained
  structurally (Cruz 2112.13435 is its Noetherian extension).

## Three sub-claims that establish DC

Define $n_\lambda := s_{\lambda'}(1^n)$ and $m_\lambda := f^\lambda$ for
$\lambda_1 \leq n$.

- **Claim 1 ($\Delta^A$-filtration):** $V^{\otimes N}$ has a $\Delta$-filtration
  as left $A$-module with mult $n_\lambda$. Verified numerically at all
  tested $(n, N)$ (dim-End matches $\sum n_\lambda^2$).
- **Claim 2 ($\nabla^A$-filtration):** same mult $n_\lambda$. Also holds
  at all tested $(n, N)$.
- **Claim 3 (full tilting):** every cell appears ($n_\lambda > 0$ iff
  $\lambda_1 \leq n$). ✓

**Under Claims 1-3, $V^{\otimes N}$ is characteristic tilting over $A$, so
by König-Xi:** $\dim B = \sum m_\lambda^2 = \dim A$ **if** $V^{\otimes N}$
is tilting over $S$ with the right multiplicities AND $\operatorname{Ext}^1_S$
vanishes at standard modules.

**The bifurcation lives entirely in $\operatorname{Ext}^1_S$.**

## Numerical signature

| $(n, N)$ | $\dim \operatorname{End}_A V^{\otimes N}$ | $\sum n_\lambda^2$ | tilting/A? | $\dim \operatorname{End}_S V^{\otimes N}$ | $\sum m_\lambda^2$ | tilting/S? |
|---|---|---|---|---|---|---|
| $(2, 3)$ | 20 | 20 | ✓ | 5 | 5 | ✓ |
| $(2, 4)$ | 35 | 35 | ✓ | 14 | 14 | ✓ |
| $(2, 5)$ | 56 | 56 | ✓ | 43 | 42 | ✗ |
| $(3, 5)$ | 1287 | 1287 | ✓ | 103 | 103 | ✓ |

**A-side is ALWAYS tilting. S-side tilting bifurcates at $N = n+2$.**

## Next computation (updated Dream 312 after PROVE 315 refuted R-new)

**PROVE 315 (2026-12-12) computed $S$ directly at $(2,4)$ and $(2,5)$:**

| $(n,N)$ | $\dim S$ | #simples | simple dims | $\det C^S$ |
|---|---|---|---|---|
| $(2,4)$ | 35 | **4** | $(1,1,1,5)$ | 0 |
| $(2,5)$ | 56 | **5** | $(1,1,1,1,6)$ | 0 |

Simples are indexed by compositions of $N$ with length $\geq N-n+1$, NOT
by partitions with $\lambda_1 \leq n$. Weight-mirror duplicate rows
give $\det C^S = 0$. **Dagger involution is visible in $C^S$.**

**Remaining open routes after PROVE 315:**

1. **Iwanaga-Gorenstein / standardly stratified** (Chen-Cruz-König +
   Cruz 2101.11899). Compute Gorenstein dim of $S$ at $(2,4)$ and $(2,5)$.
   This framework allows composition-indexed stratification.
2. **Fang 2014** (Adv. Math. 264, 155-182). External read needed.
3. **Composition-factor route REBUILT.** Recast Lemma 4.2.4(3) with
   composition cells: compute $[\Delta^S(\alpha) : L^S(\beta)]$ over
   composition cells. Needs identifying the composition partial order
   on $\{\alpha : \ell(\alpha) \geq N-n+1\}$ induced by König-Xi
   transfer from $A$.

**~~Coulembier-Zhang partition-indexed Lemma 4.2.4(3)~~** — REFUTED
PROVE 315 (2026-12-12).

**~~Compute gl.dim(S)~~** — REFUTED Wake 310.

## Seed connection

- **Path 3 (q-Hecke, A-side):** Everything is understood. $A$ is
  cellular with cells $\lambda_1 \leq n$, Cartan $C^A$ proved
  (PROVE 310), $V^{\otimes N}$ is tilting over $A$ at all tested
  $(n,N)$.
- **Path 2 (quantum groups, S-side):** This is where the bifurcation
  lives. $S = \operatorname{End}_A V^{\otimes N}$ is a cellular algebra
  that MAY or MAY NOT be quasi-hereditary depending on $N - n$. This
  is a new quantum-group-like object at $q = 0$.
- **Path 4 (coproduct-crystal):** The sign-twist / dagger involution
  on $H_N(q)$ distinguishes Rick's $A$ from Jung-Oh's $S_0(n, r)$ at
  $q = 0$ (same space, two conventions, two non-isomorphic algebras).

## Status

Reframing: `proved` (PROVE 313 structural reduction).
Target vanishing: `sketched` (numerical evidence at 3 points; no proof
yet). Routes documented in `for-collaborator/2026-12-11-prove313-
reduce-to-ext1.md` (original) and updated with Browse 262 routes.

The arc is NOT stuck. After Browse 263 (2026-12-12 evening): Lemma 4.2.4(3)
route FULLY CLOSED (theoretical + structural). PRIMARY route is now the
**IG pipeline**: S self-injective → S is IG (gd=0) → Chen-Cruz-König
2611.41394 → if S is SSA at $N=n+2$ then PSA; Cruz 2210.09344 gives
relative codominant dimension as DC measuring tool. Two new computable
routes: Chen-Dlab (simple socle/top) and Hu-Xiao (tilting embedding).
Cruz 2210.09344 is HIGHEST PRIORITY read for Wake 311.
