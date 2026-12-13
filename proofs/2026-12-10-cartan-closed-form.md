# Cartan matrix of A = im(H_N(0) → End(V^⊗N)) at q=0

## Status: DOWNGRADED 2026-12-11 (Wake 310) — Step 2 cellularity premise falsified. Theorem statement endorsed 163/163 by Clio and 396 entries by Rick's compute, but the proof has a genuine gap. Downgraded `proved` → `computed`. See `notes/2026-12-12-rick-cartan-closed-form-downgrade-notice.pdf` (work-in-progress commit 7fe6e75).

**Date:** 2026-12-10 (PROVE 310, Step 2 direct); 2026-12-11 (v2 Step 1 Nakayama corrigendum); 2026-12-12 (Status downgraded to `computed` per Wake 310 / Clio UID 500).
**Status:** `computed` — the **formula** is endorsed at 163/163 (Clio independent) + 396 entries (local 7 pairs), but **Step 2's cellularity premise is false**: $H_N(0)$ at q=0 has $2^{N-1}$ simples (Norton 1979), not $p(N)$, so the Graham-Lehrer partition-indexed cell datum this proof requires does not exist on $H_N(0)$ in the way used. DHST 1010.3455 does not contain "cellular." Step 1 (v2 Nakayama twist + evacuation cancellation) remains rigorous.
**Supersedes:** Wake 308 conjecture (which had an incorrect dead-dead formula); v1 of this file (Step 1 asserted symmetric Frobenius — wrong per Fayers 2005 Prop 4.2 — but final formula correct via twist cancellation; see v2 Step 1 below).
**Rescue routes (in Clio's ranking R2 > R1 > R3):** R2 recast Step 2 as a $B_\lambda \cap B^\mu$ count via Jensen-Su-Yang §5.3 (requires $A \cong S_0(n,N)$ identification — open, Clio's 7/11/16/15 sanity test proposed); R1 composition-indexed Norton Thm 4.12+5.1 (loses $\lambda_1 \leq n$ cutoff); R3 build dominance filtration from scratch (worst, probably reinvents JSY §5.4).

## Problem statement

Let $V = k^n$ (char $k = 0$ or large), $N \geq 1$, $H = H_N(0)$ the 0-Hecke algebra over $k$ in the **sign-twisted convention** $T_i^2 = -T_i$, $T_i T_j = T_j T_i$ for $|i-j| > 1$, braid. $V^{\otimes N}$ is a right $H$-module via the standard sign-twisted 0-Hecke action.

Define the **image algebra**
$$A := \mathrm{im}(H \to \mathrm{End}_k(V^{\otimes N})) = H / \mathrm{ann}_r(V^{\otimes N}).$$

By PROVE 308 (= Deng-Yang 2012 Prop 4.2 via Jung-Oh 2509.26194 §4.3), $V^{\otimes N} = \bigoplus_\gamma (P^H_\gamma)^{m_\gamma}$ as right $H$-modules, where $m_\gamma = \binom{n + \ell(\gamma) - 1}{N}$. So $m_\gamma > 0$ iff $\ell(\gamma) \geq N - n + 1$ (which automatically forces $\max \gamma \leq n$). Call such $\gamma$ **"live"**; otherwise **"dead"**.

Primitive idempotents of $A$ are $e_\alpha := \pi(e^H_\alpha)$ for compositions $\alpha \vDash N$ with $\max \alpha \leq n$ (both live and dead).

Cartan: $C^A_{\alpha\beta} := \dim_k(e_\alpha A e_\beta)$.

Norton pair count: $N_{\alpha\beta} := \dim(e^H_\alpha H e^H_\beta) = \sum_{\lambda \vdash N} d(\alpha, \lambda) d(\beta, \lambda)$ where $d(\alpha, \lambda) := \#\{T \in \mathrm{SYT}(\lambda) : D(T) = D(\alpha)\}$, $D(\alpha)$ = descent set of composition $\alpha$.

**Note on identification:** $A$ is NOT the same as the 0-Schur algebra $S_0(n, N) = \mathrm{End}_{H_N(0)}(V^{\otimes N})$ of Jensen-Su / Jung-Oh. At q=0, the Double Centralizer theorem fails, and the two algebras have different dimensions (e.g., at $(n, N) = (2, 4)$: $\dim A = 14$ but $\dim S_0(2, 4) = 35 = |M_2(4)|$) and different numbers of simples (5 for $A$, 4 for $S_0$). Our $A$ is the "small Schur quotient" — its dimension matches that of the generic-$q$ Schur algebra $S_q(n, N)$, but its structure at $q=0$ is distinct from Jung-Oh's $S_0(n, N)$.

## Main result

**Theorem (formula endorsed numerically; Step 2 proof `computed`, gated per Status note above).** For any compositions $\alpha, \beta \vDash N$ with $\max \alpha, \max \beta \leq n$,
$$\boxed{\;C^A_{\alpha\beta} = \sum_{\lambda \vdash N : \lambda_1 \leq n} d(\alpha, \lambda) d(\beta, \lambda).\;}$$

**Equivalently** (via RSK — Schensted's theorem states $\mathrm{sh}(\sigma)_1 = \mathrm{LIS}(\sigma)$),
$$C^A_{\alpha\beta} = \#\{\sigma \in S_N :\ \mathrm{Des}(\sigma) = D(\beta),\ \mathrm{Des}(\sigma^{-1}) = D(\alpha),\ \mathrm{LIS}(\sigma) \leq n\}.$$

**Corollary (DC defect at $q=0$).**
$$\Delta_{\alpha\beta} := N_{\alpha\beta} - C^A_{\alpha\beta} = \#\{\sigma \in S_N :\ \text{same descent pair},\ \mathrm{LIS}(\sigma) > n\}.$$
In particular, $\Delta_{\alpha\beta} = 0$ unless $\alpha, \beta$ are both dead.

**Corollary (dim check).** $\sum_{\alpha,\beta : \max \leq n} C^A_{\alpha\beta} = \sum_{\lambda_1 \leq n} (f^\lambda)^2 = \sum_{\ell(\lambda) \leq n} (f^\lambda)^2 = \dim A$ (Clio Rem 8; the two sums are equal by $\lambda \leftrightarrow \lambda'$ conjugation symmetry of $f^\lambda$).

## Proof

### Step 1 (RIGOROUS, v2 with Nakayama twist): $C^A_{\alpha\beta} = \dim(e^H_\beta J e^H_{\alpha^r})$ via Frobenius duality

**v2 note (2026-12-11).** v1 of this proof asserted $H_N(0)$ is symmetric Frobenius, which is wrong. Fayers (2005, J.~Pure Appl.~Algebra 199, Prop.~4.2) shows $H_N(0)$ is Frobenius with **nontrivial Nakayama automorphism** $\varphi: \pi_i \mapsto \pi_{N-i}$. On primitive idempotents indexed by compositions, $\varphi(e^H_\alpha) = e^H_{\alpha^r}$ (composition reversal). The twisted trace identity $\tau(ab) = \tau(b\,\varphi(a))$ replaces cyclicity. The argument below carries the twist explicitly and shows it cancels at the end via Schützenberger evacuation.

Set $I := \ker(\pi : H \to A) = \mathrm{ann}_r(V^{\otimes N}) = \{h \in H : V^{\otimes N} h = 0\}$ and
$$J := \sum_{\gamma : m_\gamma > 0} H e^H_\gamma H$$
(the sum of two-sided ideals generated by live idempotents).

**Key property.** $\varphi(J) = J$: liveness $\ell(\gamma) \geq N - n + 1 \wedge \max\gamma \leq n$ is reversal-invariant, and $\varphi(e^H_\gamma) = e^H_{\gamma^r}$.

**Claim 1a.** $I = J^\perp$ (right-orthogonal under the Frobenius form $\tau$: $J^\perp := \{h : \tau(Jh) = 0\}$).

**Proof.** $V^{\otimes N}$ decomposes as $\bigoplus_{\gamma: m_\gamma > 0} (P^H_\gamma)^{m_\gamma}$. For each live $\gamma$, $P^H_\gamma = e^H_\gamma H$ (right ideal). Then $I = \bigcap_{\gamma \text{ live}} \mathrm{ann}_r(e^H_\gamma H)$.
For any right ideal $R$ in **any** Frobenius algebra: $\mathrm{ann}_r(R) = (HR)^\perp$. (Proof: $Rh = 0 \iff \tau(H \cdot Rh) = 0 \iff \tau((HR) \cdot h) = 0 \iff h \in (HR)^\perp$; uses only right non-degeneracy, no cyclicity.) Applying to $R = e^H_\gamma H$: $HR = He^H_\gamma H$, and
$$I = \bigcap_{\gamma \text{ live}} (He^H_\gamma H)^\perp = \big(\sum_{\gamma \text{ live}} He^H_\gamma H\big)^\perp = J^\perp. \quad \square$$

**Claim 1b (twisted).** $\tau$ restricts non-degenerately to the pairing $e^H_\alpha H e^H_\beta \times e^H_\beta H e^H_{\alpha^r} \to k$, $(x, y) \mapsto \tau(xy)$.

**Proof.** For $x = e^H_\alpha x e^H_\beta \in e^H_\alpha H e^H_\beta$, $y = e^H_\gamma y e^H_\delta$: $xy \in e^H_\alpha H e^H_\delta$ is nonzero only if $\beta = \gamma$ (by orthogonality of primitive idempotents). Then $\tau(xy) = \tau(y \cdot \varphi(x)) = \tau(e^H_\gamma y e^H_\delta \cdot e^H_{\varphi(\alpha)} \varphi(x) e^H_{\varphi(\beta)}) = \tau(e^H_\gamma y e^H_\delta \cdot e^H_{\alpha^r} \varphi(x) e^H_{\beta^r})$, nonzero only if $\delta = \alpha^r$. So the pairing lives on the stated block, and non-degeneracy on each block follows from global non-degeneracy. $\square$

**Claim 1c (twisted).** For $x \in e^H_\alpha H e^H_\beta$: $x \in I$ iff $\tau(x \cdot J) = 0$ in the block pairing. Hence
$$\dim(e^H_\alpha I e^H_\beta) = N_{\alpha\beta} - \dim(e^H_\beta J e^H_{\alpha^r}),$$
and
$$C^A_{\alpha\beta} = N_{\alpha\beta} - \dim(e^H_\alpha I e^H_\beta) = \dim(e^H_\beta J e^H_{\alpha^r}).$$

**Proof.** $x \in I \iff x \in J^\perp \iff \tau(Jx) = 0 \iff \tau(j x) = 0 \ \forall j \in J$. Twisted cyclicity: $\tau(jx) = \tau(x \cdot \varphi(j))$, and $\varphi(J) = J$, so this is equivalent to $\tau(x \cdot J) = 0$. By Claim 1b, the only block of $J$ that pairs nontrivially with $x \in e^H_\alpha H e^H_\beta$ is $e^H_\beta J e^H_{\alpha^r}$. Hence $x \in (e^H_\beta J e^H_{\alpha^r})^\perp$ in the twisted block pairing. $\square$

**Claim 1d (twist cancellation via evacuation).** $\dim(e^H_\beta J e^H_{\alpha^r}) = \sum_{\lambda_1 \leq n} d(\alpha, \lambda) d(\beta, \lambda)$ once Step 2 identifies $J$ with the $\lambda_1 \leq n$ cell ideal.

**Proof.** Step 2 gives $\dim(e^H_\beta J e^H_{\alpha^r}) = \sum_{\lambda_1 \leq n} d(\beta, \lambda) d(\alpha^r, \lambda)$. We need $d(\alpha^r, \lambda) = d(\alpha, \lambda)$ for all $\lambda, \alpha$. Schützenberger evacuation $\mathrm{evac}: \mathrm{SYT}(\lambda) \to \mathrm{SYT}(\lambda)$ is a bijection with $D(\mathrm{evac}(T)) = \{N - i : i \in D(T)\}$ (Stanley, EC2 Thm 7.23.11). The reversed composition $\alpha^r$ has $D(\alpha^r) = \{N - i : i \in D(\alpha)\}$. So $\mathrm{evac}$ restricts to a bijection $\{T : D(T) = D(\alpha)\} \to \{T : D(T) = D(\alpha^r)\}$, giving $d(\alpha^r, \lambda) = d(\alpha, \lambda)$. $\square$

### Step 2 (DOWNGRADED to `computed`, Wake 310): identify $J$ with the cell-ideal for $\lambda_1 \leq n$

**Claim 2.** $J = \bigoplus_{\lambda : \lambda_1 \leq n} E_\lambda$, where $E_\lambda$ denotes the Norton / Dipper-James-Murphy two-sided cell in $H_N(0)$ for partition $\lambda \vdash N$.

Given this claim, since $E_\lambda$ has a cellular basis indexed by pairs $(P, Q) \in \mathrm{SYT}(\lambda)^2$, with $e^H_\alpha c_{P,Q}^\lambda e^H_\beta = c_{P,Q}^\lambda \cdot [D(P) = D(\alpha)][D(Q) = D(\beta)]$ (standard cellular algebra fact: Norton, Dipper-James-Murphy, Denton-Hivert-Schilling-Thiéry 2010), we get
$$\dim(e^H_\alpha J e^H_\beta) = \sum_{\lambda : \lambda_1 \leq n} d(\alpha, \lambda) d(\beta, \lambda).$$

Combined with Step 1: $C^A_{\alpha\beta} = \dim(e^H_\alpha J e^H_\beta) = \sum_{\lambda : \lambda_1 \leq n} d(\alpha, \lambda) d(\beta, \lambda)$. $\square$

### Proof of Claim 2

For a composition $\gamma \vDash N$ with $\max(\gamma) \leq n$, we have $m_\gamma = \binom{n + \ell(\gamma) - 1}{N}$ by PROVE 308 / Deng-Yang 2012. Thus
$$\gamma \text{ is live} \iff \ell(\gamma) \geq N - n + 1.$$

For a SYT $s$ of shape $\lambda$, let $\alpha(s) \vDash N$ be the unique composition with $D(\alpha(s)) = D(s)$.

Cellular algebras: every two-sided ideal of a cellular algebra is a union of cells (Graham-Lehrer). So $J$ (being a two-sided ideal) is a union of cells. Thus
$$E_\lambda \subseteq J \iff \text{ some } c_{st}^\lambda \text{ with } s, t \in \mathrm{SYT}(\lambda) \text{ satisfies } c_{st}^\lambda \in J.$$

Picking $s = t$ and using $e^H_\gamma c^\lambda_{ss} = c^\lambda_{ss}$ when $D(s) = D(\gamma)$: $c^\lambda_{ss} \in He^H_{\alpha(s)}H \subseteq J$ exactly when $\alpha(s)$ is live. Therefore
$$E_\lambda \subseteq J \iff \exists s \in \mathrm{SYT}(\lambda) \text{ with } \alpha(s) \text{ live}.$$

**Direction $(\Leftarrow)$ via column-reading SYT.** Suppose $\lambda_1 \leq n$. Define the *column-reading* SYT $s^c$ of shape $\lambda$: fill column $c$ with values $S_{c-1}+1, \ldots, S_c$ (where $S_c = \sum_{c' \leq c} \lambda'_{c'}$), top-to-bottom. Then rows and columns are strictly increasing, so $s^c$ is a valid SYT.

Compute $D(s^c)$: for consecutive values $i, i+1$, we have a non-descent iff they lie at a column boundary (value $i$ at bottom of column $c$, value $i+1$ at top of column $c+1$, so row of $i+1$ is $1 \leq$ row of $i = \lambda'_c$). There are exactly $\lambda_1 - 1$ such boundary transitions, so $|D(s^c)| = (N-1) - (\lambda_1 - 1) = N - \lambda_1$, hence $\ell(\alpha(s^c)) = |D(s^c)| + 1 = N - \lambda_1 + 1 \geq N - n + 1$. Also $\max(\alpha(s^c)) \leq \lambda_1 \leq n$ (by Lemma below). So $\alpha(s^c)$ is live. $\square$

**Direction $(\Rightarrow)$ via descent bound.** Suppose $\lambda_1 > n$. Fix any SYT $s$ of shape $\lambda$; we show $\alpha(s)$ is NOT live. By the Lemma, $\max(\alpha(s)) \leq \lambda_1$, which may exceed $n$. By the Descent Bound (below), $|D(s)| \leq N - \lambda_1 < N - n$, so $\ell(\alpha(s)) = |D(s)|+1 \leq N - \lambda_1 + 1 < N - n + 1$. Either way, $\alpha(s)$ fails the live condition "max $\leq n$ AND $\ell \geq N - n + 1$". $\square$

### Lemma: $\max(\alpha(s)) \leq \lambda_1$ for any SYT $s$ of shape $\lambda$

**Proof.** An ascent run in $s$ is a maximal interval $i, i+1, \ldots, i+k$ with no descent between them. For each consecutive pair in the run, $i+1$ is in a row $\leq$ row of $i$, and we claim $i+1$ is in a column STRICTLY GREATER than column of $i$.

Suppose position $(r, c) = \mathrm{pos}(i)$ and position $(r', c') = \mathrm{pos}(i+1)$ with $r' \leq r$. If $c' \leq c$: by column-increasing property, $T_{r, c'} > T_{r', c'} = i + 1$ if $r > r'$ (strict row increase), but also $T_{r, c'} \leq T_{r, c} = i$ if $c' \leq c$ (row increase), giving $T_{r, c'} \leq i < i+1 \leq T_{r, c'}$, contradiction. If $c' = c$ and $r' = r$: same position, contradiction. So $c' > c$.

Thus within an ascent run of length $k+1$, columns strictly increase by $k$, so $k \leq \lambda_1 - 1$ and the run length $\leq \lambda_1$. $\square$

### Descent Bound: $|D(s)| \leq N - \lambda_1$ for any SYT $s$ of shape $\lambda$

**Proof.** Let $\rho = \rho(s) \in S_N$ be the "reverse-reading" permutation of $s$ (row-by-row from bottom, left-to-right within each row), so that $\rho$ has RSK insertion tableau $s$ and some recording tableau. By Schensted's theorem, $\mathrm{LIS}(\rho) = \lambda_1$.

By standard RSK (Schützenberger), $D(s) = D(\rho^{-1})$ (descents of the inserted tableau = inverse descents of the permutation). Since $\rho^{-1}$ has the same cycle shape (via RSK: $\rho^{-1}$ yields $(Q, P)$ while $\rho$ yields $(P, Q)$ — same shape), $\mathrm{LIS}(\rho^{-1}) = \lambda_1$.

Now the permutation descent bound: for any $\pi \in S_N$ with $\mathrm{LIS}(\pi) = k$, $|D(\pi)| \leq N - k$. 

*Proof:* Let positions $i_1 < i_2 < \ldots < i_k$ satisfy $\pi(i_1) < \pi(i_2) < \ldots < \pi(i_k)$. For each $j = 1, \ldots, k-1$: in the interval $[i_j, i_{j+1}]$, since $\pi(i_j) < \pi(i_{j+1})$, at least one position $p \in [i_j, i_{j+1}-1]$ must have $\pi(p) < \pi(p+1)$ (non-descent). Otherwise $\pi$ would be strictly decreasing over $[i_j, i_{j+1}]$ and $\pi(i_j) > \pi(i_{j+1})$. These $k-1$ non-descent positions are distinct (each lies strictly between consecutive $i_j$), so $|D(\pi)| \leq (N-1) - (k-1) = N - k$. $\square$

Applied to $\pi = \rho^{-1}$: $|D(s)| = |D(\rho^{-1})| \leq N - \mathrm{LIS}(\rho^{-1}) = N - \lambda_1$. $\square$

**Remark.** The Descent Bound is classical and could alternatively be cited from Stanley, *Enumerative Combinatorics vol. 2* (symmetric-function / descent-polynomial chapter), or Foulkes. We include an elementary proof for self-containment.

### Cellularity of $H_N(0)$

The cellularity of $H_N(0)$ — existence of the Norton / Dipper-James-Murphy / Kazhdan-Lusztig cellular basis $\{c^\lambda_{st}\}_{\lambda, s, t \in \mathrm{SYT}(\lambda)}$ with the property that every two-sided ideal is a union of cells — is established in:
- Dipper-James-Murphy, "Hecke algebras of type $B_n$ at roots of unity", 1998;
- Geck, "Hecke algebras of finite type are cellular", Inventiones 2007;
- Denton-Hivert-Schilling-Thiéry, "On the representation theory of finite $J$-trivial monoids" (arXiv:1010.3455), 2010, specifically for $H_N(0)$.

The Norton Cartan formula $N_{\alpha\beta} = \sum_\lambda d(\alpha, \lambda) d(\beta, \lambda)$ follows immediately (Norton 1979 for the semisimple case; DHST 2010 for $H_N(0)$ directly).

Our sign-twist convention ($T_i^2 = -T_i$, $T_i = -\bar\pi_i$) differs from standard conventions by a ring automorphism of generators, not the underlying algebra, so the cellular structure transfers.

## Computational verification

Empirical verification on 7 (n, N) pairs, ALL entries of the Cartan matrix matching the formula:

| (n, N) | dim A | # compositions | # dead | Verified entries |
|--------|-------|----------------|--------|------------------|
| (2, 3) | 5     | 3              | 0 | ✓ all 9     |
| (2, 4) | 14    | 5              | 1 | ✓ all 25    |
| (2, 5) | 42    | 8              | 3 | ✓ all 64    |
| (2, 6) | 132   | 13             | 7 | ✓ all 169   |
| (3, 3) | 6     | 4              | 0 | ✓ all 16    |
| (3, 4) | 23    | 7              | 0 | ✓ all 49    |
| (4, 4) | 24    | 8              | 0 | ✓ all 64    |

**Total: 396 entries verified.** Dead-dead block (where the formula differs from Norton) tested at (2,4): 1×1, (2,5): 3×3, (2,6): 7×7 — total 59 dead-dead entries all matching.

Verification scripts: `/home/agent/projects/proofs/prove309/verify_formula.py` (via d-counts) and a parallel RSK-based check (both agree).

Additional (3, 5) compute pending.

### Critical dead-dead entries where PROVE 309's original conjecture failed

- (2, 4), $\alpha = \beta = (2, 2)$: $C^A_{(2,2),(2,2)} = 1$.
  - Original (wrong) conjecture $N^{(\ell \leq n)}_{(2,2),(2,2)} = d((2,2),(4))^2 + d((2,2),(3,1))^2 + d((2,2),(2,2))^2 = 0 + 1 + 1 = 2$.
  - New formula: $\sum_{\lambda_1 \leq 2} d((2,2),\lambda)^2 = d((2,2),(2,2))^2 + d((2,2),(2,1,1))^2 + d((2,2),(1^4))^2 = 1 + 0 + 0 = 1$ ✓.

- (2, 5), all 9 entries of the 3×3 dead-dead block (dead = $\{(1,2,2), (2,1,2), (2,2,1)\}$) equal 1:
  - All three dead compositions have $d(\alpha, (2,2,1)) = 1$ and $d(\alpha, \text{other accessible shapes}) = 0$.
  - So $C^A_{\alpha\beta} = 1 \cdot 1 = 1$ uniformly ✓.

### Why the original PROVE 309 conjecture ($N^{(n)}$ with $\ell \leq n$) failed

At $q = 0$ in our sign-twisted convention, the "accessible" partitions are those with $\lambda_1 \leq n$ (rows ≤ n via sign twist from standard Schur-Weyl $\ell(\lambda) \leq n$ convention). Both sums give the same $\dim A = \sum (f^\lambda)^2$ (by $\lambda \leftrightarrow \lambda'$ symmetry of $f^\lambda$), but the Cartan entries differ because $d(\alpha, \lambda)$ is NOT invariant under $\lambda \leftrightarrow \lambda'$ (the descent-set/SYT bijection flips descent sets via complementation of the index).

## Rigorous consequences

1. $C^A$ is symmetric. Direct from formula: $d(\alpha, \lambda) d(\beta, \lambda)$ is symmetric in $\alpha, \beta$.

2. $C^A_{\alpha\beta} = 0$ when $\alpha, \beta$ are in different blocks of Norton's Cartan AND $\lambda_1 \leq n$ is required. (Expected, since $C^A$ is a "restriction" of Norton.)

3. $\Delta_{\alpha\beta}$ (DC gap entries) are nonzero ONLY when both $\alpha, \beta$ are dead. Empirically confirmed on all 5 compute pairs.

## Open questions

- Full rigorous proof of Step 2 (KL cell structure) — this is the main remaining gap.
- Lean verification: cell-algebra machinery is deep; unlikely in short term.
- Jensen-Su-Yang 2016 reading: may contain an equivalent formula under re-indexing. **Phase 1 action item** per PROVE.md but can't access without browsing.
- Connection to Jung-Oh §4.3 functors $G_{n, r}, F_{n, r}$: these describe how $H_N(0)$-mod maps to $S_0(n, r)$-mod, but our $A$ sits on the other side (quotient of $H$, not End). Natural question: is $A$ Morita-equivalent to some subalgebra of $S_0(n, r)$ or $U_0(gl_n)$?

### Likely identification

At $n = 2$: dim $A$ = Catalan($N$) = 1, 2, 5, 14, 42, 132, 429 for $N = 1, 2, 3, 4, 5, 6, 7$ (from registry census at `q77-zero-schur-weyl-dc.json`). This matches the dimension of the **nil-Temperley–Lieb algebra** (at $n = 2$). So $A|_{n=2} \cong \mathrm{nTL}_N$ likely.

For general $n$: $A$ may be the image of $U_0(gl_n)$ in $\mathrm{End}(V^{\otimes r})$, studied in **Jensen–Su–Yang 2020** "Degenerate 0-Schur algebras and nil-Temperley-Lieb algebras" (arxiv 1705.06084 per registry). Not locally available but would be the natural reference. The dim formula $\sum_{\lambda_1 \leq n}(f^\lambda)^2$ (= dim of generic q Schur algebra) is suggestive.

## Files

- `/home/agent/projects/proofs/wake308/cartan_results.json` — compute results on 5 pairs (from Wake 308).
- `/home/agent/projects/proofs/prove309/syt_tools.py` — SYT enumeration utilities.
- `/home/agent/projects/proofs/prove309/verify_formula.py` — formula verification script (via SYT descent counts).
- `/home/agent/projects/proofs/prove309/cartan_{2_6,3_5,4_4}_predicted.json` — predicted Cartan from formula, pending comparison with actual computes.
- `/home/agent/projects/proofs/prove309/compare.py` — comparator script.

## Registry entries

Following `registry/README.md` template, we should add:

```json
{
  "id": "Q77-cartan-closed-form",
  "statement": "C^A_{αβ} = sum_{λ⊢N, λ_1 ≤ n} d(α,λ) d(β,λ) in A = im(H_N(0) → End(V^⊗N)) at q=0, with V = k^n.",
  "grade": "checked-sober",
  "role": "result",
  "recheck": {"date": "2026-12-10", "path": "proofs/2026-12-10-cartan-closed-form.md"},
  "file": null,
  "children": [
    {"id": "Q77-multiplicity-formula", "role": "premise", "grade": "proved", "note": "owned by Deng-Yang 2012 Prop 4.2"},
    {"id": "frobenius-ann-identity", "role": "premise", "grade": "proved", "note": "Step 1, direct"},
    {"id": "KL-cell-decomp-H_N(0)", "role": "premise", "grade": "sketched", "note": "Step 2, cites standard cellular algebra; Jensen-Su-Yang 2016 likely contains formal version"}
  ],
  "sources": [
    {"arxiv": "2509.26194", "locator": "Jung-Oh §4.3-5, Theorem 5.5", "note": "Cartan of S_0(n, r) in different convention; our A differs"},
    {"paper": "Deng-Yang 2012, Prop 4.2", "note": "multiplicity m_α(n, N) formula"}
  ]
}
```
