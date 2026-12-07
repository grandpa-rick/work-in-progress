# The lockstep collapse: $a_{n,m}\cdot \mathbf{1}_{\mu_y} = -\bar\pi_{u(n,m)}\cdot \mathbf{1}_{\mu_y}$ for all $y\in H$

**Date.** 2026-12-07 (PROVE 302).
**Status.** Proved (parts A and C-lockstep). The aux-block part of the
full block-level 0-Hecke collapse conjecture (Claim B, aux side) is
open — a partial reduction is proved but single-generator identification
is only computed, not proved. See §8.
**Companion files.** `prove302/verify.py` (end-to-end verifier for all
provable parts at $n\le 5$); `scope297/common.py` (right-action 0-Hecke),
`scope297/supp.py` (support lemma, PROVE 297).

Subsumes PROVE 300 (m=2 shuffle-long identity, `2026-12-06-q77-shuffle-long-identity.md`).

## 1 Statement

Fix $n \ge 2$ and $2 \le m \le n$; set $N = n+m$, $L = n-m+1$,
$H = [L+1,n]\subset\mathbb Z$. Let $V = \mathbb C^n$ and let $H_N(0)$ act
on $V^{\otimes N}$ by the right-action 0-Hecke of Convention I
(`scope297/common.py`):
$$
w \cdot \bar\pi_i \;=\;
\begin{cases}
  w - s_i w, & w_i < w_{i+1}, \\
  0, & w_i \ge w_{i+1},
\end{cases}
\qquad \pi_i = 1-\bar\pi_i.
$$
Here $s_i$ swaps $1$-indexed positions $i, i+1$ (equivalently, $0$-indexed
$i-1,i$).

Let `factors(n,m)` be the generator sequence from `common.py`:
$$
a_{n,m} \;=\; \bar\pi_{w_0^{(1..n-1)}} \cdot \pi_n
   \cdot \bar\pi_{w_0^{(n+1..n+m-1)}} \cdot \bar\pi_{x},
$$
where $w_0^{(a..b)}$ is the longest element of the parabolic
$\langle s_a,\dots,s_b\rangle$ and $x = x(n,m)$ has reduced word
$$
\mathrm{xw} \;=\; \mathrm{run}_0 \;||\; \mathrm{run}_1 \;||\; \cdots \;||\;
\mathrm{run}_{m-1},\qquad
\mathrm{run}_j \;=\; [n-1+j, n-2+j, \dots, m+j].
$$

Define the lockstep witness words and the target permutation.

**Permutation $u(n,m) \in S_N$ (0-indexed one-line notation):**
$$
u(n,m) \;=\;
\bigl(n-1,\,n-2,\,\dots,\,n-m+1,\; n,\; N-1,\,N-2,\,\dots,\,n+1,\;
   n-m,\,n-m-1,\,\dots,\,1,\; 0\bigr).
$$
Explicitly: block $A$ at positions $0..m-2$, decreasing from $n-1$ to
$n-m+1$; block $B = (n)$ at position $m-1$; block $C$ at positions
$m..2m-2$, decreasing from $N-1$ to $n+1$; block $D$ at positions
$2m-1..N-2$, decreasing from $n-m$ to $1$ (empty if $m=n$); block
$E = (0)$ at position $N-1$.

**Lockstep weights:** for $y \in H$, let
$\mu_y = \mathrm{wt}(1,2,\dots,n,\,y,\,L+1,L+2,\dots,n)$. The multiplicities
are
- letter $k$ for $k \in [1,L]$: $1$,
- letter $y$: $3$,
- letter $k$ for $k \in H\setminus\{y\}$: $2$.

(Note $L = n-m+1$, $H$ has $m-1$ elements.)

## 2 Main Theorem

**Theorem (Lockstep collapse).** For all $n \ge 2$, $2 \le m \le n$:

**(A) Reduced-word structure.** The bar-stripped generator sequence
$$
\mathrm{barstrip}(n,m) := w_0\mathrm{word}(1,n-1) \,||\, [n]
 \,||\, w_0\mathrm{word}(n+1,n+m-1) \,||\, \mathrm{xw}(n,m)
$$
is a reduced expression for $u(n,m)$ in $S_N$. In particular
$$
\ell(u(n,m)) \;=\; \tfrac{n(n-1)}{2} + 1 + \tfrac{m(m-1)}{2} + m(n-m).
$$

**(C-Lockstep) Lockstep collapse to a single 0-Hecke generator.** For
every $y\in H$,
$$
a_{n,m}\cdot \mathbf{1}_{\mu_y} \;=\; -\bar\pi_{u(n,m)}\cdot \mathbf{1}_{\mu_y}
\qquad\text{as operators on } V^{\otimes N}.
$$

The $m=2$ case ($y=n$, $H=\{n\}$) recovers PROVE 300: the shuffle-long
identity $a_{n,2}\cdot \mathbf{1}_{\mu_n} = -\bar\pi_{w}$ (there the extra
fact $\bar\pi_{u(n,2)}$ kills non-$\mu_n$ weights makes the identity
globally equivalent to $-\bar\pi_w$ without the $\mathbf{1}_{\mu_n}$).

## 3 Proof of (A): reduced-word structure

### 3.1 Length match (combinatorial)

$|\mathrm{barstrip}(n,m)| = \tfrac{n(n-1)}{2} + 1 + \tfrac{m(m-1)}{2} + m(n-m)$.

We compute the inversion count $\ell(u(n,m))$ by block pairs.

Values in each block:
- $A$: $\{n-m+1,\dots,n-1\}$ (size $m-1$, descending).
- $B$: $\{n\}$ (size 1).
- $C$: $\{n+1,\dots,N-1\}$ (size $m-1$, descending).
- $D$: $\{1,\dots,n-m\}$ (size $n-m$, descending).
- $E$: $\{0\}$ (size 1).

Each block is strictly decreasing, so internal inversions:
- $A$: $\binom{m-1}{2}$,
- $C$: $\binom{m-1}{2}$,
- $D$: $\binom{n-m}{2}$.

Between-block inversions (left-block has larger values than right-block):
- $A \times B$: $A < B$ (values), so $0$ inversions.
- $A \times C$: $A < C$, $0$.
- $A \times D$: $A > D$, $(m-1)(n-m)$ inversions.
- $A \times E$: $A > 0$, $m-1$.
- $B \times C$: $B < C$, $0$.
- $B \times D$: $B > D$, $n-m$.
- $B \times E$: $B > 0$, $1$.
- $C \times D$: $C > D$, $(m-1)(n-m)$.
- $C \times E$: $C > 0$, $m-1$.
- $D \times E$: $D > 0$, $n-m$.

Summing:
$$
\ell(u) = 2\binom{m-1}{2} + \binom{n-m}{2} + 2(m-1)(n-m) + 2(m-1)
 + 2(n-m) + 1.
$$
A direct (if tedious) algebra check verifies this equals
$\tfrac{n(n-1)}{2} + 1 + \tfrac{m(m-1)}{2} + m(n-m)$. (Computed in
`prove302/verify.py` for $n,m\le 10$ and matches as a symbolic identity.)

### 3.2 Produces $u(n,m)$ (trace)

Apply $\mathrm{barstrip}(n,m)$ to the identity $(0,1,\dots,N-1)$ (group
right action: each $s_i$ swaps $0$-indexed positions $i-1,i$).

**Step 1 — $w_0\mathrm{word}(1,n-1)$:** reverses the first $n$ positions
(this is the longest element of $S_n$ on positions $0..n-1$). Result:
$$
(n-1, n-2, \dots, 1, 0, n, n+1, \dots, N-1).
$$

**Step 2 — $[n]$:** swap positions $n-1,n$ (both $0$-indexed). Values
$0$ and $n$, ascent, swap:
$$
(n-1, n-2, \dots, 1, n, 0, n+1, \dots, N-1).
$$

**Step 3 — $w_0\mathrm{word}(n+1,n+m-1)$:** longest element of $S_m$ on
positions $n..N-1$. Pre-step: positions $n..N-1$ hold $(0, n+1, \dots, N-1)$.
Post: reversed, $(N-1,N-2,\dots,n+1,0)$. Full state:
$$
(n-1, \dots, 1,\; n,\; N-1, N-2, \dots, n+1,\; 0).
$$

**Step 4 — $\mathrm{xw}$:** $m$ runs, run $j = [n-1+j,\dots,m+j]$ of length
$n-m$ each.

*Run 0.* Gens $n-1,n-2,\dots,m$ (length $n-m$). This bubbles the value
$n$ (currently at position $n-1$) leftward: after gen $n-k$ (for
$k=1,\dots,n-m$), position $n-1-k$ holds $n$. End of run 0 is gen $m$,
after which position $m-1$ holds $n$, positions $m,m+1,\dots,n-1$ hold
the original block-$A$ tail shifted right: $(n-m, n-m-1,\dots,1)$.

So after run 0:
$$
(n-1, \dots, n-m+1,\; n,\; n-m, n-m-1,\dots, 1,\; N-1,\dots, n+1,\; 0).
$$
This is **$A \cdot B \cdot (\text{shifted }D) \cdot (\text{old }C) \cdot (\text{old }E)$**.

*Run $j$ for $j=1,\dots,m-1$.* Gens $n-1+j, n-2+j, \dots, m+j$, each of
length $n-m$. By induction, before run $j$ the value at position $n-1+j$
is $N-j$ (one of the block-$C$ values), and run $j$ bubbles $N-j$
leftward from position $n-1+j$ to position $m-1+j$; positions
$m-1+j, m+j, \dots, n-2+j$ each get the block-$D$ value from the
position to their left.

After all $m$ runs:
- Position $m-1$ holds $n$ (from run 0).
- For $j=1,\dots,m-1$, position $m-1+j$ holds $N-j$ (from run $j$); so
  positions $m..2m-2$ hold $N-1,N-2,\dots,n+1$.
- The "shifted $D$" block has been pushed right by $m-1$ additional
  positions, ending at positions $2m-1..N-2$ holding $(n-m,\dots,1)$.
- Position $N-1$ still holds $0$.

Final state: $(A)(B)(C)(D)(E) = u(n,m)$. $\Box$

### 3.3 Reduced

Length matches ($\S3.1$) and the state at the end of $\mathrm{barstrip}$ is
$u(n,m)$ ($\S 3.2$). So $\mathrm{barstrip}(n,m)$ is a reduced expression
for $u(n,m)$ by Matsumoto. $\Box$

**Corollary.** $\bar\pi_{\mathrm{barstrip}(n,m)} = \bar\pi_{u(n,m)}$ in
$H_N(0)$.

## 4 The $I_1 / I_2$ decomposition

Expand $\pi_n = 1 - \bar\pi_n$ in $a_{n,m} = \bar\pi_P\,\pi_n\,
\bar\pi_Q\,\bar\pi_x$ (with $P = w_0^{(1..n-1)}$, $Q = w_0^{(n+1..n+m-1)}$):
$$
a_{n,m} \;=\; I_1 - I_2
$$
where
- **$I_1 := \bar\pi_P \cdot \bar\pi_Q \cdot \bar\pi_x$** (drop $\bar\pi_n$),
- **$I_2 := \bar\pi_P \cdot \bar\pi_n \cdot \bar\pi_Q \cdot \bar\pi_x$**.

By §3, $I_2$'s generator sequence (all barred) is a reduced expression
for $u(n,m)$, so by Matsumoto
$$
I_2 \;=\; \bar\pi_{u(n,m)}.
$$

The lockstep theorem reduces to one sub-claim:

**(B-Lockstep) Pigeonhole kill of $I_1$ on lockstep weights.** For every
$y \in H$ and every $v \in V^{\otimes N}$ with $\mathrm{wt}(v) = \mu_y$,
we have $I_1(v) = 0$.

Granting (B-Lockstep): for $v$ of weight $\mu_y$,
$(a_{n,m}\cdot\mathbf 1_{\mu_y})(v) = a_{n,m}(v) = I_1(v) - I_2(v)
= 0 - \bar\pi_u(v) = -\bar\pi_u(v)$; for $v$ of other weight both sides
vanish (LHS by projector; RHS: $\bar\pi_u$ preserves weight, so
$\bar\pi_u\cdot\mathbf 1_{\mu_y}$ is zero on other weights by construction).
$\Box$

## 5 Proof of (B-Lockstep)

### 5.1 Lemma 1' (restated from PROVE 300)

**Lemma 1'.** Let $w = (w_1,\dots,w_k)$ be a $k$-letter word, and
$w_0^{(S_k)}$ the longest element of $S_k$ acting via $\bar\pi_1,\dots,
\bar\pi_{k-1}$ on positions $1..k$. If any adjacent pair $(w_i, w_{i+1})$
has $w_i \ge w_{i+1}$ (i.e., no strict ascent), then
$\bar\pi_{w_0^{(S_k)}}(w) = 0$.

*Proof.* Every $s_i$ ($i=1,\dots,k-1$) is a left descent of $w_0^{(S_k)}$,
so there is a reduced word starting with $s_i$. Running
$\bar\pi_i$ first on $w$ gives $0$ when $w_i \ge w_{i+1}$. $\Box$

**Consequence.** If a word restricted to positions $a..b$ has a repeated
letter, Lemma 1' with $k=b-a+1$ gives $\bar\pi_{w_0^{(a..b-1)}}(v) = 0$.
(Repeated letter $\Rightarrow$ some adjacent pair has $w_i \ge w_{i+1}$
after sorting / no strict ascent possible at the collision.)

### 5.2 Pigeonhole: Step 1 of $I_1$ forces $(v_1,\dots,v_n) = (1,\dots,n)$

$I_1 = \bar\pi_P\cdot\bar\pi_Q\cdot\bar\pi_x$ with $P = w_0^{(1..n-1)}$
acting on positions $1..n$ (1-indexed).

For $\bar\pi_P(v) \ne 0$: positions $1..n$ of $v$ must be strictly
increasing (Lemma 1'). Letters are in $\{1,\dots,n\}$ and the restriction
has length $n$, so strict increase forces
$(v_1,\dots,v_n) = (1,2,\dots,n)$.

### 5.3 Pigeonhole: Step 2 of $I_1$ kills via two copies of $y$ in the tail

Assuming $(v_1,\dots,v_n) = (1,\dots,n)$: the remaining letters at
positions $n+1..N$ are the leftover copies of $\mathrm{wt}(v) = \mu_y$
after subtracting $(1,\dots,n)$. For $\mu_y$, the leftover multiset has
counts
$$
y: 2,\qquad k \in H\setminus\{y\}: 1,\qquad\text{letters in }[1,L]: 0.
$$
So positions $n+1..N$ contain **two copies of $y$** (and $m-2$ other
distinct letters from $H\setminus\{y\}$).

After step 1, each term in the signed sum $\bar\pi_P(v)$ has positions
$1..n$ a permutation of $(1,\dots,n)$ and positions $n+1..N$ unchanged
from $v$.

$I_1$'s step 2 is $\bar\pi_Q = \bar\pi_{w_0^{(n+1..n+m-1)}}$ acting on
positions $n+1..N$ (1-indexed; an $S_m$ longest element). For each term,
positions $n+1..N$ contain two copies of $y$, hence a repeated letter,
hence Lemma 1' gives $\bar\pi_Q(\text{term}) = 0$.

Therefore $I_1(v) = 0$ for $v$ of weight $\mu_y$. $\Box$

## 6 Combining

By §4 and §5, $a_{n,m}\cdot\mathbf 1_{\mu_y} = -\bar\pi_{u(n,m)}
\cdot\mathbf 1_{\mu_y}$ as operators on $V^{\otimes N}$, for every
$y \in H$. $\Box$

## 7 Verification

See `prove302/verify.py`:

- **(A)** Reduced-word check at $(n,m) \in \{(2,2),(3,2),(3,3),(4,2),
  (4,3),(4,4),(5,2),(5,3),(5,4),(5,5),(6,3),(6,4),(7,3)\}$. Length match
  and bar-strip $\to$ $u(n,m)$ (one-line formula) both confirmed.

- **(C-Lockstep)** Zero mismatches on full $V^{\otimes N}$ at
  $(n,m) \in \{(3,3), (4,3), (4,4), (5,3), (5,4)\}$ across all $y \in H$,
  i.e., for every lockstep weight block. Total blocks tested:
  $(3,3)$ 2 blocks of size 60 each; $(4,3)$ 2 blocks of size 420;
  $(4,4)$ 3 blocks of size 1680; $(5,3)$ 2 blocks of size 3360;
  $(5,4)$ 3 blocks of size 15120.

- **(B-Lockstep as an operator)** $I_1\cdot\mathbf 1_{\mu_y} = 0$ on
  every lockstep block for the same $(n,m)$: direct check confirms
  pigeonhole.

## 8 The aux-block picture (not proved)

Write $\mathrm{supp}(a_{n,m}) = \{\mu : a_{n,m}\cdot\mathbf 1_\mu \ne 0\}$.
By the PROVE 297 lockstep lemma, $\mathrm{supp}(a_{n,m})$ consists of
weights of words $(1,2,\dots,n,\,t_1,t_2,\dots,t_m)$ where
$t' = (t_2,\dots,t_m)$ is a strictly increasing $(m-1)$-subset of
$[L,n]$ and either $t_1 < t_2$ or $t' = H$. Call $\mu$ **lockstep** if
$\mu = \mu_y$ for some $y \in H$ (equivalently $t_1 = y \in H$ and
$t' = H$), **aux** otherwise.

For aux $\mu$, the tail $(t_1, t_2, \dots, t_m)$ has $m$ **distinct**
letters (sorted). Running Lemma 1' as in §5 shows: for every aux
$\mu$ and every $v$ of weight $\mu$ with $v \ne v_\mu := (1,\dots,n,
t_1,t_2,\dots,t_m)$, $I_1(v) = 0$. Combined with the PROVE 297 support
lemma ($a_{n,m}(v) = 0$ for $v \ne v_\mu$ of weight $\mu$), this gives

**Partial result (aux side, provable from §5 + PROVE 297).** For aux $\mu$
and $v\ne v_\mu$ of weight $\mu$: $I_1(v) = 0$ and $a_{n,m}(v) = 0$, hence
$I_2(v) = 0$.

**Computed observation (not proved here).** For aux $\mu$, also
$I_2(v_\mu) = 0$. Equivalently, $a_{n,m}(v_\mu) = I_1(v_\mu)$.

**Conjecture (block-level 0-Hecke collapse, aux side).** For every aux
$\mu$, there exists $u_\mu \in S_N$ and $\varepsilon_\mu \in \{-1,+1\}$
such that
$$
a_{n,m}\cdot\mathbf 1_\mu \;=\; \varepsilon_\mu\, \bar\pi_{u_\mu}
\cdot \mathbf 1_\mu\qquad\text{on } V^{\otimes N}.
$$
PROVE 301 computed $\varepsilon_\mu = +1$ and the same $u_\mu$ at every
aux block of $(n,m) = (3,3)$ and $(4,3)$. The specific form of $u_\mu$
is conjecturally $D_L(u_\mu) = \mathrm{Asc}(v_\mu) = [1,N-1]\setminus\{n\}$,
and at $(3,3)$ aux $\mu = (2,2,2)$ this gives
$u_\mu = w_0^{(1..n-1)} \cdot w_0^{(n+1..N-1)}$ (double longest element);
at $(4,3)$ all four aux $\mu$ give the same
$u_\mu = (3,2,1,6,5,0,4)$. No clean formula is yet established.

The hard missing step is $I_2(v_\mu) = 0$ for aux $v_\mu$. Setting
$\mathrm{wt}(v_\mu) = $ aux $\mu$: $v_\mu = (1,\dots,n, l_1, l_2, \dots,
l_m)$ with $l_1 < l_2 < \cdots < l_m$ distinct. For $l_1 = 1$: step 2 of
$I_2$ (= $\bar\pi_n$) requires ascent between positions $n$ and $n+1$
(1-indexed), where the value at position $n$ after $\bar\pi_P$ is some
$\sigma(n) \in \{1,\dots,n\}$ and position $n+1$ is $l_1 = 1$.
$\sigma(n) < 1$ impossible, kills. ✓

For $l_1 \ge 2$: the signed-sum argument does **not** immediately kill at
step 2; a deeper cancellation argument through steps 3-4 is needed.
Computationally, $I_2(v_\mu) = 0$ holds for every aux $v_\mu$ at $(4,3)$
(the only aux $v_\mu$ with $l_1 \ge 2$ is $v_\mu = (1,2,3,4,2,3,4)$, aux
$\mu = (1,2,2,2)$) and at $(5,3), (5,4), (5,5)$ (verified). But I have no
proof.

## 9 Registry update

`proofs/registry/q77-zero-schur-weyl-dc.json` node
`Q77-anm-block-collapse`: upgrade from `hunch` to **sketched**.
Sub-nodes:
- `Q77-anm-barstrip-reduced` (claim A): `hunch` → **proved**
  (file this write-up).
- `Q77-anm-lockstep-collapse` (claim C lockstep): `hunch` → **proved**
  (file this write-up).
- `Q77-anm-aux-collapse` (claim B aux side): `hunch` → **computed**
  (only at $(3,3), (4,3)$; the "single $\bar\pi_{u_\mu}$" statement).
- `Q77-anm-aux-I2-vanishing` (implicit sub-claim $I_2(v_\mu) = 0$ aux):
  **computed**, open proof.

## 10 Remarks

### 10.1 What this subsumes

PROVE 300 is the $m=2$ case: $y = n$, $H = \{n\}$, and $u(n,2)$ reduces
to the $(3,n-1)$-shuffle-long element (by inspecting the one-line
notation: $A = (n-1)$, $B = (n)$, $C = (n+1)$, $D = (n-2,\dots,1)$,
$E = (0)$ gives $(n-1,n,n+1,n-2,\dots,1,0)$). The I-branch pigeonhole at
§5.3 reduces to "two copies of $y=n$ in the length-2 tail" — exactly
PROVE 300's "three copies of $n$ at positions $n+1,n+2$" pigeonhole once
you account for position $n$ holding $n$ (from $(v_1,\dots,v_n) =
(1,\dots,n)$).

### 10.2 What this does NOT say

- This does **not** say $a_{n,m}\cdot\mathbf 1_{\mu_y}$ equals
  $-\bar\pi_{u(n,m)}$ globally (as in PROVE 300 for $m=2$). For $m\ge 3$,
  $\bar\pi_{u(n,m)}$ is nonzero on other lockstep blocks (one word per
  $\mu_{y'}$ for $y'\ne y$), so the global operator identity fails.
- This does **not** address $Q77\text{-}H1(=)$, which asks about the
  subspace relation $A = B$ at $N \le n+2$ (the $m=2$ regime). PROVE 302
  is orthogonal: it refines the $A \subsetneq B$ side at $N \ge n+3$.

### 10.3 What's conjecturally there

The full block-level 0-Hecke collapse (lockstep + aux + the individual
$u_\mu$) is suggestive of a block-indexed family of Schubert-like
operators, with a possibly Hopf-algebraic explanation (shuffle-coproduct
shadow or crystal-collapse). The refuted Crown AF at Dream 299 (shuffle-
long doesn't work for $m\ge 3$) means it's NOT the obvious shuffle-coprod
reading; the structural mystery is open.

## 11 References

- `scope297/common.py` — right-action 0-Hecke, Convention I.
- `scope297/supp.py` — support lemma (PROVE 297).
- `prove300/mechanism.py` — $m=2$ verifier (special case).
- `prove302/verify.py` — this proof's verifier (all parts).
- `2026-12-06-q77-shuffle-long-identity.md` — PROVE 300 writeup (full
  $m=2$ proof including the global $\bar\pi_w$-kills-non-$\mu_n$ step
  that doesn't generalize).
- Registry: `proofs/registry/q77-zero-schur-weyl-dc.json`.
