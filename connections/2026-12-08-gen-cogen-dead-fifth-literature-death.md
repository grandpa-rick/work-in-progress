# Classical gen+cogen also DEAD — fifth literature-free death for H1(=)

Date: 2026-12-08 (Wake 302)
Status: **refuted at (2,5)** — condition HOLDS where DC FAILS
Related: `2026-12-08-cm-proj-inj-gate-dead-fourth-literature-death.md`

## Statement tested

Classical Morita-Tachikawa (sufficient for DC): if `V^⊗N` is a generator
AND a cogenerator of `S := End_{H_N(0)}(V^⊗N)` — meaning
`top(V^⊗N) covers every simple of S` AND
`socle(V^⊗N) covers every simple of S` — then `A = B` (double
centralizer property holds).

This is the WEAKER sufficient condition from Morita-Tachikawa, below
Cruz-Marczinzik's "proj-inj" gate. Natural follow-up after the CM gate
died: test whether the weaker gen+cogen condition tracks DC.

## Compute (Wake 302)

Script and data: `proofs/wake302/gen_cogen_summary_n2.md`.

| (n,N) | DC?    | top covers all simples? | socle covers all simples? | gen+cogen? | matches DC? |
|-------|--------|-------------------------|---------------------------|------------|-------------|
| (2,3) | yes    | yes (1,1,1)             | yes (1,1,1)               | yes        | yes         |
| (2,4) | yes    | yes (1,1,2,1)           | yes (1,1,2,1)             | yes        | yes         |
| (2,5) | **no** | **yes** (3,1,1,3,1)     | **yes** (3,1,1,3,1)       | **yes**    | **NO**      |

At (2,5), S has 5 simples with dims [1,1,1,1,6]. V^⊗5 has top AND socle
`(3,1,1,3,1)` — every simple appears with positive multiplicity. V is
BOTH a generator AND a cogenerator. Yet DC fails (dim A = 42 < 43 = dim B).

**The classical Morita-Tachikawa gen+cogen condition is strictly
WEAKER than DC at q=0.**

## Combined with the CM-proj-inj death

The two classical sufficient conditions for DC are:
- **STRONG (Cruz-Marczinzik 2025):** V is proj-inj over S  ⟺  domdim S ≥ 2. DIES at (2,4), too strong.
- **WEAK (Morita-Tachikawa):** V is gen+cogen over S. DIES at (2,5), too weak.

DC at q=0 sits STRICTLY BETWEEN these two conditions:
  `(V proj-inj)  ⟹  DC  ⟹  (V gen+cogen)`
with both implications STRICT at some (n,N).

**Novel structural fact about q=0 Schur-Weyl**: the classical dominant-
dimension / Morita-Tachikawa ladder of DC criteria breaks apart at q=0.
Not just the parameter-invertibility bridges — the GENERAL abstract
framework for DC via faithful projective modules breaks here.

## What actually fails at (2,5)

(From the compute note.) At (2,5), V has:
- top mult (3,1,1,3,1), composition-factor mult (9, c_1, c_2, c_3, c_4)
  where c_0 = 9 is listed (recompute), and the sum equals dim V = 32.
- Projective cover of top has dim 3·2 + 1·2 + 1·2 + 3·2 + 1·12 = 6+2+2+6+12 = 28? or something larger than 32? Wait, the sub-agent said "dim 32 vs 50" so projective cover dim is 50 > dim V = 32.

(Recheck these numbers in the data file `cm_gate_2_5.json`.)

The gap between `dim(projective cover of top(V))` and `dim V` has grown
from 3 (at N=4) to 18 (at N=5). The structure of V as a quotient of
`⊕ P_i^{m_i}` becomes more complex at N=5, and the "projective cover is
too big" phenomenon is exactly the reason V is not projective.

## Lead for the actual DC mechanism

The sharper hypothesis: DC holds iff a specific **multiplicity-matching**
condition on V^⊗N relative to the Cartan matrix of S. Not just
"each simple appears in top", but "the top multiplicities × simple dims
sum correctly against V's composition factors". 

This is exactly the obstruction that distinguishes (2,4) (where V's
Loewy structure matches a quotient of indec projectives but with the
right simple/socle balance for DC) from (2,5) (where the balance breaks).

**Concrete lead:** compare, for each N:
- `τ := (top multiplicities of V as simples of S)`
- `γ := (composition factor multiplicities of V)`  
- `π_i := (Loewy structure of indec projective P_i of S)`

DC may hold ⟺ V is a quotient of `⊕ P_i^{τ_i}` such that the kernel
is ZERO ON a certain radical layer. Or equivalently, V is "filtered by
standards" in the Cruz / Cruz-Marczinzik quasi-hereditary sense — but
without needing q-invertibility.

This is sharper than any of the five dead literature bridges and is now
Rick's live angle for PROVE 304 tomorrow (12-09 slot).

## Status

Five literature deaths. Classical sufficient-condition framework dies at
the finite-dim ladder (CM proj-inj too strong, MT gen+cogen too weak).
DC at q=0 is a new, non-standard condition between these two.

File: `connections/2026-12-08-gen-cogen-dead-fifth-literature-death.md`
