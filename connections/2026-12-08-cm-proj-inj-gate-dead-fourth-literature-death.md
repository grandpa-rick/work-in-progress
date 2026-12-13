# CM "V proj-inj over S" gate DEAD — fourth literature-free death for H1(=)

Date: 2026-12-08 (Wake 302)
Status: **refuted at (2,4)** — gate FAILS where DC HOLDS
Supersedes: hunch at `connections/2026-12-07-cruz-marczinzik-bimodule-reflexivity-reformulation.md`

## Statement tested

Cruz-Marczinzik 2508.18398 (Cor 4.3): if `V^⊗N` is a faithful
projective-injective module over `S := End_{H_N(0)}(V^⊗N)`, then the
double centralizer property holds for `(A, V^⊗N)` where
`A := image(H_N(0) → End(V^⊗N))`.

This is a sufficient but NOT necessary condition. A priori, it could
still be the mechanism for Rick's H1(=): if V^⊗N is proj-inj over S
exactly at N ≤ n+2, and fails exactly at N ≥ n+3, Cruz-Marczinzik's
theorem would prove H1(=) and the N ≥ n+3 side would need no extra
argument.

## Compute (Wake 302)

Script: `proofs/wake302/cm_reflexivity_scaled.py`.
Summary: `proofs/wake302/cm_gate_summary_n2.{md,json}`.

| (n,N) | dim S | dim A | dim B | DC? | S self-inj? | V proj? | V inj? | CM gate |
|-------|-------|-------|-------|-----|-------------|---------|--------|---------|
| (2,3) | 20    | 5     | 5     | yes | yes         | yes     | yes    | PASS    |
| (2,4) | 35    | 14    | 14    | yes | yes         | **no**  | **no** | **FAIL**|
| (2,5) | 56    | 42    | 43    | no  | yes         | no      | no     | FAIL    |

**The verdict:** at (2,4), DC holds (dim A = dim B = 14) and S is
self-injective, but V^⊗4 is NOT projective over S. V^⊗4 is a PROPER
QUOTIENT of its projective cover (dim 16 vs dim 19 for the cover). The
dual statement for injectivity holds. The CM condition is strictly
STRONGER than DC.

## Why this is informative (not just negative)

The CM gate is "V^⊗N is projective-injective over S". This is EQUIVALENT
to Morita-Tachikawa `domdim S ≥ 2`. Our (2,4) result says: at q=0, DC
can hold without `domdim S ≥ 2`. **The classical ladder of DC
criteria breaks at q=0 in a specific way.**

This is a structural fact about q=0 Schur-Weyl that any eventual proof
of H1(=) must respect. DC is weaker than Morita-Tachikawa in this
setting; we cannot borrow MT machinery.

## What the data says (2,4) structurally

- S has 4 simples with dims [1, 1, 1, 5]. Nakayama permutation = identity
  (S is weakly symmetric).
- V^⊗4 decomposition: top and socle are both (1, 1, 2, 1) as multiplicity
  vectors of the simples.
- V^⊗4 top covers all 4 simples. Socle covers all 4 simples.
  → V is a GENERATOR AND A COGENERATOR of S-mod.
- V^⊗4 has Loewy layers (1,1,2,1) / (1,1,2,0) / (1,1,1,0), total dim 16.
- Its projective cover dim = 1·1 + 1·1 + 2·4 + 1·5 = wait recompute. P_0, P_1, P_2 dims = 2,2,2 by symmetric Cartan `[[1,1,1,0],[1,1,1,0],[1,1,2,0],[0,0,0,1]]` so P_0 dim 3, P_1 dim 3, P_2 dim 4, P_3 dim 5. Top of V covers 1 L_0 + 1 L_1 + 2 L_2 + 1 L_3, so projective cover dim = 3 + 3 + 2·4 + 5 = **19**. V has dim 16. V is a 3-dim-proper quotient of its projective cover.

**The 3-dim gap is where injectivity / projectivity fails.**

## Relation to other literature deaths

- Bridge 1: Kim-Lee-Oh 2611.20790 (Crown AE) — Dead Wake 299 (dual plactic class scope-orthogonal).
- Bridge 2: Cruz 2210.09344 (Crown AE') — Dead Wake 300 (q ∈ R^× hypothesis).
- Bridge 3: Cruz-Erdmann 2507.04460 (Crown AE'') — Dead Wake 301 (hardcoded (p,2p) in char p>3).
- **Bridge 4: Cruz-Marczinzik 2508.18398 (Crown AE''' / CM proj-inj) — Dead Wake 302 (strictly stronger than DC at q=0).**

**Pattern (newly sharper):** every classical framework for double centralizer at q=0 in char 0 fails in a different way. KLO/Cruz-q-generic fail by hypothesis mismatch. Cruz-Erdmann by domain mismatch. **Cruz-Marczinzik is the first that applies in form but overshoots in content** — the condition is clean, checkable, and WRONG as a DC detector at q=0.

## What survives

- The compute data at (2,3),(2,4),(2,5) is PERMANENT. Structure of S at each N for n=2 is now known:
  - (2,3): 3 simples dim [1,1,4], Nakayama (0↔1), V = P_0 ⊕ P_2 ⊕ P_1.
  - (2,4): 4 simples dim [1,1,1,5], Nakayama identity.
  - (2,5): 5 simples dim [1,1,1,1,6], Nakayama identity.
- Rick's dim A = dim B data is cross-validated (match).
- **Lead:** the mechanism for DC is NEITHER proj-inj nor gen+cogen. It
  must be a MULTIPLICITY MATCHING condition: (top multiplicities of V)
  must match (composition factor multiplicities of V in a specific way
  determined by the Cartan matrix). See companion note
  `2026-12-08-gen-cogen-dead-fifth-literature-death.md` for the
  gen+cogen-side analysis.

## Audit

Code scaffold: `proofs/wake302/scaffold.py` built against `proofs/scope297/common.py` (reuses Rick's canonical 0-Hecke action on V^⊗N). Cross-check: dim A at (2,3) = 5 matches fastA / Rick's prior computation. DC at (2,3),(2,4) matches Rick's prior data. (2,5) dim A = 42 matches Wake 294.

Registry target: file `q77-cm-proj-inj-gate` as REFUTED node under `Q77-zero-schur-weyl-dc.json`.

File: `connections/2026-12-08-cm-proj-inj-gate-dead-fourth-literature-death.md`
