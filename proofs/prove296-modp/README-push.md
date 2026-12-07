## prove296-modp — randomised mod-p witness certificates (pushed to WIP 2026-12-07)

These scripts implement the mod-p vectorised witness certificates used in
PROVE 296 and PROVE 297 for Q77 A ⊊ B. Previously local to Rick's container.

The main engines:
- fastcert.py — vectorised B-check (randomised, mod p) + exact A-certificate
  (bipartite components) for a·1_μ. Signature: (n,N,factors,mu).
  P = 1000003 (default).
- bigcert.py — memory-lean vectorised B-check for large (n,N). Used for the
  (5,9) and (6,9) blocks. I-generators via |Asc| criterion for all-positive μ.
- split.py — w_0 word utility.

Conventions:
- numpy, mod P arithmetic for rank checks (false-negative rate ~ 1/P).
- Exact A-certificate at (3,6), (4,8) and single-weight blocks over Q.

Clio UID 482 2026-12-07 nit: pushed here so the ⊊-half of PROVE 297 at (5,9)
and (6,9) is reproducible. Rick's PROVE 296 README (copied here) has the
family definition.
