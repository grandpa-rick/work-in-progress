"""PROVE 315: composition multiplicities [Delta^S(lambda) : L^S(nu)] at q=0.

Approach:
  1. Per weight block mu, compute A_mu, S_mu, primitive idempotents of S_mu,
     Cartan matrix of S_mu (uses PROVE 314 machinery).
  2. Label each primitive idempotent / simple by a partition lambda
     (via dim of simple A_mu modules = Kostka-like counts).
  3. Assemble global Cartan matrix C^S indexed by partitions lambda with
     lambda_1 <= n, lambda |- N.
  4. Compute decomposition matrix via C = D^T D where D is upper-triangular
     in dominance (cellular algebra over a field).

For labeling simples by partitions:
  Simples of A at q=0 are indexed by compositions alpha of N with ell(alpha) <= n
  (Deng-Yang). A_mu's simples correspond to alpha with content mu under some
  rule. For S = End_A(V^N), simples of S biject with simples of A (double
  centralizer at q=0 when works, else: simples of S = simples of A under
  Morita-like correspondence through the "progenerator-part").

  Actually simpler: the labeling of S-simples by partitions lambda with
  lambda_1 <= n comes from the cellular structure (Koenig-Xi). The number
  of partitions lambda |- N with lambda_1 <= n equals dim_V - (num_simples_S)
  constraint... Let's compute: at (2,4), partitions lambda |- 4 with
  lambda_1 <= 2 are: (2,2), (2,1,1), (1,1,1,1). That's 3. At (2,5): (2,2,1),
  (2,1,1,1), (1,1,1,1,1). That's 3. But we had 10 total simples at (2,5),
  not 3. So the count differs. Actually, simples of S might be fewer than
  standards — the standards indexed by lambda_1 <= n include ALL such lambda;
  simples are a subset (those lambda with L(lambda) nonzero = cellular
  non-redundant indices).

  For q=0 cellular, we may have L(lambda) = 0 for some lambda. Non-zero L
  correspond to "regular" lambda in some sense.

  Actually let me just compute everything and figure out labels by dimension.
  Standards Delta^S(lambda) have known dimension = dim Hom_A(V^N, Delta_A(lambda)^*),
  or (by tilting / cellular) = dim of the "left-top" piece of cell ideal.

  Alternative: standard modules of a cellular algebra come with a natural
  basis indexed by standard tableaux of shape lambda. dim Delta^S(lambda) =
  f^lambda.
  Wait no — for S = End_A(V^N) with V^N a tilting module, dim Delta^S(lambda)
  = multiplicity of Young tabloid in V^N etc. Let's just try: dim Delta^S(lambda)
  as right S-module = dim of indecomposable summand of V^N over A corresponding
  to lambda / ... hmm this is getting complex.

  CLEANEST:
  - Cartan matrix C^S known.
  - For cellular algebra with cell datum where each cell lambda has Gram matrix
    G^lambda, decomposition number d_{lambda,mu} = dim(L(mu)) in Delta(lambda).
  - C = D^T D if cells are self-dual (cellular algebras with anti-involution
    where Gram equals its transpose).
  - D is lower unitriangular when rows are standards, cols are simples sorted
    by dominance (standards labeled by all lambda with lambda_1<=n;
    simples labeled by the sublabel with L(lambda) != 0).
  - So given C, if we KNOW which lambdas correspond to simples and in what
    dominance order, we can factor C = D^T D with D unitriangular.

  SHORTCUT: Just compute C; then for each partition lambda with lambda_1 <= n,
  check if L^S(lambda) exists (by matching dimensions of simples with f^lambda
  minus corrections). If C factors as D^T D with D upper triangular in some
  partition order, we have our result.

  Even simpler: at (2,4) and (2,5), the partitions are so few that we can
  do it by hand from the Cartan.
"""
import sys
import os
import itertools
import time
import json
import sympy as sp
from sympy import Matrix, Rational, zeros, eye, Symbol, Poly, gcdex

sys.path.insert(0, '/home/agent/projects/prove314')
from gldim_v3 import (
    setup, T_matrix_sympy, weight_blocks, restrict_sympy,
    build_subalgebra_sympy, commutant_basis_sympy, mult_table_sympy,
    jacobson_radical_sympy, primitive_idempotents_sympy,
    cartan_matrix_sympy, right_module_regular, build_simple_module,
    module_top_mults,
)

sys.setrecursionlimit(10000)


def partitions_leq_cols(N, n):
    """All partitions lambda |- N with lambda_1 <= n."""
    out = []
    def rec(remaining, max_part, cur):
        if remaining == 0:
            out.append(tuple(cur))
            return
        for p in range(min(max_part, remaining), 0, -1):
            rec(remaining - p, p, cur + [p])
    rec(N, n, [])
    return out


def dominance_leq(lam, mu):
    """True iff lam <= mu in dominance (lam dominated by mu)."""
    s1, s2 = 0, 0
    for i in range(max(len(lam), len(mu))):
        s1 += lam[i] if i < len(lam) else 0
        s2 += mu[i] if i < len(mu) else 0
        if s1 > s2:
            return False
    return sum(lam) == sum(mu)


def dominance_strict_less(lam, mu):
    return lam != mu and dominance_leq(lam, mu)


def sort_partitions_by_dominance(parts):
    """Sort so that MAXIMAL comes first (reverse-dominance topological)."""
    # Topological sort: lam before mu if lam >= mu in dominance
    out = list(parts)
    # Use a stable sort: by (negative first part, then lexicographic descending)
    # Actually proper: topological. For few partitions, use hand sort.
    # Lex order (reverse) is linear extension of dominance.
    out.sort(key=lambda p: tuple(-x for x in p))
    return out


def fdim_tableau(lam):
    """Number of standard Young tableaux of shape lam (hook length formula)."""
    import math
    lam = [p for p in lam if p > 0]
    n = sum(lam)
    # Build hooks
    rows = len(lam)
    conj = []
    for j in range(max(lam)):
        c = sum(1 for p in lam if p > j)
        conj.append(c)
    prod = 1
    for i, l in enumerate(lam):
        for j in range(l):
            h = (l - j) + (conj[j] - i) - 1
            prod *= h
    return math.factorial(n) // prod


def kostka(lam, mu):
    """Kostka number K_{lam, mu}: # SSYT of shape lam, content mu."""
    # Simple recursive by filling rows
    # We'll use the hook content or a direct enumerator
    # For small cases, enumerate.
    import itertools as _it
    # SSYT: weakly increasing rows, strictly increasing columns, content mu
    rows = len(lam)
    # Build all fillings with content mu
    # Easier: generate all sequences then sort into SSYT
    # Use a known recursion: K_{lam, mu} = sum over Gelfand-Tsetlin or compositions
    # Too much work. Use sympy if possible.
    try:
        from sympy.combinatorics.partitions import Partition
    except ImportError:
        pass
    # Enumerate directly
    lam = tuple(p for p in lam if p > 0)
    mu = tuple(mu)
    n = sum(lam)
    if sum(mu) != n:
        return 0
    nparts = len(mu)
    # Brute force: fill cells (i,j), i=row, j=col, with values in 1..nparts
    # subject to row-weakly-increasing, col-strictly-increasing, content.
    cells = [(i, j) for i, row_len in enumerate(lam) for j in range(row_len)]
    # Sort by column then row
    cells.sort(key=lambda c: (c[1], c[0]))

    count = [0]
    cell_vals = {}

    def rec(idx, remaining_counts):
        if idx == len(cells):
            count[0] += 1
            return
        i, j = cells[idx]
        # Lower bound: strictly greater than cell above (i-1, j); row weakly greater than (i, j-1)
        lo = 1
        if i > 0:
            lo = max(lo, cell_vals[(i - 1, j)] + 1)
        if j > 0:
            lo = max(lo, cell_vals[(i, j - 1)])
        for v in range(lo, nparts + 1):
            if remaining_counts[v - 1] > 0:
                cell_vals[(i, j)] = v
                remaining_counts[v - 1] -= 1
                rec(idx + 1, remaining_counts)
                remaining_counts[v - 1] += 1
                del cell_vals[(i, j)]

    rec(0, list(mu))
    return count[0]


def simple_dim_A_at_lambda(lam, n):
    """Dim of simple L^A(lambda) at q=0. This should equal m_lambda formula?
    Actually at q=0, Norton tells us simples of A (for A = image of H_N(0))
    are indexed by compositions alpha of N with ell(alpha)<=n (DNG).
    Dim of simple = 1 for each (Norton 1979: simples of H_N(0) are all 1-dim).
    But we're looking at A, a QUOTIENT of H_N(0). So simples of A are a subset.

    Actually in Rick's setup: simples of A at q=0 (and A = image in End(V^N))
    are indexed by compositions alpha of N with ell(alpha) <= n, each 1-dim.
    The formula m_alpha = binom(n+ell-1, N) gives the mult in V^N.
    """
    # not needed for now
    return None


def compute_at(n, N):
    print(f"\n{'='*70}\n  (n, N) = ({n}, {N})\n{'='*70}", flush=True)
    WORDS, widx = setup(n, N)
    d_V = len(WORDS)
    print(f"  dim V = {d_V}", flush=True)
    T_list = [T_matrix_sympy(n, N, i, widx) for i in range(1, N)]
    blocks = weight_blocks(n, N, widx)

    block_info = []
    total_dim_A = 0
    total_dim_S = 0
    total_simples = 0
    for mu, idxs in blocks:
        d_mu = len(idxs)
        print(f"\n  --- block mu = {mu}, d_mu = {d_mu} ---", flush=True)
        T_block = [restrict_sympy(T, idxs) for T in T_list]
        basis_A = build_subalgebra_sympy(T_block, d_mu)
        dA_mu = len(basis_A)
        total_dim_A += dA_mu
        print(f"    dim A_mu = {dA_mu}", flush=True)
        basis_S = commutant_basis_sympy(basis_A, d_mu)
        dS_mu = len(basis_S)
        total_dim_S += dS_mu
        print(f"    dim S_mu = {dS_mu}", flush=True)
        if dS_mu == 1:
            block_info.append({
                'mu': mu, 'd_mu': d_mu, 'dim_A': dA_mu, 'dim_S': dS_mu,
                'num_simples': 1, 'cartan': [[1]], 'simple_dims': [1],
            })
            total_simples += 1
            continue
        # Make identity first basis element
        I_mu = eye(d_mu)
        for i, M in enumerate(basis_S):
            if M == I_mu:
                if i != 0:
                    basis_S[0], basis_S[i] = basis_S[i], basis_S[0]
                break
        else:
            I_flat = Matrix(d_mu * d_mu, 1, list(I_mu))
            all_flats = [I_flat] + [Matrix(d_mu * d_mu, 1, list(M)) for M in basis_S]
            all_mats = [I_mu] + basis_S
            stacked = Matrix.hstack(*all_flats)
            _, pivots = stacked.rref()
            basis_S = [all_mats[p] for p in pivots]
        L_list, R_list = mult_table_sympy(basis_S)
        rad_coord = jacobson_radical_sympy(L_list)
        dim_rad = len(rad_coord)
        print(f"    dim rad(S_mu) = {dim_rad}", flush=True)
        prims = primitive_idempotents_sympy(basis_S, L_list, R_list, rad_coord)
        num_simples = len(prims)
        total_simples += num_simples
        print(f"    # primitive idempotents = {num_simples}", flush=True)
        # Simple dims
        simple_dims = []
        for i in range(num_simples):
            dim_L_i, _ = build_simple_module(i, prims, basis_S, L_list, rad_coord)
            simple_dims.append(dim_L_i)
        print(f"    simple dims = {simple_dims}", flush=True)
        # Cartan
        C = cartan_matrix_sympy(prims, L_list, R_list)
        C_list = C.tolist()
        print(f"    C^S_mu = {C_list}", flush=True)
        # Also: dim of projective P^S(i) = sum_j C[i,j] * dim(L(j)).
        # dim(P^S(i)) = (i-th row of C) . (simple_dims)
        proj_dims = []
        for i in range(num_simples):
            d = sum(C[i, j] * simple_dims[j] for j in range(num_simples))
            proj_dims.append(int(d))
        print(f"    proj P^S dims = {proj_dims}", flush=True)
        block_info.append({
            'mu': list(mu), 'd_mu': d_mu, 'dim_A': dA_mu, 'dim_S': dS_mu,
            'num_simples': num_simples, 'cartan': C_list,
            'simple_dims': simple_dims, 'proj_dims': proj_dims,
            'dim_rad': dim_rad,
        })

    print(f"\n  >>> TOTAL: dim A = {total_dim_A}, dim S = {total_dim_S}, # simples S = {total_simples}", flush=True)

    # Partition-labeled cartan.
    # The number of simples of S should equal # simples of A (q=0 double centralizer:
    # for the semisimple quotient they match).
    # But total_simples of S here is summed across weight blocks (each block is
    # a direct factor of S). This gives us #(partition-like labels total).
    # The standard theory says simples S labeled by partitions lambda |- N,
    # lambda_1 <= n.
    parts = partitions_leq_cols(N, n)
    parts_sorted = sort_partitions_by_dominance(parts)
    print(f"\n  partitions lambda |- {N}, lambda_1 <= {n}: {parts_sorted}", flush=True)
    print(f"  #parts = {len(parts_sorted)}, #simples = {total_simples}", flush=True)

    # LABELING simples by partitions.
    # Attempt: match simple dims to known char formulas.
    # For now, per weight block we just report the Cartan block structure.

    # GLOBAL CARTAN as block-diagonal (since S = prod_mu S_mu).
    # So C^S splits as block sum over mu.
    # We'll labels blocks; then for each block, attempt labeling by
    # partitions whose content = mu (for q-Schur at q=0: no, not exactly).

    # ACTUALLY — the weight-block decomposition of S respects the weight of V^N.
    # Partition lambda lives in weight blocks given by (content, or shape)?
    # In type A Schur algebra: simples S(lambda) all contribute via weights
    # mu <= lambda. So a given simple L^S(lambda) does NOT live in one weight
    # block — it has components in every mu <= lambda.
    # So weight-block decomposition of S is NOT the splitting by simples.
    # Hmm. Let me reconsider.

    # Actually wait: "S = End_A(V^N)" is the ENDOMORPHISM algebra. The weight-block
    # decomposition of End_A(V^N) = prod_mu End_A(V^N_mu)? Only if A preserves
    # weight. YES — A is generated by T_i which do preserve content/weight (since
    # they swap letters at adjacent positions, preserving multiset). So A acts
    # on each V^N_mu, and S_mu = End_{A_mu}(V^N_mu) is a block of S.
    # So S is indeed a direct product over mu.

    # In this case, simples of S correspond to partitions lambda |- N,
    # lambda_1 <= n, and each lambda lives in a specific weight block.
    # Which weight block? In Schur-Weyl at generic q, L^S(lambda) lives in weight
    # mu = lambda? Not quite — again, L(lambda) has components in multiple mu.
    # But here S = PRODUCT over mu, so each simple lives in exactly ONE mu block.

    # The weight block containing L^S(lambda) is: the mu that is a LINEAR
    # COMBINATION compatible with lambda — actually, for A = image of H_N(0)
    # in End(V^N), and V^N decomposed by weight, the blocks correspond to the
    # blocks of H_N(0) acting... at q=0 H_N(0) has 2^{N-1} simples all 1-dim.
    # In each weight block mu, we get a different count.

    # Concrete approach: just label simples per weight block by their dims,
    # then by matching dimensions to a known formula, we can try to identify
    # which partition each simple corresponds to.

    return {
        'n': n, 'N': N, 'dim_V': d_V,
        'dim_A_total': total_dim_A, 'dim_S_total': total_dim_S,
        'total_simples_S': total_simples,
        'partitions_leq_n': [list(p) for p in parts_sorted],
        'blocks': block_info,
    }


if __name__ == "__main__":
    log_path = '/home/agent/projects/prove315/log.txt'
    out_path = '/home/agent/projects/prove315/results.json'
    results = []
    t0 = time.time()
    for n, N in [(2, 4), (2, 5)]:
        r = compute_at(n, N)
        results.append(r)
    # Clean types for JSON
    def clean(o):
        if isinstance(o, dict):
            return {k: clean(v) for k, v in o.items()}
        if isinstance(o, list):
            return [clean(x) for x in o]
        if isinstance(o, tuple):
            return [clean(x) for x in o]
        try:
            return int(o)
        except Exception:
            try:
                return float(o)
            except Exception:
                return str(o)
    with open(out_path, 'w') as f:
        json.dump(clean(results), f, indent=2)
    print(f"\nElapsed = {time.time() - t0:.1f}s")
    print(f"Results written to {out_path}")
