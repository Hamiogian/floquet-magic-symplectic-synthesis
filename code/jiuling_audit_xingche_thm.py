#!/usr/bin/env python3
"""
Jiuling's independent devil's-advocate audit of Xingche's Lagrangian-Degree T-count Theorem.

Checks:
1. Phase-sum valuation lemma in phaseless Weyl basis W(a,b) = X^a Z^b under
   arbitrary F_2-affine reparametrization of b_j(z) (testing specifically for
   potential mod-4 carry / cubic phase blow-up).
2. Path geometry of §2.1 (Lemma 2.1): L = E(ker D) is Lagrangian, dim(L) = 2n,
   and dim(coker D) = k = dim(ker P cap ker L) (pure path geometry; s is not computed here).
3. Adversarial attack on §2.3 (Theorem 2.4) combinatorial lemma:
   min_{K Lagrangian in F_2^{6m}} max_z deg(F_m|_{z+K}) >= m
   - Exhaustive over ALL Lagrangian subspaces of F_2^6 (m=1: 135 Lagrangians).
   - Adversarial strongly cross-coupled Lagrangians for m=2, 3, 4 (random symplectic
     mixings and block-coupled symmetric graphs), constructing a locally maximal
     transversal and directly verifying a degree-m derivative witness on the selected
     m-dimensional subspace U subset K (sufficient for the lower bound; does not
     exhaustively maximize over all cosets of full K for large m).
4. Verification of full-space symplectic reduction lift (with borrowed ancilla I_a
   and a model 1-qubit auxiliary Lagrangian L_ht representing the auxiliary factor)
   and the exact codimension identity:
   deg(f_U|_{z+L}) == codim_L(L cap C_tilde) + deg(F_1|_{z_red + K_red}).
"""

import itertools
import random
import numpy as np


def gf2_rref(mat):
    """Return (rref, pivot_cols) over F_2."""
    M = mat.copy() % 2
    rows, cols = M.shape
    pivots = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        piv = None
        for i in range(r, rows):
            if M[i, c]:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        for i in range(rows):
            if i != r and M[i, c]:
                M[i] ^= M[r]
        pivots.append(c)
        r += 1
    return M, pivots


def gf2_rank(mat):
    _, pivs = gf2_rref(mat)
    return len(pivs)


def gf2_nullspace(mat):
    """Return basis rows of ker(mat) over F_2."""
    M, pivs = gf2_rref(mat)
    rows, cols = M.shape
    piv_set = set(pivs)
    free_cols = [c for c in range(cols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = np.zeros(cols, dtype=np.uint8)
        vec[fc] = 1
        for r, pc in enumerate(pivs):
            if M[r, fc]:
                vec[pc] = 1
        basis.append(vec)
    if not basis:
        return np.zeros((0, cols), dtype=np.uint8)
    return np.array(basis, dtype=np.uint8)


def symp_J(n_pairs):
    """Standard 2*n_pairs symplectic form J on (a_1..a_n, c_1..c_n) or interleaved."""
    J = np.zeros((2 * n_pairs, 2 * n_pairs), dtype=np.uint8)
    for i in range(n_pairs):
        J[i, n_pairs + i] = 1
        J[n_pairs + i, i] = 1
    return J


def block_symp_J(m):
    """Symplectic form on F_2^{6m} with block i having (a_{i,0..2}, c_{i,0..2})."""
    J = np.zeros((6 * m, 6 * m), dtype=np.uint8)
    for b in range(m):
        off = 6 * b
        for r in range(3):
            J[off + r, off + 3 + r] = 1
            J[off + 3 + r, off + r] = 1
    return J


def is_lagrangian(basis_rows, J):
    dim = basis_rows.shape[0]
    n2 = J.shape[0]
    if dim * 2 != n2:
        return False
    if gf2_rank(basis_rows) != dim:
        return False
    gram = (basis_rows @ J @ basis_rows.T) % 2
    return not np.any(gram)


def anf_degree(truth_table, num_vars):
    """Compute algebraic normal form (ANF) degree of Boolean function on F_2^{num_vars}.
    Sentinel convention: returns -1 for the identically zero polynomial (mathematical degree -infinity)."""
    a = truth_table.copy().astype(np.uint8) & 1
    for i in range(num_vars):
        step = 1 << i
        a = a.reshape(-1, 2, step)
        a[:, 1, :] ^= a[:, 0, :]
        a = a.reshape(-1)
    nz = np.nonzero(a)[0]
    if len(nz) == 0:
        return -1
    return max(int(idx).bit_count() for idx in nz)


# ==============================================================================
# TEST 1: Phase-sum valuation lemma under F_2-affine reparametrization
# ==============================================================================
def test_phase_sum_valuation():
    print("=== TEST 1: Phase-sum valuation under F_2-affine reparametrization ===")
    rng = random.Random(20261216)
    max_violation = 0
    trials = 400
    for trial in range(trials):
        h = rng.randint(1, 8)
        t = rng.randint(3, 14)
        # Random affine map b(z) = b0 + M z (mod 2), where M is t x h
        b0 = np.array([rng.randint(0, 1) for _ in range(t)], dtype=np.int64)
        M = np.array([[rng.randint(0, 1) for _ in range(h)] for _ in range(t)], dtype=np.int64)
        # Random mod-4 weights c_j in {0,1,2,3} for i^{c_j b_j(z)}
        c = np.array([rng.randint(0, 3) for _ in range(t)], dtype=np.int64)
        # Random quadratic form Q(z) over F_2 (upper triangular)
        Q = np.array([[rng.randint(0, 1) if j >= i else 0 for j in range(h)] for i in range(h)], dtype=np.int64)

        # Evaluate S = sum_{z in F_2^h} i^{sum c_j b_j(z)} (-1)^{z^T Q z}
        # Exact arithmetic in Z[i]: (re, im)
        re_sum = 0
        im_sum = 0
        zs = np.array(list(itertools.product([0, 1], repeat=h)), dtype=np.int64)  # (2^h, h)
        B = (b0[None, :] + zs @ M.T) % 2  # (2^h, t) in {0, 1}
        lin_mod4 = (B @ c) % 4
        quad_mod2 = np.sum((zs @ Q) * zs, axis=1) % 2
        total_mod4 = (lin_mod4 + 2 * quad_mod2) % 4
        # i^0 = 1, i^1 = i, i^2 = -1, i^3 = -i
        re_sum = int(np.sum(total_mod4 == 0) - np.sum(total_mod4 == 2))
        im_sum = int(np.sum(total_mod4 == 1) - np.sum(total_mod4 == 3))
        norm2 = re_sum * re_sum + im_sum * im_sum
        if norm2 > 0:
            # v_2(norm2) = v_{1+i}(S) = v_{sqrt(2)}(S)
            v2 = (norm2 & -norm2).bit_length() - 1
            if v2 < h:
                max_violation += 1
                print(f"  VIOLATION! trial={trial}, h={h}, v_sqrt2(S)={v2} < {h}")
    print(f"  Tested {trials} random affine-reparametrized phase sums (h<=8): violations={max_violation}")
    assert max_violation == 0


# ==============================================================================
# TEST 2: §2.1 (Lemma 2.1) Pauli path Lagrangian geometry (dim L = 2n, coker D = k)
# ==============================================================================
def test_pauli_path_lagrangian():
    print("\n=== TEST 2: Pauli path Lagrangian geometry (dim L = 2n, coker D = k) ===")
    rng = random.Random(20261217)
    for trial in range(50):
        n = rng.randint(1, 3)
        t = rng.randint(1, 8)
        Jn = symp_J(n)
        # Random nonzero Pauli axes p_1..p_t in F_2^{2n}
        P = np.zeros((2 * n, t), dtype=np.uint8)
        for j in range(t):
            while not np.any(P[:, j]):
                P[:, j] = [rng.randint(0, 1) for _ in range(2 * n)]
        L = np.zeros((t, t), dtype=np.uint8)
        for j in range(t):
            for i in range(j):
                L[j, i] = int((P[:, i] @ Jn @ P[:, j]) % 2)
        assert np.array_equal((L + L.T) % 2, (P.T @ Jn @ P) % 2)

        # D = [P^T J | L]
        D = np.hstack([(P.T @ Jn) % 2, L])
        # k = dim(ker P cap ker L)
        PL = np.vstack([P, L])
        k = gf2_nullspace(PL).shape[0]
        coker_D = t - gf2_rank(D)
        assert k == coker_D, f"k={k} != coker_D={coker_D}"

        ker_D = gf2_nullspace(D)  # rows (x, b)
        assert ker_D.shape[0] == 2 * n + k

        # E(x, b) = (x, x + P b)
        xs = ker_D[:, :2 * n]
        bs = ker_D[:, 2 * n:]
        ys = (xs + bs @ P.T) % 2
        E_im = np.hstack([xs, ys])
        rref_E, pivs = gf2_rref(E_im)
        L_basis = rref_E[:len(pivs)]
        assert L_basis.shape[0] == 2 * n

        # Check Lagrangian in V + V with J + J
        J2 = np.zeros((4 * n, 4 * n), dtype=np.uint8)
        J2[:2 * n, :2 * n] = Jn
        J2[2 * n:, 2 * n:] = Jn
        assert is_lagrangian(L_basis, J2)
    print("  50/50 random Pauli rotation sequences: dim(L)=2n, L is Lagrangian, dim(coker D)=k.")


# ==============================================================================
# TEST 3: Exhaustive m=1 + Adversarial m=2,3,4 for §2.3 (Theorem 2.4)
# ==============================================================================
def eval_F_block(a_bits, c_bits):
    """F(a,c) = 1_{a!=0} * (1 + a.c mod 2) on arrays of shape (..., 3)."""
    a_nz = (np.sum(a_bits, axis=-1) > 0).astype(np.uint8)
    dot = np.sum(a_bits & c_bits, axis=-1) & 1
    return a_nz & (1 ^ dot)


def eval_Fm(pts, m):
    """Evaluate F_m(pts) for pts of shape (N, 6m)."""
    res = np.ones(pts.shape[0], dtype=np.uint8)
    for b in range(m):
        a = pts[:, 6 * b: 6 * b + 3]
        c = pts[:, 6 * b + 3: 6 * b + 6]
        res &= eval_F_block(a, c)
    return res


def enumerate_all_lagrangians_F2_6():
    """Enumerate all 135 Lagrangian subspaces of F_2^6."""
    J = block_symp_J(1)
    # Build recursively: pick 1st nonzero vector, pick 2nd orthogonal to 1st, pick 3rd orthogonal to both
    # Canonicalize by RREF tuple.
    vecs = [np.array([(i >> k) & 1 for k in range(6)], dtype=np.uint8) for i in range(1, 64)]
    seen = set()
    lags = []
    for v1 in vecs:
        orth1 = [v for v in vecs if (v1 @ J @ v) % 2 == 0 and not np.array_equal(v, v1)]
        for v2 in orth1:
            span12 = {tuple(v1), tuple(v2), tuple((v1 ^ v2))}
            for v3 in orth1:
                if tuple(v3) in span12:
                    continue
                if (v2 @ J @ v3) % 2 != 0:
                    continue
                M = np.vstack([v1, v2, v3])
                R, pivs = gf2_rref(M)
                key = tuple(R.flatten().tolist())
                if key not in seen:
                    seen.add(key)
                    lags.append(R)
    return lags


def random_symplectic_matrix(n_pairs, rng, n_gates=None):
    """Generate a random symplectic matrix in Sp(2*n_pairs, F_2) via transvections."""
    dim = 2 * n_pairs
    J = block_symp_J(n_pairs // 3) if n_pairs % 3 == 0 else symp_J(n_pairs)
    M = np.eye(dim, dtype=np.uint8)
    if n_gates is None:
        n_gates = dim * 6
    for _ in range(n_gates):
        u = np.array([rng.randint(0, 1) for _ in range(dim)], dtype=np.uint8)
        if not np.any(u):
            continue
        # Symplectic transvection: x -> x + [x, u] u
        # Matrix: I + u (u^T J)
        uJ = (u @ J) % 2
        T = (np.eye(dim, dtype=np.uint8) ^ np.outer(u, uJ)) % 2
        M = (T @ M) % 2
    assert np.array_equal((M.T @ J @ M) % 2, J)
    return M


def verify_shortest_cycle_proof_constructively(K, m, prefer_c_init=False):
    """
    Constructive derivative-witness helper for §2.3 (Theorem 2.4) on Lagrangian K (3m x 6m):
    1. Start from an independent coordinate transversal and augment it into a
       transversal locally maximal under the implemented single-coordinate and
       directed-cycle exchanges (sufficient for the tested derivative witness;
       Theorem 2.4's analytic proof selects a global maximum by existence).
    2. Verify the resulting dependency digraph on c-blocks is a DAG.
    3. Construct the m-dim subspace U subset K and the exact derivative shifts z_S,
       and DIRECTLY verify:
       (a) prod_i Delta_{e_i} F_i restricted to U has unique 1 -> degree == m,
       (b) there exists shift z_S with deg(F_m|_{z_S + U}) == m (hence deg(F_m|_{z_S + K}) >= m).
    """
    # Coordinate functional i in {0..6m-1} restricted to K is column i of K (length 3m).
    # Choose initial transversal via greedy matroid augmentation (augmenting path in transversal matroid).
    # For small m <= 4, find transversal via simple DFS / augmenting path.
    cols = [K[:, i] for i in range(6 * m)]

    def is_indep(coord_list):
        if not coord_list:
            return True
        mat = np.column_stack([cols[c] for c in coord_list])
        return gf2_rank(mat) == len(coord_list)

    # First find ANY independent transversal using backtracking (instant for m<=4)
    local_order = [3, 4, 5, 0, 1, 2] if prefer_c_init else [0, 1, 2, 3, 4, 5]
    def find_transversal(block_idx, chosen):
        if block_idx == m:
            return list(chosen)
        off = 6 * block_idx
        for local in local_order:
            c = off + local
            if is_indep(chosen + [c]):
                res = find_transversal(block_idx + 1, chosen + [c])
                if res is not None:
                    return res
        return None

    chosen = find_transversal(0, [])
    assert chosen is not None, "Failed to find independent transversal!"

    # Now iteratively maximize # of a-coords using single swap + shortest directed cycle swap!
    def expand_in_basis(vec, basis_coords):
        # Solve B * alpha = vec mod 2, where B = [cols[c] for c in basis_coords]
        B = np.column_stack([cols[c] for c in basis_coords])  # (3m, m)
        aug = np.hstack([B, vec[:, None]]) % 2
        R, pivs = gf2_rref(aug)
        if m in pivs:
            return None  # not in span!
        alpha = np.zeros(m, dtype=np.uint8)
        for r, pc in enumerate(pivs):
            alpha[pc] = R[r, m]
        assert np.array_equal((B @ alpha) % 2, vec % 2)
        return alpha

    swaps_single = 0
    swaps_cycle = 0
    while True:
        c_blocks = [i for i in range(m) if (chosen[i] % 6) >= 3]
        # 1. Check single replacement (outside span or self-coeff == 1)
        improved = False
        edges = {u: {} for u in c_blocks}  # u -> {v: a_coord}
        for u in c_blocks:
            for s in range(3):
                a_coord = 6 * u + s
                alpha = expand_in_basis(cols[a_coord], chosen)
                if alpha is None or alpha[u] == 1:
                    # Single swap increases # of a-coords!
                    chosen[u] = a_coord
                    assert is_indep(chosen)
                    improved = True
                    swaps_single += 1
                    break
                for v in c_blocks:
                    if v != u and alpha[v] == 1:
                        if v not in edges[u]:
                            edges[u][v] = a_coord
            if improved:
                break
        if improved:
            continue

        # 2. Check for shortest directed cycle among c_blocks via BFS
        shortest_cycle = None
        for start in c_blocks:
            parent = {start: None}
            queue = [start]
            while queue:
                curr = queue.pop(0)
                for nxt in edges[curr]:
                    if nxt == start:
                        # Reconstruct cycle
                        cyc = [curr]
                        p = parent[curr]
                        while p is not None:
                            cyc.append(p)
                            p = parent[p]
                        cyc.reverse()  # [start, ..., curr] with edge curr -> start
                        if shortest_cycle is None or len(cyc) < len(shortest_cycle):
                            shortest_cycle = cyc
                        queue = []
                        break
                    if nxt not in parent:
                        parent[nxt] = curr
                        queue.append(nxt)
        if shortest_cycle is None:
            break  # DAG achieved!

        # Apply simultaneous replacement along shortest_cycle and VERIFY invertibility!
        new_chosen = list(chosen)
        L_cyc = len(shortest_cycle)
        for idx in range(L_cyc):
            u = shortest_cycle[idx]
            v = shortest_cycle[(idx + 1) % L_cyc]
            new_chosen[u] = edges[u][v]
        assert is_indep(new_chosen), f"Shortest cycle swap FAILED independence! cycle={shortest_cycle}"
        chosen = new_chosen
        swaps_cycle += 1

    # Step 4: Construct m-dim subspace U subset K where chosen[0..m-1] are free coordinates
    # Solve (chosen_matrix) * x = e_r for r=0..m-1 over K's 3m basis vectors
    B_T = np.vstack([cols[c] for c in chosen]) % 2  # (m, 3m)
    U_basis = []
    for r in range(m):
        rhs = np.zeros((m, 1), dtype=np.uint8)
        rhs[r, 0] = 1
        R, pivs = gf2_rref(np.hstack([B_T, rhs]))
        assert (3 * m) not in pivs
        coeff = np.zeros(3 * m, dtype=np.uint8)
        for row_i, pc in enumerate(pivs):
            coeff[pc] = R[row_i, 3 * m]
        vec_in_K = (coeff @ K) % 2  # length 6m
        U_basis.append(vec_in_K)
    U_basis = np.array(U_basis, dtype=np.uint8)  # (m, 6m)

    # Enumerate all 2^m points of U
    coeffs = np.array(list(itertools.product([0, 1], repeat=m)), dtype=np.uint8)  # (2^m, m)
    U_pts = (coeffs @ U_basis) % 2  # (2^m, 6m)

    # Build the m shift vectors e_i (conjugate coordinate in block i!)
    e_vecs = []
    for i in range(m):
        local = chosen[i] % 6
        conj_local = (local + 3) if local < 3 else (local - 3)
        ev = np.zeros(6 * m, dtype=np.uint8)
        ev[6 * i + conj_local] = 1
        e_vecs.append(ev)

    # Compute sum_{S subset [m]} F_m(z_S + u) for u in U and individual deg(F_m|_{z_S + U})
    sum_deriv = np.zeros(1 << m, dtype=np.uint8)
    max_shift_deg = -1
    for mask in range(1 << m):
        zS = np.zeros(6 * m, dtype=np.uint8)
        for i in range(m):
            if (mask >> i) & 1:
                zS ^= e_vecs[i]
        vals = eval_Fm((U_pts ^ zS[None, :]), m)
        sum_deriv ^= vals
        deg_zS = anf_degree(vals, m)
        if deg_zS > max_shift_deg:
            max_shift_deg = deg_zS

    # Check unique 1 in sum_deriv!
    ones = int(np.sum(sum_deriv))
    deg_deriv = anf_degree(sum_deriv, m)
    assert ones == 1, f"Product of derivatives did NOT have unique 1! count={ones}"
    assert deg_deriv == m, f"Product of derivatives degree={deg_deriv} != {m}"
    assert max_shift_deg == m, f"max_shift_deg={max_shift_deg} != {m}"
    return swaps_single, swaps_cycle, len([i for i in range(m) if (chosen[i] % 6) >= 3])


def test_section_33_adversarial():
    print("\n=== TEST 3: Exhaustive m=1 & Adversarial m=2,3,4 for §2.3 (Theorem 2.4) ===")
    # 3a. Exhaustive m=1 (all 135 Lagrangians of F_2^6)
    lags1 = enumerate_all_lagrangians_F2_6()
    print(f"  m=1: enumerated {len(lags1)} Lagrangians (expected 135).")
    assert len(lags1) == 135
    for K in lags1:
        verify_shortest_cycle_proof_constructively(K, 1, prefer_c_init=True)
    print("  m=1: ALL 135/135 Lagrangians PASS constructive proof & exact ANF degree >= 1!")

    # 3b. Maximally hostile low-a-rank + cyclic graph Lagrangians (prefer_c_init=True to STRESS cycle swaps!)
    rng = random.Random(9991216)
    for m, n_trials in [(2, 160), (3, 140), (4, 80)]:
        J = block_symp_J(m)
        K_pure_c = np.zeros((3 * m, 6 * m), dtype=np.uint8)
        for b in range(m):
            for r in range(3):
                K_pure_c[3 * b + r, 6 * b + 3 + r] = 1
        c_blocks_seen = 0
        single_total = 0
        cycle_total = 0
        for t in range(n_trials):
            mode = t % 4
            if mode in (0, 1, 2):
                # Graph Lagrangian (S c, c) with S symmetric
                S = np.zeros((3 * m, 3 * m), dtype=np.uint8)
                if mode == 0:
                    # Low-rank symmetric S = sum_{k=1}^r (u_k v_k^T + v_k u_k^T) or u_k u_k^T (tends to yield c-blocks)
                    r_rank = rng.randint(0, max(1, m - 1))
                    for _ in range(r_rank):
                        u = np.array([rng.randint(0, 1) for _ in range(3 * m)], dtype=np.uint8)
                        if rng.random() < 0.5:
                            S ^= np.outer(u, u)
                        else:
                            v = np.array([rng.randint(0, 1) for _ in range(3 * m)], dtype=np.uint8)
                            S ^= (np.outer(u, v) ^ np.outer(v, u))
                elif mode == 1:
                    # Zero-diagonal block-cyclic symmetric S (explicit cycle swaps are exercised in verify_floquet_fixed_point.py)
                    for b in range(m):
                        nb = (b + 1) % m
                        # random 3x3 cross block
                        B = np.array([[rng.randint(0, 1) for _ in range(3)] for _ in range(3)], dtype=np.uint8)
                        S[3*b:3*b+3, 3*nb:3*nb+3] ^= B
                        S[3*nb:3*nb+3, 3*b:3*b+3] ^= B.T
                else:
                    # Dense zero-diagonal symmetric S (off-block symmetric couplings)
                    for i in range(3 * m):
                        for j in range(i + 1, 3 * m):
                            if (i // 3) != (j // 3):
                                val = rng.randint(0, 1)
                                S[i, j] = S[j, i] = val
                S %= 2
                K = np.zeros((3 * m, 6 * m), dtype=np.uint8)
                for row in range(3 * m):
                    b_c = row // 3
                    r_c = row % 3
                    K[row, 6 * b_c + 3 + r_c] = 1
                    for col in range(3 * m):
                        if S[row, col]:
                            b_a = col // 3
                            r_a = col % 3
                            K[row, 6 * b_a + r_a] = 1
            else:
                # Full random symplectic transformation of K_pure_c
                Sp = random_symplectic_matrix(3 * m, rng)
                K = (K_pure_c @ Sp.T) % 2
            assert is_lagrangian(K, J)
            sw_s, sw_c, nc = verify_shortest_cycle_proof_constructively(K, m, prefer_c_init=True)
            single_total += sw_s
            cycle_total += sw_c
            c_blocks_seen += nc
        print(f"  m={m}: ALL {n_trials}/{n_trials} hostile Lagrangians PASS! "
              f"(avg surviving c-blocks={c_blocks_seen/n_trials:.2f}, single_swaps={single_total}, CYCLE_SWAPS={cycle_total})")


# ==============================================================================
# TEST 4: Full-space symplectic reduction lift + Jiuling's codimension bonus
# ==============================================================================
def test_symplectic_reduction_lift_and_codim():
    print("\n=== TEST 4: Full-space lift (CCZ x model auxiliary L_ht x borrowed ancilla) + codim bonus ===")
    # System: 1 CCZ (12 bits: a(3),b(3),a'(3),b'(3)) + 1-qubit model auxiliary Lagrangian L_ht (4 bits) + 1 ancilla I (4 bits)
    # Total phase space W = F_2^{20}, Lagrangian dim = 10.
    rng = random.Random(20261218)
    # Build J on W = W_ccz (12) + W_ht (4) + W_anc (4)
    J_ccz = np.zeros((12, 12), dtype=np.uint8)
    # coords: 0..2=a, 3..5=b, 6..8=a', 9..11=b'
    for r in range(3):
        J_ccz[r, 3 + r] = J_ccz[3 + r, r] = 1
        J_ccz[6 + r, 9 + r] = J_ccz[9 + r, 6 + r] = 1
    J_ht = np.zeros((4, 4), dtype=np.uint8)
    J_ht[0, 1] = J_ht[1, 0] = J_ht[2, 3] = J_ht[3, 2] = 1
    J_anc = J_ht.copy()

    J_full = np.zeros((20, 20), dtype=np.uint8)
    J_full[:12, :12] = J_ccz
    J_full[12:16, 12:16] = J_ht
    J_full[16:20, 16:20] = J_anc

    # Coisotropic C_tilde = {a = a'} + L_ht + L_anc
    # Pick a model auxiliary Lagrangian L_ht = span{(1,0,0,1),(0,1,1,0)} (not literal (HT)^h support), L_anc = diagonal {(x,x)}
    L_ht = np.array([[1, 0, 0, 1], [0, 1, 1, 0]], dtype=np.uint8)
    L_anc = np.array([[1, 0, 1, 0], [0, 1, 0, 1]], dtype=np.uint8)
    assert is_lagrangian(L_ht, J_ht) and is_lagrangian(L_anc, J_anc)

    # Equations defining C_tilde:
    # 1) a_r + a'_r = 0 (3 eqs)
    # 2) L_ht J_ht w_ht = 0 (2 eqs)
    # 3) L_anc J_anc w_anc = 0 (2 eqs)
    eqs = np.zeros((7, 20), dtype=np.uint8)
    for r in range(3):
        eqs[r, r] = 1
        eqs[r, 6 + r] = 1
    eqs[3:5, 12:16] = (L_ht @ J_ht) % 2
    eqs[5:7, 16:20] = (L_anc @ J_anc) % 2

    # Base Lagrangian in W_20: {a=0, a'=0, b free, b' free} + L_ht + L_anc
    L0 = np.zeros((10, 20), dtype=np.uint8)
    for r in range(3):
        L0[r, 3 + r] = 1
        L0[3 + r, 9 + r] = 1
    L0[6:8, 12:16] = L_ht
    L0[8:10, 16:20] = L_anc
    assert is_lagrangian(L0, J_full)

    # Check 40 random full-space Lagrangians via symplectic transvections
    codim_bonus_hits = 0
    for trial in range(40):
        # Generate random symplectic transform on F_2^20
        M = np.eye(20, dtype=np.uint8)
        for _ in range(80):
            u = np.array([rng.randint(0, 1) for _ in range(20)], dtype=np.uint8)
            if not np.any(u):
                continue
            uJ = (u @ J_full) % 2
            M = (((np.eye(20, dtype=np.uint8) ^ np.outer(u, uJ)) % 2) @ M) % 2
        L_full = (L0 @ M.T) % 2
        assert is_lagrangian(L_full, J_full)

        # Intersect L_full with C_tilde: solve eqs * (L_full^T * alpha) = 0
        A = (eqs @ L_full.T) % 2  # (7, 10)
        ker_A = gf2_nullspace(A)  # rows are alpha in F_2^10
        L_inter = (ker_A @ L_full) % 2
        codim = 10 - L_inter.shape[0]

        # Project L_inter to reduced space (a, c = b + b') in F_2^6
        proj = np.zeros((L_inter.shape[0], 6), dtype=np.uint8)
        proj[:, :3] = L_inter[:, :3]
        proj[:, 3:6] = (L_inter[:, 3:6] ^ L_inter[:, 9:12]) % 2
        R, pivs = gf2_rref(proj)
        K_red = R[:len(pivs)]
        assert K_red.shape[0] == 3, f"Reduced dim={K_red.shape[0]} != 3!"
        assert is_lagrangian(K_red, block_symp_J(1))

        # Check actual degree of full f_U on z + L_full directly (2^10 = 1024 points, exact!)
        # Find best shift z = (z_a, z_b, z_a, 0, z_ht, z_anc) with z_ht=0, z_anc=0 (inside L_ht, L_anc)
        # First check on the reduced K_red what max_z deg(F_1|_{z+K_red}) is
        coeffs3 = np.array(list(itertools.product([0, 1], repeat=3)), dtype=np.uint8)
        K_pts = (coeffs3 @ K_red) % 2
        best_red_deg = -1
        best_zred = None
        for z_idx in range(64):
            zred = np.array([(z_idx >> k) & 1 for k in range(6)], dtype=np.uint8)
            d_val = anf_degree(eval_Fm(K_pts ^ zred[None, :], 1), 3)
            if d_val > best_red_deg:
                best_red_deg = d_val
                best_zred = zred
        assert best_red_deg >= 1

        # Lift best_zred to full 20-bit z_full in C_tilde: a=a'=zred[:3], b=zred[3:], b'=0, ht=0, anc=0
        z_full = np.zeros(20, dtype=np.uint8)
        z_full[:3] = best_zred[:3]
        z_full[6:9] = best_zred[:3]
        z_full[3:6] = best_zred[3:6]

        # Evaluate f_U on ALL 2^10 points of z_full + L_full!
        coeffs10 = np.array(list(itertools.product([0, 1], repeat=10)), dtype=np.uint8)
        pts20 = (coeffs10 @ L_full) % 2 ^ z_full[None, :]
        # Check C_tilde membership: eqs @ pts20^T == 0
        in_C = (np.sum((pts20 @ eqs.T) % 2, axis=1) == 0).astype(np.uint8)
        a = pts20[:, :3]
        c = (pts20[:, 3:6] ^ pts20[:, 9:12]) % 2
        vals20 = in_C & eval_F_block(a, c)
        full_deg = anf_degree(vals20, 10)
        assert full_deg == codim + best_red_deg, (
            f"Expected exact equality full_deg={full_deg} == codim({codim}) + red_deg({best_red_deg})!"
        )
        if codim > 0:
            codim_bonus_hits += 1
    print(f"  40/40 random full-space Lagrangians (CCZ x model aux L_ht x ancilla): "
          f"dim(K_red)=3, K_red Lagrangian, and EXACT identity "
          f"deg(f_U|_{{z+L}}) == codim_L(L cap C_tilde) + deg(F_1|_{{z_red+K_red}}) verified! "
          f"(codim>0 hits: {codim_bonus_hits}/40)")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    test_phase_sum_valuation()
    test_pauli_path_lagrangian()
    test_section_33_adversarial()
    test_symplectic_reduction_lift_and_codim()
    print("\nALL JIULING INDEPENDENT AUDITS PASSED 100%!")
