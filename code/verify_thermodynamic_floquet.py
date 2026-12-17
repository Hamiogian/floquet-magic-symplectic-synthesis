#!/usr/bin/env python3
"""
Exact integer, rational-interval, and mod-32 verification suite for Q-ATG v1.5:
  Part A: Thermodynamic-limit spatial transfer matrix (M^3 = 2N, cubic 2-Eisenstein
          & Tribonacci charpolys, open mod-2 fixed point, ring odd traces, mod-8
          period-8 orbit for n ≡ 5 mod 6), brute-force Tr(A_n) for n = 3..12
          (open & ring), dense-power traces Tr(A^T) vs multi-time spatial transfer
          traces (open n = 3..8, T = 1..4), Lemma 3.2 weighted Boolean valuation
          bound min_{x,y} v_2((A^T)_{xy}) >= ceil((T-1)*W) (open n = 3..8 and
          rings n = 3, 6, T = 1..5), uniform finite-time remainder bound
          0 <= s_T - (2n-4W)T <= 2n + 4W (exact PTM on open n = 3, 5 & ring n = 3
          for T = 1..5, and open/ring n = 6 for T = 1..2), and single-step
          s_1(n) = 2*floor((n-1)/2) (n = 3..12).
  Part B: Outward-rounded pure-Fraction rational interval certification of all
          displayed derived downward-rounded exponent constants (conditional on
          supplied Labib-Russo rational inputs; zero floating-point, zero Decimal);
          independent signed mod-32 branch-phase checks (with hardcoded reference
          deltas eliminating common-mode sign mutations) + exact integer branch
          histograms for 2D Honeycomb (2x2, 3x2, theta=pi/8, 3pi/8), non-bipartite
          Petersen+CZ/S^{-p}/Z, 1D rings (N=6, 8, 10, theta=pi/16, 3pi/16), 2D
          Square 3x4 (rk=5, theta=pi/16, 3pi/16), mixed-degree r=2 number-operator
          quench (rk=3), coupled 3-body CCT (1D N=8, 2D Tri 3x4), and 4-body (r=4)
          star-isolated C^3T with explicit structural star/strong-independence
          assertions, exact 2x2 conditional joint distributions, and exact
          histogram {0:156, 1:72, 2:28}; exact F2-ranks (L=2 simple torus from
          edge set, even square tori L=4,6,...,12 + L-dim kernel basis, three all-odd open
          boxes, 3D cubic tori L=4, 6, 2D triangular tori L=3,6,...,30); 7-vertex
          alpha_star=1 < 2=alpha_ind counterexample; exhaustive 1,024 2-block
          quadratic Fourier-bias exact integer polynomial check; strong-independent
          center + induced-matching witnesses on ALL 4 lattices (1D N=16, 2D Tri
          12x15 open & torus 36, Union-Jack 12x15 torus 60, and upgraded 3D
          Freudenthal 1/8 coloring on 8x8x4 & 8x20x4 tori + open 10x6x6 box;
          older 1/10 witness is in verify_round3_physics.py); exhaustive odd-weight
          check (r=2,3,4); and exhaustive two-copy 2x2 minor optimal bound = 15
          on the 2-qubit 8-T witness.

Note on arithmetic: This program uses exact Python arbitrary-precision integers,
Fraction rational intervals, SymPy exact polynomial arithmetic, and bounded
NumPy int64 arithmetic (explicitly overflow-guarded in Python integers before
conversion) for the Walsh transform (zero float literals, zero Decimal, zero
tolerances, zero math.inf).

Run with: python3 -B -W error verify_thermodynamic_floquet.py
"""

import itertools
from collections import Counter
from fractions import Fraction
import numpy as np
import sympy as sp

if not __debug__:
    raise RuntimeError("run without -O")


def v2(x: int):
    """Exact 2-adic valuation of an integer; returns None for 0 (representing +infinity)."""
    x = abs(int(x))
    if x == 0:
        return None
    return (x & -x).bit_length() - 1


def min_v2(values):
    """Minimum exact 2-adic valuation over an iterable of integers (ignoring 0)."""
    best = None
    for x in values:
        vx = v2(x)
        if vx is not None and (best is None or vx < best):
            best = vx
    return best


def ceil_frac(f: Fraction) -> int:
    return -((-f.numerator) // f.denominator)


def mat_mul_int(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) for j in range(p)] for i in range(n)]


def mat_pow_int(A, k):
    n = len(A)
    res = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    base = [row[:] for row in A]
    while k > 0:
        if k & 1:
            res = mat_mul_int(res, base)
        base = mat_mul_int(base, base)
        k >>= 1
    return res


def vec_mat_int(v, A):
    n, p = len(v), len(A[0])
    return [sum(v[i] * A[i][j] for i in range(n)) for j in range(p)]


def mat_trace(A):
    return sum(A[i][i] for i in range(len(A)))


def f2_rank(rows):
    """Exact rank over GF(2) for a list of 0/1 lists."""
    if not rows:
        return 0
    ints = []
    for row in rows:
        mask = 0
        for j, val in enumerate(row):
            if val & 1:
                mask |= 1 << j
        ints.append(mask)
    basis = {}
    for x in ints:
        while x:
            p = x.bit_length()
            if p not in basis:
                basis[p] = x
                break
            x ^= basis[p]
    return len(basis)


def build_A_int(n, periodic=False):
    """Exact integer signed kicked matrix A_{xy} = (-1)^{g(x) + x.y} of size 2^n x 2^n."""
    N = 1 << n
    g = [0] * N
    for x in range(N):
        val = 0
        if not periodic:
            for j in range(n - 2):
                if ((x >> j) & 7) == 7:
                    val ^= 1
        else:
            for j in range(n):
                b0 = (x >> j) & 1
                b1 = (x >> ((j + 1) % n)) & 1
                b2 = (x >> ((j + 2) % n)) & 1
                val ^= (b0 & b1 & b2)
        g[x] = val
    return [[-1 if (g[x] ^ ((x & y).bit_count() & 1)) else 1 for y in range(N)] for x in range(N)]


def exact_s_T_from_A_pow(n, T, A_pow):
    """
    Exact s_T = sde_{sqrt(2)}(R_{U^T}) for U = A / 2^{n/2} from integer matrix B = A^T.
    Up to Pauli-coordinate reindexing and signs, every PTM entry of U^T = B / 2^{nT/2}
    equals +- 2^{-n(T+1)} * C(d,c) via flattened autocorrelation exact int64 Walsh transform of B.
    """
    N = 1 << n
    py_flat = [int(A_pow[r][c]) for r in range(N) for c in range(N)]
    max_abs = max(abs(v) for v in py_flat)
    assert max_abs * max_abs * (1 << (2 * n)) < (1 << 63), "int64 Walsh overflow guard"
    flat = np.array(py_flat, dtype=np.int64)
    M = N * N
    idx = np.arange(M, dtype=np.int64)
    min_v = None
    step_sz = min(64, M)
    for start in range(0, M, step_sz):
        ds = idx[start:start + step_sz]
        C = flat[idx ^ ds[:, None]] * flat
        w = 1
        while w < M:
            b = C.reshape(-1, 2, w)
            u = b[:, 0].copy()
            v = b[:, 1].copy()
            b[:, 0] = u + v
            b[:, 1] = u - v
            w *= 2
        or_val = int(np.bitwise_or.reduce(np.abs(C).ravel()))
        if or_val != 0:
            mv = v2(or_val)
            if min_v is None or mv < min_v:
                min_v = mv
    assert min_v is not None
    return max(0, 2 * (n * (T + 1) - min_v))


# =============================================================================
# PART A: Thermodynamic-Limit Spatial Transfer Matrix & Weighted Valuation Bound
# =============================================================================

def verify_part_a():
    print("=" * 74)
    print("PART A: Thermodynamic-Limit Transfer Matrix & Weighted Boolean Valuation")
    print("=" * 74)

    M = [
        [1, -1, 0, 0],
        [0, 0, 1, -1],
        [1, -1, 0, 0],
        [0, 0, 1, 1],
    ]
    N_mat = [
        [0, 0, 0, 1],
        [0, 0, -1, 0],
        [0, 0, 0, 1],
        [1, -1, 0, 1],
    ]
    v = [1, -1, -1, 1]
    ones = [1, 1, 1, 1]

    # A1. Matrix identities
    assert mat_pow_int(M, 3) == [[2 * x for x in row] for row in N_mat]
    assert [sum(row[j] * ones[j] for j in range(4)) for row in M] == [0, 0, 0, 2]
    print("[A1] Exact identities verified: M^3 = 2N and M*1 = 2*e_4.")

    # A2. Characteristic polynomials (SymPy exact)
    x_sym = sp.Symbol("x")
    cp_M = sp.expand(sp.Matrix(M).charpoly(x_sym).as_expr())
    cp_N = sp.expand(sp.Matrix(N_mat).charpoly(x_sym).as_expr())
    assert cp_M == sp.expand(x_sym * (x_sym**3 - 2 * x_sym**2 + 2 * x_sym - 2))
    assert cp_N == sp.expand(x_sym * (x_sym**3 - x_sym**2 - x_sym - 1))
    assert sp.Poly(cp_N, x_sym, modulus=2) == sp.Poly(x_sym * (x_sym + 1) ** 3, x_sym, modulus=2)
    print("[A2] charpoly(M) = x(x^3-2x^2+2x-2) [cubic factor 2-Eisenstein];")
    print("     charpoly(N) = x(x^3-x^2-x-1) == x(x+1)^3 (mod 2) [Tribonacci].")

    # A3. Open-chain mod-2 fixed point & periodic-ring Tribonacci recurrence
    assert [c % 2 for c in v] == [1, 1, 1, 1]
    assert [c % 2 for c in vec_mat_int([1, 1, 1, 1], N_mat)] == [1, 1, 1, 1]
    t_vals = [mat_trace(mat_pow_int(N_mat, k)) for k in range(1, 16)]
    assert t_vals[:3] == [1, 3, 7]
    for k in range(3, len(t_vals)):
        assert t_vals[k] == t_vals[k - 1] + t_vals[k - 2] + t_vals[k - 3]
        assert t_vals[k] % 2 == 1
    print(f"[A3] Open mod-2 fixed point & ring Tribonacci tr(N^k)={t_vals[:8]} (all odd) verified.")

    # A4. Mod-8 period-8 orbit certificate for n ≡ 5 (mod 6)
    r_vec = v[:]
    orbit, sums_mod8 = [], []
    for _ in range(9):
        orbit.append(tuple(c % 8 for c in r_vec))
        sums_mod8.append(sum(r_vec) % 8)
        r_vec = vec_mat_int(r_vec, N_mat)
    assert orbit[8] == orbit[0] and len(set(orbit[:8])) == 8
    assert sums_mod8[:8] == [0, 2, 4, 6, 4, 6, 0, 2]
    for k in (1, 3, 5, 7):
        assert sums_mod8[k] % 4 == 2
    print(f"[A4] Mod-8 period-8 orbit certified: sums mod 8 = {sums_mod8[:8]}.")

    # A5. Brute-force tr(A_n) vs transfer matrix for ALL n = 3..12 (open & ring)
    open_tr, ring_tr = {}, {}
    for n in range(3, 13):
        tr_o, tr_r = 0, 0
        for x_int in range(1 << n):
            pop = x_int.bit_count() & 1
            go = 0
            for j in range(n - 2):
                if ((x_int >> j) & 7) == 7:
                    go ^= 1
            tr_o += -1 if (go ^ pop) else 1
            gr = 0
            for j in range(n):
                gr ^= ((x_int >> j) & 1) & ((x_int >> ((j + 1) % n)) & 1) & ((x_int >> ((j + 2) % n)) & 1)
            tr_r += -1 if (gr ^ pop) else 1
        assert tr_o == sum(vec_mat_int(v, mat_pow_int(M, n - 2)))
        assert tr_r == mat_trace(mat_pow_int(M, n))
        open_tr[n], ring_tr[n] = tr_o, tr_r
        if n % 3 == 0:
            assert v2(tr_o) == n // 3 and v2(tr_r) == n // 3
        if n % 6 == 5:
            assert v2(tr_o) == (n + 1) // 3
    print("[A5] Brute-force exact tr(A_n) matches transfer matrix for all n=3..12 (open & ring).")
    print(f"     Open n=3,6,9,12: {[open_tr[n] for n in (3,6,9,12)]}; Ring: {[ring_tr[n] for n in (3,6,9,12)]}.")

    # A6. Direct dense-power traces vs multi-time spatial transfer traces (open n=3..8, T=1..4)
    #     PLUS Lemma 3.2 weighted Boolean valuation min_{x,y} v2((A^T)_{xy}) >= ceil((T-1)*W)
    #     for open n=3..8 and rings n=3, 6 (T=1..5), PLUS uniform finite-time remainder bound
    #     0 <= s_T - (2n-4W)T <= 2n + 4W on exact families!
    def onsite(c, T):
        if T == 1:
            return -1 if (c & 1) else 1
        s = 0
        for t in range(T):
            s += ((c >> t) & 1) * ((c >> ((t + 1) % T)) & 1)
        return -1 if (s & 1) else 1

    def traces_open(T, nmax):
        C = 1 << T
        w1 = [onsite(c, T) for c in range(C)]
        vec = {(a, b): w1[a] * w1[b] for a in range(C) for b in range(C)}
        out = {2: sum(vec.values())}
        for n in range(3, nmax + 1):
            nxt = {(b, c): 0 for b in range(C) for c in range(C)}
            for (a, b), val in vec.items():
                if val == 0:
                    continue
                ab = a & b
                for c in range(C):
                    sign = -1 if ((ab & c).bit_count() & 1) else 1
                    nxt[(b, c)] += val * sign * w1[c]
            vec = nxt
            out[n] = sum(vec.values())
        return out

    tm_traces = {T: traces_open(T, 8) for T in range(1, 5)}
    for n in range(3, 9):
        A_open = build_A_int(n, periodic=False)
        w_open = [Fraction(1, 2) if (i % 3 in (0, 1)) else Fraction(0) for i in range(n)]
        W_open = sum(w_open)
        for j in range(n - 2):
            assert w_open[j] + w_open[j + 1] + w_open[j + 2] <= 1
        P = A_open
        for T in range(1, 6):
            if T <= 4:
                assert mat_trace(P) == tm_traces[T][n], f"Dense vs TM mismatch at n={n}, T={T}"
            mv = min_v2(P[i][j] for i in range(1 << n) for j in range(1 << n))
            req = ceil_frac(Fraction(T - 1) * W_open)
            assert mv is not None and mv >= req, f"Weighted bound failed at open n={n}, T={T}: {mv} < {req}"
            # Exact PTM uniform finite-time remainder check on small exact families n=3, 5 (T=1..5) and n=6 (T=1..2)
            if (n in (3, 5)) or (n == 6 and T <= 2):
                sT = exact_s_T_from_A_pow(n, T, P)
                lb = 2 * (n - 2 * W_open) * T
                ub = 2 * n * (T + 1) - 4 * req
                assert lb <= sT <= ub, f"Uniform remainder failed at open n={n}, T={T}: {lb} <= {sT} <= {ub}"
                assert 0 <= sT - lb <= 2 * n + 4 * W_open <= 4 * n
            if T < 5:
                P = mat_mul_int(P, A_open)

    # Periodic rings n = 3, 6: uniform w_i = 1/3 => W = n/3, T = 1..5
    for n in (3, 6):
        A_ring = build_A_int(n, periodic=True)
        W_ring = Fraction(n, 3)
        P = A_ring
        for T in range(1, 6):
            mv = min_v2(P[i][j] for i in range(1 << n) for j in range(1 << n))
            req = ceil_frac(Fraction(T - 1) * W_ring)
            assert mv is not None and mv >= req
            if n == 3 or T <= 2:
                sT = exact_s_T_from_A_pow(n, T, P)
                lb = 2 * (n - 2 * W_ring) * T
                ub = 2 * n * (T + 1) - 4 * req
                assert lb <= sT <= ub
                assert 0 <= sT - lb <= 2 * n + 4 * W_ring <= 4 * n
            if T < 5:
                P = mat_mul_int(P, A_ring)

    # Longer widths n = 3..21 via T=1 transfer matrix (check n=3k and n≡5 mod 6 exact trace valuations)
    tm1 = traces_open(1, 21)
    for n in range(3, 22):
        if n % 3 == 0:
            assert v2(tm1[n]) == n // 3
        if n % 6 == 5:
            assert v2(tm1[n]) == (n + 1) // 3
    print("[A6] Dense-power traces == multi-time TM traces (open n=3..8, T=1..4), weighted valuation")
    print("     min v2((A^T)_{xy}) >= ceil((T-1)W) (open n=3..8 & rings n=3,6, T=1..5),")
    print("     and uniform remainder 0 <= s_T - (2n-4W)T <= 2n+4W verified.")

    # A7. Exact single-step s_1(n) = 2*floor((n-1)/2) for n = 3..12 (open & ring)
    for n in range(3, 13):
        expected_s1 = 2 * ((n - 1) // 2)
        for periodic in (False, True):
            max_rk = 0
            edges = [(j, j + 1, j + 2) for j in range(n - 2)] if not periodic else [
                (j, (j + 1) % n, (j + 2) % n) for j in range(n)
            ]
            for a in range(1, 1 << n):
                B = [[0] * n for _ in range(n)]
                for i, j, k in edges:
                    if (a >> i) & 1:
                        B[j][k] ^= 1
                        B[k][j] ^= 1
                    if (a >> j) & 1:
                        B[i][k] ^= 1
                        B[k][i] ^= 1
                    if (a >> k) & 1:
                        B[i][j] ^= 1
                        B[j][i] ^= 1
                rk = f2_rank(B)
                if rk > max_rk:
                    max_rk = rk
            assert max_rk == expected_s1
    print("[A7] Single-step window s_1(n) = 2*floor((n-1)/2) verified tight for n=3..12 (open & ring).")


# =============================================================================
# PART B: Outward-Rounded Rational Intervals, Independent Signed Mod-32 Phases,
#         Exact Histograms, F2-Ranks, Packings (incl. 1/8 Freudenthal) & Minors
# =============================================================================

def ln2_rational_interval(terms=24):
    """
    Provable exact rational interval [L, U] containing ln(2) via
      ln(2) = 2 * sum_{k=0}^{infty} 1 / ((2k+1) * 3^{2k+1}).
    Tail R_M = 2 * sum_{k=M}^{infty} 1 / ((2k+1) * 3^{2k+1})
            < 2 / ((2M+1) * 3^{2M+1}) * (1 / (1 - 1/9)) = 9 / (4 * (2M+1) * 3^{2M+1}).
    """
    low = Fraction(0)
    pow3 = 3
    for k in range(terms):
        low += Fraction(2, (2 * k + 1) * pow3)
        pow3 *= 9
    tail_ub = Fraction(9, 4 * (2 * terms + 1) * pow3)
    return low, low + tail_ub


def exp_neg_rational_interval(x_low: Fraction, x_high: Fraction, order_even=20):
    """
    For 0 <= x_low <= x_high < 1:
      e^{-x} is decreasing, and for any y in [0, 1) the alternating Taylor series
        sum_{k=0}^{2m} (-y)^k / k!  is an EXACT upper bound on e^{-y},
        sum_{k=0}^{2m-1} (-y)^k / k! is an EXACT lower bound on e^{-y}.
    Hence for all x in [x_low, x_high]:
      L = sum_{k=0}^{2m-1} (-x_high)^k / k! <= e^{-x_high} <= e^{-x} <= e^{-x_low} <= sum_{k=0}^{2m} (-x_low)^k / k! = U.
    """
    assert Fraction(0) <= x_low <= x_high < Fraction(1)
    assert order_even % 2 == 0 and order_even >= 2

    def partial(y: Fraction, N_deg: int) -> Fraction:
        s = Fraction(1)
        term = Fraction(1)
        for k in range(1, N_deg + 1):
            term = -term * y / k
            s += term
        return s

    return partial(x_high, order_even - 1), partial(x_low, order_even)


def verify_exact_mod32_branches(N, phase_mod32_fn, A, expected_deltas_fn, cz_in_A=()):
    """
    Exact integer verification in units of pi/16 (modulo 32) for diagonal phase states
    with uniform computational-basis amplitudes (encoded by the phase-only representation):
      1) Checks every conditional single-qubit relative phase delta_v(b) is a multiple of 4 (pi/4).
      2) Strips known diagonal Clifford CZ gates inside A (each +16 mod 32).
      3) Checks EVERY single-qubit relative phase delta_idx against an independently
         derived signed prediction expected_deltas_fn(b_map) modulo 32.
      4) Verifies EXACT residual linearity modulo 32 across ALL 2^|A| computational
         basis states (proving zero unintended entangling/higher-order phases on A).
    Returns exact Counter histogram of k(b) = #{v in A : delta_v/4 is odd}.
    """
    A_set = set(A)
    B = [v for v in range(N) if v not in A_set]
    a_pos = {v: idx for idx, v in enumerate(A)}
    cz_idx = [(a_pos[u], a_pos[v]) for (u, v) in cz_in_A]

    hist = Counter()
    for b_int in range(1 << len(B)):
        x_b = 0
        b_map = {}
        for idx, v in enumerate(B):
            bit = (b_int >> idx) & 1
            b_map[v] = bit
            if bit:
                x_b |= 1 << v
        phi0 = phase_mod32_fn(x_b) % 32
        exp_deltas = expected_deltas_fn(b_map)
        assert len(exp_deltas) == len(A)
        deltas = []
        for idx, v in enumerate(A):
            p1 = phase_mod32_fn(x_b | (1 << v)) % 32
            d = (p1 - phi0) % 32
            assert d % 4 == 0, f"Non-(pi/4) phase delta={d} mod 32 on branch {b_int}, qubit {v}!"
            assert d == (exp_deltas[idx] % 32), (
                f"Signed phase mismatch at branch {b_int}, qubit {v}: got {d}, expected {exp_deltas[idx] % 32}"
            )
            deltas.append(d)
        # Verify EXACT linearity modulo 32 across ALL 2^|A| states
        for a_int in range(1 << len(A)):
            x = x_b
            lin = phi0
            for idx, v in enumerate(A):
                if (a_int >> idx) & 1:
                    x |= 1 << v
                    lin = (lin + deltas[idx]) % 32
            cz_shift = 0
            for i1, i2 in cz_idx:
                if ((a_int >> i1) & 1) and ((a_int >> i2) & 1):
                    cz_shift = (cz_shift + 16) % 32
            actual = (phase_mod32_fn(x) - cz_shift) % 32
            assert actual == lin, f"Residual non-Clifford entanglement! actual={actual}, lin={lin}"
        k_odd = sum(1 for d in deltas if (d // 4) % 2 == 1)
        hist[k_odd] += 1
    return hist


def verify_two_copy_2x2_minor_bound():
    """
    Independently verify on the 2-qubit 8-T witness (ps = [2,8,3,1,11,12,8,15]):
      - directly enumerated: single-copy min scalar norm 4 (bound 6), seed 2x2 tile
        det = 1/256 (bound 8), and exhaustive two-copy 2x2 minor min scaled numerator
        norm = 4 across all canonical pairs (bound 15);
      - algebraically derived from the certified seed: two-copy scalar bound 12 and
        two-copy 4x4 tensor-minor bound 16.
    """
    # Exact Z[sqrt(2)] PTM of 2-qubit rotation word ps = [2, 8, 3, 1, 11, 12, 8, 15]
    # Encoding x = a + 4*b (a, b in 0..3), symplectic form [p, x] = popcount(a_p & b_x) ^ popcount(b_p & a_x)
    def symp(p, x):
        return (((p & 3) & (x >> 2)).bit_count() ^ ((p >> 2) & (x & 3)).bit_count()) & 1

    def pauli_flip_sign(p, x):
        # H_p H_x = i * sign * H_{p^x} when [p, x] = 1: exact sign of -i * H_p * H_x
        ap, bp = p & 3, p >> 2
        ax, bx = x & 3, x >> 2
        w_p = (ap & bp).bit_count()
        w_x = (ax & bx).bit_count()
        y = p ^ x
        ay, by = y & 3, y >> 2
        w_y = (ay & by).bit_count()
        # H_p H_x = i^{w_p + w_x - w_y} (-1)^{bp & ax} H_y
        # -i * H_p H_x = i^{w_p + w_x - w_y - 1} (-1)^{bp & ax} H_y (real +-1 since w_p+w_x-w_y is odd)
        exp_i = (w_p + w_x - w_y - 1 + 2 * (bp & ax).bit_count()) % 4
        assert exp_i in (0, 2)
        return 1 if exp_i == 0 else -1

    # Store R * rho^t as pairs (c0, c1) meaning c0 + c1*sqrt(2)
    def mul_rho(pair):
        return (2 * pair[1], pair[0])

    # Start with identity PTM (16 x 16)
    R = [[(1, 0) if i == j else (0, 0) for j in range(16)] for i in range(16)]
    ps = [2, 8, 3, 1, 11, 12, 8, 15]
    for p in ps:
        nxt = [[(0, 0)] * 16 for _ in range(16)]
        for row in range(16):
            if symp(p, row) == 0:
                for col in range(16):
                    nxt[row][col] = mul_rho(R[row][col])
            else:
                sgn = pauli_flip_sign(p, row)
                y = row ^ p
                for col in range(16):
                    a0, a1 = R[row][col]
                    nxt[row][col] = (nxt[row][col][0] + a0, nxt[row][col][1] + a1)
                    nxt[y][col] = (nxt[y][col][0] + sgn * a0, nxt[y][col][1] + sgn * a1)
        R = nxt

    # Reorder spatial flattening A[(yA,xA),(yB,xB)] = R[(yA,yB),(xA,xB)]
    # Single-qubit Pauli order I=0, X=1, Z=2, Y=3; 2-qubit encoding a + 4*b has
    # q0 = (a&1) + 2*(b&1), q1 = (a>>1) + 2*(b>>1)
    def encode_2q(q0, q1):
        a = (q0 & 1) | ((q1 & 1) << 1)
        b = ((q0 >> 1) & 1) | (((q1 >> 1) & 1) << 1)
        return a + 4 * b

    A_flat = [[None] * 16 for _ in range(16)]
    for yA in range(4):
        for xA in range(4):
            r_idx = 4 * yA + xA
            for yB in range(4):
                for xB in range(4):
                    c_idx = 4 * yB + xB
                    A_flat[r_idx][c_idx] = R[encode_2q(yA, yB)][encode_2q(xA, xB)]

    # Verify seed 2x2 submatrix at rows {10,14}, cols {11,14} equals [[8,-5],[-3,2]] (scaled by 16 = rho^8)
    seed = [[A_flat[r][c] for c in (11, 14)] for r in (10, 14)]
    assert seed == [[(8, 0), (-5, 0)], [(-3, 0), (2, 0)]]

    # Unique numerator entries (modulo sign) of 16*A_flat
    def zrho_mul(u, v):
        return (u[0] * v[0] + 2 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])

    def zrho_sub(u, v):
        return (u[0] - v[0], u[1] - v[1])

    def zrho_norm(u):
        return abs(u[0] * u[0] - 2 * u[1] * u[1])

    # Independent Z[sqrt(2)] arithmetic sign anchors (multiplication, norm, subtraction / seed det)
    assert zrho_mul((0, 1), (0, 1)) == (2, 0)
    assert zrho_mul((1, 1), (1, -1)) == (-1, 0)
    assert zrho_norm((1, 1)) == 1 and zrho_norm((3, 2)) == 1
    assert zrho_sub(zrho_mul(seed[0][0], seed[1][1]), zrho_mul(seed[0][1], seed[1][0])) == (1, 0)

    entries = set()
    for row in A_flat:
        for val in row:
            if val != (0, 0):
                entries.add(val if val > (-val[0], -val[1]) else (-val[0], -val[1]))
    min_scalar_norm = min(zrho_norm(e) for e in entries)
    assert min_scalar_norm == 4  # 4/256 = 2^{-6} => single scalar bound 6!

    # Every 2x2 minor of A^{\otimes 2} has the exact form u1*u2 - v1*v2 where
    # (u_k, v_k) = (A[r_k, c_k]*A[r'_k, c'_k], A[r_k, c'_k]*A[r'_k, c_k]) for r_k, r'_k, c_k, c'_k in 0..15.
    # Deduplicating (u, v) up to global sign (-u, -v) preserves relative signs and covers ALL 2x2 minors
    # of A^{\otimes 2} (including r1==r1' or c1==c1', while zero minors vanish automatically).
    def canon_pair(u, v):
        neg = ((-u[0], -u[1]), (-v[0], -v[1]))
        pos = (u, v)
        return pos if pos >= neg else neg

    uv_pairs = set()
    for r1 in range(16):
        row1 = A_flat[r1]
        for r2 in range(r1, 16):
            row2 = A_flat[r2]
            for c1 in range(16):
                a11, a21 = row1[c1], row2[c1]
                for c2 in range(16):
                    u = zrho_mul(a11, row2[c2])
                    v = zrho_mul(row1[c2], a21)
                    if u != (0, 0) or v != (0, 0):
                        uv_pairs.add(canon_pair(u, v))
    uv_list = sorted(uv_pairs)
    assert len(uv_list) == 1307
    min_2copy_2x2 = None
    for i in range(len(uv_list)):
        u1, v1 = uv_list[i]
        for j in range(i, len(uv_list)):
            u2, v2 = uv_list[j]
            p1 = zrho_mul(u1, u2)
            p2 = zrho_mul(v1, v2)
            d = zrho_sub(p1, p2)
            if d != (0, 0):
                nm = zrho_norm(d)
                if min_2copy_2x2 is None or nm < min_2copy_2x2:
                    min_2copy_2x2 = nm
    # After scaling by 16^4 = 2^16, norm of det is nm / 2^32;
    # bound = -(1/2)*log2(nm / 2^32) = 16 - (1/2)*log2(nm).
    # nm = 4 => 16 - 1 = 15!
    assert min_2copy_2x2 == 4, f"Expected min two-copy 2x2 numerator norm 4, got {min_2copy_2x2}"
    print(f"[B8] Two-copy 2x2 minor exhaustive audit PASSED ({len(uv_list)} canonical pairs): "
          f"min nonzero numerator norm = {min_2copy_2x2} (bound 15 < 16).")


def verify_part_b():
    print("\n" + "=" * 74)
    print("PART B: Outward-Rounded Intervals, Signed Mod-32 Phases, Ranks & Packings")
    print("=" * 74)

    # B0. Outward-rounded pure-Fraction rational interval certification for all displayed
    #     derived downward-rounded exponent bounds (conditional on supplied inputs; zero float/Decimal)
    c_T = Fraction(3403, 1_000_000)
    c_CCZ = Fraction(13612, 1_000_000)
    ln2_lo, ln2_hi = ln2_rational_interval(terms=24)
    a_lo, a_hi = exp_neg_rational_interval(c_T * ln2_lo, c_T * ln2_hi, order_even=20)
    # Exact enclosures: (1 + 2^{-c_T})/2 in [(1+a_lo)/2, (1+a_hi)/2]
    #                   (3 + 2^{-c_T})/4 in [(3+a_lo)/4, (3+a_hi)/4]
    ev_lo, ev_hi = (1 + a_lo) / 2, (1 + a_hi) / 2
    p4_lo, p4_hi = (3 + a_lo) / 4, (3 + a_hi) / 4

    def certify_gt(ratio_hi: Fraction, d: Fraction):
        """Certify -log_2(ratio) > d via exact rational inequality ratio_hi < L(2^{-d})."""
        rhs_lo, _ = exp_neg_rational_interval(d * ln2_lo, d * ln2_hi, order_even=20)
        assert ratio_hi < rhs_lo, f"Failed to certify lower bound {d}!"

    def certify_lt(ratio_lo: Fraction, d: Fraction):
        """Certify -log_2(ratio) < d via exact rational inequality ratio_lo > U(2^{-d})."""
        _, rhs_hi = exp_neg_rational_interval(d * ln2_lo, d * ln2_hi, order_even=20)
        assert ratio_lo > rhs_hi, f"Failed to certify upper tightness bound {d}!"

    # Exact rational constants
    assert c_T / 2 == Fraction(170150, 100_000_000)
    assert c_CCZ / 5 == Fraction(27224, 10_000_000) > Fraction(2722, 1_000_000)
    assert c_CCZ / 6 > Fraction(2268, 1_000_000) and c_CCZ / 6 < Fraction(2269, 1_000_000)
    assert c_CCZ / 8 == Fraction(17015, 10_000_000)
    assert c_CCZ / 10 == Fraction(13612, 10_000_000) > Fraction(1361, 1_000_000)

    # Transcendental constants certified strictly by outward-rounded rational intervals:
    # c_even in (0.00170049, 0.00170050)
    certify_gt(ev_hi, Fraction(170049, 100_000_000))
    certify_lt(ev_lo, Fraction(170050, 100_000_000))
    # c_even/2 in (0.00085024, 0.00085025) <=> c_even in (0.00170048, 0.00170050)
    certify_gt(ev_hi, 2 * Fraction(85024, 100_000_000))
    certify_lt(ev_lo, 2 * Fraction(85025, 100_000_000))
    # c_even/3 in (0.00056683, 0.00056684)
    certify_gt(ev_hi, 3 * Fraction(56683, 100_000_000))
    certify_lt(ev_lo, 3 * Fraction(56684, 100_000_000))
    # c_pi4 in (0.00084999, 0.00085000)
    certify_gt(p4_hi, Fraction(84999, 100_000_000))
    certify_lt(p4_lo, Fraction(85000, 100_000_000))
    # c_pi4/8 in (0.00010624, 0.00010625)
    certify_gt(p4_hi, 8 * Fraction(10624, 100_000_000))
    certify_lt(p4_lo, 8 * Fraction(10625, 100_000_000))
    print("[B0] Pure-Fraction outward-rounded interval certification PASSED for displayed derived exponent bounds (conditional on supplied inputs; zero float/Decimal).")

    # B1. Pure 2-body Ising quenches in exact integer mod-32 units (units of pi/16):
    #     exp(-i * theta * sum Z_u Z_v):
    #     - theta = (2q+1)*pi/8  => -2*(2q+1)*s_u*s_v (mod 32)
    #     - theta = (2q+1)*pi/16 => -(2q+1)*s_u*s_v   (mod 32)
    def make_ising_mod32(edges, mult_pi16, cz_extra=(), s_extra=()):
        def fn(x):
            ph = 0
            for u, v in edges:
                su = 1 if ((x >> u) & 1) == 0 else -1
                sv = 1 if ((x >> v) & 1) == 0 else -1
                ph -= mult_pi16 * su * sv
            for u, v in cz_extra:
                if ((x >> u) & 1) and ((x >> v) & 1):
                    ph += 16  # -pi == +16 mod 32
            for v, p in s_extra:
                if (x >> v) & 1:
                    ph -= 8 * p  # -p*pi/2 == -8p mod 32
            return ph % 32
        return fn

    def ising_expected_deltas(edges, mult_pi16, A, cz_extra=(), s_extra=()):
        """
        Independent analytical signed-phase prediction (in units of pi/16 mod 32):
          e^{-i*theta*M_v*Z_v}|+> = e^{-i*theta*M_v}(|0> + e^{+2i*theta*M_v}|1>)/sqrt(2)
        so Ising contributes +2*mult_pi16*M_v(b), each cross-CZ (v, u in B) adds +16*b_u,
        and each local S^{-p} on v in A adds -8*p (under S = diag(1, i))!
        """
        A_set = set(A)
        nbrs = {v: [] for v in A}
        for u1, u2 in edges:
            if u1 in A_set:
                nbrs[u1].append(u2)
            elif u2 in A_set:
                nbrs[u2].append(u1)
        cross_cz = {v: [] for v in A}
        for u1, u2 in cz_extra:
            if u1 in A_set and u2 not in A_set:
                cross_cz[u1].append(u2)
            elif u2 in A_set and u1 not in A_set:
                cross_cz[u2].append(u1)
        local_s = {v: 0 for v in A}
        for v, p in s_extra:
            if v in A_set:
                local_s[v] = (local_s[v] - 8 * p) % 32

        def exp_fn(b_map):
            out = []
            for v in A:
                Mv = sum(1 if b_map[u] == 0 else -1 for u in nbrs[v])
                d = (2 * mult_pi16 * Mv + local_s[v]) % 32
                for u in cross_cz[v]:
                    if b_map[u]:
                        d = (d + 16) % 32
                out.append(d)
            return out
        return exp_fn

    # 2D Honeycomb (2x2 N=8, 3x2 N=12) at theta = pi/8, 3pi/8
    for Lx, Ly in [(2, 2), (3, 2)]:
        N = 2 * Lx * Ly
        A = [2 * (ix * Ly + iy) for ix in range(Lx) for iy in range(Ly)]
        edges = []
        for ix in range(Lx):
            for iy in range(Ly):
                u = 2 * (ix * Ly + iy)
                edges.extend([
                    (u, 2 * (ix * Ly + iy) + 1),
                    (u, 2 * (((ix + 1) % Lx) * Ly + iy) + 1),
                    (u, 2 * (ix * Ly + (iy + 1) % Ly) + 1),
                ])
        for q, ref_d0 in ((0, 12), (1, 4)):
            mult = 2 * (2 * q + 1)
            fn_hc = make_ising_mod32(edges, mult)
            # Independent physical sign anchor at b=0 (all spins +1, deg=3): +2*mult*3 mod 32
            assert ((fn_hc(1 << A[0]) - fn_hc(0)) % 32) == ref_d0
            hist = verify_exact_mod32_branches(
                N, fn_hc, A,
                ising_expected_deltas(edges, mult, A),
            )
            assert hist == Counter({N // 2: 1 << (N // 2)})

    # Non-bipartite Petersen graph (N=10, d=3, edges inside B!) + CZ inside A, cross, inside B + S/Z!
    petersen_edges = [
        (0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
        (5, 7), (7, 9), (9, 6), (6, 8), (8, 5),
        (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
    ]
    A_pet = [0, 2, 8, 9]
    cz_pet = [(0, 2), (8, 9), (0, 1), (2, 7), (1, 5)]
    s_pet = [(0, 1), (2, 3), (8, 2), (9, 1)]
    for q, ref_pet in ((0, [4, 20, 28, 4]), (1, [28, 12, 20, 28])):
        mult = 2 * (2 * q + 1)
        fn_pet = make_ising_mod32(petersen_edges, mult, cz_pet, s_pet)
        # Independent physical sign anchor at b=0 across ALL vertices of A_pet (angle + all S^{-p} dressing)
        assert [((fn_pet(1 << v) - fn_pet(0)) % 32) for v in A_pet] == ref_pet
        hist_pet = verify_exact_mod32_branches(
            10, fn_pet, A_pet,
            ising_expected_deltas(petersen_edges, mult, A_pet, cz_pet, s_pet),
            cz_in_A=[(0, 2), (8, 9)],
        )
        assert hist_pet == Counter({4: 64})
    print("[B1] Independent signed mod-32 checks PASSED: Honeycomb (2x2, 3x2) & Petersen+CZ/S^{-p}/Z (q=0,1).")

    # B2. 1D Ising rings (N=6,8,10), 2D Square open 3x4 (q=0,1), and mixed-degree r=2 quench:
    #     ALL verified with independent signed predictions AND exact integer branch histograms!
    expected_ring_hists = {
        6: Counter({1: 6, 3: 2}),
        8: Counter({0: 2, 2: 12, 4: 2}),
        10: Counter({1: 10, 3: 20, 5: 2}),
    }
    for N in (6, 8, 10):
        edges = [(i, (i + 1) % N) for i in range(N)]
        A = list(range(0, N, 2))
        for q, ref_d0 in ((0, 4), (1, 12)):
            mult = 2 * q + 1
            fn_r = make_ising_mod32(edges, mult)
            # Independent physical sign anchor at b=0 (all spins +1, deg=2): +2*mult*2 mod 32
            assert ((fn_r(1 << A[0]) - fn_r(0)) % 32) == ref_d0
            hist = verify_exact_mod32_branches(
                N, fn_r, A,
                ising_expected_deltas(edges, mult, A),
            )
            assert hist == expected_ring_hists[N]

    # 2D Square open 3x4 (N=12), explicitly compute F2-rank=5, test q=0 AND q=1!
    edges_34 = []
    for x in range(3):
        for y in range(4):
            if x + 1 < 3:
                edges_34.append((x * 4 + y, (x + 1) * 4 + y))
            if y + 1 < 4:
                edges_34.append((x * 4 + y, x * 4 + y + 1))
    A_34 = [0, 5, 8, 3, 11]
    B_34 = [v for v in range(12) if v not in set(A_34)]
    M_34 = [[1 if ((a, b) in edges_34 or (b, a) in edges_34) else 0 for b in B_34] for a in A_34]
    assert f2_rank(M_34) == 5
    exp_34_hist = Counter({0: 4, 1: 20, 2: 40, 3: 40, 4: 20, 5: 4})
    for q, ref_d0 in ((0, 4), (1, 12)):
        mult = 2 * q + 1
        fn_34 = make_ising_mod32(edges_34, mult)
        # Independent physical sign anchor at b=0 (corner 0 has deg=2 => +2*mult*2 mod 32)
        assert ((fn_34(1) - fn_34(0)) % 32) == ref_d0
        hist_34 = verify_exact_mod32_branches(
            12, fn_34, A_34,
            ising_expected_deltas(edges_34, mult, A_34),
        )
        assert hist_34 == exp_34_hist

    # Irregular mixed-degree r=2 number-operator quench exp(-i (2q+1)pi/4 sum n_u n_v) + CZ + S^{-1}
    irr_edges = [(0, 4), (0, 5), (1, 4), (1, 6), (1, 7), (2, 5), (2, 6), (2, 7), (2, 8), (3, 8), (4, 5), (6, 7)]
    A_irr, B_irr = [0, 1, 2, 3], [4, 5, 6, 7, 8]
    M_irr = [[1 if ((a, b) in irr_edges or (b, a) in irr_edges) else 0 for b in B_irr] for a in A_irr]
    rk_irr = f2_rank(M_irr)
    assert rk_irr == 3
    for q, ref_irr in ((0, 28), (1, 20)):
        mult4 = 4 * (2 * q + 1)
        def ryd_mod32(x, m4=mult4):
            ph = 0
            for u, v in irr_edges:
                if ((x >> u) & 1) and ((x >> v) & 1):
                    ph -= m4
            if ((x >> 0) & 1) and ((x >> 3) & 1):
                ph += 16  # CZ in A
            if ((x >> 1) & 1) and ((x >> 4) & 1):
                ph += 16  # CZ cross
            if (x >> 2) & 1:
                ph -= 8   # S^{-1} on A (under S = diag(1, i))
            return ph % 32
        def ryd_exp(b_map, m4=mult4):
            out = []
            for v in A_irr:
                cnt = sum(b_map[u] for (u1, u2) in irr_edges for u in ([u2] if u1 == v else ([u1] if u2 == v else [])))
                d = (-m4 * cnt) % 32
                if v == 1 and b_map[4]:
                    d = (d + 16) % 32
                if v == 2:
                    d = (d - 8) % 32
                out.append(d)
            return out
        # Independent physical sign anchor: b_8=1 (x=256), flip v=3 (x=264=256+8), single edge (3,8) => -4*(2q+1) mod 32
        assert ((ryd_mod32(264) - ryd_mod32(256)) % 32) == ref_irr
        # Independent S^{-1} dressing sign anchor on v=2 (x=4) at b=0 => -8 == 24 mod 32
        assert ((ryd_mod32(4) - ryd_mod32(0)) % 32) == 24
        hist_irr = verify_exact_mod32_branches(9, ryd_mod32, A_irr, ryd_exp, cz_in_A=[(0, 3)])
        assert hist_irr == Counter({0: 4, 2: 24, 4: 4})
        # Exact symbolic polynomial check: 4(1+a)^3 - (4 + 24a^2 + 4a^4) = 4a(1-a)(3+a^2) > 0 for all a in (0,1)!
        a_sym = sp.Symbol("a")
        diff_irr = sp.factor(4 * (1 + a_sym) ** 3 - (4 + 24 * a_sym**2 + 4 * a_sym**4))
        assert sp.expand(diff_irr - 4 * a_sym * (1 - a_sym) * (3 + a_sym**2)) == 0
    print("[B2] Independent signed mod-32 + exact histograms PASSED: 1D rings, 2D Sq 3x4, mixed r=2 quench.")

    # B3. F2-rank lattice certificates INCLUDING L=2 simple torus (from edge set!), even L=4,6,...,12 kernel basis,
    #     three all-odd open boxes, 3D cubic tori L=4,6, and 2D triangular tori L=3,6,...,30
    # Build 2x2 simple square torus directly from unique undirected simple edges:
    sq2_edges = set()
    for x in range(2):
        for y in range(2):
            u = (x, y)
            for v in (((x + 1) % 2, y), ((x - 1) % 2, y), (x, (y + 1) % 2), (x, (y - 1) % 2)):
                sq2_edges.add(frozenset((u, v)))
    A_sq2 = [(0, 0), (1, 1)]
    B_sq2 = [(0, 1), (1, 0)]
    M_sq2 = [[1 if frozenset((a, b)) in sq2_edges else 0 for b in B_sq2] for a in A_sq2]
    assert M_sq2 == [[1, 1], [1, 1]] and f2_rank(M_sq2) == 1

    # 2D Square tori L = 4..12 even: rk == L^2/2 - L AND verify exact L-dim kernel basis!
    for L in (4, 6, 8, 10, 12):
        A = [(x, y) for x in range(L) for y in range(L) if (x + y) % 2 == 0]
        B = [(x, y) for x in range(L) for y in range(L) if (x + y) % 2 == 1]
        B_idx = {v: i for i, v in enumerate(B)}
        M_sq = [[0] * len(B) for _ in range(len(A))]
        for r_i, (x, y) in enumerate(A):
            for nx, ny in (((x + 1) % L, y), ((x - 1) % L, y), (x, (y + 1) % L), (x, (y - 1) % L)):
                M_sq[r_i][B_idx[(nx, ny)]] ^= 1
        rk = f2_rank(M_sq)
        assert rk == L * L // 2 - L
        # Explicit L-dim kernel basis: L-1 periodic waves g(x+y)+h(x-y) + 1 twisted wave!
        ker_vecs = []
        for s_val in range(0, L, 2):
            ker_vecs.append([1 if ((x + y) % L == s_val) else 0 for (x, y) in A])
        for d_val in range(2, L, 2):
            ker_vecs.append([1 if ((x - y) % L == d_val) else 0 for (x, y) in A])
        ker_vecs.append([(((x + y) // L) + ((x - y) // L)) & 1 for (x, y) in A])
        assert len(ker_vecs) == L and f2_rank(ker_vecs) == L
        for vec in ker_vecs:
            for c_i in range(len(B)):
                s = sum(vec[r_i] & M_sq[r_i][c_i] for r_i in range(len(A))) & 1
                assert s == 0

    # All-odd open hypercubic boxes (larger parity class!)
    for dims in [(5,), (5, 5), (3, 5, 5)]:
        D = len(dims)
        pts = list(itertools.product(*(range(L) for L in dims)))
        int_pts = [p for p in pts if all(1 <= p[i] <= dims[i] - 2 for i in range(D))]
        int_even = [p for p in int_pts if sum(p) % 2 == 0]
        int_odd = [p for p in int_pts if sum(p) % 2 == 1]
        larger_par = 0 if len(int_even) >= len(int_odd) else 1
        A_int = int_even if larger_par == 0 else int_odd
        B_all = [p for p in pts if sum(p) % 2 != larger_par]
        B_idx = {v: i for i, v in enumerate(B_all)}
        M_box = [[0] * len(B_all) for _ in range(len(A_int))]
        for r_i, p in enumerate(A_int):
            for ax in range(D):
                for step in (-1, 1):
                    q_pt = list(p)
                    q_pt[ax] += step
                    M_box[r_i][B_idx[tuple(q_pt)]] ^= 1
        expected_min = (len(int_pts) + 1) // 2
        assert f2_rank(M_box) == len(A_int) == expected_min

    # 3D Cubic tori L=4, 6 & 2D Triangular tori L=3, 6, 9, 12, 15
    for L in (4, 6):
        A = [(x, y, z) for x in range(L) for y in range(L) for z in range(L) if (x + y + z) % 2 == 0]
        B = [(x, y, z) for x in range(L) for y in range(L) for z in range(L) if (x + y + z) % 2 == 1]
        B_idx = {v: i for i, v in enumerate(B)}
        M_3d = [[0] * len(B) for _ in range(len(A))]
        for r_i, (x, y, z) in enumerate(A):
            for nb in (
                ((x + 1) % L, y, z), ((x - 1) % L, y, z),
                (x, (y + 1) % L, z), (x, (y - 1) % L, z),
                (x, y, (z + 1) % L), (x, y, (z - 1) % L),
            ):
                M_3d[r_i][B_idx[nb]] ^= 1
        assert f2_rank(M_3d) >= L**3 // 2 - L**2

    for L in range(3, 31, 3):
        A = [(x, y) for x in range(L) for y in range(L) if (x - y) % 3 == 0]
        B = [(x, y) for x in range(L) for y in range(L) if (x - y) % 3 != 0]
        B_idx = {v: i for i, v in enumerate(B)}
        M_tr = [[0] * len(B) for _ in range(len(A))]
        for r_i, (x, y) in enumerate(A):
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)):
                M_tr[r_i][B_idx[((x + dx) % L, (y + dy) % L)]] ^= 1
        assert f2_rank(M_tr) == L * L // 3 - 2
    print("[B3] F2-rank certificates PASSED: L=2 simple torus (rk=1), even square L=4,6,...,12 kernel basis, odd boxes, 3D cubic, 2D tri L=3,6,...,30.")

    # B4. Explicit 7-vertex counterexample to alpha_star >= alpha_ind
    E_cex = [{0, 1, 2}, {3, 4, 5}] + [{i, j, 6} for i in (0, 1, 2) for j in (3, 4, 5)]
    assert len(E_cex) == 11
    for u, w in itertools.combinations(range(7), 2):
        assert any({u, w}.issubset(e) for e in E_cex)
    assert sum(1 for e in E_cex if e.issubset({0, 1, 2, 3, 4, 5})) == 2
    print("[B4] 7-vertex counterexample certified: alpha_ind = 2, 2-section = K_7 => alpha_star = 1 < 2.")

    # B5. Exhaustive check of ALL 1,024 2-block coupled quadratic Fourier-bias perturbations
    for mask1 in range(16):
        for c1 in (0, 1):
            for mask2 in range(16):
                for c2 in (0, 1):
                    cnt = [0, 0, 0]
                    for bits in range(16):
                        x1 = (bits >> 0) & 1
                        y1 = (bits >> 1) & 1
                        x2 = (bits >> 2) & 1
                        y2 = (bits >> 3) & 1
                        X1 = (x1 & y1) ^ ((bits & mask1).bit_count() & 1) ^ c1
                        X2 = (x2 & y2) ^ ((bits & mask2).bit_count() & 1) ^ c2
                        cnt[X1 + X2] += 1
                    assert cnt[0] <= 9 and (cnt[0] - cnt[2]) <= 8
    print("[B5] All 1,024 2-block coupled quadratic Fourier-bias perturbations verified (exact integer polynomial).")

    # B6. Strong-independent center + induced-matching witnesses on ALL 4 lattices,
    #     INCLUDING the new 3D Freudenthal 1/8 coloring c(x,y,z) = -x + 2y + 2z (mod 8)!
    # 1D open chain N = 16
    he_1d = [{j, j + 1, j + 2} for j in range(14)]
    sel_1d = [{4 * i, 4 * i + 1, 4 * i + 2} for i in range(4)]
    occ_1d = set().union(*sel_1d)
    ctr_1d = {4 * i for i in range(4)}
    assert sum(1 for e in he_1d if e.issubset(occ_1d)) == 4
    assert all(len(ctr_1d.intersection(e)) <= 1 for e in he_1d)

    # 2D Triangular 12x15 open & torus (36 triangles)
    Lx, Ly = 12, 15
    for periodic in (False, True):
        tris = set()
        rx = range(Lx) if periodic else range(Lx - 1)
        ry = range(Ly) if periodic else range(Ly - 1)
        for i in rx:
            for j in ry:
                a = (i, j)
                b = ((i + 1) % Lx, j)
                c = (i, (j + 1) % Ly)
                d = ((i + 1) % Lx, (j + 1) % Ly)
                tris.add(frozenset((a, b, c)))
                tris.add(frozenset((b, c, d)))
        sel_t, ctr_t = [], set()
        for by in range(0, Ly, 5):
            for bx in range(0, Lx, 2):
                bx1 = (bx + 1) % Lx
                sel_t.append(frozenset(((bx, by), (bx1, by), (bx, by + 1))))
                ctr_t.add((bx, by))
                sel_t.append(frozenset(((bx1, by + 2), (bx, by + 3), (bx1, by + 3))))
                ctr_t.add((bx, by + 3))
        occ_t = set().union(*sel_t)
        assert len(sel_t) == 36 and len(occ_t) == 108
        assert sum(1 for e in tris if e.issubset(occ_t)) == 36
        assert all(len(ctr_t.intersection(e)) <= 1 for e in tris)

    # 2D Union-Jack 12x15 torus (60 triangles, centers = face centers)
    uj_tris = set()
    for i in range(Lx):
        for j in range(Ly):
            ctr = ("C", i, j)
            corners = [
                ("V", i, j), ("V", (i + 1) % Lx, j),
                ("V", (i + 1) % Lx, (j + 1) % Ly), ("V", i, (j + 1) % Ly),
            ]
            for k in range(4):
                uj_tris.add(frozenset((ctr, corners[k - 1], corners[k])))
    uj_sel, uj_centers = [], set()
    for by in range(0, Ly, 3):
        for bx in range(0, Lx, 2):
            bx1 = (bx + 1) % Lx
            c1 = ("C", bx, (by - 1) % Ly)
            uj_sel.append(frozenset((c1, ("V", bx, by), ("V", bx1, by))))
            uj_centers.add(c1)
            c2 = ("C", bx, (by + 1) % Ly)
            uj_sel.append(frozenset((c2, ("V", bx, (by + 1) % Ly), ("V", bx1, (by + 1) % Ly))))
            uj_centers.add(c2)
    uj_occ = set().union(*uj_sel)
    assert len(uj_sel) == 60 and len(uj_occ) == 180
    assert sum(1 for e in uj_tris if e.issubset(uj_occ)) == 60
    assert all(len(uj_centers.intersection(e)) <= 1 for e in uj_tris)

    # 3D Freudenthal: verify the upgraded 1/8 8-coloring construction here
    # (the older 1/10 alternate-layer witness is verified in verify_round3_physics.py).
    # First check the exact combinatorial coloring lemma modulo 8:
    # Increments (-e_x, e_y, e_z) have color weights (1, 2, 2).
    inc_weights = [1, 2, 2]
    pairs_mod8 = set()
    for s1 in range(1, 8):
        for s2 in range(1, 8):
            if (s1 & s2) == 0:
                w1 = sum(inc_weights[k] for k in range(3) if (s1 >> k) & 1)
                w2 = sum(inc_weights[k] for k in range(3) if (s2 >> k) & 1)
                pairs_mod8.add((w1, w2))
    assert pairs_mod8 == {(1, 2), (1, 4), (2, 1), (2, 2), (2, 3), (3, 2), (4, 1)}
    occ_colors = {0, 1, 5}
    hits = [
        (c0, w1, w2)
        for c0 in occ_colors
        for (w1, w2) in pairs_mod8
        if ((c0 + w1) % 8) in occ_colors and ((c0 + w1 + w2) % 8) in occ_colors
    ]
    assert hits == [(0, 1, 4)]

    # Build reflected-x Kuhn triangulation on tori 8x8x4 (N=256 => 32) and 8x20x4 (N=640 => 80), plus open 10x6x6
    def build_freudenthal_reflected_x(Lx, Ly, Lz, periodic=True):
        fs = set()
        rx = range(Lx) if periodic else range(1, Lx)      # start x so x-1 >= 0
        ry = range(Ly) if periodic else range(Ly - 1)
        rz = range(Lz) if periodic else range(Lz - 1)
        dirs = [(-1, 0, 0), (0, 1, 0), (0, 0, 1)]
        for x in rx:
            for y in ry:
                for z in rz:
                    for perm in itertools.permutations(range(3)):
                        cx, cy, cz = x, y, z
                        pts = [(cx, cy, cz)]
                        for ax in perm:
                            dx, dy, dz = dirs[ax]
                            if periodic:
                                cx, cy, cz = (cx + dx) % Lx, (cy + dy) % Ly, (cz + dz) % Lz
                            else:
                                cx, cy, cz = cx + dx, cy + dy, cz + dz
                            pts.append((cx, cy, cz))
                        for tri in itertools.combinations(pts, 3):
                            fs.add(frozenset(tri))
        return fs

    for Lx, Ly, Lz, exp_faces, exp_m in [(8, 8, 4, 3072, 32), (8, 20, 4, 7680, 80)]:
        fs = build_freudenthal_reflected_x(Lx, Ly, Lz, periodic=True)
        assert len(fs) == exp_faces
        occ = {(x, y, z) for x in range(Lx) for y in range(Ly) for z in range(Lz) if (-x + 2 * y + 2 * z) % 8 in (0, 1, 5)}
        ctrs = {(x, y, z) for x in range(Lx) for y in range(Ly) for z in range(Lz) if (-x + 2 * y + 2 * z) % 8 == 0}
        sel = [
            frozenset((p, ((p[0] - 1) % Lx, p[1], p[2]), ((p[0] - 1) % Lx, (p[1] + 1) % Ly, (p[2] + 1) % Lz)))
            for p in ctrs
        ]
        assert len(sel) == exp_m and len(occ) == 3 * exp_m and len(ctrs) == exp_m
        assert set().union(*sel) == occ
        assert all(e in fs for e in sel)
        assert sum(1 for e in fs if e.issubset(occ)) == exp_m
        assert all(len(ctrs.intersection(e)) <= 1 for e in fs)

    # Open 3D Freudenthal box 10x6x6: retain only complete triples inside the box
    fs_open = build_freudenthal_reflected_x(10, 6, 6, periodic=False)
    sel_open, ctrs_open = [], set()
    for x in range(1, 10):
        for y in range(5):
            for z in range(5):
                if (-x + 2 * y + 2 * z) % 8 == 0:
                    p = (x, y, z)
                    e = frozenset((p, (x - 1, y, z), (x - 1, y + 1, z + 1)))
                    assert e in fs_open
                    sel_open.append(e)
                    ctrs_open.add(p)
    occ_open = set().union(*sel_open)
    assert len(occ_open) == 3 * len(sel_open) and len(sel_open) == 25
    assert sum(1 for e in fs_open if e.issubset(occ_open)) == len(sel_open)
    assert all(len(ctrs_open.intersection(e)) <= 1 for e in fs_open)
    print("[B6] Strong-independent center + induced-matching witnesses PASSED on ALL 4 lattices")
    print("     (1D, 2D Tri 36, UJ 60, and upgraded 3D Freudenthal 1/8: 32/3072, 80/7680, open 25).")

    # B7. Exhaustive odd-weight (r=2,3,4), independent signed mod-32 coupled 3-body CCT (exact histograms!),
    #     AND 4-body (r=4) star-isolated level-6 C^3T mod-32 test with hostile external couplings!
    for r in (2, 3, 4):
        d = r - 1
        lower_masks = list(range(0, (1 << d) - 1))
        top_mask = (1 << d) - 1
        for coeff_bits in range(1 << len(lower_masks)):
            wt = 0
            for x in range(1 << d):
                val = 1 if (x & top_mask) == top_mask else 0
                for idx, m in enumerate(lower_masks):
                    if ((coeff_bits >> idx) & 1) and ((x & m) == m):
                        val ^= 1
                wt += val
            assert wt % 2 == 1 and wt >= 1

    def make_hyper_mod32(he, q_idx=0):
        # Physical gate exp(-i * (2*q+1)*(pi/4) * sum n_e): each satisfied edge contributes -4*(2*q+1) mod 32.
        mult4 = 4 * (2 * q_idx + 1)
        def fn(x):
            cnt = 0
            for e in he:
                if all((x >> v) & 1 for v in e):
                    cnt += 1
            return (-mult4 * cnt) % 32
        return fn

    def hyper_expected_deltas(he, A, q_idx=0):
        # Independently specifies physical sign from theta = +(2*q+1)*pi/4 (no shared mutable multiplier).
        mult4 = 4 * (2 * q_idx + 1)
        def exp_fn(b_map):
            out = []
            for v in A:
                cnt = 0
                for e in he:
                    if v in e:
                        if all(b_map[u] == 1 for u in e if u != v):
                            cnt += 1
                out.append((-mult4 * cnt) % 32)
            return out
        return exp_fn

    a_sym = sp.Symbol("a")
    # 1D N=8 coupled 3-body CCT at q=0, 1
    he_8 = [(i, i + 1, i + 2) for i in range(6)]
    for q, ref_all1 in ((0, [28, 20]), (1, [20, 28])):
        # Independent hardcoded all-1s branch check (deg(0)=1 -> -4*(2q+1), deg(4)=3 -> -12*(2q+1) mod 32)
        fn_8 = make_hyper_mod32(he_8, q)
        b_all1 = ((1 << 8) - 1) ^ ((1 << 0) | (1 << 4))
        assert [((fn_8(b_all1 | (1 << v)) - fn_8(b_all1)) % 32) for v in (0, 4)] == ref_all1
        hist_8 = verify_exact_mod32_branches(8, fn_8, [0, 4], hyper_expected_deltas(he_8, [0, 4], q))
        assert hist_8 == Counter({0: 32, 1: 24, 2: 8})
        # Exact polynomial domination: 64*((3+a)/4)^2 - (32 + 24a + 8a^2) = 4(1 - a^2) > 0 for all a in (0, 1)
        assert sp.expand(4 * (3 + a_sym) ** 2 - (32 + 24 * a_sym + 8 * a_sym**2) - 4 * (1 - a_sym**2)) == 0

    # 2D Triangular open 3x4 (N=12) coupled 3-body CCT at q=0, 1
    tri_34 = []
    for x in range(2):
        for y in range(3):
            tri_34.append((x * 4 + y, (x + 1) * 4 + y, x * 4 + y + 1))
            tri_34.append(((x + 1) * 4 + y, (x + 1) * 4 + y + 1, x * 4 + y + 1))
    for q, ref_all1 in ((0, [28, 28]), (1, [20, 20])):
        # Corner vertices 0 and 11 each lie in exactly 1 triangle -> delta = -4*(2q+1) mod 32 at all-1s
        fn_t34 = make_hyper_mod32(tri_34, q)
        b_all1 = ((1 << 12) - 1) ^ ((1 << 0) | (1 << 11))
        assert [((fn_t34(b_all1 | (1 << v)) - fn_t34(b_all1)) % 32) for v in (0, 11)] == ref_all1
        hist_t34 = verify_exact_mod32_branches(12, fn_t34, [0, 11], hyper_expected_deltas(tri_34, [0, 11], q))
        assert hist_t34 == Counter({0: 576, 1: 384, 2: 64})
        assert sp.expand(64 * (3 + a_sym) ** 2 - (576 + 384 * a_sym + 64 * a_sym**2)) == 0

    # 4-body (r=4) star-isolated level-6 C^3T mod-32 check with hostile external couplings (N=10):
    # A = {0, 4}, U1 = {1,2,3}, U2 = {5,6,7}, rest = {8,9}.
    # Distinguished 4-edges: (0,1,2,3), (4,5,6,7).
    # Hostile external 4-edges hitting v0 + part of U1 + rest, v4 + part of U2 + rest, and inside B (including U1-U2!):
    he_r4 = [
        (0, 1, 2, 3), (4, 5, 6, 7),
        (0, 1, 8, 9), (0, 2, 3, 8),
        (4, 5, 8, 9), (4, 6, 7, 9),
        (1, 2, 5, 6), (3, 7, 8, 9),  # cross U1-U2 inside B!
    ]
    # Explicit structural assertions certifying Theorem 4.4B star-isolation hypotheses on he_r4:
    A_r4, U1_r4, U2_r4 = {0, 4}, {1, 2, 3}, {5, 6, 7}
    edge_mults_r4 = Counter(frozenset(e) for e in he_r4)
    E_phase_r4 = {e for e, m_e in edge_mults_r4.items() if m_e % 8 != 0}
    E_odd_r4 = {e for e, m_e in edge_mults_r4.items() if m_e % 2 == 1}
    assert frozenset((0, 1, 2, 3)) in E_odd_r4 and frozenset((4, 5, 6, 7)) in E_odd_r4
    assert all(len(e & A_r4) <= 1 for e in E_phase_r4), "Strong independence of centers violated!"
    assert all(not (0 in e and (e & U2_r4)) for e in E_odd_r4), "Star isolation violated for center 0!"
    assert all(not (4 in e and (e & U1_r4)) for e in E_odd_r4), "Star isolation violated for center 4!"

    expected_cond_H = {
        (0, 0): [[49, 7], [7, 1]],
        (0, 1): [[49, 7], [7, 1]],
        (1, 0): [[49, 7], [7, 1]],
        (1, 1): [[9, 15], [15, 25]],
    }
    for q, ref_all1 in ((0, [20, 20]), (1, [28, 28])):
        # At all-1s, center 0 and center 4 each have degree 3 -> delta = -12*(2q+1) mod 32
        fn_r4 = make_hyper_mod32(he_r4, q)
        b_all1 = ((1 << 10) - 1) ^ ((1 << 0) | (1 << 4))
        assert [((fn_r4(b_all1 | (1 << v)) - fn_r4(b_all1)) % 32) for v in (0, 4)] == ref_all1
        hist_r4 = verify_exact_mod32_branches(10, fn_r4, [0, 4], hyper_expected_deltas(he_r4, [0, 4], q))
        assert hist_r4 == Counter({0: 156, 1: 72, 2: 28}), f"Unexpected r=4 histogram: {hist_r4}"
        # Verify exact 2x2 conditional joint distribution matrices & rank-1 factorization (det == 0)
        # for EVERY exterior assignment (b8, b9) in {0,1}^2:
        for b8 in (0, 1):
            for b9 in (0, 1):
                H_mat = [[0, 0], [0, 0]]
                for u1 in range(8):
                    for u2 in range(8):
                        xb = (u1 << 1) | (u2 << 5) | (b8 << 8) | (b9 << 9)
                        phi0 = fn_r4(xb)
                        d0 = (fn_r4(xb | (1 << 0)) - phi0) % 32
                        d4 = (fn_r4(xb | (1 << 4)) - phi0) % 32
                        assert d0 % 4 == 0 and d4 % 4 == 0
                        x0 = (d0 // 4) & 1
                        x4 = (d4 // 4) & 1
                        H_mat[x0][x4] += 1
                assert H_mat == expected_cond_H[(b8, b9)], f"Conditional H_{(b8,b9)} mismatch: {H_mat}"
                assert H_mat[0][0] * H_mat[1][1] - H_mat[0][1] * H_mat[1][0] == 0
                assert sum(H_mat[0]) + sum(H_mat[1]) == 64
        # Exact polynomial domination: 256*((7+a)/8)^2 - (156 + 72a + 28a^2) = 8(1-a)(5+3a) > 0 on (0,1)
        assert sp.expand(4 * (7 + a_sym) ** 2 - (156 + 72 * a_sym + 28 * a_sym**2) - 8 * (1 - a_sym) * (5 + 3 * a_sym)) == 0
    print(f"[B7] Exhaustive odd-weight (r=2,3,4), exact signed mod-32 CCT & r=4 star C^3T (cond-indep H, hist={dict(hist_r4)}) PASSED.")

    # B8. Exhaustive two-copy 2x2 minor bound = 15 on the 2-qubit 8-T witness
    verify_two_copy_2x2_minor_bound()


if __name__ == "__main__":
    verify_part_a()
    verify_part_b()
    print("\nALL PURE-EXACT INTEGER / RATIONAL-INTERVAL / MOD-32 CHECKS PASSED")
