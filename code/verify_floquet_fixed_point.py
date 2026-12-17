#!/usr/bin/env python3
r"""
Exact integer-arithmetic verification of the 2-Adic Floquet Ballistic Growth
& Universal Rank-1 Fixed Point Theorem for single-block V_r^{block} = C^{r-1}Z * H^{\otimes r} (r=3, 4),
plus explicit symmetric ring-coupled (m=2, 3, 4) cycle-exchange stress tests for the
§2.3 (Theorem 2.4) Lagrangian degree lemma.
"""

from pathlib import Path
import numpy as np
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import jiuling_audit_xingche_thm as A


def build_diag_ptm_int(n, diag_signs, scale_pow2):
    N = 1 << n
    R = np.zeros((N * N, N * N), dtype=np.int64)
    xs = np.arange(N, dtype=np.int64)
    factor_div = 1 << (n - scale_pow2)
    for a in range(N):
        f = diag_signs * diag_signs[xs ^ a]
        hat = f.copy()
        for bit in range(n):
            step = 1 << bit
            hat = hat.reshape(-1, 2, step)
            u = hat[:, 0, :].copy()
            v = hat[:, 1, :].copy()
            hat[:, 0, :] = u + v
            hat[:, 1, :] = u - v
            hat = hat.reshape(-1)
        for b in range(N):
            ab = (a & b).bit_count()
            col = (a << n) | b
            for bp in range(N):
                val = int(hat[b ^ bp])
                if val == 0:
                    continue
                abp = (a & bp).bit_count()
                assert (ab - abp) % 2 == 0
                phase = -1 if (((ab - abp) // 2) % 2 != 0) else 1
                assert val % factor_div == 0
                R[(a << n) | bp, col] = phase * (val // factor_div)
    return R


def build_Hn_ptm(n):
    N = 1 << n
    R = np.zeros((N * N, N * N), dtype=np.int64)
    for a in range(N):
        for b in range(N):
            sign = -1 if ((a & b).bit_count() % 2) else 1
            R[(b << n) | a, (a << n) | b] = sign
    return R


def verify_kicked_r_body_floquet(r, T_max=6):
    N = 1 << r
    signs = np.ones(N, dtype=np.int64)
    signs[N - 1] = -1  # C^{r-1}Z
    scale = r - 2  # denom = 2^{r-2}
    R_cz = build_diag_ptm_int(r, signs, scale_pow2=scale)
    R_H = build_Hn_ptm(r)
    Step = (R_cz @ R_H).astype(object)
    M_pow = np.eye(N * N, dtype=object)

    # Exact predicted fixed point at T >= 3:
    # f(a', b'; a, b) = F^(r)(a', b') * F^(r)(b, a)
    F_out = np.zeros(N * N, dtype=np.uint8)
    F_in = np.zeros(N * N, dtype=np.uint8)
    for a in range(N):
        for b in range(N):
            if a != 0 and ((a & b).bit_count() % 2 == 0):
                F_out[(a << r) | b] = 1
            if b != 0 and ((a & b).bit_count() % 2 == 0):
                F_in[(a << r) | b] = 1
    expected_fp = np.outer(F_out, F_in) & 1

    print(f"=== Single-block kicked {r}-body Floquet V_{r}^block = C^{r-1}Z * H^{r} (exact integer PTM) ===")
    for T in range(1, T_max + 1):
        M_pow = M_pow @ Step
        flat = [int(x) for x in M_pow.flatten() if int(x) != 0]
        min_v2 = min((abs(x) & -abs(x)).bit_length() - 1 for x in flat)
        denom_pow2 = T * scale - min_v2
        sde = 2 * denom_pow2
        assert sde == 2 * (r - 2) * T, f"Expected sde={2*(r-2)*T}, got {sde}"
        div = 1 << min_v2
        top = np.array([[(int(M_pow[i, j]) // div) & 1 for j in range(N * N)] for i in range(N * N)], dtype=np.uint8)
        rk = A.gf2_rank(top)
        nz = int(np.sum(top))
        fp_match = np.array_equal(top, expected_fp)
        if T >= 3:
            assert rk == 1 and fp_match, f"Fixed point mismatch at r={r}, T={T}!"
        print(f"  T={T}: sde={sde:2d} (== 2({r}-2)T), top_nz={nz:5d}, GF2_rank={rk:2d}, exact_FP={fp_match}")


def verify_explicit_directed_cycle_swaps():
    print("\n=== Explicit Cycle-Exchange Stress Tests (symmetric ring-coupled m=2, 3, 4) ===")
    # 1. Exact 2-cycle on m=2: K = {(Sc, c)} where ONLY S[0,3]=S[3,0]=1 (a_{0,0}=c_{1,0}, a_{1,0}=c_{0,0})
    # Starting with c-init chooses c_{0,0}, c_{1,0} -> NO single swap possible -> MUST trigger 2-cycle swap!
    S2 = np.zeros((6, 6), dtype=np.uint8)
    S2[0, 3] = S2[3, 0] = 1
    K2 = np.zeros((6, 12), dtype=np.uint8)
    for row in range(6):
        b_c, r_c = row // 3, row % 3
        K2[row, 6 * b_c + 3 + r_c] = 1
        for col in range(6):
            if S2[row, col]:
                b_a, r_a = col // 3, col % 3
                K2[row, 6 * b_a + r_a] = 1
    assert A.is_lagrangian(K2, A.block_symp_J(2))
    sw_s, sw_c, nc = A.verify_shortest_cycle_proof_constructively(K2, 2, prefer_c_init=True)
    print(f"  m=2 exact 2-cycle Lagrangian: single_swaps={sw_s}, CYCLE_SWAPS={sw_c}, surviving_c={nc}")
    assert sw_c >= 1

    # 2. Ring-coupled symmetric Lagrangians on m=3 (triangle) and m=4 (4-cycle):
    #    both trigger cycle swaps when initialized with c-coordinates.
    for m_cyc in [3, 4]:
        S = np.zeros((3 * m_cyc, 3 * m_cyc), dtype=np.uint8)
        for b in range(m_cyc):
            nb = (b + 1) % m_cyc
            S[3 * b, 3 * nb] = 1
            S[3 * nb, 3 * b] = 1
        Km = np.zeros((3 * m_cyc, 6 * m_cyc), dtype=np.uint8)
        for row in range(3 * m_cyc):
            b_c, r_c = row // 3, row % 3
            Km[row, 6 * b_c + 3 + r_c] = 1
            for col in range(3 * m_cyc):
                if S[row, col]:
                    b_a, r_a = col // 3, col % 3
                    Km[row, 6 * b_a + r_a] = 1
        assert A.is_lagrangian(Km, A.block_symp_J(m_cyc))
        sw_s, sw_c, nc = A.verify_shortest_cycle_proof_constructively(Km, m_cyc, prefer_c_init=True)
        print(f"  m={m_cyc} ring-coupled Lagrangian: single_swaps={sw_s}, CYCLE_SWAPS={sw_c}, surviving_c={nc}")
        assert sw_c >= 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    verify_kicked_r_body_floquet(3, T_max=6)
    verify_kicked_r_body_floquet(4, T_max=5)
    verify_explicit_directed_cycle_swaps()
    print("\nALL FLOQUET FIXED-POINT & CYCLE-SWAP VERIFICATIONS PASSED 100%!")
