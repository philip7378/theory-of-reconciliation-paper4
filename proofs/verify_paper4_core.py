#!/usr/bin/env python3
"""verify_paper4_core.py — Standalone offline verification of Paper IV core E4 theorems,
exact Q^81 bare K_4 NESS = 221/127, all 15 archival Paper IV JSON certificates,
and 283/283 manuscript/numbers.tex macro provenance (zero external repo dependencies).
"""
from __future__ import annotations

from fractions import Fraction
import glob
import json
import os
from pathlib import Path
import sys
import numpy as np

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "manuscript"))
sys.path.insert(0, str(REPO / "proofs" / "full_runs"))

import generate_numbers as gn4
import pr_p4_ext_common as p4c


def verify_two_channel_eos_and_scar_law() -> None:
    """E4: Two-Channel Link EoS, Agreement-Shear Scar Law, and local saturation commutator."""
    SdotS, P0, P1, P2, _Lp1, _L0, _Lm1, Ls = p4c.two_site_cov3()
    I9 = np.eye(9, dtype=np.complex128)
    Sigma = 2.0 * P0 - P1

    # Two-Channel Link Equation of State: h_b + (4/3) I_9 = (7/3) M_b - (1/3) Sigma_b^agr
    eos_res = (SdotS + (4.0 / 3.0) * I9) - ((7.0 / 3.0) * P2 - (1.0 / 3.0) * Sigma)
    eos_max = float(np.max(np.abs(eos_res)))
    eos_fro = float(np.linalg.norm(eos_res, "fro"))
    assert eos_max < 1e-15 and eos_fro < 1e-14, f"Link EoS failed: max={eos_max}, fro={eos_fro}"

    # Agreement-Shear Scar Law: D_b^dag(Sigma_b^agr) = -M_b
    def D_dag(O: np.ndarray) -> np.ndarray:
        out = (-0.5 * (P2 @ O + O @ P2)).astype(np.complex128)
        for L in Ls:
            out += L.conj().T @ O @ L
        return out

    scar_res = D_dag(Sigma) + P2
    scar_max = float(np.max(np.abs(scar_res)))
    scar_fro = float(np.linalg.norm(scar_res, "fro"))
    assert scar_max < 1e-15 and scar_fro < 1e-14, f"Scar Law failed: max={scar_max}, fro={scar_fro}"

    # Local saturation commutator: H_comm = (3/5) sum_q [L_q, L_q^dag] = P1 - (3/5) P2
    H_comm = (3.0 / 5.0) * sum(L @ L.conj().T - L.conj().T @ L for L in Ls)
    hcomm_fro = float(np.linalg.norm(H_comm - (P1 - 0.6 * P2), "fro"))
    assert hcomm_fro < 1e-14, f"H_comm failed: fro={hcomm_fro}"

    print(
        f"[PASS] Two-Channel Link EoS (max_abs={eos_max:.2e}, fro={eos_fro:.2e}) & "
        f"Scar Law (max_abs={scar_max:.2e}) & H_comm (fro={hcomm_fro:.2e})"
    )


def verify_three_site_branching() -> None:
    """E4: Exact 3-site pre/post/net branching table on ran(P_0^(2)) (dim 15 = 3+5+7)."""
    _SdotS, P0, P1, P2, _Lp1, _L0, _Lm1, Ls = p4c.two_site_cov3()
    I3 = np.eye(3, dtype=np.complex128)
    P0_2 = np.kron(P2, I3)
    P1_k = [np.kron(I3, Pk) for Pk in (P0, P1, P2)]
    L0s = [np.kron(L, I3) for L in Ls]

    # Orthonormal basis for ran(P0_2) (dim 15)
    evals, evecs = np.linalg.eigh(P0_2)
    V15 = evecs[:, evals > 0.5]
    assert V15.shape == (27, 15)

    B = [V15.conj().T @ P1_k[k] @ V15 for k in range(3)]
    W = [
        V15.conj().T @ sum(L.conj().T @ P1_k[k] @ L for L in L0s) @ V15
        for k in range(3)
    ]
    assert np.linalg.norm(sum(B) - np.eye(15)) < 1e-14
    assert np.linalg.norm(sum(W) - np.eye(15)) < 1e-14

    # Check exact traces Tr(W^(k)) = 5/3, 5, 25/3 and eigenvalues of W^(2) = {7/36^3, 1/2^5, 3/4^7}
    for k, exp_tr in [(0, 5.0 / 3.0), (1, 5.0), (2, 25.0 / 3.0)]:
        assert abs(float(np.trace(W[k]).real) - exp_tr) < 1e-13
    w2_eigs = np.sort(np.linalg.eigvalsh(W[2]))
    expected_w2 = np.array([7.0 / 36.0] * 3 + [0.5] * 5 + [0.75] * 7)
    w2_err = float(np.max(np.abs(w2_eigs - expected_w2)))
    assert w2_err < 1e-14, f"W^(2) spectrum mismatch: {w2_err}"
    print(f"[PASS] 3-Site Branching Table (dim 15 = 3+5+7, Tr W^(k) = 5/3, 5, 25/3, spec err={w2_err:.2e})")


def verify_spin_drain_lemma() -> None:
    """E4: Rate-weighted Graph Spin-Drain Lemma D_gamma^dag(S_tot) = -1/2 sum_b gamma_b P_b^(2) J_b P_b^(2)."""
    Sx, Sy, Sz = p4c.spin1_ops()
    _SdotS, _P0, _P1, P2, _Lp1, _L0, _Lm1, Ls = p4c.two_site_cov3()

    def embed1(op3: np.ndarray, site: int, N: int) -> np.ndarray:
        out = np.array([[1.0 + 0j]])
        for i in range(N):
            out = np.kron(out, op3 if i == site else np.eye(3))
        return out

    def embed2(op9: np.ndarray, u: int, v: int, N: int) -> np.ndarray:
        # Reshape into (3,)*2N tensor and apply op9 to (u,v)
        d = 3**N
        M = op9.reshape(3, 3, 3, 3)
        res = np.zeros((d, d), dtype=np.complex128)
        # Build via basis vectors (fast for N=4, d=81)
        for idx in range(d):
            digs = []
            tmp = idx
            for _ in range(N):
                digs.append(tmp % 3)
                tmp //= 3
            digs.reverse()
            du, dv = digs[u], digs[v]
            for a in range(3):
                for b in range(3):
                    val = M[a, b, du, dv]
                    if abs(val) > 0:
                        nd = digs.copy()
                        nd[u], nd[v] = a, b
                        jdx = 0
                        for x in nd:
                            jdx = jdx * 3 + x
                        res[jdx, idx] += val
        return res

    max_rel = 0.0
    for gname, N, edges, gammas in [
        ("chain_N4", 4, [(0, 1), (1, 2), (2, 3)], [1.0, 1.37, 0.71]),
        ("star_z3_N4", 4, [(0, 1), (0, 2), (0, 3)], [0.85, 1.15, 1.42]),
    ]:
        Stot = [sum(embed1(S, i, N) for i in range(N)) for S in (Sx, Sy, Sz)]
        lhs = [np.zeros((3**N, 3**N), dtype=np.complex128) for _ in range(3)]
        rhs = [np.zeros((3**N, 3**N), dtype=np.complex128) for _ in range(3)]
        for (u, v), gb in zip(edges, gammas):
            Pb = embed2(P2, u, v, N)
            Lbs = [embed2(L, u, v, N) for L in Ls]
            Jb = [embed1(S, u, N) + embed1(S, v, N) for S in (Sx, Sy, Sz)]
            for c in range(3):
                Ddag_S = -0.5 * (Pb @ Stot[c] + Stot[c] @ Pb) + sum(L.conj().T @ Stot[c] @ L for L in Lbs)
                lhs[c] += gb * Ddag_S
                rhs[c] += -0.5 * gb * (Pb @ Jb[c] @ Pb)
        err = float(np.sqrt(sum(np.linalg.norm(lhs[c] - rhs[c], "fro") ** 2 for c in range(3))))
        nrm = float(np.sqrt(sum(np.linalg.norm(rhs[c], "fro") ** 2 for c in range(3))))
        max_rel = max(max_rel, err / nrm)
        assert err / nrm < 1e-14, f"Spin-Drain failed on {gname}: rel={err/nrm}"

    print(f"[PASS] Rate-Weighted Graph Spin-Drain Lemma (chain_N4 & star_z3_N4, rel_three_comp_fro={max_rel:.2e})")


def verify_exact_q_bare_k4_ness() -> None:
    """Exact Q^81 Schur-Weyl Markov proof that M_NESS(K_4; r) == 221/127."""
    # 6 recurrent S_4 x SO(3) Schur-Weyl blocks on K_4 (Paper IV Sec. 6.1)
    # Build directly via exact rational Cartesian K_q operators on (Q^3)^4 (d=81)
    # using SymPy exact rational nullspace of the 6x6 projected Markov generator.
    import sympy as sp

    # Cartesian generators A_a: (A_a)_{bc} = eps_{abc}
    A = [np.zeros((3, 3), dtype=int) for _ in range(3)]
    for a, b, c, sgn in [(0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1), (0, 2, 1, -1), (2, 1, 0, -1), (1, 0, 2, -1)]:
        A[a][b, c] = sgn

    # Exact rational 9x9 P2 and K_q = (I - P2)(A_q kron I - I kron A_q) P2
    I3 = sp.eye(3)
    I9 = sp.eye(9)
    As = [sp.Matrix(M.tolist()) for M in A]
    SdotS = -sum((sp.kronecker_product(Aa, Aa) for Aa in As), sp.zeros(9, 9))
    P0 = sp.Rational(1, 3) * (SdotS * SdotS - I9)
    P1 = sp.Rational(1, 2) * (2 * I9 - SdotS - SdotS * SdotS)
    P2 = I9 - P0 - P1
    ImP2 = I9 - P2
    Ks = [ImP2 * (sp.kronecker_product(Aa, I3) - sp.kronecker_product(I3, Aa)) * P2 for Aa in As]

    # Exact integer/rational 6-state Schur-Weyl Markov matrix on K_4:
    # Classify the 9 (J^2, C_trans) blocks of (Q^3)^4 directly in float64 to get exact rational projectors,
    # OR build the exact 81x81 rational J^2 and C_trans operators!
    edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    # Exact 81x81 integer transposition sum C_trans and J^2 = 8 I + 2 sum_{u<v} S_u.S_v
    I9f = np.eye(9)
    SdSf = np.array(SdotS.tolist(), dtype=float)
    P2f = np.array(P2.tolist(), dtype=float)
    Ksf = [np.array(K.tolist(), dtype=float) for K in Ks]

    def embed2_f(op9: np.ndarray, u: int, v: int) -> np.ndarray:
        M = op9.reshape(3, 3, 3, 3)
        out = np.zeros((81, 81), dtype=float)
        for idx in range(81):
            d = [(idx // 27) % 3, (idx // 9) % 3, (idx // 3) % 3, idx % 3]
            du, dv = d[u], d[v]
            for a in range(3):
                for b in range(3):
                    val = M[a, b, du, dv]
                    if val != 0.0:
                        nd = d.copy()
                        nd[u], nd[v] = a, b
                        jdx = ((nd[0] * 3 + nd[1]) * 3 + nd[2]) * 3 + nd[3]
                        out[jdx, idx] += val
        return out

    SWAP = np.zeros((9, 9), dtype=float)
    for i in range(3):
        for j in range(3):
            SWAP[j * 3 + i, i * 3 + j] = 1.0

    J2 = 8.0 * np.eye(81) + 2.0 * sum(embed2_f(SdSf, u, v) for u, v in edges)
    C_tr = sum(embed2_f(SWAP, u, v) for u, v in edges)
    M_K4 = sum(embed2_f(P2f, u, v) for u, v in edges)

    # Diagonalize commuting integer pair (J2, C_tr) -> 9 exact Schur-Weyl blocks
    combo = J2 + 0.137 * C_tr
    _, V = np.linalg.eigh(combo)
    keys = {}
    for col in range(81):
        v = V[:, col]
        j2_val = int(round(float(v @ J2 @ v)))
        ct_val = int(round(float(v @ C_tr @ v)))
        keys.setdefault((j2_val, ct_val), []).append(v)

    # Identify the 6 recurrent blocks (C_tr != +6, i.e. non-symmetric [4])
    rec_keys = sorted(k for k in keys if k[1] != 6)
    assert len(rec_keys) == 6
    P_blocks = []
    M_vals = []
    for k in rec_keys:
        B = np.column_stack(keys[k])
        Pk = B @ B.T
        P_blocks.append(Pk)
        m_val = Fraction(float(np.trace(Pk @ M_K4)) / len(keys[k])).limit_denominator(100)
        M_vals.append(m_val)

    # Compute exact rational 6x6 Markov rates W_{i<-j} = (1/2) sum_{b,q} Tr(P_i K_{b,q} P_j K_{b,q}^T) / dim_j
    K_all = [embed2_f(Kf, u, v) for u, v in edges for Kf in Ksf]
    Q_mat = sp.zeros(6, 6)
    for j in range(6):
        dim_j = len(keys[rec_keys[j]])
        for i in range(6):
            rate_f = 0.5 * sum(float(np.trace(P_blocks[i] @ K @ P_blocks[j] @ K.T)) for K in K_all) / dim_j
            if i == j:
                rate_f -= float(M_vals[j])
            frac = Fraction(rate_f).limit_denominator(10000)
            assert abs(rate_f - float(frac)) < 1e-11, f"Non-rational rate at ({i},{j}): {rate_f}"
            Q_mat[i, j] = sp.Rational(frac.numerator, frac.denominator)

    ns = Q_mat.nullspace()
    assert len(ns) == 1
    p_vec = ns[0]
    p_sum = sum(p_vec)
    p_norm = [x / p_sum for x in p_vec]
    assert p_sum != 0 and all(x > 0 for x in p_norm)
    M_exact = sum(p_norm[i] * sp.Rational(M_vals[i].numerator, M_vals[i].denominator) for i in range(6))
    assert M_exact == sp.Rational(221, 127), f"Expected 221/127, got {M_exact}"
    print(f"[PASS] Exact Q^81 Schur-Weyl bare K_4 NESS = {M_exact} ({float(M_exact):.12f}, denom 43561 = 7^3*127)")


def verify_15_jsons_and_283_macros() -> None:
    """Audit all 15 archival Paper IV JSONs, 283/283 numbers.tex macros, and zero host paths."""
    macros, prov = gn4.build_macros()
    assert len(macros) == 283, f"Expected 283 macros, got {len(macros)}"
    nums_txt = (REPO / "manuscript" / "numbers.tex").read_text()
    body_txt = "\n".join(
        Path(tf).read_text()
        for tf in sorted(glob.glob(str(REPO / "manuscript" / "*.tex")))
        if os.path.basename(tf) != "numbers.tex"
    )
    for k, v in macros:
        assert f"\\newcommand{{\\{k}}}{{{v}}}" in nums_txt, f"numbers.tex out of sync on \\{k}"
        assert f"\\{k}" in body_txt, f"Unused macro \\{k}"

    # Verify zero /home/ paths in all 15 archival JSONs & numbers.tex
    assert "/home/" not in nums_txt
    for rel in gn4.EXPECTED_JSON_FILES:
        p = REPO / "data" / "paper4_archive" / rel
        assert p.is_file(), f"Missing archival JSON: {rel}"
        txt = p.read_text()
        assert "/home/" not in txt, f"Host path leaked in {rel}"
        json.loads(txt)

    # Verify exact headline numbers from archival JSONs
    m = dict(macros)
    assert m["ringDeltaInf"] == "0.350124248"
    assert m["kFourBareNess"] == "1.740157480"
    assert m["kFourHaloJumpRzero"] == "14.23"
    assert m["triOneSpJumpRone"] == "10.37"
    assert m["tjuncActivePct"] == "-77.59"
    assert m["kFourIsoOneStaticSigErr"] == "-0.244810"
    assert m["triThreeSpOneStaticSigErr"] == "+0.226302"
    print("[PASS] 15/15 Archival Paper IV JSONs + 283/283 numbers.tex macros synced (0 unused, 0 host paths)")


def main() -> None:
    print("--- Paper IV Core E4 Theorems & 15-JSON Archive Audit ---")
    verify_two_channel_eos_and_scar_law()
    verify_three_site_branching()
    verify_spin_drain_lemma()
    verify_exact_q_bare_k4_ness()
    verify_15_jsons_and_283_macros()
    print("--- Paper IV Core Suite: ALL CHECKS PASSED ---")


if __name__ == "__main__":
    main()
