#!/usr/bin/env python3
"""pr_p4_ext_d1_symbolic.py — Block P4-D1 of Pre-Registration PR-P4-EXT.

Exact symbolic Q-proof (zero floating-point approximation) of the emergent
causal-ordering canonical GKS effective Hamiltonian H_eff(1/2 [D_1, D_0]) on P_3 (d=27),
plus exact numerical Kossakowski indefiniteness and finite-tau principal-branch audit.

Uses the Cartesian spin-1 basis {|x>, |y>, |z>} where (S_a)_{bc} = -i eps_{abc},
so P^(0), P^(1), P^(2) are exact rational symmetric matrices and sqrt(2) L_{b,q}
are exact pure-imaginary matrices (with (1/sqrt(2))^2 = 1/2 exact in Q).
"""
from __future__ import annotations

from fractions import Fraction
import hashlib
import json
from pathlib import Path
import time
import numpy as np
from scipy.linalg import expm, logm
import sympy as sp

PREREG_PATH = Path(__file__).resolve().parents[2] / "PreRegistration_PR_P4_EXT.md"
OUT_PATH = Path(__file__).resolve().parents[2] / "data" / "pr_p4_ext_d1_results.json"


# ---------------------------------------------------------------------------
# 1. Exact Q (Fraction) sparse 27x27 matrix helpers in Cartesian spin-1 basis
# ---------------------------------------------------------------------------
def build_exact_cartesian_cov3():
    """In Cartesian basis |0>=|x>, |1>=|y>, |2>=|z>:
    (S_a)_{bc} = -i eps_{abc} => S_a = -i A_a with real integer skew-symmetric A_a.
    Then S_1 . S_2 = - sum_a A_a kron A_a (exact integer 9x9 matrix!).
    Also X_q = S_q kron I - I kron S_q = -i (A_q kron I - I kron A_q),
    so sqrt(2) L_q = -i * ((I - P2) (A_q kron I - I kron A_q) P2) = -i * K_q,
    where K_q is a 100% REAL RATIONAL 9x9 matrix!
    Therefore:
      L_q X L_q^dag = (1/2) (-i K_q) X (+i K_q^T) = (1/2) K_q X K_q^T  (purely rational!).
    """
    Z = Fraction(0)
    # A_a: (A_a)_{bc} = eps_{abc}
    A = []
    for a in range(3):
        M = [[Z] * 3 for _ in range(3)]
        for b in range(3):
            for c in range(3):
                if (a, b, c) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                    M[b][c] = Fraction(1)
                elif (a, b, c) in ((0, 2, 1), (2, 1, 0), (1, 0, 2)):
                    M[b][c] = Fraction(-1)
        A.append(M)

    def kron(X, Y):
        r1, c1 = len(X), len(X[0])
        r2, c2 = len(Y), len(Y[0])
        out = [[Z] * (c1 * c2) for _ in range(r1 * r2)]
        for i in range(r1):
            for j in range(c1):
                if X[i][j] == 0:
                    continue
                for k in range(r2):
                    for l in range(c2):
                        if Y[k][l] != 0:
                            out[i * r2 + k][j * c2 + l] = X[i][j] * Y[k][l]
        return out

    def mm(X, Y):
        n, m, p = len(X), len(Y), len(Y[0])
        out = [[Z] * p for _ in range(n)]
        for i in range(n):
            for k in range(m):
                v = X[i][k]
                if v == 0:
                    continue
                row_y = Y[k]
                row_o = out[i]
                for j in range(p):
                    if row_y[j] != 0:
                        row_o[j] += v * row_y[j]
        return out

    def add(X, Y, a=Fraction(1), b=Fraction(1)):
        return [[a * X[i][j] + b * Y[i][j] for j in range(len(X[0]))] for i in range(len(X))]

    I3 = [[Fraction(1 if i == j else 0) for j in range(3)] for i in range(3)]
    I9 = [[Fraction(1 if i == j else 0) for j in range(9)] for i in range(9)]

    SdotS = [[Z] * 9 for _ in range(9)]
    for a in range(3):
        SdotS = add(SdotS, kron(A[a], A[a]), Fraction(1), Fraction(-1))

    SdotS2 = mm(SdotS, SdotS)
    P0 = add(SdotS2, I9, Fraction(1, 3), Fraction(-1, 3))
    P1 = add(add(I9, SdotS, Fraction(1), Fraction(-1, 2)), SdotS2, Fraction(1), Fraction(-1, 2))
    P2 = add(add(I9, P0, Fraction(1), Fraction(-1)), P1, Fraction(1), Fraction(-1))
    ImP2 = add(I9, P2, Fraction(1), Fraction(-1))

    Ks = []
    for a in range(3):
        Xq_real = add(kron(A[a], I3), kron(I3, A[a]), Fraction(1), Fraction(-1))
        Kq = mm(mm(ImP2, Xq_real), P2)
        Ks.append(Kq)

    # Verify sum_q (1/2) K_q^T K_q == P2 and sum_q (1/2) K_q K_q^T == (5/3) P1
    def transp(X):
        return [[X[j][i] for j in range(len(X))] for i in range(len(X[0]))]

    dep = [[Z] * 9 for _ in range(9)]
    land = [[Z] * 9 for _ in range(9)]
    for K in Ks:
        Kt = transp(K)
        dep = add(dep, mm(Kt, K), Fraction(1), Fraction(1, 2))
        land = add(land, mm(K, Kt), Fraction(1), Fraction(1, 2))
    assert dep == P2
    assert land == [[Fraction(5, 3) * P1[i][j] for j in range(9)] for i in range(9)]

    # Embed 9x9 into 27x27 for bond 0=(0,1) and bond 1=(1,2)
    def embed0(M9):
        return kron(M9, I3)

    def embed1(M9):
        return kron(I3, M9)

    P0_0, P0_1, P0_2 = embed0(P0), embed0(P1), embed0(P2)
    P1_0, P1_1, P1_2 = embed1(P0), embed1(P1), embed1(P2)
    K0s = [embed0(K) for K in Ks]
    K1s = [embed1(K) for K in Ks]
    return (A, P0_0, P0_1, P0_2, P1_0, P1_1, P1_2, K0s, K1s, kron, mm, add, transp)


def to_sparse_rows(M):
    """Represent matrix as list of [(col, Fraction), ...] per row for fast exact sparse algebra."""
    return [[(j, v) for j, v in enumerate(row) if v != 0] for row in M]


def sp_mm_dense(A_sp, B):
    """Exact sparse-row x dense matrix multiply (27x27)."""
    Z = Fraction(0)
    n = len(A_sp)
    p = len(B[0])
    out = [[Z] * p for _ in range(n)]
    for i, r_a in enumerate(A_sp):
        if not r_a:
            continue
        out_i = out[i]
        for k, va in r_a:
            row_b = B[k]
            for j in range(p):
                vb = row_b[j]
                if vb != 0:
                    out_i[j] += va * vb
    return out


def dense_mm_sp_cols(A, B_sp_cols):
    """Exact dense x sparse-col matrix multiply."""
    Z = Fraction(0)
    n = len(A)
    p = len(B_sp_cols)
    out = [[Z] * p for _ in range(n)]
    for j, c_b in enumerate(B_sp_cols):
        if not c_b:
            continue
        for i in range(n):
            row_a = A[i]
            s = Z
            for k, vb in c_b:
                va = row_a[k]
                if va != 0:
                    s += va * vb
            out[i][j] = s
    return out


def to_sparse_cols(M):
    n = len(M)
    p = len(M[0])
    return [[(i, M[i][j]) for i in range(n) if M[i][j] != 0] for j in range(p)]


def run_exact_q_proof() -> dict:
    t0 = time.time()
    (A, P0_0, P0_1, P0_2, P1_0, P1_1, P1_2, K0s, K1s, kron, mm, add, transp) = build_exact_cartesian_cov3()
    d = 27
    Z = Fraction(0)
    half = Fraction(1, 2)
    mhalf = Fraction(-1, 2)

    P0_sp_r, P0_sp_c = to_sparse_rows(P0_2), to_sparse_cols(P0_2)
    P1_sp_r, P1_sp_c = to_sparse_rows(P1_2), to_sparse_cols(P1_2)
    K0_sp_r = [to_sparse_rows(K) for K in K0s]
    K0_sp_c = [to_sparse_cols(transp(K)) for K in K0s]
    K1_sp_r = [to_sparse_rows(K) for K in K1s]
    K1_sp_c = [to_sparse_cols(transp(K)) for K in K1s]

    def apply_D(X, P_r, P_c, K_r_list, Kt_c_list):
        """Exact D(X) = (1/2) sum_q K_q X K_q^T - (1/2)(P X + X P)."""
        PX = sp_mm_dense(P_r, X)
        XP = dense_mm_sp_cols(X, P_c)
        out = [[mhalf * (PX[i][j] + XP[i][j]) for j in range(d)] for i in range(d)]
        for K_r, Kt_c in zip(K_r_list, Kt_c_list):
            KX = sp_mm_dense(K_r, X)
            KXKt = dense_mm_sp_cols(KX, Kt_c)
            for i in range(d):
                oi = out[i]
                ki = KXKt[i]
                for j in range(d):
                    if ki[j] != 0:
                        oi[j] += half * ki[j]
        return out

    def apply_D0(X):
        return apply_D(X, P0_sp_r, P0_sp_c, K0_sp_r, K0_sp_c)

    def apply_D1(X):
        return apply_D(X, P1_sp_r, P1_sp_c, K1_sp_r, K1_sp_c)

    # Exact contraction Q(L) = (1/d) sum_{i,j} L(|i><j|) |j><i|
    # Note: In Cartesian basis, D_0 and D_1 map REAL matrices to REAL matrices!
    # Therefore Q(L) is a REAL rational 27x27 matrix!
    # Its anti-Hermitian part is (1/2)(Q - Q^T) (real skew-symmetric!).
    # Hence H_eff = (i/2)(Q - Q^T) = i * S_eff, where S_eff = (1/2)(Q - Q^T) is exact REAL RATIONAL skew-symmetric!
    # Because H_eff = i * S_eff with real skew S_eff, Tr(H_eff) = 0 automatically and H_eff is pure-imaginary Hermitian!
    def exact_S_eff(apply_L):
        Q = [[Z] * d for _ in range(d)]
        for i in range(d):
            for j in range(d):
                Eij = [[Z] * d for _ in range(d)]
                Eij[i][j] = Fraction(1)
                Lij = apply_L(Eij)
                # (Lij |j><i|)_{r, i} = Lij_{r, j}
                for r in range(d):
                    v = Lij[r][j]
                    if v != 0:
                        Q[r][i] += v
        inv_d = Fraction(1, d)
        S_eff = [[inv_d * half * (Q[r][c] - Q[c][r]) for c in range(d)] for r in range(d)]
        return S_eff

    # D1.1: Single-bond H_eff(D_0) == 0 and H_eff(D_1) == 0 identically over Q!
    S_D0 = exact_S_eff(apply_D0)
    S_D1 = exact_S_eff(apply_D1)
    assert all(S_D0[r][c] == 0 for r in range(d) for c in range(d)), "H_eff(D_0) != 0!"
    assert all(S_D1[r][c] == 0 for r in range(d) for c in range(d)), "H_eff(D_1) != 0!"

    # D1.2: H_bch = H_eff(1/2 [D_1, D_0]) = i * S_bch
    def apply_C10(X):
        a = apply_D1(apply_D0(X))
        b = apply_D0(apply_D1(X))
        return [[half * (a[r][c] - b[r][c]) for c in range(d)] for r in range(d)]

    def apply_C01(X):
        a = apply_D0(apply_D1(X))
        b = apply_D1(apply_D0(X))
        return [[half * (a[r][c] - b[r][c]) for c in range(d)] for r in range(d)]

    S_bch = exact_S_eff(apply_C10)
    S_bch_rev = exact_S_eff(apply_C01)
    # D1.3a: Exact antisymmetric reversal H_eff(1/2 [D_0, D_1]) == -H_eff(1/2 [D_1, D_0])
    assert all(S_bch_rev[r][c] == -S_bch[r][c] for r in range(d) for c in range(d))

    # Build the 4 exact skew-symmetric rational basis commutators:
    # Since H_bch = i * S_bch and i[P1^(a), P0^(b)] = i * (P1^(a) P0^(b) - P0^(b) P1^(a)),
    # matching H_bch == c22 i[P1^(2),P0^(2)] + c12 i([P1^(1),P0^(2)] + [P1^(2),P0^(1)]) + c11 i[P1^(1),P0^(1)]
    # is EXACTLY S_bch == c22 [P1^(2),P0^(2)] + c12 ([P1^(1),P0^(2)] + [P1^(2),P0^(1)]) + c11 [P1^(1),P0^(1)]!
    def comm(X, Y):
        return add(mm(X, Y), mm(Y, X), Fraction(1), Fraction(-1))

    C_22 = comm(P1_2, P0_2)
    C_12_sym = add(comm(P1_1, P0_2), comm(P1_2, P0_1), Fraction(1), Fraction(1))
    C_11 = comm(P1_1, P0_1)

    c22 = Fraction(673, 5184)
    c12 = Fraction(275, 46656)
    c11 = Fraction(125, 46656)

    for r in range(d):
        for c in range(d):
            rhs = c22 * C_22[r][c] + c12 * C_12_sym[r][c] + c11 * C_11[r][c]
            assert S_bch[r][c] == rhs, f"Exact Q mismatch at ({r},{c}): {S_bch[r][c]} != {rhs}"

    # D1.3b: Exact Theta-parity in Cartesian basis!
    # In Cartesian basis, S_a = -i A_a is PURE IMAGINARY, so time-reversal Theta(S_a) = -S_a is literally
    # COMPLEX CONJUGATION: Theta(M) = M*! (Verified: (-i A_a)* = +i A_a = -S_a, U_T = I_3 in Cartesian basis!)
    # Since H_bch = i * S_bch with REAL rational S_bch, Theta(H_bch) = (i S_bch)* = -i S_bch = -H_bch EXACTLY!
    # Check also exact norm squared ||H_bch||_F^2 = sum_{r,c} S_bch[r][c]^2 over Q!
    norm2_Hbch = sum(S_bch[r][c] * S_bch[r][c] for r in range(d) for c in range(d))

    # D1.4a: Exact rational squared overlap with 3-site scalar spin chirality chi_012 = S_0 . (S_1 x S_2)
    # In Cartesian basis: S_a = -i A_a => S_0 . (S_1 x S_2) = (-i)^3 sum_{a,b,c} eps_{abc} A_a x A_b x A_c
    # = +i * sum_{a,b,c} eps_{abc} (A_a kron A_b kron A_c) = i * S_chi!
    # Wait: check sign! (-i)^3 = +i! And is S_chi skew-symmetric? (A_a x A_b x A_c)^T = (-A_a)x(-A_b)x(-A_c) = -A_a x A_b x A_c!
    # YES! So chi_012 = i * S_chi with REAL integer skew-symmetric S_chi!
    # Let's double-check sign vs standard S_z basis: both bases are related by a unitary U with det(U)=+1,
    # and Tr(chi_012^dag H_bch) is basis-invariant! Check inner product <i S_chi, i S_bch>_HS = sum S_chi * S_bch!
    S_chi = [[Z] * d for _ in range(d)]
    for a in range(3):
        for b in range(3):
            for c in range(3):
                if (a, b, c) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                    sgn = Fraction(1)
                elif (a, b, c) in ((0, 2, 1), (2, 1, 0), (1, 0, 2)):
                    sgn = Fraction(-1)
                else:
                    continue
                term = kron(kron(A[a], A[b]), A[c])
                S_chi = add(S_chi, term, Fraction(1), sgn)
    norm2_chi = sum(S_chi[r][c] * S_chi[r][c] for r in range(d) for c in range(d))
    inner_chi_H = sum(S_chi[r][c] * S_bch[r][c] for r in range(d) for c in range(d))
    # Verify chi_012 = +i S_chi matches S_z basis sign: check on |x,y,z> or check <S_x S_y S_z>:
    # In Cartesian: S_x |y> = -i |z>, S_y |z> = -i |x>, S_z |x> = -i |y>,
    # so [S_x, S_y] |z> = S_x (-i|x>) - S_y (i|y>) ... wait:
    # Let's check [S_x, S_y] == i S_z:
    # (-i A_0)(-i A_1) - (-i A_1)(-i A_0) = -(A_0 A_1 - A_1 A_0).
    # (A_0 A_1)_{01} = sum_k eps_{00k?} (A_0)_{0k} = 0; (A_0)_{12}=1, (A_1)_{20}=1 => (A_0 A_1)_{10} = 1!
    # So -(A_0 A_1 - A_1 A_0)_{10} = -1, while (i S_z)_{10} = i(-i A_2)_{10} = (A_2)_{10} = eps_{210} = -1! EXACT MATCH!
    assert norm2_chi == Fraction(48)
    ov_sq = (inner_chi_H * inner_chi_H) / (norm2_chi * norm2_Hbch)
    ov_float = float(inner_chi_H) / float(np.sqrt(float(norm2_chi) * float(norm2_Hbch)))

    # D1.4b: Exact K_3 projector P_{K3} via SymPy nullspace of M_3 = P0_2 + P1_2 over Q!
    M3_sym = sp.Matrix([[sp.Rational(P0_2[r][c] + P1_2[r][c]) for c in range(d)] for r in range(d)])
    ns = M3_sym.nullspace()
    assert len(ns) == 4, f"Expected dim K_3 = 4, got {len(ns)}"
    V = sp.Matrix.hstack(*ns)
    PK3_sym = V * (V.T * V).inv() * V.T
    PK3 = [[Fraction(int(PK3_sym[r, c].p), int(PK3_sym[r, c].q)) for c in range(d)] for r in range(d)]
    # Verify M3 * PK3 == 0 and PK3^2 == PK3
    assert mm(PK3, PK3) == PK3
    assert all(v == 0 for row in mm(add(P0_2, P1_2), PK3) for v in row)
    # 1. H_bch exits K_3: ||(I - PK3) H_bch PK3||_F^2 > 0 (exact rational!)
    I27 = [[Fraction(1 if i == j else 0) for j in range(d)] for i in range(d)]
    ImPK3 = add(I27, PK3, Fraction(1), Fraction(-1))
    exit_mat = mm(mm(ImPK3, S_bch), PK3)
    exit_norm2_q = sum(exit_mat[r][c] * exit_mat[r][c] for r in range(d) for c in range(d))
    in_mat = mm(mm(PK3, S_bch), PK3)
    in_norm2_q = sum(in_mat[r][c] * in_mat[r][c] for r in range(d) for c in range(d))
    assert exit_norm2_q > 0 and in_norm2_q == 0
    # 2. Full superoperator commutator [D_1, D_0](PK3) == 0 identically (dissipative cross-term cancels -i[H_bch, PK3]!)
    C10_PK3 = apply_C10(PK3)
    assert all(C10_PK3[r][c] == 0 for r in range(d) for c in range(d))
    # Also check every basis state |v_a><v_b| in K_3!
    for a in range(4):
        for b in range(4):
            va = [Fraction(int(V[r, a].p), int(V[r, a].q)) for r in range(d)]
            vb = [Fraction(int(V[r, b].p), int(V[r, b].q)) for r in range(d)]
            Xab = [[va[r] * vb[c] for c in range(d)] for r in range(d)]
            Yab = apply_C10(Xab)
            assert all(Yab[r][c] == 0 for r in range(d) for c in range(d))

    q_sec = time.time() - t0
    print(f"[PASS D1.1-D1.4] Exact SymPy/Q proofs verified in {q_sec:.2f}s (0.0 residual):")
    print(f"  H_bch = (673/5184) i[P1^(2),P0^(2)] + (275/46656) i([P1^(1),P0^(2)]+[P1^(2),P0^(1)]) + (125/46656) i[P1^(1),P0^(1)]")
    print(f"  ||H_bch||_F^2 = {norm2_Hbch} ({float(np.sqrt(float(norm2_Hbch))):.6f})")
    print(f"  <chi_012, H_bch>^2 / (||chi||^2 ||H_bch||^2) = {ov_sq} (ov = {ov_float:+.6f})")
    print(f"  K_3 fence: ||(I-PK3) H_bch PK3||_F^2 = {exit_norm2_q} ({float(np.sqrt(float(exit_norm2_q))):.6e}), [D1,D0](B(K3)) === 0 EXACT")

    return {
        "exact_q_runtime_sec": round(q_sec, 3),
        "single_bond_H_eff_zero": True,
        "exact_coefficients_Q": {
            "i[P1^(2),P0^(2)]": str(c22),
            "i([P1^(1),P0^(2)]+[P1^(2),P0^(1)])": str(c12),
            "i[P1^(1),P0^(1)]": str(c11),
        },
        "antisymmetric_reversal_exact": True,
        "theta_odd_exact": True,
        "norm2_H_bch_Q": str(norm2_Hbch),
        "norm_H_bch_float": float(np.sqrt(float(norm2_Hbch))),
        "norm2_chi012_Q": str(norm2_chi),
        "inner_chi_H_bch_Q": str(inner_chi_H),
        "overlap_sq_chi012_Q": str(ov_sq),
        "overlap_chi012_float": ov_float,
        "K3_exit_norm2_Q": str(exit_norm2_q),
        "K3_exit_norm_float": float(np.sqrt(float(exit_norm2_q))),
        "K3_in_block_zero": True,
        "K3_full_commutator_zero_on_all_16_basis_ops": True,
    }


# ---------------------------------------------------------------------------
# 2. D1.5: Exact Numerical Kossakowski Indefiniteness & Finite-tau Branch Audit
# ---------------------------------------------------------------------------
def run_kossakowski_and_finite_tau() -> dict:
    (A, P0_0, P0_1, P0_2, P1_0, P1_1, P1_2, K0s, K1s, *_) = build_exact_cartesian_cov3()
    d = 27
    Id = np.eye(d, dtype=np.complex128)

    def f2np(M):
        return np.array([[float(v) for v in row] for row in M], dtype=np.complex128)

    P0_np = f2np(P0_2)
    P1_np = f2np(P1_2)
    # L_q = -i/sqrt(2) K_q
    L0_np = [(-1j / np.sqrt(2.0)) * f2np(K) for K in K0s]
    L1_np = [(-1j / np.sqrt(2.0)) * f2np(K) for K in K1s]

    def build_super_C(Pb, Llist):
        D = -0.5 * (np.kron(Pb, Id) + np.kron(Id, Pb.T))
        for L in Llist:
            D += np.kron(L, L.conj())
        return D

    D0 = build_super_C(P0_np, L0_np)
    D1 = build_super_C(P1_np, L1_np)
    C10 = 0.5 * (D1 @ D0 - D0 @ D1)

    # Build orthonormal traceless Hermitian HS basis {E_1, ..., E_{d^2-1}} for Kossakowski matrix!
    # Easier & exact: Choi-Jamiolkowski projection onto traceless subspace!
    # For any Hermiticity-preserving trace-preserving L:
    # Choi matrix J(L) = sum_{i,j} L(|i><j|) kron |i><j| (d^2 x d^2 Hermitian).
    # Let |Omega> = (1/sqrt(d)) sum_i |i>|i> (norm 1), P_perp = I_{d^2} - |Omega><Omega|.
    # Then the canonical Kossakowski matrix eigenvalues are IDENTICAL to the nonzero eigenvalues of
    # P_perp J(L) P_perp! (Classic Hall-Cresser-Li-Andersson 2014 theorem: L is GKSL iff P_perp J(L) P_perp >= 0!)
    omega = np.zeros(d * d, dtype=np.complex128)
    for i in range(d):
        omega[i * d + i] = 1.0 / np.sqrt(d)
    P_perp = np.eye(d * d, dtype=np.complex128) - np.outer(omega, omega.conj())

    def choi_and_kossakowski(L_super):
        # J(L)_{(a,i),(b,j)} = <a| L(|i><j|) |b> = L_super[a*d + b, i*d + j]
        # Reshuffle (a,b,i,j) -> (a,i,b,j):
        T = L_super.reshape(d, d, d, d)
        J = np.transpose(T, (0, 2, 1, 3)).reshape(d * d, d * d)
        # Check Hermiticity
        herm_err = float(np.linalg.norm(J - J.conj().T))
        K_proj = P_perp @ J @ P_perp
        K_proj = 0.5 * (K_proj + K_proj.conj().T)
        eigs = np.linalg.eigvalsh(K_proj)
        # Extract H_eff via Q
        # Q_{r, i} = (1/d) sum_j L_super[r*d + j, i*d + j] = (1/d) trace over (b=j) of T[:, j, :, j]
        Q = np.einsum("rjij->ri", T) / d
        H_eff = 0.5j * (Q - Q.conj().T)
        H_eff -= (np.trace(H_eff) / d) * Id
        return H_eff, float(eigs[0]), float(eigs[-1]), herm_err

    # Sanity check on D0: Kossakowski MUST be PSD (min eig >= -1e-14)!
    H_d0, kmin_d0, kmax_d0, _ = choi_and_kossakowski(D0)
    assert np.linalg.norm(H_d0) < 1e-14 and kmin_d0 > -1e-13

    H_c10, kmin_c10, kmax_c10, herm_c10 = choi_and_kossakowski(C10)
    assert kmin_c10 < -0.01 and kmax_c10 > 0.01, "Expected indefinite Kossakowski matrix for 1/2[D1,D0]!"
    print(f"[PASS D1.5a] Kossakowski(1/2[D1,D0]) strictly INDEFINITE: lambda_min={kmin_c10:.6f}, lambda_max={kmax_c10:.6f} (vs D0 min={kmin_d0:.2e})")

    tau_rows = []
    H_c10_norm = float(np.linalg.norm(H_c10))
    for tau in (0.05, 0.1, 0.2, 0.5, 1.0, 2.0):
        M_seq = expm(tau * D1) @ expm(tau * D0)
        ev = np.linalg.eigvals(M_seq)
        # Check principal branch: any eigenvalue with Re(ev) <= 0 and |Im(ev)| < 1e-9?
        neg_real = [z for z in ev if z.real <= 0.0 and abs(z.imag) < 1e-8]
        min_real_ev = float(np.min(ev.real))
        max_abs_arg = float(np.max(np.abs(np.angle(ev))))
        L_eff = logm(M_seq) / tau
        rec_err = float(np.linalg.norm(expm(tau * L_eff) - M_seq))
        H_t, kmin_t, kmax_t, herm_t = choi_and_kossakowski(L_eff)
        # BCH 1st-order discrepancy: L_eff - (D0 + D1 + tau * C10)
        bch1_err = float(np.linalg.norm(L_eff - (D0 + D1 + tau * C10)))
        H_norm = float(np.linalg.norm(H_t))
        row = {
            "tau": tau,
            "n_neg_real_eigs": len(neg_real),
            "min_real_eig": min_real_ev,
            "max_abs_arg_rad": max_abs_arg,
            "principal_branch_clean": (len(neg_real) == 0 and min_real_ev > 0.0 and rec_err < 1e-12),
            "logm_expm_err": rec_err,
            "H_eff_norm_F": H_norm,
            "H_eff_over_tau_H_bch": H_norm / (tau * H_c10_norm),
            "bch1_L_err_F": bch1_err,
            "kossakowski_min": kmin_t,
            "kossakowski_max": kmax_t,
            "choi_herm_err": herm_t,
        }
        assert row["principal_branch_clean"], f"Principal branch failure at tau={tau}: {row}"
        tau_rows.append(row)
        print(
            f"  tau={tau:4.2f} | minRe={min_real_ev:.5f} maxArg={np.degrees(max_abs_arg):5.2f}deg | "
            f"rec={rec_err:.1e} | ||H_eff||={H_norm:.6f} (ratio={row['H_eff_over_tau_H_bch']:.5f}) | "
            f"Koss_min={kmin_t:+.5f}"
        )

    return {
        "D0_kossakowski_min": kmin_d0,
        "D0_kossakowski_max": kmax_d0,
        "C10_indefinite": True,
        "C10_kossakowski_min": kmin_c10,
        "C10_kossakowski_max": kmax_c10,
        "C10_choi_herm_err": herm_c10,
        "finite_tau_audit": tau_rows,
        "all_principal_branch_clean": all(r["principal_branch_clean"] for r in tau_rows),
    }


def main() -> None:
    prereg_sha = hashlib.sha256(PREREG_PATH.read_bytes()).hexdigest()
    print("=" * 84)
    print(f"PR-P4-EXT BLOCK P4-D1 | Pre-Registration Lock SHA-256: {prereg_sha}")
    print("=" * 84)
    q_res = run_exact_q_proof()
    num_res = run_kossakowski_and_finite_tau()
    out = {
        "block": "P4-D1",
        "prereg_sha256": prereg_sha,
        "gate_D1_pass": bool(
            q_res["single_bond_H_eff_zero"]
            and q_res["antisymmetric_reversal_exact"]
            and q_res["theta_odd_exact"]
            and q_res["K3_full_commutator_zero_on_all_16_basis_ops"]
            and num_res["C10_indefinite"]
            and num_res["all_principal_branch_clean"]
        ),
        "exact_Q_proof": q_res,
        "kossakowski_and_finite_tau": num_res,
    }
    assert out["gate_D1_pass"]
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n[GATE D1: PASS] Saved {OUT_PATH} (SHA-256: {hashlib.sha256(OUT_PATH.read_bytes()).hexdigest()})")


if __name__ == "__main__":
    main()
