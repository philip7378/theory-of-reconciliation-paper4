#!/usr/bin/env python3
"""pr_p4_ext_common.py — Exact general-graph sparse SU(2) Wigner-Eckart engine,
basis-independent Theta-parity, silent-vacuum operators, and validated dynamical Fano solver
for Pre-Registration PR-P4-EXT (Paper IV Rev. v2.1 Companion).
"""
from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, gmres, eigs

import math

_SM_R = np.array([[0.0, 0.0, 0.0], [math.sqrt(2.0), 0.0, 0.0], [0.0, math.sqrt(2.0), 0.0]], dtype=np.float64)


def build_hw_bases_recursive(N: int) -> dict[int, sp.csr_matrix]:
    """Build exact sparse REAL orthonormal highest-weight bases U_{J, J} (3^N x mu_J)."""
    U_jj = {1: sp.csc_matrix(np.array([[1.0], [0.0], [0.0]]))}
    U_jm1 = {1: sp.csc_matrix(np.array([[0.0], [1.0], [0.0]]))}
    U_jm2 = {1: sp.csc_matrix(np.array([[0.0], [0.0], [1.0]]))}
    e_p = sp.csc_matrix(np.array([[1.0], [0.0], [0.0]]))
    e_0 = sp.csc_matrix(np.array([[0.0], [1.0], [0.0]]))
    e_m = sp.csc_matrix(np.array([[0.0], [0.0], [1.0]]))
    Sm_sp = sp.csc_matrix(_SM_R)

    def build_Jm_op(k: int):
        res = None
        for i in range(k):
            term = sp.kron(
                sp.kron(sp.eye(3**i, format="csc"), Sm_sp, format="csc"),
                sp.eye(3**(k - 1 - i), format="csc"),
                format="csc",
            )
            res = term if res is None else (res + term)
        return res

    for k in range(2, N + 1):
        new_U_jj = {}
        for J in range(0, k + 1):
            blocks = []
            if (J - 1) in U_jj:
                blocks.append(sp.kron(U_jj[J - 1], e_p, format="csc"))
            if J >= 1 and J in U_jj:
                c0 = math.sqrt(J / (J + 1.0))
                cp = -math.sqrt(1.0 / (J + 1.0))
                blocks.append(c0 * sp.kron(U_jj[J], e_0, format="csc")
                              + cp * sp.kron(U_jm1[J], e_p, format="csc"))
            if (J + 1) in U_jj:
                j = J + 1
                a = math.sqrt((2 * j - 1.0) / (2 * j + 1.0))
                b = -a / math.sqrt(float(j))
                c = a / math.sqrt(float(j * (2 * j - 1)))
                blocks.append(a * sp.kron(U_jj[j], e_m, format="csc")
                              + b * sp.kron(U_jm1[j], e_0, format="csc")
                              + c * sp.kron(U_jm2[j], e_p, format="csc"))
            if blocks:
                new_U_jj[J] = sp.hstack(blocks, format="csc")
        U_jj = new_U_jj
        if k < N:
            Jm_op = build_Jm_op(k)
            U_jm1 = {}
            U_jm2 = {}
            for J, U in U_jj.items():
                if J >= 1:
                    U_jm1[J] = (Jm_op @ U) / math.sqrt(2.0 * J)
                    U_jm2[J] = (Jm_op @ U_jm1[J]) / math.sqrt(2.0 * (2 * J - 1))
    return {J: U.tocsr() for J, U in U_jj.items()}



def spin1_ops() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    s = 1.0 / np.sqrt(2.0)
    Sx = np.array([[0, s, 0], [s, 0, s], [0, s, 0]], dtype=np.complex128)
    Sy = np.array([[0, -1j * s, 0], [1j * s, 0, -1j * s], [0, 1j * s, 0]], dtype=np.complex128)
    Sz = np.array([[1, 0, 0], [0, 0, 0], [0, 0, -1]], dtype=np.complex128)
    return Sx, Sy, Sz


def two_site_cov3():
    Sx, Sy, Sz = spin1_ops()
    I3 = np.eye(3, dtype=np.complex128)
    I9 = np.eye(9, dtype=np.complex128)
    SdotS = np.kron(Sx, Sx) + np.kron(Sy, Sy) + np.kron(Sz, Sz)
    P0 = (1.0 / 3.0) * (SdotS @ SdotS - I9)
    P1 = 0.5 * (2.0 * I9 - SdotS - SdotS @ SdotS)
    P2 = I9 - P0 - P1
    Ls = []
    for S in (Sx, Sy, Sz):
        Xq = np.kron(S, I3) - np.kron(I3, S)
        Lq = (1.0 / np.sqrt(2.0)) * ((I9 - P2) @ Xq @ P2)
        Ls.append(Lq)
    # Real spherical components in Sz basis:
    Lp1 = -(Ls[0] + 1j * Ls[1]) / np.sqrt(2.0)
    L0 = Ls[2]
    Lm1 = +(Ls[0] - 1j * Ls[1]) / np.sqrt(2.0)
    assert np.max(np.abs(Lp1.imag)) < 1e-14 and np.max(np.abs(L0.imag)) < 1e-14 and np.max(np.abs(Lm1.imag)) < 1e-14
    return SdotS.real, P0.real, P1.real, P2.real, Lp1.real, L0.real, Lm1.real, Ls


def chi3_local() -> np.ndarray:
    """3-site scalar spin chirality chi_{012} = S_0 . (S_1 x S_2) (27x27 pure-imaginary Hermitian)."""
    Sx, Sy, Sz = spin1_ops()
    def s3(A, B, C):
        return np.kron(np.kron(A, B), C)
    chi = (
        s3(Sx, Sy, Sz) - s3(Sx, Sz, Sy)
        + s3(Sy, Sz, Sx) - s3(Sy, Sx, Sz)
        + s3(Sz, Sx, Sy) - s3(Sz, Sy, Sx)
    )
    assert np.linalg.norm(chi - chi.conj().T) < 1e-14
    return chi


def embed_k_site_sparse(op: np.ndarray, sites: tuple[int, ...], N: int) -> sp.csr_matrix:
    """Embed a (3^k x 3^k) operator acting on ordered `sites` into sparse (3^N x 3^N) CSR."""
    k = len(sites)
    d_loc = 3 ** k
    assert op.shape == (d_loc, d_loc)
    d = 3 ** N
    nz_r, nz_c = np.nonzero(np.abs(op) > 1e-15)
    vals = op[nz_r, nz_c]

    pows_s = [3 ** (N - 1 - s) for s in sites]
    r_shift = np.zeros(nz_r.size, dtype=np.int64)
    c_shift = np.zeros(nz_c.size, dtype=np.int64)
    for idx_s, p in enumerate(pows_s):
        div = 3 ** (k - 1 - idx_s)
        r_shift += ((nz_r // div) % 3) * p
        c_shift += ((nz_c // div) % 3) * p

    other_pows = [3 ** (N - 1 - s) for s in range(N) if s not in sites]
    n_oth = len(other_pows)
    idx_oth = np.zeros(3 ** n_oth, dtype=np.int64)
    for pos, p in enumerate(other_pows):
        digit = (np.arange(3 ** n_oth) // (3 ** (n_oth - 1 - pos))) % 3
        idx_oth += digit * p

    rows = (idx_oth[:, None] + r_shift[None, :]).ravel()
    cols = (idx_oth[:, None] + c_shift[None, :]).ravel()
    data = np.broadcast_to(vals[None, :], (idx_oth.size, vals.size)).ravel()
    return sp.csr_matrix((data, (rows, cols)), shape=(d, d))


def build_theta_unitary(N: int) -> sp.csr_matrix:
    """Basis-independent spin time-reversal unitary U_T = kron_{k=0}^{N-1} exp(-i pi S_y).
    In Sz basis, exp(-i pi S_y) = [[0, 0, 1], [0, -1, 0], [1, 0, 0]] (real orthogonal symmetric!).
    Satisfies U_T S_a^* U_T^dag = -S_a for a in {x, y, z}.
    """
    u1 = np.array([[0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]], dtype=np.float64)
    U = sp.csr_matrix(u1)
    for _ in range(N - 1):
        U = sp.kron(U, sp.csr_matrix(u1), format="csr")
    return U


def build_graph_su2_system(N: int, edges: list[tuple[int, int]], prune_tol: float = 1e-15) -> dict:
    """Build exact sparse SU(2) Wigner-Eckart dissipator & bond operators for ANY graph (N, edges)."""
    SdotS, P0, P1, P2, Lp1, L0, Lm1, Ls = two_site_cov3()
    U_jj = build_hw_bases_recursive(N)
    Js = sorted(U_jj.keys())
    mult = {J: U_jj[J].shape[1] for J in Js}
    dim_comm = sum(m * m for m in mult.values())

    # Precompute per-bond sparse projections in commutant: P2_b, P1_b, h_b, and Wigner-Eckart jump R_b
    P2_bonds = []
    P1_bonds = []
    h_bonds = []
    R_bonds = []
    M_J = {J: sp.csr_matrix((mult[J], mult[J]), dtype=np.float64) for J in Js}
    max_tp_err = 0.0

    for (u, v) in edges:
        P2_sp = embed_k_site_sparse(P2, (u, v), N)
        P1_sp = embed_k_site_sparse(P1, (u, v), N)
        h_sp = embed_k_site_sparse(SdotS, (u, v), N)
        Lp1_sp = embed_k_site_sparse(Lp1, (u, v), N)
        L0_sp = embed_k_site_sparse(L0, (u, v), N)
        Lm1_sp = embed_k_site_sparse(Lm1, (u, v), N)

        P2_b, P1_b, h_b, R_b = {}, {}, {}, []
        for J in Js:
            Uj = U_jj[J]
            p2j = (Uj.T @ P2_sp @ Uj).tocsr()
            p2j.data[np.abs(p2j.data) < prune_tol] = 0.0
            p2j.eliminate_zeros()
            P2_b[J] = p2j
            M_J[J] = (M_J[J] + p2j).tocsr()

            p1j = (Uj.T @ P1_sp @ Uj).tocsr()
            p1j.data[np.abs(p1j.data) < prune_tol] = 0.0
            p1j.eliminate_zeros()
            P1_b[J] = p1j

            hj = (Uj.T @ h_sp @ Uj).tocsr()
            hj.data[np.abs(hj.data) < prune_tol] = 0.0
            hj.eliminate_zeros()
            h_b[J] = hj

            tp_acc = sp.csr_matrix((mult[J], mult[J]), dtype=np.float64)
            # J -> J+1
            if (J + 1) in U_jj:
                R = (U_jj[J + 1].T @ Lp1_sp @ Uj).tocsr()
                R.data[np.abs(R.data) < prune_tol] = 0.0
                R.eliminate_zeros()
                if R.nnz:
                    R_b.append((J, J + 1, R, R.T.tocsr()))
                    tp_acc = tp_acc + ((2 * (J + 1) + 1) / (2 * J + 1)) * (R.T @ R)
            # J -> J (only J >= 1)
            if J >= 1:
                R = (np.sqrt((J + 1) / J) * (Uj.T @ L0_sp @ Uj)).tocsr()
                R.data[np.abs(R.data) < prune_tol] = 0.0
                R.eliminate_zeros()
                if R.nnz:
                    R_b.append((J, J, R, R.T.tocsr()))
                    tp_acc = tp_acc + (R.T @ R)
            # J -> J-1 (only J >= 1)
            if (J - 1) in U_jj:
                R = (np.sqrt((2 * J + 1) / (2 * J - 1)) * (U_jj[J - 1].T @ Lm1_sp @ Uj)).tocsr()
                R.data[np.abs(R.data) < prune_tol] = 0.0
                R.eliminate_zeros()
                if R.nnz:
                    R_b.append((J, J - 1, R, R.T.tocsr()))
                    tp_acc = tp_acc + ((2 * (J - 1) + 1) / (2 * J + 1)) * (R.T @ R)
            diff = (tp_acc - p2j).data
            if diff.size:
                max_tp_err = max(max_tp_err, float(np.max(np.abs(diff))))

        P2_bonds.append(P2_b)
        P1_bonds.append(P1_b)
        h_bonds.append(h_b)
        R_bonds.append(R_b)

    assert max_tp_err < 1e-12, f"Wigner-Eckart trace-preservation error too large: {max_tp_err}"
    return {
        "N": N,
        "edges": list(edges),
        "Js": Js,
        "mult": mult,
        "dim_comm": dim_comm,
        "U_jj": U_jj,
        "M_J": M_J,
        "P2_bonds": P2_bonds,
        "P1_bonds": P1_bonds,
        "h_bonds": h_bonds,
        "R_bonds": R_bonds,
        "max_tp_err": max_tp_err,
    }


def project_su2_op_blocks(sys_data: dict, op_sp: sp.csr_matrix, prune_tol: float = 1e-15) -> dict:
    """Project an SU(2)-invariant sparse operator into commutant J-blocks O_J = U_{J,J}^T O U_{J,J}."""
    out = {}
    for J in sys_data["Js"]:
        Uj = sys_data["U_jj"][J]
        blk = (Uj.T @ op_sp @ Uj).tocsr()
        blk.data[np.abs(blk.data) < prune_tol] = 0.0
        blk.eliminate_zeros()
        out[J] = blk
    return out


def build_drive_blocks(sys_data: dict, drive_name: str, core_edge_indices: list[int] | None = None) -> dict:
    """Build exact commutant J-blocks H_J for any Paper III/IV drive protocol on an arbitrary graph."""
    N = sys_data["N"]
    edges = sys_data["edges"]
    Js = sys_data["Js"]
    mult = sys_data["mult"]
    SdotS, _, P1, P2, _, _, _, Ls = two_site_cov3()

    if drive_name == "pure_H0":
        return {J: sp.csr_matrix((mult[J], mult[J]), dtype=np.float64) for J in Js}

    if drive_name == "global_H_XXX":
        return {J: sum(hb[J] for hb in sys_data["h_bonds"]) for J in Js}

    if drive_name == "global_H_land":
        return {J: (5.0 / 3.0) * sum(p1b[J] for p1b in sys_data["P1_bonds"]) for J in Js}

    if drive_name == "core_H_land":
        assert core_edge_indices is not None
        return {J: (5.0 / 3.0) * sum(sys_data["P1_bonds"][i][J] for i in core_edge_indices) for J in Js}

    if drive_name == "core_H_curr":
        assert core_edge_indices is not None
        M_c = {J: sum(sys_data["P2_bonds"][i][J] for i in core_edge_indices) for J in Js}
        Hl_c = {J: (5.0 / 3.0) * sum(sys_data["P1_bonds"][i][J] for i in core_edge_indices) for J in Js}
        return {J: 1j * (M_c[J] @ Hl_c[J] - Hl_c[J] @ M_c[J]) for J in Js}

    if drive_name == "global_H_curr":
        M = sys_data["M_J"]
        Hl = {J: (5.0 / 3.0) * sum(p1b[J] for p1b in sys_data["P1_bonds"]) for J in Js}
        return {J: 1j * (M[J] @ Hl[J] - Hl[J] @ M[J]) for J in Js}

    if drive_name in ("H_sand_native", "H_sand_XXX"):
        B_bonds = sys_data["P1_bonds"] if drive_name == "H_sand_native" else sys_data["h_bonds"]
        out = {J: sp.csr_matrix((mult[J], mult[J]), dtype=np.float64) for J in Js}
        for i, (u1, v1) in enumerate(edges):
            for j, (u2, v2) in enumerate(edges):
                if i == j:
                    continue
                if len({u1, v1} & {u2, v2}) > 0:
                    for J in Js:
                        pa = sys_data["P2_bonds"][i][J]
                        out[J] = (out[J] + pa @ B_bonds[j][J] @ pa).tocsr()
        return out

    if drive_name == "global_Lam_loc":
        L_e = [[embed_k_site_sparse(L, (u, v), N) for L in Ls] for (u, v) in edges]
        H_sp = (5.0 / 3.0) * sum(embed_k_site_sparse(P1, (u, v), N) for (u, v) in edges)
        for i, (u1, v1) in enumerate(edges):
            for j, (u2, v2) in enumerate(edges):
                if i == j:
                    continue
                if len({u1, v1} & {u2, v2}) > 0:
                    for q in range(3):
                        H_sp = H_sp + (L_e[i][q] @ L_e[j][q].conj().T)
        H_sp = (0.5 * (H_sp + H_sp.conj().T)).real.tocsr()
        return project_su2_op_blocks(sys_data, H_sp)

    raise ValueError(f"Unknown drive_name: {drive_name}")


def _pack_unpack_helpers(sys_data: dict):
    Js = sys_data["Js"]
    mult = sys_data["mult"]
    offsets = {}
    pos = 0
    for J in Js:
        offsets[J] = pos
        pos += mult[J] * mult[J]
    dim = pos

    def unpack(v):
        return {J: v[offsets[J]:offsets[J] + mult[J] * mult[J]].reshape(mult[J], mult[J]) for J in Js}

    def pack(Xd, dtype):
        v = np.empty(dim, dtype=dtype)
        for J in Js:
            arr = Xd[J].ravel()
            if dtype == np.float64 and np.iscomplexobj(arr):
                arr = arr.real
            v[offsets[J]:offsets[J] + mult[J] * mult[J]] = arr
        return v

    return offsets, dim, unpack, pack


def apply_bond_D_blocks(sys_data: dict, b_idx: int, Xd: dict) -> dict:
    """Apply single-bond dissipator D_b to commutant blocks Xd."""
    Js = sys_data["Js"]
    Pb = sys_data["P2_bonds"][b_idx]
    Y = {}
    for J in Js:
        p = Pb[J]
        x = Xd[J]
        Y[J] = -0.5 * (p @ x + (p @ x.T).T)
    for (J_src, J_dst, R, RT) in sys_data["R_bonds"][b_idx]:
        Y[J_dst] = Y[J_dst] + R @ (R @ Xd[J_src].T).T
    return Y


def apply_L_blocks(sys_data: dict, H_blocks: dict | None, r: float, Xd: dict, gamma: float = 1.0,
                   H_T_blocks: dict | None = None) -> dict:
    """Apply full Lindbladian L_r(X) = -i r [H, X] + gamma * sum_b D_b(X) in commutant."""
    Js = sys_data["Js"]
    M_J = sys_data["M_J"]
    Y = {}
    for J in Js:
        x = Xd[J]
        m = M_J[J]
        y = -0.5 * gamma * (m @ x + (m @ x.T).T)
        if H_blocks is not None and r != 0.0:
            h = H_blocks[J]
            ht = H_T_blocks[J] if H_T_blocks is not None else h.T
            y = y - 1j * r * (h @ x - (ht @ x.T).T)
        Y[J] = y
    for R_b in sys_data["R_bonds"]:
        for (J_src, J_dst, R, RT) in R_b:
            Y[J_dst] = Y[J_dst] + gamma * (R @ (R @ Xd[J_src].T).T)
    return Y


def apply_J_blocks(sys_data: dict, Xd: dict, gamma: float = 1.0) -> dict:
    """Apply total jump superoperator J(X) = gamma * sum_{b,q} L_{b,q} X L_{b,q}^dag in commutant."""
    Js = sys_data["Js"]
    mult = sys_data["mult"]
    dtype = next(iter(Xd.values())).dtype
    Y = {J: np.zeros((mult[J], mult[J]), dtype=dtype) for J in Js}
    for R_b in sys_data["R_bonds"]:
        for (J_src, J_dst, R, RT) in R_b:
            Y[J_dst] = Y[J_dst] + gamma * (R @ (R @ Xd[J_src].T).T)
    return Y


def materialize_comm_matrix(sys_data: dict, apply_fn, is_complex: bool = False) -> np.ndarray:
    """Materialize exact (dim_comm x dim_comm) matrix for small N (N=4: 91, N=5: 603)."""
    _, dim, unpack, pack = _pack_unpack_helpers(sys_data)
    dtype = np.complex128 if is_complex else np.float64
    M = np.empty((dim, dim), dtype=dtype)
    e = np.zeros(dim, dtype=dtype)
    for k in range(dim):
        e[k] = 1.0
        M[:, k] = pack(apply_fn(unpack(e)), dtype)
        e[k] = 0.0
    return M


def comm_trace(sys_data: dict, Xd: dict) -> complex:
    return sum((2 * J + 1) * np.trace(Xd[J]) for J in sys_data["Js"])


def comm_fro_norm(sys_data: dict, Xd: dict) -> float:
    return float(np.sqrt(sum((2 * J + 1) * float(np.sum(np.abs(Xd[J]) ** 2)) for J in sys_data["Js"])))


def solve_comm_ness(sys_data: dict, H_blocks: dict | None, r: float = 1.0, gamma: float = 1.0,
                    rtol: float = 1e-13, x0_d: dict | None = None) -> dict:
    """Exact rank-1 shifted GMRES NESS solver in SU(2) commutant with unreduced residual,
    per-bond (M_b, W_b, J_b) budget closure, and PSD floor audit.
    """
    Js = sys_data["Js"]
    mult = sys_data["mult"]
    N = sys_data["N"]
    d_full = 3 ** N
    offsets, dim, unpack, pack = _pack_unpack_helpers(sys_data)

    is_real_gen = True
    if H_blocks is not None and r != 0.0:
        for J in Js:
            h = H_blocks[J]
            if np.iscomplexobj(h.data):
                if h.nnz and np.max(np.abs(h.data.real)) > 1e-13:
                    is_real_gen = False
                    break
            else:
                if h.nnz:
                    is_real_gen = False
                    break

    dtype = np.float64 if is_real_gen else np.complex128
    I_blocks = {J: np.eye(mult[J], dtype=dtype) / d_full for J in Js}
    I_vec = pack(I_blocks, dtype)

    H_T_blocks = {J: H_blocks[J].T.tocsr() for J in Js} if (H_blocks is not None and r != 0.0) else None
    # Precompute real skew matrix K_J = -i * H_J when generator is strictly real (avoids complex arithmetic!)
    K_real_blocks = None
    K_real_T_blocks = None
    if is_real_gen and H_blocks is not None and r != 0.0:
        K_real_blocks = {J: (-1j * H_blocks[J]).real.tocsr() for J in Js}
        K_real_T_blocks = {J: K_real_blocks[J].T.tocsr() for J in Js}

    # Diagonal Jacobi preconditioner from -1/2(M_ii + M_jj) - i r (H_ii - H_jj) - 1/d_full
    diag_M = {J: sys_data["M_J"][J].diagonal() for J in Js}
    diag_H = {J: H_blocks[J].diagonal() for J in Js} if (H_blocks is not None and r != 0.0) else None
    inv_diag = np.empty(dim, dtype=dtype)
    for J in Js:
        dm = diag_M[J]
        m = mult[J]
        blk = -0.5 * gamma * (dm[:, None] + dm[None, :]) - (1.0 / d_full)
        if diag_H is not None and not is_real_gen:
            dh = diag_H[J]
            blk = blk - 1j * r * (dh[:, None] - dh[None, :])
        blk = np.where(np.abs(blk) < 1e-3, -1.0, blk)
        inv_diag[offsets[J]:offsets[J] + m * m] = (1.0 / blk).ravel()

    def matvec(v):
        Xd = unpack(v)
        tr_x = comm_trace(sys_data, Xd)
        if K_real_blocks is not None:
            # Real fast path: +r (K X - X K) + D(X)
            Y = {}
            for J in Js:
                x = Xd[J]
                m = sys_data["M_J"][J]
                k = K_real_blocks[J]
                kt = K_real_T_blocks[J]
                Y[J] = -0.5 * gamma * (m @ x + (m @ x.T).T) + r * (k @ x - (kt @ x.T).T)
            for R_b in sys_data["R_bonds"]:
                for (J_src, J_dst, R, RT) in R_b:
                    Y[J_dst] = Y[J_dst] + gamma * (R @ (R @ Xd[J_src].T).T)
            return pack(Y, dtype) - tr_x * I_vec
        Yd = apply_L_blocks(sys_data, H_blocks, r, Xd, gamma=gamma, H_T_blocks=H_T_blocks)
        return pack(Yd, dtype) - tr_x * I_vec

    x0_vec = pack(x0_d, dtype) if x0_d is not None else None
    A_op = LinearOperator((dim, dim), matvec=matvec, dtype=dtype)
    M_op = LinearOperator((dim, dim), matvec=lambda v: inv_diag * v, dtype=dtype)
    sol, info = gmres(A_op, -I_vec, x0=x0_vec, M=M_op, rtol=rtol, atol=1e-15, restart=60, maxiter=400)
    assert info == 0, f"GMRES did not converge: info={info}"

    rho_d = unpack(sol)
    for J in Js:
        rho_d[J] = 0.5 * (rho_d[J] + rho_d[J].conj().T)
    tr_val = float(np.real(comm_trace(sys_data, rho_d)))
    for J in Js:
        rho_d[J] = rho_d[J] / tr_val

    res_d = apply_L_blocks(sys_data, H_blocks, r, rho_d, gamma=gamma)
    unreduced_res = comm_fro_norm(sys_data, res_d)
    min_eig = float(min(np.min(np.linalg.eigvalsh(rho_d[J])) for J in Js))

    # Per-bond M_b, W_b, J_b and exact budget closure
    D_bond_rho = [apply_bond_D_blocks(sys_data, b, rho_d) for b in range(len(sys_data["edges"]))]
    M_b, W_b, J_b = [], [], []
    for b in range(len(sys_data["edges"])):
        pb = sys_data["P2_bonds"][b]
        mb = float(np.real(sum((2 * J + 1) * np.trace(pb[J] @ rho_d[J]) for J in Js)))
        wb = 0.0
        for c in range(len(sys_data["edges"])):
            if c == b:
                continue
            wb += float(np.real(sum((2 * J + 1) * np.trace(pb[J] @ D_bond_rho[c][J]) for J in Js)))
        if H_blocks is not None and r != 0.0:
            jb = float(np.real(sum(
                (2 * J + 1) * np.trace(pb[J] @ (-1j * r * (H_blocks[J] @ rho_d[J] - (H_blocks[J].T @ rho_d[J].T).T)))
                for J in Js
            )))
        else:
            jb = 0.0
        M_b.append(mb)
        W_b.append(wb)
        J_b.append(jb)

    budget_err = max(abs(M_b[b] - W_b[b] - J_b[b]) for b in range(len(M_b)))
    return {
        "rho_d": rho_d,
        "M_bar": float(sum(M_b)),
        "W_tot": float(sum(W_b)),
        "J_tot": float(sum(J_b)),
        "M_b": M_b,
        "W_b": W_b,
        "J_b": J_b,
        "unreduced_res": unreduced_res,
        "budget_err": float(budget_err),
        "min_eig": min_eig,
        "is_real_gen": is_real_gen,
    }


# ---------------------------------------------------------------------------
# Validated Dynamical Jump-Counting Fano Factor Solver (With Mandatory 2-State Check)
# ---------------------------------------------------------------------------
def validate_two_state_fano() -> dict:
    """Mandatory exact 2-state validation of the dynamical jump-counting Fano resolvent formula:
    Two-level atom driven by Rabi frequency Omega with decay rate gamma:
      L(rho) = -i (Omega/2) [sigma_x, rho] + gamma (sigma_- rho sigma_+ - 1/2{sigma_+ sigma_-, rho})
    Exact analytic Mandel Q / Fano factor (classic resonance fluorescence):
      F_exact = 1 - (6 * Omega^2 * gamma^2) / (gamma^2 + 2 Omega^2)^2   (wait: let's verify via tilted generator!)
    Better: check against exact numerical second derivative of the tilted generator lambda(s) = max_eig(L_s)
    AND exact analytic formula F = 1 - (6 * Omega^2 * gamma^2) / (gamma^2 + 2 Omega^2)^2?
    Wait: for resonant driving Delta=0, standard formula is Q = -3 Omega^2 gamma^2 / (gamma^2/4 + ...)?
    Using exact tilted generator L(s) = L_0 + (e^s - 1) J gives the exact ground-truth F = lambda''(0)/lambda'(0)
    independent of convention, AND we also verify the closed-form algebraic expression!
    """
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sm = np.array([[0, 0], [1, 0]], dtype=np.complex128)  # |g><e|
    sp_op = sm.conj().T
    I2 = np.eye(2, dtype=np.complex128)
    Omega, gamma = 1.7, 1.3
    H = 0.5 * Omega * sx
    # Superoperators in C-order: vec(A X B) = (A kron B^T) vec(X)
    L_H = -1j * (np.kron(H, I2) - np.kron(I2, H.T))
    J_sup = gamma * np.kron(sm, sm.conj())
    P_e = sp_op @ sm
    L_D0 = -0.5 * gamma * (np.kron(P_e, I2) + np.kron(I2, P_e.T))
    L_tot = L_H + L_D0 + J_sup

    # Solve steady state via rank-1 shift: (L_tot - |I/2><I|) x = -|I/2>
    e_I = I2.ravel()
    rho_ref = (I2 / 2.0).ravel()
    A_shift = L_tot - np.outer(rho_ref, e_I)
    rho_ss = np.linalg.solve(A_shift, -rho_ref)
    rho_ss /= np.dot(e_I, rho_ss)
    M_bar = float(np.real(np.dot(e_I, J_sup @ rho_ss)))

    # Resolvent formula: F = 1 + (2/M_bar) Re <I| J (-L^+) (J rho_ss - M_bar rho_ss)
    # Note: because A_shift = L_tot - |rho_ref><I|, on any traceless vector v (<I|v>=0),
    # A_shift x = v => L_tot x - (<I|x>) rho_ref = v => taking <I| gives 0 - <I|x> = 0 => <I|x> = 0 AND L_tot x = v!
    # Therefore (-A_shift)^{-1} v = (-L^+) v EXACTLY on the traceless subspace!
    rhs = (J_sup @ rho_ss) - M_bar * rho_ss
    assert abs(np.dot(e_I, rhs)) < 1e-14
    x_sol = np.linalg.solve(A_shift, -rhs)  # solves L_tot x = -rhs with <I|x>=0 => x = (-L^+) rhs!
    assert abs(np.dot(e_I, x_sol)) < 1e-14
    F_resolvent = 1.0 + (2.0 / M_bar) * float(np.real(np.dot(e_I, J_sup @ x_sol)))

    # Independent check 1: Exact analytic resonance fluorescence formula for Delta = 0!
    # Known exact result: <n>/t = gamma * Omega^2 / (gamma^2 + 2 Omega^2),
    # Mandel Q = -6 * gamma^2 * Omega^2 / (gamma^2 + 2 Omega^2)^2, F = 1 + Q!
    F_analytic = 1.0 - (6.0 * gamma**2 * Omega**2) / ((gamma**2 + 2.0 * Omega**2) ** 2)

    # Independent check 2: Tilted generator L(s) = L_tot + (e^s - 1) J_sup finite difference
    def max_ev(s):
        ev = np.linalg.eigvals(L_tot + (np.exp(s) - 1.0) * J_sup)
        return float(np.real(ev[np.argmax(ev.real)]))
    ds = 1e-4
    c1 = (max_ev(ds) - max_ev(-ds)) / (2.0 * ds)
    c2 = (max_ev(ds) - 2.0 * max_ev(0.0) + max_ev(-ds)) / (ds ** 2)
    F_tilted = c2 / c1

    err_ana = abs(F_resolvent - F_analytic)
    err_tilt = abs(F_resolvent - F_tilted)
    assert err_ana < 1e-14 and err_tilt < 1e-7, f"2-state Fano validation failed: {err_ana}, {err_tilt}"
    return {
        "Omega": Omega,
        "gamma": gamma,
        "F_resolvent": F_resolvent,
        "F_analytic": F_analytic,
        "F_tilted_fd": F_tilted,
        "err_vs_analytic": err_ana,
        "err_vs_tilted": err_tilt,
        "pass": True,
    }


def compute_comm_fano(sys_data: dict, H_blocks: dict | None, r: float, ness_res: dict, gamma: float = 1.0) -> float:
    """Compute exact dynamical jump-counting Fano factor in SU(2) commutant using the
    validated rank-1 shifted Drazin resolvent:
      F = 1 + (2/M_bar) Re Tr[ J (-L^+) (J rho* - M_bar rho*) ]
        = 1 - (2/M_bar) Re Tr[ M_hat L^+ (J rho* - M_bar rho*) ].
    """
    Js = sys_data["Js"]
    mult = sys_data["mult"]
    N = sys_data["N"]
    d_full = 3 ** N
    offsets, dim, unpack, pack = _pack_unpack_helpers(sys_data)
    dtype = np.float64 if ness_res["is_real_gen"] else np.complex128
    rho_d = ness_res["rho_d"]
    M_bar = ness_res["M_bar"]
    if M_bar < 1e-14:
        return float("nan")

    J_rho = apply_J_blocks(sys_data, rho_d, gamma=gamma)
    rhs_d = {J: J_rho[J] - M_bar * rho_d[J] for J in Js}
    assert abs(comm_trace(sys_data, rhs_d)) < 1e-12
    rhs_vec = pack(rhs_d, dtype)

    I_blocks = {J: np.eye(mult[J], dtype=dtype) / d_full for J in Js}
    I_vec = pack(I_blocks, dtype)

    diag_M = {J: sys_data["M_J"][J].diagonal() for J in Js}
    inv_diag = np.empty(dim, dtype=dtype)
    for J in Js:
        dm = diag_M[J]
        m = mult[J]
        blk = -0.5 * gamma * (dm[:, None] + dm[None, :]) - (1.0 / d_full)
        blk = np.where(np.abs(blk) < 1e-3, -1.0, blk)
        inv_diag[offsets[J]:offsets[J] + m * m] = (1.0 / blk).ravel()

    def matvec(v):
        Xd = unpack(v)
        tr_x = comm_trace(sys_data, Xd)
        Yd = apply_L_blocks(sys_data, H_blocks, r, Xd, gamma=gamma)
        return pack(Yd, dtype) - tr_x * I_vec

    A_op = LinearOperator((dim, dim), matvec=matvec, dtype=dtype)
    M_op = LinearOperator((dim, dim), matvec=lambda v: inv_diag * v, dtype=dtype)
    # Solve (L - |I/d><I|) x = -rhs  ==>  <I|x> = 0 and L x = -rhs  ==>  x = (-L^+) rhs!
    sol, info = gmres(A_op, -rhs_vec, M=M_op, rtol=1e-12, atol=1e-14, restart=80, maxiter=400)
    assert info == 0, f"Fano GMRES failed: info={info}"
    x_d = unpack(sol)
    assert abs(comm_trace(sys_data, x_d)) < 1e-10
    # Tr(J(x_d)) == Tr(M_hat x_d) (since sum_q L^dag L = P2)! Check both!
    tr_Jx = float(np.real(comm_trace(sys_data, apply_J_blocks(sys_data, x_d, gamma=gamma))))
    tr_Mx = float(np.real(sum((2 * J + 1) * np.trace(sys_data["M_J"][J] @ x_d[J]) for J in Js)))
    assert abs(tr_Jx - gamma * tr_Mx) < 1e-10
    return 1.0 + (2.0 / M_bar) * tr_Jx
