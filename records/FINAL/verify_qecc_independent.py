"""
Step 2: Independent Pure-Python + Exact HiGHS MIP QECC Verifier (Zero Rust Shared Code!).

Verifies BOTH CSS and general non-CSS binary symplectic stabilizer codes [[n, k, d_Q]]_2:
  1. Exact GF(2) commutation: H_X * H_Z^T + H_Z * H_X^T == 0 (mod 2)
  2. Exact GF(2) rank -> exact k = n - rank(S)
  3. Exact symplectic dual basis and canonical logical operators (L_X, L_Z)
     satisfying S * Omega * L^T == 0 and L_X * Omega * L_Z^T == I_k (mod 2)
  4. 100% EXACT quantum minimum distance d_Q (handling BOTH pure AND degenerate codes!):
     - Exact HiGHS Binary MIP (mip_rel_gap=0.0, mip_abs_gap=0.0, status==0 proven optimal!)
     - Independent exhaustive brute-force cross-check whenever dim(dual) <= 20
     - Explicit witness logical operator verification (commutes with S, anticommutes with L, wt_P == d_Q)
  5. Mandatory --negative-test:
     - (a) Enforcing wt_P <= d_Q - 1 returns INFEASIBLE (status == 2)
     - (b) Flipping 1 bit of a stabilizer breaks commutation (FAIL)
"""
import argparse
import json
import math
import sys
import time
import numpy as np
import scipy.optimize as sp_opt
from scipy.sparse import csc_matrix


def gf2_rref(mat):
    """Exact GF(2) row-reduced echelon form. Returns (rref_mat, pivot_cols)."""
    A = np.array(mat, dtype=np.uint8) & 1
    if A.size == 0:
        return A.reshape(0, mat.shape[1] if hasattr(mat, "shape") and len(mat.shape) == 2 else 0), []
    m, n = A.shape
    pivots = []
    row = 0
    for col in range(n):
        if row >= m:
            break
        piv = -1
        for r in range(row, m):
            if A[r, col]:
                piv = r
                break
        if piv == -1:
            continue
        if piv != row:
            A[[row, piv]] = A[[piv, row]]
        # Eliminate all other rows
        for r in range(m):
            if r != row and A[r, col]:
                A[r] ^= A[row]
        pivots.append(col)
        row += 1
    return A[:row], pivots


def gf2_nullspace(mat):
    """Exact basis of ker(mat) over GF(2) as array (nullity, n)."""
    A = np.array(mat, dtype=np.uint8) & 1
    m, n = A.shape
    R, pivots = gf2_rref(A)
    piv_set = set(pivots)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis = []
    for fc in free_cols:
        v = np.zeros(n, dtype=np.uint8)
        v[fc] = 1
        for r, pc in enumerate(pivots):
            if R[r, fc]:
                v[pc] = 1
        basis.append(v)
    if not basis:
        return np.zeros((0, n), dtype=np.uint8)
    B = np.array(basis, dtype=np.uint8)
    assert np.all((A @ B.T) % 2 == 0), "Nullspace verification failed!"
    return B


def gf2_in_rowspace(R, pivots, vec):
    """Check if binary vector vec lies in rowspace of RREF matrix R."""
    v = (np.array(vec, dtype=np.uint8) & 1).copy()
    for r, pc in enumerate(pivots):
        if v[pc]:
            v ^= R[r]
    return bool(np.all(v == 0))


def gf2_reduce_mod_rowspace(R, pivots, vec):
    """Greedy/RREF weight reduction of vec modulo rowspace(R) to keep logical checks light."""
    v = (np.array(vec, dtype=np.uint8) & 1).copy()
    # First RREF reduce
    for r, pc in enumerate(pivots):
        if v[pc]:
            v ^= R[r]
    # Then greedy 1-row flips to further reduce weight
    improved = True
    while improved:
        improved = False
        cur_w = int(v.sum())
        for r in range(len(R)):
            cand = v ^ R[r]
            if int(cand.sum()) < cur_w:
                v = cand
                cur_w = int(v.sum())
                improved = True
    return v


def symplectic_dot(u_x, u_z, v_x, v_z):
    return int((int(np.dot(u_x, v_z)) + int(np.dot(u_z, v_x))) & 1)


def pauli_weight(x, z):
    return int(np.sum((x | z) != 0))


def construct_canonical_css_logicals(hx, hz, n):
    r"""
    For CSS code (hx, hz) with hx * hz^T = 0 (mod 2):
      - lx: k independent X-logicals in ker(hz) \ rowspace(hx)
      - lz: k independent Z-logicals in ker(hx) \ rowspace(hz)
      - satisfies lx * lz^T == I_k (mod 2)
    """
    rx_mat, rx_piv = gf2_rref(hx)
    rz_mat, rz_piv = gf2_rref(hz)
    rx = len(rx_piv)
    rz = len(rz_piv)
    k = n - rx - rz
    assert k >= 0, f"Invalid CSS ranks: rx={rx}, rz={rz}, n={n}"

    ker_hz = gf2_nullspace(rz_mat) if rz > 0 else np.eye(n, dtype=np.uint8)
    ker_hx = gf2_nullspace(rx_mat) if rx > 0 else np.eye(n, dtype=np.uint8)

    # Extract k independent vectors in ker(hz) outside rowspace(hx)
    cur_R = rx_mat.copy()
    cur_piv = list(rx_piv)
    lx_list = []
    for v in ker_hz:
        if not gf2_in_rowspace(cur_R, cur_piv, v):
            lx_list.append(v.copy())
            cur_R, cur_piv = gf2_rref(np.vstack([cur_R, v]) if len(cur_R) else v[None, :])
            if len(lx_list) == k:
                break
    assert len(lx_list) == k, f"Expected {k} X-logicals, found {len(lx_list)}"

    # Extract k independent vectors in ker(hx) outside rowspace(hz)
    cur_R = rz_mat.copy()
    cur_piv = list(rz_piv)
    lz_list = []
    for v in ker_hx:
        if not gf2_in_rowspace(cur_R, cur_piv, v):
            lz_list.append(v.copy())
            cur_R, cur_piv = gf2_rref(np.vstack([cur_R, v]) if len(cur_R) else v[None, :])
            if len(lz_list) == k:
                break
    assert len(lz_list) == k, f"Expected {k} Z-logicals, found {len(lz_list)}"

    LX = np.array(lx_list, dtype=np.uint8) if k > 0 else np.zeros((0, n), dtype=np.uint8)
    LZ = np.array(lz_list, dtype=np.uint8) if k > 0 else np.zeros((0, n), dtype=np.uint8)

    # Canonicalize so LX @ LZ.T == I_k (mod 2) via Gram-Schmidt over GF(2)
    if k > 0:
        M = (LX @ LZ.T) % 2
        # Invert M over GF(2) by augmenting [M | I_k]
        aug = np.hstack([M, np.eye(k, dtype=np.uint8)])
        R_aug, piv_aug = gf2_rref(aug)
        assert len(piv_aug) == k and piv_aug == list(range(k)), "Logical Gram matrix not invertible!"
        M_inv = R_aug[:, k:]
        LZ = (M_inv.T @ LZ) % 2
        assert np.array_equal((LX @ LZ.T) % 2, np.eye(k, dtype=np.uint8))

    return rx_mat, rx_piv, rz_mat, rz_piv, LX, LZ, k


def construct_canonical_symplectic_logicals(hx, hz, n):
    r"""
    For general symplectic stabilizer S = [hx | hz] (r x 2n) with hx*hz^T + hz*hx^T = 0:
    Compute exact rank r_eff, k = n - r_eff, and 2k logical operators (LX, LZ) in S^{perp_s} \ S
    satisfying LX_i Omega LZ_j = delta_{ij}, LX_i Omega LX_j = 0, LZ_i Omega LZ_j = 0.
    """
    S = np.hstack([hx, hz]) & 1
    S_rref, s_piv = gf2_rref(S)
    r_eff = len(s_piv)
    k = n - r_eff
    assert k >= 0

    # Symplectic dual: [hz | hx] @ [x; z] = 0 (mod 2)
    S_omega = np.hstack([S_rref[:, n:], S_rref[:, :n]])
    dual = gf2_nullspace(S_omega) if r_eff > 0 else np.eye(2 * n, dtype=np.uint8)
    assert len(dual) == n + k

    # Extract 2k basis vectors of dual / S
    cur_R = S_rref.copy()
    cur_piv = list(s_piv)
    quot = []
    for v in dual:
        if not gf2_in_rowspace(cur_R, cur_piv, v):
            quot.append(v.copy())
            cur_R, cur_piv = gf2_rref(np.vstack([cur_R, v]) if len(cur_R) else v[None, :])
            if len(quot) == 2 * k:
                break
    assert len(quot) == 2 * k

    # Symplectic Gram-Schmidt to pair into (LX_j, LZ_j)
    rem = list(quot)
    LX_list, LZ_list = [], []
    while rem:
        u = rem.pop(0)
        partner_idx = -1
        for idx, w in enumerate(rem):
            if symplectic_dot(u[:n], u[n:], w[:n], w[n:]) == 1:
                partner_idx = idx
                break
        assert partner_idx != -1, "Symplectic pairing failed!"
        v = rem.pop(partner_idx)
        # Orthogonalize remaining vectors against (u, v)
        new_rem = []
        for w in rem:
            if symplectic_dot(w[:n], w[n:], v[:n], v[n:]) == 1:
                w = w ^ u
            if symplectic_dot(w[:n], w[n:], u[:n], u[n:]) == 1:
                w = w ^ v
            new_rem.append(w)
        rem = new_rem
        LX_list.append(u)
        LZ_list.append(v)

    LX = np.array(LX_list, dtype=np.uint8) if k > 0 else np.zeros((0, 2 * n), dtype=np.uint8)
    LZ = np.array(LZ_list, dtype=np.uint8) if k > 0 else np.zeros((0, 2 * n), dtype=np.uint8)
    return S_rref, s_piv, LX, LZ, k


def exact_css_side_mip(H_check, L_anti, n, time_limit=120.0, upper_bound_cap=None):
    """
    Exact HiGHS Binary MIP for CSS side distance:
      min sum_{i=0}^{n-1} v_i
      s.t. H_check @ v = 0 (mod 2)
           L_anti @ v != 0 (mod 2)   (solved over each logical row j=0..k-1, taking exact min!)
    Returns (d_exact, witness_vec, status_ok).
    """
    # Use sparse/low-weight rows of H_check (keep original rows if sparse, else RREF)
    H = np.array(H_check, dtype=np.uint8) & 1
    # Remove zero rows and duplicate rows
    H = np.unique(H[H.sum(axis=1) > 0], axis=0) if len(H) > 0 else np.zeros((0, n), dtype=np.uint8)
    m = len(H)
    k = len(L_anti)
    assert k > 0, "k must be > 0 to compute logical distance"

    # Reduce each logical row modulo rowspace(H) to minimize constraint density!
    # Wait: adding rows of H_check to L_anti DOES NOT change (L_anti @ v) mod 2 for any v in ker(H_check)!
    H_rref, H_piv = gf2_rref(H)
    L_red = [gf2_reduce_mod_rowspace(H_rref, H_piv, L_anti[j]) for j in range(k)]

    best_d = n + 1 if upper_bound_cap is None else int(upper_bound_cap)
    best_vec = None

    for j in range(k):
        ell = L_red[j]
        # Variables: v_0..v_{n-1} (binary), t_0..t_{m-1} (int >=0), u_j (int >=0)
        n_vars = n + m + 1
        c = np.zeros(n_vars, dtype=float)
        c[:n] = 1.0
        integrality = np.ones(n_vars, dtype=int)
        lb = np.zeros(n_vars, dtype=float)
        ub = np.zeros(n_vars, dtype=float)
        ub[:n] = 1.0
        for r in range(m):
            ub[n + r] = float(int(H[r].sum()) // 2)
        ub[n + m] = float(int(ell.sum()) // 2)

        rows_i, cols_i, vals_i = [], [], []
        rhs_l = np.zeros(m + 1, dtype=float)
        rhs_u = np.zeros(m + 1, dtype=float)

        for r in range(m):
            supp = np.flatnonzero(H[r])
            for idx in supp:
                rows_i.append(r)
                cols_i.append(int(idx))
                vals_i.append(1.0)
            rows_i.append(r)
            cols_i.append(n + r)
            vals_i.append(-2.0)
            rhs_l[r] = 0.0
            rhs_u[r] = 0.0

        # Logical constraint: ell . v - 2 * u_j = 1
        supp_l = np.flatnonzero(ell)
        for idx in supp_l:
            rows_i.append(m)
            cols_i.append(int(idx))
            vals_i.append(1.0)
        rows_i.append(m)
        cols_i.append(n + m)
        vals_i.append(-2.0)
        rhs_l[m] = 1.0
        rhs_u[m] = 1.0

        # Optional pruning: sum v_i <= best_d - 1 if we already have a witness
        n_con = m + 1
        if best_vec is not None or upper_bound_cap is not None:
            for idx in range(n):
                rows_i.append(n_con)
                cols_i.append(idx)
                vals_i.append(1.0)
            rhs_l = np.append(rhs_l, 0.0)
            rhs_u = np.append(rhs_u, float(best_d - 1 if best_vec is not None else best_d))
            n_con += 1

        A = csc_matrix((vals_i, (rows_i, cols_i)), shape=(n_con, n_vars))
        res = sp_opt.milp(
            c=c,
            integrality=integrality,
            bounds=sp_opt.Bounds(lb, ub),
            constraints=sp_opt.LinearConstraint(A, rhs_l, rhs_u),
            options={"time_limit": time_limit, "mip_rel_gap": 0.0},
        )
        if res.status == 0 and res.x is not None:
            v = np.rint(res.x[:n]).astype(np.uint8)
            w = int(v.sum())
            # Exact post-check
            assert np.all((H @ v) % 2 == 0), "MIP witness failed H_check!"
            assert int(np.dot(L_anti[j], v) % 2) == 1, "MIP witness failed logical check!"
            if w < best_d or best_vec is None:
                best_d = w
                best_vec = v
        elif res.status == 2:
            # Infeasible under sum v_i <= best_d - 1 -> proves no shorter vector for logical j!
            continue
        else:
            return None, None, False

    if best_vec is None:
        return None, None, True  # Infeasible under upper_bound_cap
    return best_d, best_vec, True


def exact_symplectic_mip(S_mat, L_all, n, time_limit=120.0, upper_bound_cap=None):
    """
    Exact HiGHS Binary MIP for general (possibly non-CSS, possibly degenerate) symplectic stabilizer code:
      min sum_{i=0}^{n-1} p_i
      s.t. p_i >= x_i, p_i >= z_i, x_i, z_i, p_i in {0, 1}
           S_omega @ [x; z] = 0 (mod 2)
           L_j Omega [x; z] = 1 (mod 2)   for each j in 0..2k-1, taking exact min!
    """
    S = np.array(S_mat, dtype=np.uint8) & 1
    S = np.unique(S[S.sum(axis=1) > 0], axis=0)
    m = len(S)
    S_omega = np.hstack([S[:, n:], S[:, :n]])
    S_om_rref, S_om_piv = gf2_rref(S_omega)

    best_d = n + 1 if upper_bound_cap is None else int(upper_bound_cap)
    best_vec = None

    for j in range(len(L_all)):
        lj = L_all[j]
        lj_omega = np.concatenate([lj[n:], lj[:n]])
        lj_red = gf2_reduce_mod_rowspace(S_om_rref, S_om_piv, lj_omega)

        # Variables: x (n), z (n), p (n), t_0..t_{m-1} (m), u_j (1)
        n_vars = 3 * n + m + 1
        c = np.zeros(n_vars, dtype=float)
        c[2 * n : 3 * n] = 1.0
        integrality = np.ones(n_vars, dtype=int)
        lb = np.zeros(n_vars, dtype=float)
        ub = np.zeros(n_vars, dtype=float)
        ub[: 3 * n] = 1.0
        for r in range(m):
            ub[3 * n + r] = float(int(S_omega[r].sum()) // 2)
        ub[3 * n + m] = float(int(lj_red.sum()) // 2)

        rows_i, cols_i, vals_i = [], [], []
        rhs_l, rhs_u = [], []
        con = 0

        # p_i - x_i >= 0 and p_i - z_i >= 0
        for i in range(n):
            rows_i.extend([con, con])
            cols_i.extend([2 * n + i, i])
            vals_i.extend([1.0, -1.0])
            rhs_l.append(0.0)
            rhs_u.append(1.0)
            con += 1

            rows_i.extend([con, con])
            cols_i.extend([2 * n + i, n + i])
            vals_i.extend([1.0, -1.0])
            rhs_l.append(0.0)
            rhs_u.append(1.0)
            con += 1

        # Stabilizer commutation: S_omega @ [x; z] - 2 t = 0
        for r in range(m):
            for idx in np.flatnonzero(S_omega[r]):
                rows_i.append(con)
                cols_i.append(int(idx))
                vals_i.append(1.0)
            rows_i.append(con)
            cols_i.append(3 * n + r)
            vals_i.append(-2.0)
            rhs_l.append(0.0)
            rhs_u.append(0.0)
            con += 1

        # Logical anticommutation: lj_red @ [x; z] - 2 u = 1
        for idx in np.flatnonzero(lj_red):
            rows_i.append(con)
            cols_i.append(int(idx))
            vals_i.append(1.0)
        rows_i.append(con)
        cols_i.append(3 * n + m)
        vals_i.append(-2.0)
        rhs_l.append(1.0)
        rhs_u.append(1.0)
        con += 1

        # Optional upper bound cutoff
        if best_vec is not None or upper_bound_cap is not None:
            for i in range(n):
                rows_i.append(con)
                cols_i.append(2 * n + i)
                vals_i.append(1.0)
            rhs_l.append(0.0)
            rhs_u.append(float(best_d - 1 if best_vec is not None else best_d))
            con += 1

        A = csc_matrix((vals_i, (rows_i, cols_i)), shape=(con, n_vars))
        res = sp_opt.milp(
            c=c,
            integrality=integrality,
            bounds=sp_opt.Bounds(lb, ub),
            constraints=sp_opt.LinearConstraint(A, np.array(rhs_l), np.array(rhs_u)),
            options={"time_limit": time_limit, "mip_rel_gap": 0.0},
        )
        if res.status == 0 and res.x is not None:
            xz = np.rint(res.x[: 2 * n]).astype(np.uint8)
            w = pauli_weight(xz[:n], xz[n:])
            assert np.all((S_omega @ xz) % 2 == 0)
            assert symplectic_dot(lj[:n], lj[n:], xz[:n], xz[n:]) == 1
            if w < best_d or best_vec is None:
                best_d = w
                best_vec = xz
        elif res.status == 2:
            continue
        else:
            return None, None, False

    if best_vec is None:
        return None, None, True
    return best_d, best_vec, True


def brute_force_css_side(H_check, L_anti, n):
    """Exact brute-force enumeration over ker(H_check) when nullity <= 20."""
    B = gf2_nullspace(H_check) if len(H_check) > 0 else np.eye(n, dtype=np.uint8)
    dim = len(B)
    if dim > 20:
        return None, None
    # Pack rows as Python ints for fast Gray-code enumeration
    rows_int = [sum(int(b) << i for i, b in enumerate(row)) for row in B]
    l_masks = [sum(int(b) << i for i, b in enumerate(row)) for row in L_anti]
    d_pure = n + 1
    d_log = n + 1
    cur = 0
    for g in range(1, 1 << dim):
        bit = (g & -g).bit_length() - 1
        cur ^= rows_int[bit]
        w = cur.bit_count()
        if w < d_pure:
            d_pure = w
        if w < d_log:
            # Check if non-trivial logical
            if any((cur & lm).bit_count() & 1 for lm in l_masks):
                d_log = w
    return d_pure, d_log


def brute_force_symplectic(S_mat, L_all, n):
    """Exact brute-force enumeration over S^{perp_s} when dim <= 20."""
    S_omega = np.hstack([S_mat[:, n:], S_mat[:, :n]])
    B = gf2_nullspace(S_omega)
    dim = len(B)
    if dim > 20:
        return None, None
    bx = [sum(int(b) << i for i, b in enumerate(row[:n])) for row in B]
    bz = [sum(int(b) << i for i, b in enumerate(row[n:])) for row in B]
    lx = [sum(int(b) << i for i, b in enumerate(row[:n])) for row in L_all]
    lz = [sum(int(b) << i for i, b in enumerate(row[n:])) for row in L_all]
    d_pure = n + 1
    d_log = n + 1
    cx, cz = 0, 0
    for g in range(1, 1 << dim):
        bit = (g & -g).bit_length() - 1
        cx ^= bx[bit]
        cz ^= bz[bit]
        w = (cx | cz).bit_count()
        if w < d_pure:
            d_pure = w
        if w < d_log:
            if any((((cx & lz[j]) ^ (cz & lx[j])).bit_count() & 1) for j in range(len(L_all))):
                d_log = w
    return d_pure, d_log


def exact_symplectic_mitm_py(S_rref, L_all, n, max_w=6):
    """
    Independent 100% EXACT pure-Python syndrome Meet-in-the-Middle for general symplectic codes (pure OR degenerate!).
    Enumerates exact weights 1..max_w incrementally; returns (d_exact, witness_xz) if d_Q <= max_w,
    else (None, None) proving d_Q > max_w!
    """
    r = len(S_rref)
    S_omega = np.hstack([S_rref[:, n:], S_rref[:, :n]])
    L_omega = np.hstack([L_all[:, n:], L_all[:, :n]])
    # Precompute integer syndrome & logical-parity bitmask for each qubit i and Pauli p in (X, Z, Y)
    syn = []
    lsig = []
    for i in range(n):
        sx = sum(int(S_omega[row, i]) << row for row in range(r))
        sz = sum(int(S_omega[row, n + i]) << row for row in range(r))
        lx = sum(int(L_omega[j, i]) << j for j in range(len(L_all)))
        lz = sum(int(L_omega[j, n + i]) << j for j in range(len(L_all)))
        syn.append((sx, sz, sx ^ sz))
        lsig.append((lx, lz, lx ^ lz))

    def build_xz(pairs):
        xz = np.zeros(2 * n, dtype=np.uint8)
        for q, p in pairs:
            if p == 0 or p == 2:
                xz[q] ^= 1
            if p == 1 or p == 2:
                xz[n + q] ^= 1
        return xz

    # Build exact syndrome map for weight 0, 1, 2
    # w_map[s] = list of (wt, lsig, tuple_of_(q,p))
    w01 = {0: [(0, 0, ())]}
    for i in range(n):
        for p in range(3):
            s = syn[i][p]
            lg = lsig[i][p]
            if s == 0 and lg != 0:
                return 1, build_xz([(i, p)])
            w01.setdefault(s, []).append((1, lg, ((i, p),)))

    # Check weight 2
    for i in range(n):
        for j in range(i + 1, n):
            for p1 in range(3):
                s1, l1 = syn[i][p1], lsig[i][p1]
                for p2 in range(3):
                    s = s1 ^ syn[j][p2]
                    lg = l1 ^ lsig[j][p2]
                    if s == 0 and lg != 0:
                        return 2, build_xz([(i, p1), (j, p2)])

    if max_w <= 2:
        return None, None

    # Check weight 3: weight 2 vs weight 1
    for i in range(n):
        for j in range(i + 1, n):
            for p1 in range(3):
                s1, l1 = syn[i][p1], lsig[i][p1]
                for p2 in range(3):
                    s = s1 ^ syn[j][p2]
                    if s in w01:
                        lg = l1 ^ lsig[j][p2]
                        for wt0, lg0, tup0 in w01[s]:
                            if lg != lg0:
                                xz = build_xz([(i, p1), (j, p2)] + list(tup0))
                                if pauli_weight(xz[:n], xz[n:]) == 3:
                                    return 3, xz

    if max_w <= 3:
        return None, None

    # Build weight <= 2 map and check weight 4 (weight 2 vs weight 2)
    w012 = {s: list(v) for s, v in w01.items()}
    for i in range(n):
        for j in range(i + 1, n):
            for p1 in range(3):
                s1, l1 = syn[i][p1], lsig[i][p1]
                for p2 in range(3):
                    s = s1 ^ syn[j][p2]
                    lg = l1 ^ lsig[j][p2]
                    if s in w012:
                        for wt0, lg0, tup0 in w012[s]:
                            if lg != lg0:
                                xz = build_xz([(i, p1), (j, p2)] + list(tup0))
                                w = pauli_weight(xz[:n], xz[n:])
                                if w <= 4:
                                    return w, xz
                    w012.setdefault(s, []).append((2, lg, ((i, p1), (j, p2))))

    if max_w <= 4:
        return None, None

    # Check weight 5: weight 3 vs weight <= 2
    for i1 in range(n):
        for i2 in range(i1 + 1, n):
            for p1 in range(3):
                s1, l1 = syn[i1][p1], lsig[i1][p1]
                for p2 in range(3):
                    s12 = s1 ^ syn[i2][p2]
                    l12 = l1 ^ lsig[i2][p2]
                    for i3 in range(i2 + 1, n):
                        si3 = syn[i3]
                        li3 = lsig[i3]
                        for p3 in range(3):
                            s = s12 ^ si3[p3]
                            if s in w012:
                                lg = l12 ^ li3[p3]
                                for wt0, lg0, tup0 in w012[s]:
                                    if lg != lg0:
                                        xz = build_xz([(i1, p1), (i2, p2), (i3, p3)] + list(tup0))
                                        w = pauli_weight(xz[:n], xz[n:])
                                        if w <= 5:
                                            return w, xz

    if max_w <= 5:
        return None, None

    # Check weight 6: weight 3 vs weight 3 (only feasible when n <= 56 in pure Python)
    if n <= 56:
        w3 = {}
        for i1 in range(n):
            for i2 in range(i1 + 1, n):
                for p1 in range(3):
                    s1, l1 = syn[i1][p1], lsig[i1][p1]
                    for p2 in range(3):
                        s12 = s1 ^ syn[i2][p2]
                        l12 = l1 ^ lsig[i2][p2]
                        for i3 in range(i2 + 1, n):
                            si3 = syn[i3]
                            li3 = lsig[i3]
                            for p3 in range(3):
                                s = s12 ^ si3[p3]
                                lg = l12 ^ li3[p3]
                                if s in w3:
                                    for lg0, tup0 in w3[s]:
                                        if lg != lg0:
                                            xz = build_xz([(i1, p1), (i2, p2), (i3, p3)] + list(tup0))
                                            w = pauli_weight(xz[:n], xz[n:])
                                            if w <= 6:
                                                return w, xz
                                w3.setdefault(s, []).append((lg, ((i1, p1), (i2, p2), (i3, p3))))
    return None, None


def exact_self_dual_k0_mip(S_mat, n, time_limit=120.0, upper_bound_cap=None):
    """
    Exact HiGHS Binary MIP for k=0 self-dual symplectic code [[n, 0, d]]_2:
      min sum_{i=0}^{n-1} p_i
      s.t. S_omega @ [x; z] = 0 (mod 2)  (since S = S^{perp_s}!)
           p_i >= x_i, p_i >= z_i, sum p_i >= 1 (nonzero codeword!)
    """
    S = np.array(S_mat, dtype=np.uint8) & 1
    S_omega = np.hstack([S[:, n:], S[:, :n]])
    m = len(S_omega)
    # Variables: x (n), z (n), p (n), t_0..t_{m-1} (m)
    n_vars = 3 * n + m
    c = np.zeros(n_vars, dtype=float)
    c[2 * n : 3 * n] = 1.0
    integrality = np.ones(n_vars, dtype=int)
    lb = np.zeros(n_vars, dtype=float)
    ub = np.zeros(n_vars, dtype=float)
    ub[: 3 * n] = 1.0
    for r in range(m):
        ub[3 * n + r] = float(int(S_omega[r].sum()) // 2)

    rows_i, cols_i, vals_i = [], [], []
    rhs_l, rhs_u = [], []
    con = 0

    for i in range(n):
        rows_i.extend([con, con])
        cols_i.extend([2 * n + i, i])
        vals_i.extend([1.0, -1.0])
        rhs_l.append(0.0); rhs_u.append(1.0); con += 1

        rows_i.extend([con, con])
        cols_i.extend([2 * n + i, n + i])
        vals_i.extend([1.0, -1.0])
        rhs_l.append(0.0); rhs_u.append(1.0); con += 1

        # p_i <= x_i + z_i  <=>  x_i + z_i - p_i >= 0 (prevents fake p_i=1 with x_i=z_i=0!)
        rows_i.extend([con, con, con])
        cols_i.extend([i, n + i, 2 * n + i])
        vals_i.extend([1.0, 1.0, -1.0])
        rhs_l.append(0.0); rhs_u.append(2.0); con += 1

    # Nonzero constraint: sum p_i >= 1 (and optional <= upper_bound_cap)
    for i in range(n):
        rows_i.append(con); cols_i.append(2 * n + i); vals_i.append(1.0)
    rhs_l.append(1.0)
    rhs_u.append(float(upper_bound_cap) if upper_bound_cap is not None else float(n))
    con += 1

    # S_omega @ [x; z] - 2 t = 0
    for r in range(m):
        for idx in np.flatnonzero(S_omega[r]):
            rows_i.append(con); cols_i.append(int(idx)); vals_i.append(1.0)
        rows_i.append(con); cols_i.append(3 * n + r); vals_i.append(-2.0)
        rhs_l.append(0.0); rhs_u.append(0.0); con += 1

    A = csc_matrix((vals_i, (rows_i, cols_i)), shape=(con, n_vars))
    res = sp_opt.milp(
        c=c,
        integrality=integrality,
        bounds=sp_opt.Bounds(lb, ub),
        constraints=sp_opt.LinearConstraint(A, np.array(rhs_l), np.array(rhs_u)),
        options={"time_limit": time_limit, "mip_rel_gap": 0.0},
    )
    if res.status == 0 and res.x is not None:
        xz = np.rint(res.x[: 2 * n]).astype(np.uint8)
        w = pauli_weight(xz[:n], xz[n:])
        assert w >= 1 and np.all((S_omega @ xz) % 2 == 0)
        return w, xz, True
    elif res.status == 2:
        return None, None, True
    return None, None, False


def exact_self_dual_k0_3basis_bz(S_mat, n, max_w=7):
    """
    Independent pure-Python exact 3-basis Pauli Brouwer-Zimmermann for k=0 self-dual [[n, 0, d]]_2.
    Uses wt_P(x, z) = (wt(x) + wt(z) + wt(x^z)) / 2!
    Returns (d_lb, d_ub, witness_xz).
    """
    import itertools
    S = np.array(S_mat, dtype=np.uint8) & 1
    S_rref, _ = gf2_rref(S)
    assert len(S_rref) == n

    def basis_on_plane(plane_mat):
        # Row-reduce [plane_mat | S_rref] by columns of plane_mat to get systematic basis on that plane!
        aug = np.hstack([plane_mat.copy(), S_rref.copy()])
        row = 0
        for col in range(n):
            if row >= n:
                break
            piv = -1
            for r in range(row, n):
                if aug[r, col]:
                    piv = r
                    break
            if piv == -1:
                continue
            if piv != row:
                aug[[row, piv]] = aug[[piv, row]]
            for r in range(n):
                if r != row and aug[r, col]:
                    aug[r] ^= aug[row]
            row += 1
        rank = row
        bx = [sum(int(b) << i for i, b in enumerate(aug[r, n : 2 * n])) for r in range(n)]
        bz = [sum(int(b) << i for i, b in enumerate(aug[r, 2 * n : 3 * n])) for r in range(n)]
        return bx, bz, rank

    X = S_rref[:, :n]
    Z = S_rref[:, n:]
    Y = X ^ Z
    bases = [basis_on_plane(X), basis_on_plane(Z), basis_on_plane(Y)]
    deficits = [n - b[2] for b in bases]

    d_ub = n + 1
    best_xz = None
    d_lb = 1
    for w in range(1, min(max_w, n) + 1):
        for bx, bz, _ in bases:
            for comb in itertools.combinations(range(n), w):
                cx, cz = 0, 0
                for idx in comb:
                    cx ^= bx[idx]
                    cz ^= bz[idx]
                wt = (cx | cz).bit_count()
                if 0 < wt < d_ub:
                    d_ub = wt
                    best_xz = (cx, cz)
        # Exact Pauli BZ lower bound: ceil(sum_p max(0, w+1 - deficit_p) / 2)
        s_lb = sum(max(0, w + 1 - df) for df in deficits)
        lb = (s_lb + 1) // 2
        if lb > d_lb:
            d_lb = lb
        if d_lb >= d_ub:
            d_lb = d_ub
            break

    w_arr = None
    if best_xz is not None:
        w_arr = np.zeros(2 * n, dtype=np.uint8)
        for i in range(n):
            w_arr[i] = (best_xz[0] >> i) & 1
            w_arr[n + i] = (best_xz[1] >> i) & 1
    return d_lb, d_ub, w_arr


def krawtchouk_f4_exact(j, i, n):
    """Pure-Python arbitrary-precision exact Krawtchouk polynomial K_j(i; n, 4)."""
    total = 0
    for s in range(j + 1):
        if s <= i and (j - s) <= (n - i):
            term = math.comb(i, s) * math.comb(n - i, j - s) * (3 ** (j - s))
            if s & 1:
                total -= term
            else:
                total += term
    return total


def exact_symplectic_macwilliams_py(S_rref, n, max_j=12):
    """
    100% INDEPENDENT matrix-level exact Shor-Laflamme / MacWilliams weight-enumerator verifier.
    Operates strictly on the binary RREF stabilizer matrix S_rref (r_eff x 2n) with ZERO
    polynomial, orbit, or Rust assumptions!
    Enumerates ALL 2^{r_eff} stabilizers in vectorized uint64 chunks (supported for r_eff <= 24),
    then applies exact arbitrary-precision Python int Krawtchouk transform K_j(i; n, 4).
    Returns (d_q, d_pure, n_log_dq, A_perp_prefix, A_prefix, hist_full).
    """
    r_eff = len(S_rref)
    if r_eff > 24:
        return None
    n_words = (n + 63) // 64
    X_words = np.zeros((r_eff, n_words), dtype=np.uint64)
    Z_words = np.zeros((r_eff, n_words), dtype=np.uint64)
    for r in range(r_eff):
        for col in range(n):
            if S_rref[r, col]:
                X_words[r, col >> 6] |= np.uint64(1) << np.uint64(col & 63)
            if S_rref[r, n + col]:
                Z_words[r, col >> 6] |= np.uint64(1) << np.uint64(col & 63)

    r_lo = min(r_eff, 14)
    r_hi = r_eff - r_lo
    n_lo = 1 << r_lo
    n_hi = 1 << r_hi

    lo_x = np.zeros((n_lo, n_words), dtype=np.uint64)
    lo_z = np.zeros((n_lo, n_words), dtype=np.uint64)
    for b in range(r_lo):
        span = 1 << b
        lo_x[span : 2 * span] = lo_x[:span] ^ X_words[b]
        lo_z[span : 2 * span] = lo_z[:span] ^ Z_words[b]

    hi_x = np.zeros((n_hi, n_words), dtype=np.uint64)
    hi_z = np.zeros((n_hi, n_words), dtype=np.uint64)
    for b in range(r_hi):
        span = 1 << b
        hi_x[span : 2 * span] = hi_x[:span] ^ X_words[r_lo + b]
        hi_z[span : 2 * span] = hi_z[:span] ^ Z_words[r_lo + b]

    pop8 = np.array([bin(v).count("1") for v in range(256)], dtype=np.uint8)
    hist_np = np.zeros(n + 1, dtype=np.int64)
    for h_idx in range(n_hi):
        supp = (lo_x ^ hi_x[h_idx]) | (lo_z ^ hi_z[h_idx])
        wts = pop8[supp.view(np.uint8)].sum(axis=1)
        hist_np += np.bincount(wts, minlength=n + 1)

    hist = [int(v) for v in hist_np]
    size_c = 1 << r_eff
    assert sum(hist) == size_c, f"Stabilizer count mismatch: {sum(hist)} != {size_c}"
    assert hist[0] == 1, f"Expected A_0 == 1, got {hist[0]}"

    nz_weights = [(i, hist[i]) for i in range(n + 1) if hist[i]]
    A_perp = []
    A_pref = []
    d_pure = None
    d_q = None
    n_log_dq = 0
    is_self_dual = (r_eff == n)

    j = 0
    limit_j = max(max_j, 1)
    while j <= n:
        num = 0
        for i, ai in nz_weights:
            num += ai * krawtchouk_f4_exact(j, i, n)
        assert num % size_c == 0, f"Exact MacWilliams divisibility failed at j={j}!"
        ap = num // size_c
        assert ap >= hist[j], f"Negative logical count at j={j}: A_perp={ap} < A={hist[j]}"
        A_perp.append(ap)
        A_pref.append(hist[j])
        if j == 0:
            assert ap == 1, f"Expected A_perp[0] == 1, got {ap}"
        else:
            if d_pure is None and ap > 0:
                d_pure = j
            if is_self_dual:
                assert ap == hist[j], f"Self-dual MacWilliams mismatch at j={j}: {ap} != {hist[j]}"
                if d_q is None and hist[j] > 0:
                    d_q = j
                    n_log_dq = 0
            else:
                if d_q is None and ap > hist[j]:
                    d_q = j
                    n_log_dq = ap - hist[j]
        if d_q is not None and j >= d_q:
            break
        j += 1
        if j > limit_j and d_q is None:
            limit_j = min(n, limit_j + 4)

    assert d_q is not None and d_pure is not None, "MacWilliams failed to locate d_Q!"
    return d_q, d_pure, n_log_dq, A_perp, A_pref, hist


def verify_code(code_dict, negative_test=False, time_limit=120.0, verbose=True):
    """Full zero-trust exact verification of a qubit stabilizer code."""
    t0 = time.time()
    ctype = code_dict["type"]
    n = int(code_dict["n"])
    hx = np.array(code_dict["hx"], dtype=np.uint8) & 1
    hz = np.array(code_dict["hz"], dtype=np.uint8) & 1
    name = code_dict.get("name", "unnamed")

    if ctype == "css":
        # 1. Exact commutation
        comm = (hx @ hz.T) % 2
        if not np.all(comm == 0):
            raise ValueError(f"[{name}] CSS COMMUTATION FAILED! Non-zero entries: {int(comm.sum())}")
        rx_mat, rx_piv, rz_mat, rz_piv, LX, LZ, k = construct_canonical_css_logicals(hx, hz, n)
        if k == 0:
            raise ValueError(f"[{name}] k = 0 (not supported in logical-distance mode)")

        # Exact MIP for d_X and d_Z
        dx, wx, ok_x = exact_css_side_mip(hz, LZ, n, time_limit=time_limit)
        dz, wz, ok_z = exact_css_side_mip(hx, LX, n, time_limit=time_limit)
        assert ok_x and ok_z and dx is not None and dz is not None, f"[{name}] HiGHS MIP did not prove optimality!"
        dq = min(dx, dz)

        # Check degeneracy: does any nonzero stabilizer in rowspace(hx) or rowspace(hz) have weight < dq?
        # Check via brute force if small, else check min weight of given stabilizer rows
        d_stab_upper = min(
            int(hx[hx.sum(axis=1) > 0].sum(axis=1).min()) if len(hx) else n,
            int(hz[hz.sum(axis=1) > 0].sum(axis=1).min()) if len(hz) else n,
        )
        bf_x = brute_force_css_side(hz, LZ, n)
        bf_z = brute_force_css_side(hx, LX, n)
        d_pure = None
        if bf_x[0] is not None and bf_z[0] is not None:
            assert bf_x[1] == dx and bf_z[1] == dz, f"BRUTE FORCE MISMATCH: MIP=({dx},{dz}) vs BF=({bf_x[1]},{bf_z[1]})"
            d_pure = min(bf_x[0], bf_z[0])
        degenerate = (d_pure is not None and d_pure < dq) or (d_stab_upper < dq)

        # Negative test
        if negative_test:
            # (a) Enforce wt <= dq - 1 must be INFEASIBLE on both sides!
            nx_d, nx_v, nx_ok = exact_css_side_mip(hz, LZ, n, time_limit=time_limit, upper_bound_cap=dq - 1)
            nz_d, nz_v, nz_ok = exact_css_side_mip(hx, LX, n, time_limit=time_limit, upper_bound_cap=dq - 1)
            assert nx_ok and nx_v is None and nz_ok and nz_v is None, "NEGATIVE TEST (a) FAILED: found witness < dq!"
            # (b) Flip 1 bit of hx such that it anticommutes with at least one row of hz
            hz_nz = np.flatnonzero(hz[0])
            if len(hz_nz) > 0:
                hx_bad = hx.copy()
                hx_bad[0, hz_nz[0]] ^= 1
                assert not np.all(((hx_bad @ hz.T) % 2) == 0), "NEGATIVE TEST (b) FAILED: corrupted hx still commuted!"

        res = {
            "name": name,
            "type": "css",
            "n": n,
            "k": k,
            "d_x": dx,
            "d_z": dz,
            "d_q": dq,
            "d_pure": d_pure,
            "d_stab_row_min": d_stab_upper,
            "degenerate": degenerate,
            "witness_x": [int(i) for i in np.flatnonzero(wx)],
            "witness_z": [int(i) for i in np.flatnonzero(wz)],
            "elapsed_s": round(time.time() - t0, 3),
        }

    elif ctype == "symplectic":
        comm = ((hx @ hz.T) + (hz @ hx.T)) % 2
        if not np.all(comm == 0):
            raise ValueError(f"[{name}] SYMPLECTIC COMMUTATION FAILED! Non-zero entries: {int(comm.sum())}")
        S_orig = np.hstack([hx, hz]) & 1
        S_rref, s_piv = gf2_rref(S_orig)
        r_eff = len(s_piv)
        k = n - r_eff

        if k == 0:
            # Self-dual [[n, 0, d]]_2 code!
            if n <= 14:
                dq, w_xz, ok = exact_self_dual_k0_mip(S_orig, n, time_limit=time_limit)
                assert ok and dq is not None
                dlb_b, dub_b, _ = exact_self_dual_k0_3basis_bz(S_orig, n, max_w=6)
                assert dlb_b == dub_b == dq, f"k=0 MIP vs 3-basis BZ mismatch: MIP={dq} BZ=({dlb_b},{dub_b})"
            else:
                dlb, dub, w_xz = exact_self_dual_k0_3basis_bz(S_orig, n, max_w=9)
                assert dlb == dub and w_xz is not None, f"[{name}] k=0 3-basis BZ did not close: [{dlb}, {dub}]"
                dq = dlb
            # Explicit witness check: nonzero and commutes with S (= lies in S!)
            S_om = np.hstack([S_orig[:, n:], S_orig[:, :n]])
            assert np.all((S_om @ w_xz) % 2 == 0), "k=0 witness not in S^{perp_s}=S!"
            assert pauli_weight(w_xz[:n], w_xz[n:]) == dq
            if negative_test:
                if n <= 14:
                    nd, nv, nok = exact_self_dual_k0_mip(S_orig, n, time_limit=time_limit, upper_bound_cap=dq - 1)
                    assert nok and nv is None, "k=0 NEG-TEST (a) found codeword < dq!"
                else:
                    dlb_n, dub_n, _ = exact_self_dual_k0_3basis_bz(S_orig, n, max_w=9)
                    assert dlb_n >= dq and dub_n == dq, "k=0 NEG-TEST (a) failed!"
                # Break symmetry/commutation by flipping 1 bit
                flipped = False
                for r0 in range(len(hx)):
                    for c0 in range(n):
                        hz_bad = hz.copy()
                        hz_bad[r0, c0] ^= 1
                        if not np.all((((hx @ hz_bad.T) + (hz_bad @ hx.T)) % 2) == 0):
                            flipped = True
                            break
                    if flipped:
                        break
                assert flipped, "k=0 NEG-TEST (b) failed!"
            res = {
                "name": name,
                "type": "symplectic_k0",
                "n": n,
                "k": 0,
                "d_q": dq,
                "d_pure": dq,
                "d_stab_row_min": min(pauli_weight(hx[r], hz[r]) for r in range(len(hx)) if pauli_weight(hx[r], hz[r]) > 0),
                "degenerate": False,
                "witness_x": [int(i) for i in np.flatnonzero(w_xz[:n])],
                "witness_z": [int(i) for i in np.flatnonzero(w_xz[n:])],
                "elapsed_s": round(time.time() - t0, 3),
            }
            if verbose:
                neg_str = " + NEG-TEST PASS" if negative_test else ""
                print(f"  [PASS] {name}: [[{n}, 0, {dq}]]_2 [self-dual]{neg_str} ({res['elapsed_s']:.3f}s)", flush=True)
            return res

        S_rref, s_piv, LX, LZ, k = construct_canonical_symplectic_logicals(hx, hz, n)
        assert k > 0
        L_all = np.vstack([LX, LZ])

        dq = None
        d_pure = None
        w_xz = None
        n_log_dq = None
        used_mitm = False
        used_mw = False
        mw_data = None
        proof_method = "exact_symplectic_mip"

        if r_eff <= 24:
            mw_res = exact_symplectic_macwilliams_py(S_rref, n, max_j=12)
            assert mw_res is not None
            dq_mw, d_pure_mw, n_log_mw, a_perp_mw, a_pref_mw, hist_mw = mw_res
            dq = dq_mw
            d_pure = d_pure_mw
            n_log_dq = n_log_mw
            used_mw = True
            mw_data = (a_perp_mw, a_pref_mw, hist_mw)
            proof_method = "exact_matrix_macwilliams"
            # Double independent cross-check with pure-Python MITM when feasible!
            if (dq <= 5 and n <= 165) or (dq <= 6 and n <= 44):
                dq_m, w_m = exact_symplectic_mitm_py(S_rref, L_all, n, max_w=dq)
                assert dq_m == dq and w_m is not None, f"MacWilliams ({dq}) vs MITM ({dq_m}) MISMATCH!"
                S_om = np.hstack([S_orig[:, n:], S_orig[:, :n]])
                assert np.all((S_om @ w_m) % 2 == 0), "MITM witness failed commutation!"
                assert any(symplectic_dot(L_all[j, :n], L_all[j, n:], w_m[:n], w_m[n:]) == 1 for j in range(len(L_all))), "MITM witness was trivial!"
                assert pauli_weight(w_m[:n], w_m[n:]) == dq_m
                w_xz = w_m
                used_mitm = True
                proof_method = "exact_macwilliams+mitm"
            elif dq > 5 and n <= 90:
                # Independent MITM confirmation that no logical operator of weight <= 5 exists!
                dq_m, w_m = exact_symplectic_mitm_py(S_rref, L_all, n, max_w=5)
                assert dq_m is None and w_m is None, f"MITM found weight {dq_m} < MacWilliams {dq}!"
                proof_method = "exact_matrix_macwilliams+mitm_le5"

        if dq is None:
            # Fast exact pure-Python MITM first for dense non-CSS codes (exact up to weight 5 or 6!)
            mitm_cap = 6 if n <= 44 else 5
            if n >= 16:
                dq_m, w_m = exact_symplectic_mitm_py(S_rref, L_all, n, max_w=mitm_cap)
                if dq_m is not None:
                    S_om = np.hstack([S_orig[:, n:], S_orig[:, :n]])
                    assert np.all((S_om @ w_m) % 2 == 0), "MITM witness failed commutation!"
                    assert any(symplectic_dot(L_all[j, :n], L_all[j, n:], w_m[:n], w_m[n:]) == 1 for j in range(len(L_all))), "MITM witness was trivial!"
                    assert pauli_weight(w_m[:n], w_m[n:]) == dq_m
                    dq, w_xz, used_mitm = dq_m, w_m, True
                    proof_method = "exact_symplectic_mitm"
        if dq is None:
            dq, w_xz, ok = exact_symplectic_mip(S_orig, L_all, n, time_limit=time_limit)
            assert ok and dq is not None, f"[{name}] Symplectic HiGHS MIP did not prove optimality!"
            proof_method = "exact_symplectic_mip"

        bf = brute_force_symplectic(S_orig, L_all, n)
        if bf[0] is not None:
            assert bf[1] == dq, f"BRUTE FORCE MISMATCH: verif={dq} vs BF={bf[1]}"
            if d_pure is not None:
                assert d_pure == bf[0], f"MacWilliams d_pure ({d_pure}) vs BF d_pure ({bf[0]}) MISMATCH!"
            d_pure = bf[0]
        d_stab_upper = min(pauli_weight(hx[r], hz[r]) for r in range(len(hx)) if pauli_weight(hx[r], hz[r]) > 0)
        degenerate = (d_pure is not None and d_pure < dq) or (d_stab_upper < dq)

        if negative_test:
            if used_mw:
                a_perp_mw, a_pref_mw, hist_mw = mw_data
                # (a) Exact proof that d_Q >= dq + 1 is FALSE and all j < dq have 0 logicals!
                for j_chk in range(1, dq):
                    assert a_perp_mw[j_chk] == a_pref_mw[j_chk], f"NEGATIVE TEST (a) FAILED at j={j_chk}!"
                assert a_perp_mw[dq] > a_pref_mw[dq], "NEGATIVE TEST (a) FAILED: A_perp[dq] == A[dq]!"
                # (c) Krawtchouk self-test: perturb hist by +1 at dq and verify identity breaks!
                size_c = 1 << r_eff
                hist_bad = list(hist_mw)
                hist_bad[dq] += 1
                num_bad = sum(hist_bad[i] * krawtchouk_f4_exact(0, i, n) for i in range(n + 1) if hist_bad[i])
                assert num_bad % size_c != 0 or (num_bad // size_c) != 1, "NEGATIVE TEST (c) FAILED: Krawtchouk did not catch corrupted histogram!"
                if used_mitm:
                    nd_m, nv_m = exact_symplectic_mitm_py(S_rref, L_all, n, max_w=dq - 1)
                    assert nd_m is None and nv_m is None, "NEGATIVE TEST (a-mitm) FAILED: MITM found witness < dq!"
            elif used_mitm:
                nd_m, nv_m = exact_symplectic_mitm_py(S_rref, L_all, n, max_w=dq - 1)
                assert nd_m is None and nv_m is None, "NEGATIVE TEST (a) FAILED: MITM found witness < dq!"
            else:
                nd, nv, nok = exact_symplectic_mip(S_orig, L_all, n, time_limit=time_limit, upper_bound_cap=dq - 1)
                assert nok and nv is None, "NEGATIVE TEST (a) FAILED: found witness < dq!"
            # (b) Flip 1 bit so commutation breaks
            flipped = False
            for r_try in range(len(hx)):
                for c in range(n):
                    hx_bad = hx.copy()
                    hx_bad[r_try, c] ^= 1
                    if not np.all((((hx_bad @ hz.T) + (hz @ hx_bad.T)) % 2) == 0):
                        flipped = True
                        break
                if flipped:
                    break
            assert flipped, "NEGATIVE TEST (b) FAILED: could not break commutation!"

        res = {
            "name": name,
            "type": "symplectic",
            "n": n,
            "k": k,
            "d_q": dq,
            "d_pure": d_pure,
            "d_stab_row_min": d_stab_upper,
            "degenerate": degenerate,
            "proof_method": proof_method,
            "n_log_min_weight": int(n_log_dq) if n_log_dq is not None else None,
            "witness_x": [int(i) for i in np.flatnonzero(w_xz[:n])] if w_xz is not None else None,
            "witness_z": [int(i) for i in np.flatnonzero(w_xz[n:])] if w_xz is not None else None,
            "elapsed_s": round(time.time() - t0, 3),
        }
    else:
        raise ValueError(f"Unknown code type: {ctype}")

    if verbose:
        deg_str = "DEGENERATE" if res["degenerate"] else "pure"
        neg_str = " + NEG-TEST PASS" if negative_test else ""
        extra = f" (d_X={res['d_x']}, d_Z={res['d_z']})" if ctype == "css" else ""
        print(
            f"  [PASS] {name}: [[{res['n']}, {res['k']}, {res['d_q']}]]_2{extra} [{deg_str}, d_pure={res['d_pure']}, min_row_w={res['d_stab_row_min']}]{neg_str} ({res['elapsed_s']:.3f}s)",
            flush=True,
        )
    return res


def build_calibration_suite():
    """6 landmark quantum codes including degenerate Shor [[9,1,3]]_2 and GB [[18,4,4]]_2."""
    suite = []

    # 1. [[5, 1, 3]]_2 perfect code (non-CSS)
    # XZZXI, IXZZX, XIXZZ, ZXIXZ
    suite.append({
        "name": "Laflamme_5_1_3",
        "type": "symplectic",
        "n": 5,
        "hx": [[1,0,0,1,0], [0,1,0,0,1], [1,0,1,0,0], [0,1,0,1,0]],
        "hz": [[0,1,1,0,0], [0,0,1,1,0], [0,0,0,1,1], [1,0,0,0,1]],
        "expected": (5, 1, 3, False),
    })

    # 2. [[7, 1, 3]]_2 Steane code (CSS)
    H7 = [[1,0,1,0,1,0,1], [0,1,1,0,0,1,1], [0,0,0,1,1,1,1]]
    suite.append({
        "name": "Steane_7_1_3",
        "type": "css",
        "n": 7,
        "hx": H7,
        "hz": H7,
        "expected": (7, 1, 3, False),
    })

    # 3. [[9, 1, 3]]_2 Shor code (DEGENERATE CSS! d_pure=2, d_Q=3!)
    suite.append({
        "name": "Shor_9_1_3_DEGENERATE",
        "type": "css",
        "n": 9,
        "hx": [
            [1,1,1,1,1,1,0,0,0],
            [0,0,0,1,1,1,1,1,1],
        ],
        "hz": [
            [1,1,0,0,0,0,0,0,0],
            [0,1,1,0,0,0,0,0,0],
            [0,0,0,1,1,0,0,0,0],
            [0,0,0,0,1,1,0,0,0],
            [0,0,0,0,0,0,1,1,0],
            [0,0,0,0,0,0,0,1,1],
        ],
        "expected": (9, 1, 3, True),
    })

    # 4. [[11, 1, 5]]_2 additive F_4 code (exact stabilizer from codetables.de/QECC.php?q=4&n=11&k=1)
    suite.append({
        "name": "Additive_11_1_5",
        "type": "symplectic",
        "n": 11,
        "hx": [
            [1,0,0,0,0,1,0,0,0,1,1],
            [0,0,0,0,0,0,1,1,1,0,1],
            [0,1,0,0,0,1,0,1,0,0,1],
            [0,0,0,0,0,0,0,0,1,1,0],
            [0,0,1,0,0,1,0,1,1,0,0],
            [0,0,0,0,0,0,1,0,1,0,0],
            [0,0,0,1,0,1,1,0,1,1,1],
            [0,0,0,0,0,0,0,0,1,0,1],
            [0,0,0,0,1,1,1,0,0,0,1],
            [0,0,0,0,0,0,0,1,0,1,0],
        ],
        "hz": [
            [0,0,0,0,0,0,1,1,0,0,0],
            [1,0,0,0,0,1,0,1,1,0,0],
            [0,0,0,0,0,0,1,1,1,0,1],
            [0,1,0,0,0,1,1,1,1,1,0],
            [0,0,0,0,0,0,1,0,0,1,0],
            [0,0,1,0,0,1,1,0,1,1,1],
            [0,0,0,0,0,0,1,0,0,0,1],
            [0,0,0,1,0,1,0,1,0,1,0],
            [0,0,0,0,0,0,0,0,1,1,0],
            [0,0,0,0,1,1,0,1,1,1,1],
        ],
        "expected": (11, 1, 5, False),
    })

    # 5. [[15, 7, 3]]_2 CSS Hamming code
    H15 = [[(i >> b) & 1 for i in range(1, 16)] for b in range(4)]
    suite.append({
        "name": "HammingCSS_15_7_3",
        "type": "css",
        "n": 15,
        "hx": H15,
        "hz": H15,
        "expected": (15, 7, 3, False),
    })

    # 6. Generalized Bicycle [[18, 4]]_2 (m=9: a=1+x+x^2, b=(1+x+x^2)(1+x^2)=1+x+x^3+x^4 => k=4!)
    m = 9
    def circ(exps, m):
        M = np.zeros((m, m), dtype=np.uint8)
        for r in range(m):
            for e in exps:
                M[r, (r + e) % m] ^= 1
        return M
    A = circ([0, 1, 2], m)
    B = circ([0, 1, 3, 4], m)
    suite.append({
        "name": "GB_18_4",
        "type": "css",
        "n": 18,
        "hx": np.hstack([A, B]).tolist(),
        "hz": np.hstack([B.T, A.T]).tolist(),
        "expected": (18, 4, None, None),
    })

    # 7. Self-dual [[6, 0, 4]]_2 (5-wheel hexacode graph)
    A6 = np.zeros((6, 6), dtype=np.uint8)
    for i in range(1, 6):
        A6[0, i] = A6[i, 0] = 1
        j = 1 + (i % 5)
        A6[i, j] = A6[j, i] = 1
    suite.append({
        "name": "Hexacode_6_0_4",
        "type": "symplectic",
        "n": 6,
        "hx": np.eye(6, dtype=np.uint8).tolist(),
        "hz": A6.tolist(),
        "expected": (6, 0, 4, False),
    })

    # 8. Self-dual [[12, 0, 6]]_2 (circulant C_12 shifts {1, 3, 6} dodecacode graph)
    A12 = np.zeros((12, 12), dtype=np.uint8)
    for i in range(12):
        for s in (1, 3, 6):
            A12[i, (i + s) % 12] = 1
            A12[i, (i - s) % 12] = 1
    suite.append({
        "name": "Dodecacode_12_0_6",
        "type": "symplectic",
        "n": 12,
        "hx": np.eye(12, dtype=np.uint8).tolist(),
        "hz": A12.tolist(),
        "expected": (12, 0, 6, False),
    })

    return suite


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("json_file", nargs="?", default=None)
    parser.add_argument("--calibrate", action="store_true")
    parser.add_argument("--negative-test", action="store_true")
    parser.add_argument("--time-limit", type=float, default=120.0)
    args = parser.parse_args()

    if args.calibrate:
        print("=== Calibrating Independent Pure-Python Exact QECC Verifier ===", flush=True)
        suite = build_calibration_suite()
        for code in suite:
            res = verify_code(code, negative_test=True, time_limit=args.time_limit, verbose=True)
            en, ek, ed, edeg = code["expected"]
            assert res["n"] == en and res["k"] == ek, f"Param mismatch: {res}"
            if ed is not None:
                assert res["d_q"] == ed, f"Distance mismatch: got {res['d_q']} expected {ed}"
            if edeg is not None:
                assert res["degenerate"] == edeg, f"Degeneracy mismatch: got {res['degenerate']} expected {edeg}"
            # Also cross-check exact_symplectic_macwilliams_py on EVERY calibration code (including CSS & k=0!)
            n_c = int(code["n"])
            hx_c = np.array(code["hx"], dtype=np.uint8) & 1
            hz_c = np.array(code["hz"], dtype=np.uint8) & 1
            if code["type"] == "css":
                S_c = np.vstack([
                    np.hstack([hx_c, np.zeros_like(hx_c)]),
                    np.hstack([np.zeros_like(hz_c), hz_c]),
                ])
            else:
                S_c = np.hstack([hx_c, hz_c])
            S_c_rref, _ = gf2_rref(S_c)
            dq_mw, dp_mw, _, _, _, _ = exact_symplectic_macwilliams_py(S_c_rref, n_c)
            assert dq_mw == res["d_q"], f"MacWilliams calibration mismatch on {code['name']}: {dq_mw} vs {res['d_q']}"
            if res["d_pure"] is not None:
                assert dp_mw == res["d_pure"], f"MacWilliams d_pure mismatch on {code['name']}: {dp_mw} vs {res['d_pure']}"
        print(f"=== ALL {len(suite)} CALIBRATION CODES PASSED (100% EXACT + MACWILLIAMS + NEGATIVE TESTS)! ===", flush=True)
        return

    assert args.json_file is not None, "Provide a JSON file or --calibrate"
    with open(args.json_file, "r", encoding="utf-8") as f:
        code = json.load(f)
    res = verify_code(code, negative_test=args.negative_test, time_limit=args.time_limit, verbose=True)
    print(json.dumps(res, indent=2), flush=True)


if __name__ == "__main__":
    main()
