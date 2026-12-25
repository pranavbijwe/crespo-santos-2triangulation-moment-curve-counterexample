#!/usr/bin/env python3
"""
Standalone exact verifier for the counterexample to Crespo Ruiz & Santos,
Conjecture `conj:rigid-k=2` (Discrete & Computational Geometry 73 (2025),
973-1015, DOI: 10.1007/s00454-024-00698-y, arXiv:2212.14265v2).

Checks (all exact unless explicitly labeled high-precision numerical SVD):
  1. T (30 edges on 10 vertices) is a genuine 2-triangulation:
     size, endpoints, all cyclic length-1 and length-2 edges, zero 3-crossings,
     maximality (all 15 non-edges create a 3-crossing), and six 2-stars.
  2. Q(G) = 12 G^5 - 244 G^4 - 905 G^3 - 1134 G^2 - 594 G - 108 is
     irreducible over Q, has a unique positive real root gamma in (23, 24),
     and t_i(G) are strictly increasing for all G > 0.
  3. Exact rank 29 and primitive integer self-stresses omega in Z[G]^30
     satisfying omega^T M == 0 mod Q(G) on all 40 columns for ALL THREE
     equivalent rigidity matrices R (bar-and-joint), P_4 (polynomial /
     hyperconnectivity), and C_4 (cofactor). All 30 entries are nonzero mod Q.
  4. Symbolic pinning determinant
     15 G^2 (G+1)^3 (G+2)(G+4)(3G+7)(7G^2+34G+44) > 0 for all G > 0,
     and exact Bareiss integer determinants of the 30x30 pinned matrix
     R_tilde(T, G) with det R_tilde(23) < 0 < det R_tilde(24) (zero-field IVT).
  5. 65-digit mpmath SVD cross-check on raw and row-normalized R(T, p(gamma)).
  6. Seven Red-Beam positive / planted-error controls (7/7).
  7. Consistency of the omega_R table in lean/CrespoSantosCounterexample.lean.

Uses only SymPy exact ZZ/QQ arithmetic and mpmath; no imports from any
other project directory.
"""

import itertools
import re
import sys
import time
from pathlib import Path

import mpmath as mp
import sympy as sp
from sympy.polys.matrices import DomainMatrix

# ---------------------------------------------------------------------------
# 0. Witness data
# ---------------------------------------------------------------------------
N = 10
EDGES = [
    (0, 1), (0, 2), (0, 3), (0, 6), (0, 8), (0, 9),
    (1, 2), (1, 3), (1, 5), (1, 6), (1, 9),
    (2, 3), (2, 4), (2, 5),
    (3, 4), (3, 5), (3, 8), (3, 9),
    (4, 5), (4, 6), (4, 7), (4, 8),
    (5, 6), (5, 7),
    (6, 7), (6, 8), (6, 9),
    (7, 8), (7, 9), (8, 9),
]

G = sp.Symbol("G")
Q_EXPR = 12 * G**5 - 244 * G**4 - 905 * G**3 - 1134 * G**2 - 594 * G - 108
Q_POLY = sp.Poly(Q_EXPR, G, domain=sp.QQ)
Q_ZZ = sp.Poly(Q_EXPR, G, domain=sp.ZZ)


def t_vec(g_val):
    """t_i = 1 + floor(i/2)*(1 + G) + (i mod 2), i = 0..9."""
    return [1 + (i // 2) * (1 + g_val) + (i % 2) for i in range(N)]


# ---------------------------------------------------------------------------
# 1. Combinatorial 2-triangulation verifier
# ---------------------------------------------------------------------------
def edges_cross(e1, e2):
    a, b = min(e1), max(e1)
    c, d = min(e2), max(e2)
    if a == c or a == d or b == c or b == d:
        return False
    return (a < c < b < d) or (c < a < d < b)


def count_3_crossings(edge_list):
    cnt = 0
    for e1, e2, e3 in itertools.combinations(edge_list, 3):
        if edges_cross(e1, e2) and edges_cross(e1, e3) and edges_cross(e2, e3):
            cnt += 1
    return cnt


def check_2_triangulation(edge_list, n=N, verbose=True):
    norm = sorted({(min(u, v), max(u, v)) for (u, v) in edge_list if u != v})
    ok_size = len(norm) == len(edge_list) == 4 * n - 10
    ok_range = all(0 <= u < v < n for (u, v) in norm)
    len1 = {(min(i, (i + 1) % n), max(i, (i + 1) % n)) for i in range(n)}
    len2 = {(min(i, (i + 2) % n), max(i, (i + 2) % n)) for i in range(n)}
    eset = set(norm)
    ok_len1 = len1.issubset(eset)
    ok_len2 = len2.issubset(eset)
    n_3cross = count_3_crossings(norm)
    ok_free = n_3cross == 0

    all_edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    non_edges = [e for e in all_edges if e not in eset]
    non_blocking = []
    for ne in non_edges:
        found = False
        crossing_with_ne = [e for e in norm if edges_cross(ne, e)]
        for e1, e2 in itertools.combinations(crossing_with_ne, 2):
            if edges_cross(e1, e2):
                found = True
                break
        if not found:
            non_blocking.append(ne)
    ok_max = len(non_blocking) == 0

    stars = []
    for verts in itertools.combinations(range(n), 5):
        s = list(verts)
        star_edges = {(min(s[idx], s[(idx + 2) % 5]), max(s[idx], s[(idx + 2) % 5]))
                      for idx in range(5)}
        if star_edges.issubset(eset):
            stars.append(s)

    if verbose:
        print(f"  |T| = {len(norm)} (expected {4*n-10}): {ok_size}")
        print(f"  Endpoints in 0..{n-1}: {ok_range}")
        print(f"  Contains all 10 len-1 & 10 len-2 cyclic edges: {ok_len1 and ok_len2}")
        relevant = sorted(eset - len1 - len2)
        print(f"  Relevant diagonals (len >= 3): {len(relevant)} -> {relevant}")
        print(f"  3-crossings among all C(30,3)=4060 triples: {n_3cross}")
        print(f"  Non-edges ({len(non_edges)}) all create 3-crossings: {ok_max} "
              f"(exceptions={non_blocking})")
        print(f"  2-stars (expected n-2k=6): {len(stars)} -> {stars}")
    return ok_size and ok_range and ok_len1 and ok_len2 and ok_free and ok_max


# ---------------------------------------------------------------------------
# 2. The three equivalent rigidity matrices
# ---------------------------------------------------------------------------
def build_R_matrix(edge_list, t_vals):
    """Bar-and-joint R(p), p_i = (t_i, t_i^2, t_i^3, t_i^4)."""
    pts = [[t, t**2, t**3, t**4] for t in t_vals]
    rows = []
    for (u, v) in edge_list:
        row = [sp.Integer(0)] * (4 * N)
        for c in range(4):
            diff = pts[u][c] - pts[v][c]
            row[4 * u + c] = diff
            row[4 * v + c] = -diff
        rows.append(row)
    return sp.Matrix(rows)


def build_P4_matrix(edge_list, t_vals):
    """Polynomial / hyperconnectivity matrix H(p), p_i = (1, t_i, t_i^2, t_i^3)."""
    pts = [[sp.Integer(1), t, t**2, t**3] for t in t_vals]
    rows = []
    for (u, v) in edge_list:
        row = [sp.Integer(0)] * (4 * N)
        for c in range(4):
            row[4 * u + c] = pts[v][c]
            row[4 * v + c] = -pts[u][c]
        rows.append(row)
    return sp.Matrix(rows)


def build_C4_matrix(edge_list, t_vals):
    """Cofactor rigidoity matrix C_4(q), q_i = (t_i, t_i^2)."""
    rows = []
    for (u, v) in edge_list:
        dx = t_vals[u] - t_vals[v]
        dy = t_vals[u]**2 - t_vals[v]**2
        cvec = [dx**3, dy * dx**2, dy**2 * dx, dy**3]
        row = [sp.Integer(0)] * (4 * N)
        for c in range(4):
            row[4 * u + c] = cvec[c]
            row[4 * v + c] = -cvec[c]
        rows.append(row)
    return sp.Matrix(rows)


# ---------------------------------------------------------------------------
# 3. Exact number-field linear algebra over K = QQ[G]/(Q(G))
# ---------------------------------------------------------------------------
def poly_mod(expr, q_poly):
    return sp.Poly(expr, G, domain=sp.QQ).rem(q_poly)


def poly_inv_mod(p_poly, q_poly):
    s, _t, g_gcd = sp.gcdex(p_poly, q_poly)
    assert g_gcd.degree() == 0 and g_gcd.as_expr() != 0, "Element not invertible mod Q!"
    return sp.Poly(s.as_expr() / g_gcd.as_expr(), G, domain=sp.QQ).rem(q_poly)


def nf_rank_and_left_nullspace(mat_sympy, q_poly):
    """Exact Gaussian elimination over K on mat^T: returns (rank, left nullspace)."""
    m, n = mat_sympy.shape
    zero = sp.Poly(0, G, domain=sp.QQ)
    A = [[poly_mod(mat_sympy[r, c], q_poly) for r in range(m)] for c in range(n)]

    pivot_cols = []
    row_idx = 0
    for col in range(m):
        piv = None
        for r in range(row_idx, n):
            if not A[r][col].is_zero:
                piv = r
                break
        if piv is None:
            continue
        A[row_idx], A[piv] = A[piv], A[row_idx]
        inv_p = poly_inv_mod(A[row_idx][col], q_poly)
        A[row_idx] = [(x * inv_p).rem(q_poly) for x in A[row_idx]]
        for r in range(n):
            if r != row_idx and not A[r][col].is_zero:
                fac = A[r][col]
                A[r] = [(A[r][j] - fac * A[row_idx][j]).rem(q_poly) for j in range(m)]
        pivot_cols.append(col)
        row_idx += 1

    rank = len(pivot_cols)
    free_cols = [c for c in range(m) if c not in pivot_cols]
    null_vecs = []
    for fc in free_cols:
        vec = [zero] * m
        vec[fc] = sp.Poly(1, G, domain=sp.QQ)
        for r_i, pc in enumerate(pivot_cols):
            vec[pc] = (-A[r_i][fc]).rem(q_poly)
        null_vecs.append(vec)
    return rank, null_vecs


def clear_denominators_primitive(vec_polys):
    """Scale a vector of Q[G] polynomials to primitive Z[G] polynomials."""
    exprs = [p.as_expr() for p in vec_polys]
    denoms = []
    for e in exprs:
        p = sp.Poly(e, G, domain=sp.QQ)
        for coeff in p.all_coeffs():
            denoms.append(sp.fraction(coeff)[1])
    lcm_d = sp.ilcm(*denoms) if denoms else 1
    int_polys = [sp.Poly(e * lcm_d, G, domain=sp.ZZ) for e in exprs]
    all_coeffs = []
    for ip in int_polys:
        all_coeffs.extend(ip.all_coeffs())
    g_all = sp.igcd(*all_coeffs) if all_coeffs else 1
    if g_all > 1:
        int_polys = [sp.Poly(ip.as_expr() / g_all, G, domain=sp.ZZ) for ip in int_polys]
    return int_polys


def verify_stress_in_ZZ_G(int_stress, mat_sympy, q_poly):
    """Verify identically in Z[G] that every column of stress^T * mat is divisible by Q."""
    m, n = mat_sympy.shape
    nonzero_entries = sum(1 for p in int_stress if not p.is_zero)
    assert nonzero_entries > 0, "Stress is identically zero!"
    assert any(not p.rem(Q_ZZ).is_zero for p in int_stress), "Stress is 0 mod Q!"
    for c in range(n):
        acc = sp.Integer(0)
        for r in range(m):
            if mat_sympy[r, c] != 0 and not int_stress[r].is_zero:
                acc += int_stress[r].as_expr() * mat_sympy[r, c]
        _quot, rem = sp.div(sp.Poly(acc, G, domain=sp.QQ), q_poly)
        if not rem.is_zero:
            return False, nonzero_entries, c
    return True, nonzero_entries, None


# ---------------------------------------------------------------------------
# 4. Pinning validity and exact Bareiss determinants
# ---------------------------------------------------------------------------
PINNED_COLS = [0, 1, 2, 3, 4, 5, 6, 8, 9, 12]
KEEP_COLS = [c for c in range(4 * N) if c not in PINNED_COLS]


def check_pinning_validity():
    """Verify the 10-dim Euclidean rigid motion space projects isomorphically onto PINNED_COLS."""
    t_vals = t_vec(G)
    pts = [[t, t**2, t**3, t**4] for t in t_vals]
    basis_vecs = []
    for a in range(4):
        v = [sp.Integer(0)] * (4 * N)
        for i in range(N):
            v[4 * i + a] = sp.Integer(1)
        basis_vecs.append(v)
    for a in range(4):
        for b in range(a + 1, 4):
            v = [sp.Integer(0)] * (4 * N)
            for i in range(N):
                v[4 * i + a] = pts[i][b]
                v[4 * i + b] = -pts[i][a]
            basis_vecs.append(v)

    R_sym = build_R_matrix(EDGES, t_vals)
    B_mat = sp.Matrix(basis_vecs).T
    prod = R_sym * B_mat
    assert all(sp.expand(x) == 0 for x in prod), "Rigid motion not in ker(R)!"
    B_pin = B_mat[PINNED_COLS, :]
    return sp.factor(B_pin.det())


def pinned_det(g_int):
    R_g = build_R_matrix(EDGES, t_vec(sp.Integer(g_int)))[:, KEEP_COLS]
    return int(DomainMatrix.from_Matrix(R_g).convert_to(sp.ZZ).det())


# ---------------------------------------------------------------------------
# 5. Main verification
# ---------------------------------------------------------------------------
def main():
    t_start = time.time()
    print("=" * 74)
    print("EXACT VERIFIER — CRESPO RUIZ & SANTOS Conjecture conj:rigid-k=2")
    print("=" * 74)

    # --- STEP 1: 2-triangulation ---
    print("\n[STEP 1] 2-Triangulation Verification (n=10, k=2)")
    ok_tri = check_2_triangulation(EDGES, n=N, verbose=True)
    assert ok_tri, "FAILED 2-triangulation check!"

    # --- STEP 2: Q(G) and moment-curve monotonicity ---
    print("\n[STEP 2] Minimal Polynomial Q(G) and Strictly Increasing Moment-Curve Points")
    is_irred = Q_POLY.is_irreducible
    n_pos_roots = sp.count_roots(Q_POLY, 0, sp.oo)
    n_1_50_roots = sp.count_roots(Q_POLY, 1, 50)
    n_23_24_roots = sp.count_roots(Q_POLY, 23, 24)
    n_all_real = sp.count_roots(Q_POLY)
    print(f"  Q(G) = {Q_EXPR}")
    print(f"  Irreducible over Q: {is_irred}")
    print(f"  Total real roots (Sturm): {n_all_real}")
    print(f"  Positive real roots (0, oo): {n_pos_roots}")
    print(f"  Roots in (1, 50): {n_1_50_roots}; roots in (23, 24): {n_23_24_roots}")
    print(f"  Q(1) = {Q_EXPR.subs(G, 1)}, Q(23) = {Q_EXPR.subs(G, 23)}, "
          f"Q(24) = {Q_EXPR.subs(G, 24)}, Q(50) = {Q_EXPR.subs(G, 50)}")
    assert is_irred and n_pos_roots == 1 and n_23_24_roots == 1

    mp.mp.dps = 65

    def f_q(x):
        return 12 * x**5 - 244 * x**4 - 905 * x**3 - 1134 * x**2 - 594 * x - 108

    gamma_mp = mp.findroot(f_q, mp.mpf("23.69"))
    res_q = abs(f_q(gamma_mp))
    print(f"  gamma (55 digits) = {mp.nstr(gamma_mp, 55)}")
    print(f"  |Q(gamma)| = {mp.nstr(res_q, 10)}")
    assert res_q < mp.mpf("1e-55")

    t_sym = t_vec(G)
    gaps = [sp.simplify(t_sym[i + 1] - t_sym[i]) for i in range(N - 1)]
    print(f"  t(G) = {t_sym}")
    print(f"  Consecutive gaps = {gaps}  (all > 0 for every G > 0)")
    assert gaps == [1, G, 1, G, 1, G, 1, G, 1]

    # --- STEP 3: Exact rank drop & self-stress on R, P_4, C_4 ---
    print("\n[STEP 3] Exact Number-Field Rank & Self-Stress on ALL THREE Matrices (R, P_4, C_4)")
    R_sym = build_R_matrix(EDGES, t_sym)
    P4_sym = build_P4_matrix(EDGES, t_sym)
    C4_sym = build_C4_matrix(EDGES, t_sym)

    stresses = {}
    for name, M in [("R (bar-and-joint)", R_sym),
                    ("P_4 (polynomial/hyperconn)", P4_sym),
                    ("C_4 (cofactor)", C4_sym)]:
        rk, nvecs = nf_rank_and_left_nullspace(M, Q_POLY)
        print(f"  {name}: rank_K = {rk} (expected 29), dim(left nullspace) = {len(nvecs)}")
        assert rk == 29 and len(nvecs) == 1
        int_stress = clear_denominators_primitive(nvecs[0])
        ok_zz, nnz, err = verify_stress_in_ZZ_G(int_stress, M, Q_POLY)
        print(f"    Exact Z[G] divisibility (omega^T M == 0 mod Q): {ok_zz}, "
              f"nonzero edges = {nnz}/30 (bad column = {err})")
        assert ok_zz and nnz == 30
        stresses[name] = int_stress

    # --- STEP 4: Pinning validity and exact integer IVT sign flip ---
    print("\n[STEP 4] Pinning Validity, Exact Bareiss Integer Determinants & Zero-Field IVT")
    det_pin = check_pinning_validity()
    print(f"  10x10 rigid-motion pinning determinant = {det_pin}")
    expected_pin = 15 * G**2 * (G + 1)**3 * (G + 2) * (G + 4) * (3 * G + 7) * (7 * G**2 + 34 * G + 44)
    assert sp.expand(det_pin - expected_pin) == 0, "Pinning determinant factor mismatch!"
    det_pin_poly = sp.Poly(det_pin, G, domain=sp.QQ)
    det_pin_nz = det_pin_poly
    while det_pin_nz.eval(0) == 0:
        det_pin_nz = sp.Poly(det_pin_nz.as_expr() / G, G, domain=sp.QQ)
    assert det_pin != 0 and sp.count_roots(det_pin_nz, 0, sp.oo) == 0
    print("  All six factors are strictly positive for G > 0 => pinning preserves rank for all G > 0.")

    det_vals = {}
    for g_int in [1, 20, 23, 24, 30, 50]:
        d_int = pinned_det(g_int)
        det_vals[g_int] = d_int
        sgn = "+" if d_int > 0 else ("-" if d_int < 0 else "0")
        print(f"  det R_tilde(T, G={g_int:2d}): sign = {sgn}, digits = {len(str(abs(d_int)))}")
    assert det_vals[1] < 0 and det_vals[20] < 0 and det_vals[23] < 0
    assert det_vals[24] > 0 and det_vals[30] > 0 and det_vals[50] > 0
    print("  EXACT ZERO-FIELD IVT SIGN FLIP: det R_tilde(23) < 0 < det R_tilde(24)")
    print(f"    det R_tilde(23) = {det_vals[23]}")
    print(f"    det R_tilde(24) = {det_vals[24]}")
    print("    Continuity of det R_tilde(G) => some gamma in (23,24) has det R_tilde(gamma)=0")

    # --- STEP 5: 65-digit mpmath SVD cross-check ---
    print("\n[STEP 5] 65-digit mpmath SVD Cross-Check on R(T, p(gamma))")
    t_mp = [mp.mpf(1) + (i // 2) * (mp.mpf(1) + gamma_mp) + (i % 2) for i in range(N)]
    pts_mp = [[t, t**2, t**3, t**4] for t in t_mp]
    R_mp = mp.matrix(30, 40)
    R_mp_norm = mp.matrix(30, 40)
    for r_i, (u, v) in enumerate(EDGES):
        row_norm_sq = mp.mpf(0)
        for c in range(4):
            diff = pts_mp[u][c] - pts_mp[v][c]
            R_mp[r_i, 4 * u + c] = diff
            R_mp[r_i, 4 * v + c] = -diff
            row_norm_sq += 2 * diff**2
        rn = mp.sqrt(row_norm_sq)
        for c in range(4):
            R_mp_norm[r_i, 4 * u + c] = R_mp[r_i, 4 * u + c] / rn
            R_mp_norm[r_i, 4 * v + c] = R_mp[r_i, 4 * v + c] / rn
    _, S_raw, _ = mp.svd_r(R_mp)
    S_raw_sorted = sorted([abs(s) for s in S_raw], reverse=True)
    _, S_norm, _ = mp.svd_r(R_mp_norm)
    S_norm_sorted = sorted([abs(s) for s in S_norm], reverse=True)
    print(f"  Raw R:          sigma_1 = {mp.nstr(S_raw_sorted[0], 8)}, "
          f"sigma_29 = {mp.nstr(S_raw_sorted[28], 8)}, "
          f"sigma_30 = {mp.nstr(S_raw_sorted[29], 8)}")
    print(f"  Row-normalized: sigma_1 = {mp.nstr(S_norm_sorted[0], 8)}, "
          f"sigma_29 = {mp.nstr(S_norm_sorted[28], 8)}, "
          f"sigma_30 = {mp.nstr(S_norm_sorted[29], 8)}")
    print(f"  Condition gap sigma_30 / sigma_29 (raw) = "
          f"{mp.nstr(S_raw_sorted[29] / S_raw_sorted[28], 8)}")
    assert S_raw_sorted[29] < mp.mpf("1e-45") and S_raw_sorted[28] > mp.mpf("1e-3")
    assert S_norm_sorted[29] < mp.mpf("1e-55")
    assert S_norm_sorted[29] / S_norm_sorted[28] < mp.mpf("1e-50")

    # --- STEP 6: 7 Red-Beam positive & planted-error controls ---
    print("\n[STEP 6] Red-Beam Positive & Planted-Error Controls (7/7)")
    # Control 1: positive control G = 1 -> rank 30
    R_1 = build_R_matrix(EDGES, t_vec(sp.Integer(1)))
    rk_1 = DomainMatrix.from_Matrix(R_1).convert_to(sp.QQ).rank()
    print(f"  [Control 1] G=1 (t=1..10): rank R(T,p(1)) = {rk_1} (expected 30)")
    assert rk_1 == 30

    # Control 2a: invalid edge swap -> 3-crossings
    edges_bad = [e for e in EDGES if e != (0, 3)] + [(0, 4)]
    c3_bad = count_3_crossings(edges_bad)
    print(f"  [Control 2a] Swap (0,3)->(0,4): 3-crossings = {c3_bad} > 0 (rejected)")
    assert c3_bad > 0

    # Control 2b: valid flip -> rank 30 at gamma
    e_rem = (0, 3)
    base_29 = [e for e in EDGES if e != e_rem]
    all_edges = [(i, j) for i in range(N) for j in range(i + 1, N)]
    flip_candidates = [ne for ne in all_edges
                       if ne not in set(EDGES) and count_3_crossings(base_29 + [ne]) == 0]
    assert len(flip_candidates) == 1, f"Expected unique flip, got {flip_candidates}"
    T_flip = sorted(base_29 + [flip_candidates[0]])
    assert check_2_triangulation(T_flip, n=N, verbose=False)
    rk_flip, _ = nf_rank_and_left_nullspace(build_R_matrix(T_flip, t_sym), Q_POLY)
    print(f"  [Control 2b] Valid flip (0,3)->{flip_candidates[0]}: valid 2-triangulation, "
          f"rank_K at gamma = {rk_flip} (expected 30)")
    assert rk_flip == 30

    # Control 3: planted error in stress -> rejected
    bad_stress = list(stresses["R (bar-and-joint)"])
    bad_stress[0] = sp.Poly(bad_stress[0].as_expr() + 1, G, domain=sp.ZZ)
    ok_corrupt, _, _ = verify_stress_in_ZZ_G(bad_stress, R_sym, Q_POLY)
    print(f"  [Control 3] Planted error: omega_R[0] += 1 => verified = {ok_corrupt} (rejected)")
    assert not ok_corrupt

    # Control 4: perturbed Q (-244 -> -243) -> rank 30
    Q_pert = sp.Poly(12 * G**5 - 243 * G**4 - 905 * G**3 - 1134 * G**2 - 594 * G - 108,
                     G, domain=sp.QQ)
    rk_pert, _ = nf_rank_and_left_nullspace(R_sym, Q_pert)
    print(f"  [Control 4] Perturbed Q (-244->-243): rank over Q[G]/(Q_pert) = {rk_pert} (expected 30)")
    assert rk_pert == 30

    # Control 5: greedy/fan 2-triangulation valid, full rank at gamma
    T_greedy = sorted(
        {(min(i, (i + 1) % N), max(i, (i + 1) % N)) for i in range(N)}
        | {(min(i, (i + 2) % N), max(i, (i + 2) % N)) for i in range(N)}
        | {(0, j) for j in range(3, 8)}
        | {(1, j) for j in range(4, 9)}
    )
    ok_greedy = check_2_triangulation(T_greedy, n=N, verbose=False)
    assert ok_greedy
    rk_greedy, _ = nf_rank_and_left_nullspace(build_R_matrix(T_greedy, t_sym), Q_POLY)
    print(f"  [Control 5] Greedy/fan 2-triangulation: valid={ok_greedy}, "
          f"rank at gamma = {rk_greedy} (expected 30)")
    assert rk_greedy == 30

    # Control 6: edge deletion rejected
    ok_del = check_2_triangulation(EDGES[:-1], n=N, verbose=False)
    print(f"  [Control 6] Delete 1 edge: valid 2-triangulation = {ok_del} (rejected)")
    assert not ok_del

    # Control 7: bracket points G=23, G=24 full rank 30
    rk_23 = DomainMatrix.from_Matrix(build_R_matrix(EDGES, t_vec(sp.Integer(23)))
                                     ).convert_to(sp.QQ).rank()
    rk_24 = DomainMatrix.from_Matrix(build_R_matrix(EDGES, t_vec(sp.Integer(24)))
                                     ).convert_to(sp.QQ).rank()
    print(f"  [Control 7] Bracket points: rank(23) = {rk_23}, rank(24) = {rk_24} (both expected 30)")
    assert rk_23 == 30 and rk_24 == 30

    # --- STEP 7: Lean stress table consistency ---
    print("\n[STEP 7] Consistency with lean/CrespoSantosCounterexample.lean")
    lean_path = Path(__file__).resolve().parent.parent / "lean" / "CrespoSantosCounterexample.lean"
    if lean_path.exists():
        text = lean_path.read_text(encoding="utf-8")
        m = re.search(r"def stress : List P5 := \[(.*?)\n\]", text, re.S)
        assert m, "Could not locate stress table in Lean file!"
        rows = re.findall(r"⟨\s*(-?\d+),\s*(-?\d+),\s*(-?\d+),\s*(-?\d+),\s*(-?\d+)\s*⟩", m.group(1))
        lean_stress = [[int(x) for x in row] for row in rows]
        computed = [[int(p.nth(k)) for k in range(5)]
                    for p in stresses["R (bar-and-joint)"]]
        assert len(lean_stress) == 30 and lean_stress == computed, "Lean stress table mismatch!"
        lean_polys = [sp.Poly(sum(c * G**k for k, c in enumerate(row)), G, domain=sp.ZZ)
                      for row in lean_stress]
        ok_lean, nnz_lean, _ = verify_stress_in_ZZ_G(lean_polys, R_sym, Q_POLY)
        assert ok_lean and nnz_lean == 30
        print(f"  Lean omega_R table ({len(lean_stress)} entries) matches primitive R stress exactly; "
              f"omega^T R == 0 mod Q verified (nonzero = {nnz_lean}/30).")
    else:
        print("  lean/CrespoSantosCounterexample.lean not found (skipped table comparison).")

    elapsed = time.time() - t_start
    print("\n" + "=" * 74)
    print(f"ALL EXACT CHECKS & 7/7 RED-BEAM CONTROLS PASSED in {elapsed:.2f}s")
    print("=" * 74)


if __name__ == "__main__":
    main()
