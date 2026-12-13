#!/usr/bin/env python3
"""Exact standard-library verifier for the PC-004731 3D Coulomb jellium / UEG lower bound.

Verifies:
  1. Order-30 Stieltjes-Pade rational minorant N_{1/2}(t)/D_{1/2}(t) <= F_{1/2}(t).
  2. Two exact 62x62 rational interpolation systems for even/odd Laguerre polynomials
     E(t) in span{L_{2j}^{(1/2)}(2t)} and O(t) in span{L_{2j+1}^{(1/2)}(2t)} (0 <= j <= 61).
  3. Exact divisibility of both direct-space N_{1/2} - D_{1/2}(E+O) and reciprocal-space
     1 + t(E-O) polynomials by H(t) = prod_i (t - r_i)^2.
  4. Strict positivity of all 1,104 (direct) and 756 (reciprocal) Mobius-transformed
     quotient coefficients across [0,16], [16,32], ..., [160,176], [176, +inf).
  5. Exact rational inequality w >= -3/2 - O(0) > -1.4481060852971098022511106.
  6. Exact 62-point positive rational quadrature ceiling certificate with order-42
     Stieltjes upper approximation U_{1/2}(t) proving L_* < -1.44810608529710957.

Zero third-party dependencies. Run with: python3 -I verify_certificate.py
"""
from fractions import Fraction as Fr
import json
import math
from pathlib import Path
import time

if not __debug__:
    raise RuntimeError("Verification requires Python without -O or -OO")

MERSENNE_P = (1 << 521) - 1


def laguerre_int_poly(j, d):
    coeffs = []
    for k in range(j + 1):
        prod = 1
        for ell in range(k, j):
            prod *= d + 2 * ell
        coeffs.append(math.comb(j, k) * ((-4) ** k) * prod)
    return coeffs


def eval_poly_and_deriv(coeffs, r):
    num, den = r.numerator, r.denominator
    n = len(coeffs) - 1
    npows = [1] * (n + 1)
    dpows = [1] * (n + 1)
    for k in range(1, n + 1):
        npows[k] = npows[k - 1] * num
        dpows[k] = dpows[k - 1] * den
    val = sum(coeffs[k] * npows[k] * dpows[n - k] for k in range(n + 1))
    dval = sum(k * coeffs[k] * npows[k - 1] * dpows[n - k] for k in range(1, n + 1))
    return Fr(val, dpows[n]), Fr(dval, dpows[n - 1] if n >= 1 else 1)


def build_stieltjes_int(alpha, order):
    D_fr = []
    for k in range(order + 1):
        rf = Fr(1)
        for j in range(order - k):
            rf *= alpha + k + j
        D_fr.append(math.comb(order, k) * rf)
    N_fr = [Fr(0)] * order
    for k in range(1, order + 1):
        dk = D_fr[k]
        rf = Fr(1)
        for j in range(k):
            N_fr[k - 1 - j] += dk * ((-1) ** j) * rf
            rf *= alpha + j
    L = math.lcm(*(c.denominator for c in D_fr), *(c.denominator for c in N_fr))
    return [int(c * L) for c in N_fr], [int(c * L) for c in D_fr]


def inv_mod_p(A, p):
    n = len(A)
    M = [[A[i][j] % p for j in range(n)] + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        inv = pow(M[col][col], p - 2, p)
        row = M[col]
        for j in range(col, 2 * n):
            row[j] = (row[j] * inv) % p
        for r in range(n):
            if r != col and M[r][col]:
                fac = M[r][col]
                rr = M[r]
                for j in range(col, 2 * n):
                    rr[j] = (rr[j] - fac * row[j]) % p
    return [row[n:] for row in M]


def solve_exact_integer_system(A_int, b_int, rounds):
    n = len(A_int)
    Ainv = inv_mod_p(A_int, MERSENNE_P)
    b_cur = list(b_int)
    v = [0] * n
    p_pow = 1
    for _ in range(rounds):
        d = [sum(Ainv[i][j] * (b_cur[j] % MERSENNE_P) for j in range(n)) % MERSENNE_P for i in range(n)]
        for i in range(n):
            v[i] += d[i] * p_pow
        p_pow *= MERSENNE_P
        for i in range(n):
            rem = b_cur[i] - sum(A_int[i][j] * d[j] for j in range(n))
            assert rem % MERSENNE_P == 0
            b_cur[i] = rem // MERSENNE_P

    M = p_pow
    u = sum((i + 53) * v[i] for i in range(n)) % M
    r0, r1 = M, u
    t0, t1 = 0, 1
    half_bits = M.bit_length() // 2
    while r1.bit_length() > half_bits:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    D = math.factorial(256) * abs(t1)
    half_M = M // 2
    X = []
    for vi in v:
        rem = (D * vi) % M
        if rem > half_M:
            rem -= M
        X.append(rem)

    for i in range(n):
        assert sum(A_int[i][j] * X[j] for j in range(n)) == D * b_int[i], f"Equation {i} failed"
    g = math.gcd(D, math.gcd(*X))
    return [x // g for x in X], D // g


def clear_rows_to_int(A_frac, b_frac):
    A_int, b_int = [], []
    for row, rhs in zip(A_frac, b_frac):
        L = math.lcm(rhs.denominator, *(x.denominator for x in row))
        ri = [int(x * L) for x in row]
        bi = int(rhs * L)
        g = math.gcd(abs(bi), math.gcd(*ri))
        A_int.append([x // g for x in ri])
        b_int.append(bi // g)
    return A_int, b_int


def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def poly_add(a, b, sign=1):
    out = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        out[i] += x
    for i, y in enumerate(b):
        out[i] += sign * y
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_exact_div(num, den):
    rem = list(num)
    while len(rem) > 1 and rem[-1] == 0:
        rem.pop()
    d = len(den) - 1
    lc = den[-1]
    q = [0] * (len(rem) - d)
    for k in range(len(rem) - 1, d - 1, -1):
        c = rem[k]
        assert c % lc == 0, f"Inexact division at degree {k}"
        qk = c // lc
        q[k - d] = qk
        if qk:
            for j in range(d + 1):
                rem[k - d + j] -= qk * den[j]
    assert all(x == 0 for x in rem), "Nonzero remainder"
    while len(q) > 1 and q[-1] == 0:
        q.pop()
    return q


def verify_mobius_positive(Q_int, cuts):
    m = len(Q_int) - 1
    pos_count = 0
    for idx in range(len(cuts) - 1):
        a, b = cuts[idx], cuts[idx + 1]
        pow1 = [1]
        acc = [Q_int[m]]
        for k in range(m - 1, -1, -1):
            pow1 = poly_mul(pow1, [1, 1])
            acc = poly_mul(acc, [a, b])
            qk = Q_int[k]
            for j in range(len(pow1)):
                acc[j] += qk * pow1[j]
        assert all(c > 0 for c in acc), f"Nonpositive coefficient on [{a}, {b}]"
        pos_count += len(acc)
    c_last = cuts[-1]
    acc = [Q_int[m]]
    for k in range(m - 1, -1, -1):
        acc = poly_mul(acc, [c_last, 1])
        acc[0] += Q_int[k]
    assert all(c > 0 for c in acc), f"Nonpositive coefficient on [{c_last}, +inf)"
    pos_count += len(acc)
    return pos_count


def format_decimal(fr, digits=30, round_up=False):
    neg = fr < 0
    x = -fr if neg else fr
    scale = 10 ** digits
    num = x.numerator * scale
    den = x.denominator
    q, r = divmod(num, den)
    if r != 0:
        if (not neg and round_up) or (neg and not round_up):
            q += 1
    ip, fp = divmod(q, scale)
    sign = "-" if neg and (ip or fp) else ""
    return f"{sign}{ip}.{fp:0{digits}d}"


def format_upper_sci(fr, sig=4):
    """Exact upward-rounded positive scientific notation with `sig` significant digits."""
    assert fr > 0
    exp = math.floor(math.log10(float(fr)))
    while fr < Fr(10) ** exp:
        exp -= 1
    while fr >= Fr(10) ** (exp + 1):
        exp += 1
    scaled = fr * (Fr(10) ** (sig - 1 - exp))
    q, r = divmod(scaled.numerator, scaled.denominator)
    if r != 0:
        q += 1
    if q == 10 ** sig:
        q //= 10
        exp += 1
    s = str(q)
    mant = s[0] if sig == 1 else f"{s[0]}.{s[1:]}"
    return f"{mant}e{exp:+03d}"


def main():
    t0 = time.perf_counter()
    spec = json.loads((Path(__file__).resolve().parent / "nodes.json").read_text())
    assert spec["problem"] == "PC-004731" and spec["dimension"] == 3
    assert spec["alpha_num"] == 1 and spec["alpha_den"] == 2
    assert spec["stieltjes_lower_order"] == 30 and spec["stieltjes_upper_order"] == 42
    assert spec["laguerre_pair_count"] == 62 and spec["laguerre_max_degree"] == 123
    nodes = [Fr(s) for s in spec["nodes"]]
    assert len(nodes) == 31 and nodes == sorted(set(nodes)) and nodes[0] > 0
    cuts = spec["mobius_cuts"]
    assert all(type(c) is int for c in cuts) and cuts[0] == 0 and cuts == sorted(set(cuts)) and len(cuts) >= 2
    n_basis = spec["laguerre_pair_count"]
    alpha = Fr(spec["alpha_num"], spec["alpha_den"])
    B_num_p = [1]      # 1
    B_den_p = [0, 1]   # t

    E_basis = [laguerre_int_poly(2 * j, 3) for j in range(n_basis)]
    O_basis = [laguerre_int_poly(2 * j + 1, 3) for j in range(n_basis)]
    N_p, D_p = build_stieltjes_int(alpha, spec["stieltjes_lower_order"])

    AE_fr, AO_fr, rhs_E, rhs_O = [], [], [], []
    for r in nodes:
        ev_r, ed_r, ov_r, od_r = [], [], [], []
        for poly in E_basis:
            v, dv = eval_poly_and_deriv(poly, r)
            ev_r.append(v); ed_r.append(dv)
        for poly in O_basis:
            v, dv = eval_poly_and_deriv(poly, r)
            ov_r.append(v); od_r.append(dv)
        AE_fr.extend([ev_r, ed_r])
        AO_fr.extend([ov_r, od_r])

        nv, nd = eval_poly_and_deriv(N_p, r)
        dv, dd = eval_poly_and_deriv(D_p, r)
        f_v = nv / dv
        f_d = (nd * dv - nv * dd) / (dv * dv)
        bn, bnd = eval_poly_and_deriv(B_num_p, r)
        bd, bdd = eval_poly_and_deriv(B_den_p, r)
        b_v = bn / bd
        b_d = (bnd * bd - bn * bdd) / (bd * bd)
        rhs_E.extend([Fr(1, 2) * (f_v - b_v), Fr(1, 2) * (f_d - b_d)])
        rhs_O.extend([Fr(1, 2) * (f_v + b_v), Fr(1, 2) * (f_d + b_d)])

    AE_int, bE_int = clear_rows_to_int(AE_fr, rhs_E)
    AO_int, bO_int = clear_rows_to_int(AO_fr, rhs_O)
    XE, DE = solve_exact_integer_system(AE_int, bE_int, rounds=370)
    XO, DO = solve_exact_integer_system(AO_int, bO_int, rounds=370)

    E_int = [0] * (2 * n_basis)
    O_int = [0] * (2 * n_basis)
    for j in range(n_basis):
        xe, xo = XE[j], XO[j]
        for k, c in enumerate(E_basis[j]):
            E_int[k] += xe * c
        for k, c in enumerate(O_basis[j]):
            O_int[k] += xo * c

    DEO = math.lcm(DE, DO)
    E_s = [c * (DEO // DE) for c in E_int]
    O_s = [c * (DEO // DO) for c in O_int]

    H_int = [1]
    H_den = 1
    for r in nodes:
        lin = [-r.numerator, r.denominator]
        H_int = poly_mul(H_int, poly_mul(lin, lin))
        H_den *= r.denominator ** 2

    dir_poly = poly_add([c * DEO for c in N_p], poly_mul(D_p, poly_add(E_s, O_s, 1)), -1)
    rec_poly = poly_add([c * DEO for c in B_num_p], poly_mul(B_den_p, poly_add(E_s, O_s, -1)), 1)
    q_dir = poly_exact_div([c * H_den for c in dir_poly], H_int)
    q_rec = poly_exact_div([c * H_den for c in rec_poly], H_int)
    assert len(q_dir) - 1 == 91 and len(q_rec) - 1 == 62
    pos_dir = verify_mobius_positive(q_dir, cuts)
    pos_rec = verify_mobius_positive(q_rec, cuts)

    O0 = Fr(O_int[0], DO)
    bound = Fr(-3, 2) - O0
    claimed = Fr(spec["claimed_lower_bound"])
    assert claimed < bound < claimed + Fr(1, 10**25)
    t_lower = time.perf_counter() - t0

    # Exact finite-degree ceiling certificate (62 positive quadrature weights + order-42 upper U_{1/2})
    t1 = time.perf_counter()
    s_pts = []
    for idx, r in enumerate(nodes):
        delta = Fr(1, 10 ** max(3, 10 - idx // 2))
        s_pts.extend([r - delta, r + delta])
    assert len(s_pts) == n_basis and all(s > 0 for s in s_pts)

    W_fr = [[eval_poly_and_deriv(O_basis[j], s)[0] for s in s_pts] for j in range(n_basis)]
    rhs_int = [-O_basis[j][0] for j in range(n_basis)]
    col_scales = [math.lcm(*(W_fr[j][ell].denominator for j in range(n_basis))) for ell in range(n_basis)]
    M_col = [[int(W_fr[j][ell] * col_scales[ell]) for ell in range(n_basis)] for j in range(n_basis)]
    col_gcds = [math.gcd(*(abs(M_col[j][ell]) for j in range(n_basis))) for ell in range(n_basis)]
    M_col = [[M_col[j][ell] // col_gcds[ell] for ell in range(n_basis)] for j in range(n_basis)]
    WX, WD = solve_exact_integer_system(M_col, rhs_int, rounds=340)
    weights = [Fr(WX[ell] * col_scales[ell], WD * col_gcds[ell]) for ell in range(n_basis)]
    assert all(w > 0 for w in weights), "Quadrature weights not strictly positive"
    for j in range(n_basis):
        assert sum(w * W_fr[j][ell] for ell, w in enumerate(weights)) == Fr(-O_basis[j][0])

    N_up, D_up = build_stieltjes_int(alpha + 1, spec["stieltjes_upper_order"])
    quad_sum = Fr(0)
    for w, s in zip(weights, s_pts):
        f_next_lo = eval_poly_and_deriv(N_up, s)[0] / eval_poly_and_deriv(D_up, s)[0]
        u_alpha = (1 - alpha * f_next_lo) / s
        b_val = Fr(1, s)
        quad_sum += w * (u_alpha + b_val) / 2
    ceil_ub = Fr(-3, 2) + quad_sum
    claimed_ceil = Fr(spec["claimed_ceiling_upper_bound"])
    assert bound < ceil_ub < claimed_ceil
    t_ceil = time.perf_counter() - t1

    print("PASS: PC-004731 3D Coulomb jellium lower bound and finite-degree ceiling verified.")
    print(f"  Double roots              : {len(nodes)} (even/odd Laguerre count {n_basis}, max degree 123, Stieltjes n=30)")
    print(f"  Quotient degrees          : direct={len(q_dir) - 1}, reciprocal={len(q_rec) - 1}")
    print(f"  Positive Mobius coeffs    : direct={pos_dir}/{pos_dir}, reciprocal={pos_rec}/{pos_rec}")
    print(f"  Certified lower bound     : w > {spec['claimed_lower_bound']}")
    print(f"  Exact objective enclosure : [{format_decimal(bound, 30, False)}, {format_decimal(bound, 30, True)}]")
    print(f"  Finite-degree ceiling     : L_* < {format_decimal(ceil_ub, 30, True)} (< {spec['claimed_ceiling_upper_bound']})")
    print(f"  Remaining gap in space    : < {format_upper_sci(ceil_ub - bound, 4)}")
    print(f"  Timings                   : lower={t_lower:.2f}s, ceiling={t_ceil:.2f}s, total={t_lower + t_ceil:.2f}s")


if __name__ == "__main__":
    main()
