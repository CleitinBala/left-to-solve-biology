#!/usr/bin/env python3
"""
Certified computation for Left to Solve biology problem:
  ctln-target-free-clique-smallest-counterexample

Certifies that the minimal number of neurons n_min of a counterexample to the
CTLN target-free clique conjecture lies in ["6", "6"]:
  - Lower bound n_min >= 6: 100% exact zero-float exhaustive proof over all
    non-clique loopless digraphs on m = 2, 3, 4, 5 vertices (completeness
    verified via Orbit-Stabilizer sum == 2^(m*(m-1))) across the entire legal
    parameter region delta > 0, 0 < eps < delta/(1 + delta).
  - Upper bound n_min <= 6: 100% exact rational (Fraction) verification of
    Geneson's 6-vertex counterexample (arXiv:2607.21396, Theorem 3.2) at
    eps = 1/100, delta = 29/2500 (positivity, Routh-Hurwitz stability,
    non-clique support, and full CTLN nondegeneracy).
"""

import itertools
import json
import time
from fractions import Fraction
from math import comb, gcd
import numpy as np


# --- 1. Exact Integer Linear Algebra & Polynomials (Zero Floats) ---

def det_int(M):
    """Exact Bareiss determinant of an integer matrix M."""
    n = len(M)
    if n == 0:
        return 1
    A = [list(row) for row in M]
    sign, prev = 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            swap = next((r for r in range(k + 1, n) if A[r][k] != 0), None)
            if swap is None:
                return 0
            A[k], A[swap] = A[swap], A[k]
            sign = -sign
        piv = A[k][k]
        for i in range(k + 1, n):
            aik = A[i][k]
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * piv - aik * A[k][j]) // prev
        prev = piv
    return sign * A[n - 1][n - 1]


def charpoly_int_plus(M):
    """Exact det(z I + M) = z^n + c_1 z^{n-1} + ... + c_n via Faddeev-LeVerrier over int."""
    n = len(M)
    coeffs = [1]
    B = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        MB = M if k == 1 else [[sum(M[i][r] * B[r][j] for r in range(n)) for j in range(n)] for i in range(n)]
        tr = sum(MB[i][i] for i in range(n))
        assert tr % k == 0
        ck = tr // k
        coeffs.append(ck)
        if k < n:
            B = [[-MB[i][j] + (ck if i == j else 0) for j in range(n)] for i in range(n)]
    return coeffs


def make_vandermonde_inv(d):
    n = d + 1
    A = [[Fraction(x ** j) for j in range(n)] + [Fraction(1 if i == j else 0) for j in range(n)] for i, x in enumerate(range(n))]
    for col in range(n):
        pv = A[col][col]
        for c in range(2 * n):
            A[col][c] /= pv
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                for c in range(2 * n):
                    A[r][c] -= f * A[col][c]
    return [[A[i][n + j] for j in range(n)] for i in range(n)]


VINV_CACHE = {d: make_vandermonde_inv(d) for d in (2, 3, 4, 5)}


def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def interp_poly_int(vals, Vinv):
    coeffs = []
    for i in range(len(vals)):
        s = sum(Vinv[i][j] * vals[j] for j in range(len(vals)))
        assert s.denominator == 1
        coeffs.append(int(s))
    return poly_trim(coeffs)


def poly_add(a, b):
    res = [0] * max(len(a), len(b))
    for i, c in enumerate(a):
        res[i] += c
    for i, c in enumerate(b):
        res[i] += c
    return poly_trim(res)


def poly_sub(a, b):
    res = [0] * max(len(a), len(b))
    for i, c in enumerate(a):
        res[i] += c
    for i, c in enumerate(b):
        res[i] -= c
    return poly_trim(res)


def poly_mul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] += ai * bj
    return poly_trim(res)


def poly_eval(p, x):
    val = 0
    for c in reversed(p):
        val = val * x + c
    return val


def poly_prim(p):
    p = poly_trim(p)
    if p == [0]:
        return [0]
    g = 0
    for c in p:
        g = gcd(g, abs(c))
    return [c // g for c in p] if g > 1 else p


def poly_deriv(p):
    return [0] if len(p) <= 1 else poly_trim([i * p[i] for i in range(1, len(p))])


def poly_rem_pos(a, b):
    a = [Fraction(c) for c in poly_trim(a)]
    b = [Fraction(c) for c in poly_trim(b)]
    db = len(b) - 1
    while len(a) - 1 >= db and a != [Fraction(0)]:
        coef = a[-1] / b[-1]
        sh = len(a) - 1 - db
        for i in range(db + 1):
            a[sh + i] -= coef * b[i]
        a = poly_trim(a)
    if a == [Fraction(0)]:
        return [0]
    lcm_d = 1
    for c in a:
        lcm_d = lcm_d * c.denominator // gcd(lcm_d, c.denominator)
    return poly_prim([int(c * lcm_d) for c in a])


def poly_gcd(a, b):
    a, b = poly_prim(a), poly_prim(b)
    while b != [0]:
        a, b = b, poly_rem_pos(a, b)
    return [-c for c in a] if a[-1] < 0 else a


def poly_div_exact(a, b):
    a = [Fraction(c) for c in poly_trim(a)]
    b = [Fraction(c) for c in poly_trim(b)]
    db = len(b) - 1
    if len(a) - 1 < db:
        return [0]
    q = [Fraction(0)] * (len(a) - db)
    while len(a) - 1 >= db and a != [Fraction(0)]:
        coef = a[-1] / b[-1]
        sh = len(a) - 1 - db
        q[sh] = coef
        for i in range(db + 1):
            a[sh + i] -= coef * b[i]
        a = poly_trim(a)
    assert a == [Fraction(0)]
    lcm_d = 1
    for c in q:
        lcm_d = lcm_d * c.denominator // gcd(lcm_d, c.denominator)
    return poly_prim([int(c * lcm_d) for c in q])


# --- 2. Exact Sturm Root Isolation on (0, +inf) ---

def sturm_chain(p):
    p = poly_prim(p)
    if len(p) <= 1:
        return [p]
    chain = [p, poly_prim(poly_deriv(p))]
    while len(chain[-1]) > 1:
        r = poly_rem_pos(chain[-2], chain[-1])
        if r == [0]:
            break
        chain.append([-c for c in r])
    return chain


def sign_changes(vals):
    nz = [v for v in vals if v != 0]
    return sum(1 for i in range(len(nz) - 1) if (nz[i] > 0) != (nz[i + 1] > 0))


def sturm_roots_open(chain, lo, hi):
    v_lo = sign_changes([poly_eval(p, lo) for p in chain])
    v_hi = sign_changes([p[-1] for p in chain]) if hi == "inf" else sign_changes([poly_eval(p, hi) for p in chain])
    cnt = v_lo - v_hi
    if hi != "inf" and poly_eval(chain[0], hi) == 0:
        cnt -= 1
    return cnt


def isolate_pos_roots_samples(p):
    """Exact rational sample points in every open interval between positive real roots of p(u)."""
    p = poly_prim(p)
    while len(p) > 1 and p[0] == 0:
        p = p[1:]
    if len(p) <= 1:
        return [Fraction(1)]
    g = poly_gcd(p, poly_deriv(p))
    if len(g) > 1:
        p = poly_div_exact(p, g)
    chain = sturm_chain(p)
    total = sturm_roots_open(chain, Fraction(0), "inf")
    if total == 0:
        return [Fraction(1)]

    M = Fraction(1 + max(abs(c) for c in p[:-1]) // abs(p[-1]) + 1)
    while poly_eval(p, M) == 0:
        M += 1
    assert sturm_roots_open(chain, Fraction(0), M) == total

    ivs = []

    def bisect(lo, hi, cnt):
        if cnt == 0:
            return
        if cnt == 1:
            ivs.append((lo, hi))
            return
        mid = (lo + hi) / 2
        if poly_eval(p, mid) == 0:
            cl = sturm_roots_open(chain, lo, mid)
            bisect(lo, mid, cl)
            ivs.append((mid, mid))
            bisect(mid, hi, cnt - 1 - cl)
        else:
            cl = sturm_roots_open(chain, lo, mid)
            bisect(lo, mid, cl)
            bisect(mid, hi, cnt - cl)

    bisect(Fraction(0), M, total)

    def shrink(lo, hi, cond):
        while lo < hi and cond(lo, hi):
            mid = (lo + hi) / 2
            if poly_eval(p, mid) == 0:
                return mid, mid
            if sturm_roots_open(chain, lo, mid) == 1:
                hi = mid
            else:
                lo = mid
        return lo, hi

    ref = [shrink(lo, hi, lambda a, b: a == 0 or poly_eval(p, a) == 0 or poly_eval(p, b) == 0) for lo, hi in ivs]
    samples = [ref[0][0] / 2]
    for i in range(len(ref) - 1):
        hi_i, lo_n = ref[i][1], ref[i + 1][0]
        if hi_i < lo_n:
            samples.append((hi_i + lo_n) / 2)
        elif ref[i][0] == ref[i][1]:
            ref[i + 1] = shrink(ref[i + 1][0], ref[i + 1][1], lambda a, b, h=hi_i: a == h)
            samples.append((hi_i + ref[i + 1][0]) / 2)
        elif ref[i + 1][0] == ref[i + 1][1]:
            ref[i] = shrink(ref[i][0], ref[i][1], lambda a, b, l=lo_n: b == l)
            samples.append((ref[i][1] + lo_n) / 2)
        else:
            samples.append(hi_i)
    samples.append(ref[-1][1] + 1)
    assert len(samples) == total + 1 and all(poly_eval(p, q) != 0 for q in samples)
    return samples


# --- 3. Bivariate Polynomials in (u, s) & 2D Integer Bernstein Subdivision ---

def bv_trim(P):
    P = [poly_trim(p) for p in P]
    while len(P) > 1 and P[-1] == [0]:
        P.pop()
    return P


def bv_add(A, B):
    res = [[0] for _ in range(max(len(A), len(B)))]
    for i, a in enumerate(A):
        res[i] = poly_add(res[i], a)
    for i, b in enumerate(B):
        res[i] = poly_add(res[i], b)
    return bv_trim(res)


def bv_sub(A, B):
    res = [[0] for _ in range(max(len(A), len(B)))]
    for i, a in enumerate(A):
        res[i] = poly_add(res[i], a)
    for i, b in enumerate(B):
        res[i] = poly_sub(res[i], b)
    return bv_trim(res)


def bv_mul(A, B):
    res = [[0] for _ in range(len(A) + len(B) - 1)]
    for i, ai in enumerate(A):
        if ai != [0]:
            for j, bj in enumerate(B):
                if bj != [0]:
                    res[i + j] = poly_add(res[i + j], poly_mul(ai, bj))
    return bv_trim(res)


def bv_mul_u(A):
    return bv_trim([[0] + p if p != [0] else [0] for p in A])


def bv_strip_pos(P):
    P = bv_trim(P)
    while len(P) > 1 and P[0] == [0]:
        P = P[1:]
    min_u = min((next((i for i, c in enumerate(p) if c != 0), 10**9) for p in P if p != [0]), default=0)
    if 0 < min_u < 10**9:
        P = [p[min_u:] if len(p) > min_u else [0] for p in P]
    return bv_trim(P)


def bv_all_nonpos(P):
    has_neg = False
    for p in P:
        for c in p:
            if c > 0:
                return False
            if c < 0:
                has_neg = True
    return has_neg


def lcm_list(nums):
    res = 1
    for x in nums:
        res = res * x // gcd(res, x)
    return res


def bv_to_bernstein_2d(P):
    """Exact integer 2D Bernstein grid under u = a/(1-a), s = b/(1-b) on (0,1)^2."""
    P = bv_strip_pos(P)
    Ds = len(P) - 1
    Du = max((len(p) - 1 for p in P), default=0)
    su = lcm_list([comb(Du, i) for i in range(Du + 1)])
    ss = lcm_list([comb(Ds, j) for j in range(Ds + 1)])
    return [
        [(P[j][i] if i < len(P[j]) else 0) * (su // comb(Du, i)) * (ss // comb(Ds, j)) for i in range(Du + 1)]
        for j in range(Ds + 1)
    ]


def poly_to_bernstein_1d(p):
    D = len(p) - 1
    sc = lcm_list([comb(D, i) for i in range(D + 1)])
    return [p[i] * (sc // comb(D, i)) for i in range(D + 1)]


def de_casteljau_split(b):
    D = len(b) - 1
    if D == 0:
        return [b[0]], [b[0]]
    cur = list(b)
    left, right = [0] * (D + 1), [0] * (D + 1)
    left[0], right[D] = cur[0] << D, cur[D] << D
    for k in range(1, D + 1):
        cur = [cur[i] + cur[i + 1] for i in range(D - k + 1)]
        sh = D - k
        left[k], right[D - k] = cur[0] << sh, cur[-1] << sh
    return left, right


def shrink_1d(b):
    m = 0
    for x in b:
        m |= abs(x)
    tz = (m & -m).bit_length() - 1 if m else 0
    return [x >> tz for x in b] if tz else b


def shrink_2d(B):
    m = 0
    for row in B:
        for x in row:
            m |= abs(x)
    tz = (m & -m).bit_length() - 1 if m else 0
    return [[x >> tz for x in row] for row in B] if tz else B


def split_2d_a(B):
    lr = [de_casteljau_split(row) for row in B]
    return shrink_2d([x[0] for x in lr]), shrink_2d([x[1] for x in lr])


def split_2d_b(B):
    Ds, Du = len(B) - 1, len(B[0]) - 1
    left = [[0] * (Du + 1) for _ in range(Ds + 1)]
    right = [[0] * (Du + 1) for _ in range(Ds + 1)]
    for i in range(Du + 1):
        l, r = de_casteljau_split([B[j][i] for j in range(Ds + 1)])
        for j in range(Ds + 1):
            left[j][i], right[j][i] = l[j], r[j]
    return shrink_2d(left), shrink_2d(right)


def is_nonpos_2d(B):
    has_neg = False
    for row in B:
        for x in row:
            if x > 0:
                return False
            if x < 0:
                has_neg = True
    return has_neg


def sign_1d(b):
    hp = any(x > 0 for x in b)
    hn = any(x < 0 for x in b)
    return 0 if (hp and hn) else (1 if hp else (-1 if hn else 0))


# --- 4. Exact Enumeration & Non-Existence Proof for m = 2, 3, 4, 5 ---

def enumerate_canonical_digraphs(m):
    pairs = [(i, j) for i in range(m) for j in range(m) if i != j]
    p2b = {p: idx for idx, p in enumerate(pairs)}
    perms = list(itertools.permutations(range(m)))
    n_perms, n_bits = len(perms), len(pairs)

    if n_bits <= 12:
        N_tot = 1 << n_bits
        g = np.arange(N_tot, dtype=np.int32)
        is_min = np.ones(N_tot, dtype=bool)
        aut = np.ones(N_tot, dtype=np.int32)
        for perm in perms[1:]:
            pg = np.zeros(N_tot, dtype=np.int32)
            for b, (i, j) in enumerate(pairs):
                pg |= ((g >> b) & 1) << p2b[(perm[i], perm[j])]
            is_min &= (pg >= g)
            aut += (pg == g)
        canon, aut_c = g[is_min], aut[is_min]
        assert np.all(n_perms % aut_c == 0)
        orbit_sum = int(np.sum(n_perms // aut_c))
    else:
        half = n_bits // 2
        mask_lo = (1 << half) - 1
        lut_lo = np.zeros((n_perms, 1 << half), dtype=np.int32)
        lut_hi = np.zeros((n_perms, 1 << (n_bits - half)), dtype=np.int32)
        for pidx, perm in enumerate(perms):
            bmap = [p2b[(perm[i], perm[j])] for (i, j) in pairs]
            for v in range(1 << half):
                ol, oh = 0, 0
                for b in range(half):
                    if (v >> b) & 1:
                        ol |= (1 << bmap[b])
                        oh |= (1 << bmap[b + half])
                lut_lo[pidx, v], lut_hi[pidx, v] = ol, oh
        parts, orbit_sum = [], 0
        for start in range(0, 1 << n_bits, 65536):
            g = np.arange(start, start + 65536, dtype=np.int32)
            lo, hi = g & mask_lo, g >> half
            is_min = np.ones(65536, dtype=bool)
            aut = np.ones(65536, dtype=np.int32)
            for pidx in range(1, n_perms):
                pg = lut_lo[pidx, lo] | lut_hi[pidx, hi]
                is_min &= (pg >= g)
                aut += (pg == g)
            c, a = g[is_min], aut[is_min]
            assert np.all(n_perms % a == 0)
            parts.append(c)
            orbit_sum += int(np.sum(n_perms // a))
        canon = np.concatenate(parts)

    res = [int(x) for x in canon]
    assert len(set(res)) == len(res) and orbit_sum == (1 << n_bits)
    return res, pairs


def get_rh_polynomials(N, m):
    Vinv = VINV_CACHE[m]
    a_vals = [[] for _ in range(m + 1)]
    b_vals = [[] for _ in range(m + 1)]
    for u in range(m + 1):
        beta = 2 + u
        C0 = [[(1 if i == j else 0) + beta * N[i][j] for j in range(m)] for i in range(m)]
        C1 = [[C0[i][j] + 1 for j in range(m)] for i in range(m)]
        p0, p1 = charpoly_int_plus(C0), charpoly_int_plus(C1)
        for k in range(1, m + 1):
            a_vals[k].append(p0[k])
            b_vals[k].append(p1[k] - p0[k])

    tc = {}
    for k in range(1, m + 1):
        ak, bk = interp_poly_int(a_vals[k], Vinv), interp_poly_int(b_vals[k], Vinv)
        # Reparametrize legal region by u = beta - 2 > 0 and w = t - 1/u > 0:
        # tilde_c_k(u, w) = u * c_k(2+u, 1/u + w) = (u*a_k(u) + b_k(u)) + w * (u*b_k(u))
        tc[k] = bv_trim([poly_add([0] + ak, bk), [0] + bk])

    rh = [tc[k] for k in range(m, 0, -1)]
    if m >= 3:
        H2 = bv_sub(bv_mul(tc[1], tc[2]), bv_mul_u(tc[3]))
        rh.append(H2)
    if m == 4:
        H3 = bv_sub(bv_mul(tc[3], H2), bv_mul(bv_mul(tc[1], tc[1]), tc[4]))
        rh.append(H3)
    elif m == 5:
        # Hermite-Biehler necessary conditions for degree-5 Hurwitz polynomial:
        # P(i*w) = (c5 - c3*w^2 + c1*w^4) + i*w*(c4 - c2*w^2 + w^4)
        # Both quadratics in y = w^2 must have two distinct positive real roots, so:
        #   Delta_V = c2^2 - 4*c4 > 0   => u^2 Delta_V = tc2^2 - 4*u*tc4 > 0
        #   Delta_U = c3^2 - 4*c1*c5 > 0 => u^2 Delta_U = tc3^2 - 4*tc1*tc5 > 0
        dV = bv_sub(bv_mul(tc[2], tc[2]), bv_mul_u(bv_mul([[4]], tc[4])))
        dU = bv_sub(bv_mul(tc[3], tc[3]), bv_mul([[4]], bv_mul(tc[1], tc[5])))
        H3 = bv_sub(bv_mul(tc[3], H2), bv_mul(tc[1], bv_sub(bv_mul(tc[1], tc[4]), bv_mul_u(tc[5]))))
        inner = bv_add(bv_sub(bv_mul(tc[2], H2), bv_mul_u(bv_mul(tc[1], tc[4]))), bv_mul_u(bv_mul_u(tc[5])))
        H4 = bv_sub(bv_mul(tc[4], H3), bv_mul(tc[5], inner))
        rh.extend([dV, dU, H3, H4])
    return rh


def certify_bernstein_2d(d_poly, p_polys, rh_polys, max_boxes=8000):
    rh_b = [bv_to_bernstein_2d(P) for P in rh_polys]
    d_b = poly_to_bernstein_1d(d_poly)
    p_bs = [poly_to_bernstein_1d(pp) for pp in p_polys]
    stack = [(0, d_b, p_bs, rh_b)]
    boxes = 0
    while stack:
        axis, db, pbs, rhs = stack.pop()
        boxes += 1
        assert boxes <= max_boxes, f"Exceeded max_boxes={max_boxes}"
        sd = sign_1d(db)
        if sd != 0 and any(sign_1d(pb) == -sd for pb in pbs):
            continue
        if any(is_nonpos_2d(B) for B in rhs):
            continue
        if axis == 0:
            db_l, db_r = de_casteljau_split(db)
            db_l, db_r = shrink_1d(db_l), shrink_1d(db_r)
            pb_lr = [de_casteljau_split(pb) for pb in pbs]
            pbs_l, pbs_r = [shrink_1d(x[0]) for x in pb_lr], [shrink_1d(x[1]) for x in pb_lr]
            rh_lr = [split_2d_a(B) for B in rhs]
            stack.append((1, db_l, pbs_l, [x[0] for x in rh_lr]))
            stack.append((1, db_r, pbs_r, [x[1] for x in rh_lr]))
        else:
            rh_lr = [split_2d_b(B) for B in rhs]
            stack.append((0, db, pbs, [x[0] for x in rh_lr]))
            stack.append((0, db, pbs, [x[1] for x in rh_lr]))
    return boxes


def certify_no_counterexample_for_size(m):
    t0 = time.time()
    canon, pairs = enumerate_canonical_digraphs(m)
    Vinv = VINV_CACHE[m]
    st = {k: 0 for k in ("total", "clique", "not_perm_fast", "not_perm_sturm", "rh_direct", "bernstein_2d", "max_boxes")}
    st["total"] = len(canon)

    for g_int in canon:
        if g_int == 0:
            st["clique"] += 1
            continue
        N = [[0] * m for _ in range(m)]
        for b, (i, j) in enumerate(pairs):
            if (g_int >> b) & 1:
                N[i][j] = 1

        d_vals, p_vals = [], [[] for _ in range(m)]
        for u in range(m + 1):
            beta = 2 + u
            C = [[(1 if i == j else 0) + beta * N[i][j] for j in range(m)] for i in range(m)]
            d_vals.append(det_int(C))
            for col in range(m):
                Cr = [list(row) for row in C]
                for r in range(m):
                    Cr[r][col] = 1
                p_vals[col].append(det_int(Cr))

        d_poly = interp_poly_int(d_vals, Vinv)
        p_polys = [interp_poly_int(p_vals[c], Vinv) for c in range(m)]

        if (
            d_poly == [0]
            or any(pp == [0] for pp in p_polys)
            or (all(c >= 0 for c in d_poly) and any(all(c <= 0 for c in pp) for pp in p_polys))
            or (all(c <= 0 for c in d_poly) and any(all(c >= 0 for c in pp) for pp in p_polys))
        ):
            st["not_perm_fast"] += 1
            continue

        F = d_poly
        for pp in p_polys:
            F = poly_mul(F, pp)
        samples = isolate_pos_roots_samples(F)
        if not any(poly_eval(d_poly, x) != 0 and all(poly_eval(pp, x) * poly_eval(d_poly, x) > 0 for pp in p_polys) for x in samples):
            st["not_perm_sturm"] += 1
            continue

        rh_polys = get_rh_polynomials(N, m)
        if any(bv_all_nonpos(P) for P in rh_polys):
            st["rh_direct"] += 1
            continue

        boxes = certify_bernstein_2d(d_poly, p_polys, rh_polys)
        st["bernstein_2d"] += 1
        st["max_boxes"] = max(st["max_boxes"], boxes)

    assert st["clique"] + st["not_perm_fast"] + st["not_perm_sturm"] + st["rh_direct"] + st["bernstein_2d"] == st["total"]
    st["seconds"] = round(time.time() - t0, 2)
    return st


# --- 5. Exact Rational Verification of Geneson's 6-Vertex Counterexample ---

def det_frac(M):
    n = len(M)
    A = [[Fraction(x) for x in row] for row in M]
    det = Fraction(1)
    for col in range(n):
        piv_r = next((r for r in range(col, n) if A[r][col] != 0), None)
        if piv_r is None:
            return Fraction(0)
        if piv_r != col:
            A[col], A[piv_r] = A[piv_r], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        for r in range(col + 1, n):
            if A[r][col] != 0:
                f = A[r][col] / pv
                for c in range(col + 1, n):
                    A[r][c] -= f * A[col][c]
    return det


def solve_frac(M, b):
    n = len(M)
    A = [[Fraction(x) for x in row] + [Fraction(b[i])] for i, row in enumerate(M)]
    for col in range(n):
        piv_r = next((r for r in range(col, n) if A[r][col] != 0), None)
        if piv_r is None:
            return None
        if piv_r != col:
            A[col], A[piv_r] = A[piv_r], A[col]
        pv = A[col][col]
        for c in range(col, n + 1):
            A[col][c] /= pv
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                for c in range(col + 1, n + 1):
                    A[r][c] -= f * A[col][c]
    return [A[i][n] for i in range(n)]


def charpoly_frac_minus(M):
    n = len(M)
    A = [[Fraction(x) for x in row] for row in M]
    coeffs = [Fraction(1)]
    B = [[Fraction(1) if i == j else Fraction(0) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        AB = A if k == 1 else [[sum(A[i][r] * B[r][j] for r in range(n)) for j in range(n)] for i in range(n)]
        ck = -sum(AB[i][i] for i in range(n)) / k
        coeffs.append(ck)
        if k < n:
            B = [[AB[i][j] + (ck if i == j else Fraction(0)) for j in range(n)] for i in range(n)]
    return coeffs


def certify_geneson_n6():
    """Exact Q-verification of Geneson (arXiv:2607.21396, Theorem 3.2) at eps=1/100, delta=29/2500."""
    N = [
        [0, 0, 0, 0, 1, 1],
        [0, 0, 0, 0, 0, 1],
        [0, 0, 0, 0, 0, 1],
        [1, 1, 0, 0, 1, 0],
        [0, 0, 1, 1, 0, 0],
        [0, 0, 0, 1, 1, 0],
    ]
    n = 6
    eps, delta = Fraction(1, 100), Fraction(29, 2500)
    assert delta > 0 and eps > 0 and eps < delta / (1 + delta)

    W = [[Fraction(0) if i == j else (-1 - delta if N[i][j] == 1 else -1 + eps) for j in range(n)] for i in range(n)]
    A = [[(Fraction(1) if i == j else Fraction(0)) - W[i][j] for j in range(n)] for i in range(n)]

    x = solve_frac(A, [Fraction(1)] * n)
    assert x is not None and all(v > 0 for v in x)
    for i in range(n):
        assert sum(A[i][j] * x[j] for j in range(n)) == Fraction(1)

    J_mat = [[-A[i][j] for j in range(n)] for i in range(n)]
    coeffs = charpoly_frac_minus(J_mat)
    assert all(c > 0 for c in coeffs)
    H = [[coeffs[2 * i - j + 1] if 0 <= 2 * i - j + 1 <= n else Fraction(0) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        assert det_frac([row[:k] for row in H[:k]]) > 0

    assert any(N[i][j] == 1 for i in range(n) for j in range(n) if i != j)

    # Verify full CTLN nondegeneracy across all 63 nonempty subsets
    for mask in range(1, 1 << n):
        rho = [i for i in range(n) if (mask >> i) & 1]
        k = len(rho)
        sub = [[A[rho[i]][rho[j]] for j in range(k)] for i in range(k)]
        assert det_frac(sub) != 0
        for col in range(k):
            sub_r = [list(row) for row in sub]
            for r in range(k):
                sub_r[r][col] = Fraction(1)
            assert det_frac(sub_r) != 0

    return {"n": 6, "eps": str(eps), "delta": str(delta), "x_min": str(min(x)), "nondeg_subsets": (1 << n) - 1}


def main():
    t0 = time.time()
    print("Certifying lower bound n_min >= 6 (exact zero-float exhaustive proof for m = 2, 3, 4, 5)...")
    for m in (2, 3, 4, 5):
        print(f"  m={m}: {certify_no_counterexample_for_size(m)}")
    print("Certifying upper bound n_min <= 6 (exact Q-verification of Geneson's 6-vertex counterexample)...")
    print(f"  n=6: {certify_geneson_n6()}")
    print(f"All certifications passed in {time.time() - t0:.2f}s.")
    print(json.dumps({"interval": [str(Fraction(6)), str(Fraction(6))]}))


if __name__ == "__main__":
    main()
