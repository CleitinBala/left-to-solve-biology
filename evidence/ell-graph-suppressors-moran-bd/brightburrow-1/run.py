"""Certified suppressor proof for ell-graph-suppressors-moran-bd (N = 6, 8, ..., 24).

Proves rigorously in exact integer/rational arithmetic (zero floating-point arithmetic):
  1. Builds the exact symmetry-reduced Birth-death Moran linear system M(r) x(r) = b(r)
     for every even order N = 2n + 2 from N = 6 to N_max = 24.
  2. Reconstructs the exact coprime rational function Phi_{ell_N}(r) = P_N(r) / Q_N(r)
     via multi-prime modular block-tridiagonal solves, Cauchy rational interpolation, and CRT.
  3. Deterministically certifies P_N(r)/Q_N(r) == Phi_{ell_N}(r) identically in Q(r) using
     Cramer's degree bound, Cauchy-Hadamard coefficient bounds on |z| = 1, and multi-prime
     identity checks whose prime product strictly exceeds the coefficient bound (zero error).
  4. Independently validates the symmetry reduction and exact rational function against the
     raw full 2^N-state Birth-death graph equations for all N <= 14 (N = 6, 8, 10, 12, 14)
     at multiple rational r > 1 (plus direct full-system dense solve for N = 6, 8).
  5. Shifts r = 1 + t and certifies Q_N(1+t) > 0 and Num(Phi_0 - Phi_{ell_N})(1+t) > 0 for
     all t > 0 via exact Polya/Descartes coefficient positivity (with exact primitive Sturm
     sequence fallback).

Prints progress to stderr and ONE final JSON line to stdout: {"interval": ["24", "24"]}.
"""
import json
import sys
import time
from fractions import Fraction
from math import gcd, isqrt
import numpy as np

N_MAX_TARGET = 24  # Certify all even orders N = 6, 8, ..., 24 (previous record: 10)
PRIME_LIMIT = 1_500_000_000  # < 2^30.5 so (p-1)^2 < 2.25e18 < 2^63-1 (exact int64)


# --- Exact integer & modular arithmetic helpers ---------------------------------------------

def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def generate_primes_below(limit, count):
    p = limit - 1 if limit % 2 == 0 else limit - 2
    out = []
    while len(out) < count:
        if is_prime(p):
            out.append(p)
        p -= 2
    return out


def crt_combine(remainders, moduli):
    x, M = 0, 1
    for r, m in zip(remainders, moduli):
        t = ((r - x) % m) * pow(M % m, -1, m) % m
        x += M * t
        M *= m
    return x, M


def rational_reconstruct(a, m):
    a %= m
    b = isqrt(m // 2)
    r0, r1 = m, a
    t0, t1 = 0, 1
    while r1 > b:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if t1 < 0:
        r1, t1 = -r1, -t1
    if t1 == 0 or t1 > b or gcd(abs(r1), t1) != 1 or (r1 - a * t1) % m != 0:
        return None
    return r1, t1


def batch_inv_mod_p(a, p, rows=8):
    """Exact 2D Montgomery batch modular inversion in int64 (zero overflow for p < 1.5e9)."""
    B = len(a)
    if B <= 16:
        return np.array([pow(int(x), -1, p) for x in a], dtype=np.int64)
    C = (B + rows - 1) // rows
    pad = rows * C - B
    if pad:
        ap = np.empty(rows * C, dtype=np.int64)
        ap[:B] = a
        ap[B:] = 1
    else:
        ap = a
    M = ap.reshape(rows, C)
    pref = np.empty((rows, C), dtype=np.int64)
    pref[0] = M[0]
    for i in range(1, rows):
        pref[i] = (pref[i - 1] * M[i]) % p
    inv_acc = np.array([pow(int(x), -1, p) for x in pref[rows - 1]], dtype=np.int64)
    out = np.empty((rows, C), dtype=np.int64)
    for i in range(rows - 1, 0, -1):
        out[i] = (inv_acc * pref[i - 1]) % p
        inv_acc = (inv_acc * M[i]) % p
    out[0] = inv_acc
    return out.ravel()[:B]


# --- Exact polynomial shift, Polya positivity, and primitive Sturm sequence -----------------

def poly_trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_content(p):
    g = 0
    for c in p:
        g = gcd(g, abs(c))
        if g == 1:
            return 1
    return g


def poly_primitive(p):
    p = poly_trim(p)
    if not p:
        return []
    g = poly_content(p)
    return [c // g for c in p] if g > 1 else p


def poly_shift_plus_one(p):
    """Exact integer Horner shift returning q(t) = p(1 + t)."""
    p = poly_trim(p)
    d = len(p) - 1
    if d < 0:
        return []
    c = list(p)
    for k in range(d):
        for j in range(d - 1, k - 1, -1):
            c[j] += c[j + 1]
    return poly_trim(c)


def poly_deriv(p):
    return poly_trim([i * p[i] for i in range(1, len(p))]) if len(p) > 1 else []


def poly_pseudo_rem(a, b):
    """Sign-preserving exact integer pseudo-remainder (scales a by positive |lc(b)|//g)."""
    r = poly_trim(a)
    b = poly_trim(b)
    db, lb = len(b) - 1, b[-1]
    while len(r) - 1 >= db and r:
        sh = len(r) - 1 - db
        lr = r[-1]
        g = gcd(abs(lr), abs(lb))
        mul_r = abs(lb) // g
        mul_b = (lr // g) * (1 if lb > 0 else -1)
        for i in range(len(r)):
            r[i] *= mul_r
        for i in range(db + 1):
            r[i + sh] -= mul_b * b[i]
        r = poly_trim(r)
    return r


def poly_gcd(a, b):
    a = poly_primitive(a)
    if a and a[-1] < 0:
        a = [-c for c in a]
    b = poly_primitive(b)
    if b and b[-1] < 0:
        b = [-c for c in b]
    while b:
        r = poly_pseudo_rem(a, b)
        r = poly_primitive(r)
        if r and r[-1] < 0:
            r = [-c for c in r]
        a, b = b, r
    return a


def poly_exact_div(a, b):
    r = poly_trim(a)
    b = poly_trim(b)
    da, db, lb = len(r) - 1, len(b) - 1, b[-1]
    q = [0] * (da - db + 1)
    for k in range(da - db, -1, -1):
        c = r[k + db]
        assert c % lb == 0
        qk = c // lb
        q[k] = qk
        if qk:
            for j in range(db + 1):
                r[k + j] -= qk * b[j]
    assert not poly_trim(r)
    return poly_trim(q)


def certify_positive_on_pos_reals(p):
    """Certify p(t) > 0 for all real t > 0 (after factoring out t^k at t = 0)."""
    p = poly_trim(p)
    if not p:
        return False, {"reason": "zero"}
    k = 0
    while k < len(p) and p[k] == 0:
        k += 1
    q = poly_primitive(p[k:])
    if not q or q[0] <= 0 or q[-1] <= 0:
        return False, {"reason": "non-positive endpoint", "t_mult": k}
    if all(c >= 0 for c in q):
        return True, {"method": "polya_nonneg_coeffs", "t_mult": k, "deg": len(q) - 1}

    # Fallback: exact primitive Sturm sequence on squarefree part of q(t)
    g = poly_gcd(q, poly_deriv(q))
    sqf = poly_exact_div(q, g) if len(g) > 1 else q
    if sqf[-1] < 0:
        sqf = [-c for c in sqf]
    chain = [sqf, poly_primitive(poly_deriv(sqf))]
    while len(chain[-1]) > 1:
        rem = poly_pseudo_rem(chain[-2], chain[-1])
        if not rem:
            break
        neg_rem = [-c for c in rem]
        c = poly_content(neg_rem)
        chain.append([v // c for v in neg_rem] if c > 1 else neg_rem)
    if len(chain[-1]) != 1:
        return False, {"reason": "sturm_incomplete"}

    def sign_changes(vals):
        nz = [1 if v > 0 else -1 for v in vals if v != 0]
        return sum(1 for i in range(len(nz) - 1) if nz[i] != nz[i + 1])

    s0 = [next(c for c in poly if c != 0) for poly in chain]
    sinf = [poly[-1] for poly in chain]
    roots_pos = sign_changes(s0) - sign_changes(sinf)
    val1 = sum(q)
    ok = (roots_pos == 0) and (val1 > 0)
    return ok, {"method": "sturm_exact", "t_mult": k, "deg": len(q) - 1, "roots_pos": roots_pos}


# --- Symmetry-reduced ell_{2n+2} Birth-death Moran chain ------------------------------------

def canon_state(i, j, a, b):
    """Canonical representative under Aut(ell_{2n+2}) >= (S_n x S_n) rtimes Z_2."""
    return (i, j, a, b) if (i, a) <= (j, b) else (j, i, b, a)


def build_reduced_chain(n):
    """Build exact integer block-tridiagonal equations M(r) x(r) = b(r) for ell_{2n+2}.

    Vertices: A (size n, deg 2n), B (size n, deg 2n), a (deg n+1), b (deg n+1).
    State (i, j, a, b) tracks mutant counts i in A, j in B, bits a, b in {0, 1},
    reduced by (i, a) <= (j, b) and grouped into blocks by total mutants k = i+j+a+b.
    Equations are scaled by D = 2n(n+1) and reduced by row gcd to exact integers.
    """
    N = 2 * n + 2
    blocks = [[] for _ in range(N)]
    for i in range(n + 1):
        for j in range(n + 1):
            for a in (0, 1):
                for b in (0, 1):
                    if (i, a) > (j, b):
                        continue
                    k = i + j + a + b
                    if 1 <= k <= N - 1:
                        blocks[k].append((i, j, a, b))
    idx_in_block = {}
    for k in range(1, N):
        blocks[k].sort()
        for pos, s in enumerate(blocks[k]):
            idx_in_block[s] = (k, pos)

    D0, D1, L, U, B1 = [None] * N, [None] * N, [None] * N, [None] * N, [None] * N
    for k in range(1, N):
        sk = len(blocks[k])
        sk_prev = len(blocks[k - 1]) if k > 1 else 0
        sk_next = len(blocks[k + 1]) if k < N - 1 else 0
        d0, d1, b1 = [0] * sk, [0] * sk, [0] * sk
        lk = [[0] * sk_prev for _ in range(sk)]
        uk = [[0] * sk_next for _ in range(sk)]

        for r_idx, (i, j, a, b) in enumerate(blocks[k]):
            up_trans = {}
            for w, ns in (
                ((n - i) * ((n + 1) * (i + j) + 2 * n * a), canon_state(i + 1, j, a, b)),
                ((n - j) * ((n + 1) * (i + j) + 2 * n * b), canon_state(i, j + 1, a, b)),
                ((1 - a) * ((n + 1) * i + 2 * n * b), canon_state(i, j, 1, b)),
                ((1 - b) * ((n + 1) * j + 2 * n * a), canon_state(i, j, a, 1)),
            ):
                if w:
                    up_trans[ns] = up_trans.get(ns, 0) + w
            dn_trans = {}
            for w, ns in (
                (i * ((n + 1) * (2 * n - i - j) + 2 * n * (1 - a)), canon_state(i - 1, j, a, b)),
                (j * ((n + 1) * (2 * n - i - j) + 2 * n * (1 - b)), canon_state(i, j - 1, a, b)),
                (a * ((n + 1) * (n - i) + 2 * n * (1 - b)), canon_state(i, j, 0, b)),
                (b * ((n + 1) * (n - j) + 2 * n * (1 - a)), canon_state(i, j, a, 0)),
            ):
                if w:
                    dn_trans[ns] = dn_trans.get(ns, 0) + w

            tot_up = sum(up_trans.values())
            tot_dn = sum(dn_trans.values())
            g = gcd(tot_up, tot_dn)
            for v in up_trans.values():
                g = gcd(g, v)
            for v in dn_trans.values():
                g = gcd(g, v)
            if g > 1:
                tot_up //= g
                tot_dn //= g
                up_trans = {k2: v // g for k2, v in up_trans.items()}
                dn_trans = {k2: v // g for k2, v in dn_trans.items()}

            d1[r_idx], d0[r_idx] = tot_up, tot_dn
            for ns, v in up_trans.items():
                if ns == (n, n, 1, 1):
                    b1[r_idx] += v
                else:
                    kk, pos = idx_in_block[ns]
                    assert kk == k + 1
                    uk[r_idx][pos] += v
            for ns, v in dn_trans.items():
                if ns == (0, 0, 0, 0):
                    continue
                kk, pos = idx_in_block[ns]
                assert kk == k - 1
                lk[r_idx][pos] += v

        D0[k], D1[k], L[k], U[k], B1[k] = d0, d1, lk, uk, b1

    assert blocks[1] == [(0, 0, 0, 1), (0, 1, 0, 0)]
    return {
        "n": n, "N": N, "m": sum(len(blocks[k]) for k in range(1, N)),
        "blocks": blocks, "idx": idx_in_block,
        "D0": D0, "D1": D1, "L": L, "U": U, "B1": B1,
        "D0_np": [None] + [np.array(D0[k], dtype=np.int64) for k in range(1, N)],
        "D1_np": [None] + [np.array(D1[k], dtype=np.int64) for k in range(1, N)],
        "L_np": [None] + [np.array(L[k], dtype=np.int64) for k in range(1, N)],
        "U_np": [None] + [np.array(U[k], dtype=np.int64) for k in range(1, N)],
        "B1_np": [None] + [np.array(B1[k], dtype=np.int64) for k in range(1, N)],
    }


def eval_phi_mod_p_batched(ch, r_vals, p):
    """Exact int64 batched block-tridiagonal Thomas algorithm mod p (p < 1.5e9 -> zero overflow)."""
    n, N = ch["n"], ch["N"]
    r_arr = np.array([r % p for r in r_vals], dtype=np.int64)
    B = len(r_arr)

    inv_np1 = pow(n + 1, -1, p)
    v = np.empty((B, 2), dtype=np.int64)
    v[:, 0] = inv_np1
    v[:, 1] = (n * inv_np1) % p

    E_prev = None
    for k in range(1, N):
        d0, d1 = ch["D0_np"][k], ch["D1_np"][k]
        sk = len(d0)
        ncols = len(ch["D0_np"][k + 1]) if k < N - 1 else 1
        Aug = np.zeros((B, sk, sk + ncols), dtype=np.int64)
        idx = np.arange(sk)
        Aug[:, idx, idx] = (d0[None, :] + r_arr[:, None] * d1[None, :]) % p
        if k > 1:
            Lk = ch["L_np"][k]
            LE = np.matmul(Lk[None, :, :], E_prev) % p
            Aug[:, :, :sk] = (Aug[:, :, :sk] - LE) % p
        if k < N - 1:
            Uk = ch["U_np"][k]
            Aug[:, :, sk:] = (r_arr[:, None, None] * Uk[None, :, :]) % p
        else:
            b1 = ch["B1_np"][k]
            Aug[:, :, sk] = (r_arr[:, None] * b1[None, :]) % p

        for col in range(sk):
            piv = Aug[:, col, col]
            zeros = np.flatnonzero(piv == 0)
            if len(zeros):
                for bi in zeros:
                    found = False
                    for r2 in range(col + 1, sk):
                        if Aug[bi, r2, col] != 0:
                            Aug[bi, [col, r2]] = Aug[bi, [r2, col]]
                            found = True
                            break
                    if not found:
                        return None, False
                piv = Aug[:, col, col]
            inv_p = batch_inv_mod_p(piv, p)
            Aug[:, col, col + 1:] = (Aug[:, col, col + 1:] * inv_p[:, None]) % p
            if col + 1 < sk:
                fac = Aug[:, col + 1:, col]
                Aug[:, col + 1:, col + 1:] = (
                    Aug[:, col + 1:, col + 1:] - fac[:, :, None] * Aug[:, col:col + 1, col + 1:]
                ) % p

        for col in range(sk - 1, 0, -1):
            fac = Aug[:, :col, col]
            Aug[:, :col, sk:] = (Aug[:, :col, sk:] - fac[:, :, None] * Aug[:, col:col + 1, sk:]) % p

        if k < N - 1:
            E_prev = Aug[:, :, sk:]
            v_next = np.zeros((B, ncols), dtype=np.int64)
            for i in range(sk):
                v_next = (v_next + (v[:, i:i + 1] * E_prev[:, i, :]) % p) % p
            v = v_next
        else:
            x_last = Aug[:, :, sk]
            phi = np.zeros(B, dtype=np.int64)
            for i in range(sk):
                phi = (phi + (v[:, i] * x_last[:, i]) % p) % p
            return phi, True


def cauchy_interp_consec_mod_p(ys_np, p, deg_bound=None):
    """Exact Cauchy rational interpolation mod p at nodes x = 1, 2, ..., M."""
    M = len(ys_np)
    dd = ys_np.astype(np.int64).copy()
    for j in range(1, M):
        inv_j = pow(j, -1, p)
        dd[j:] = ((dd[j:] - dd[j - 1:-1]) * inv_j) % p

    F = np.zeros(M, dtype=np.int64)
    basis = np.zeros(M, dtype=np.int64)
    basis[0] = 1
    for j in range(M):
        cj = int(dd[j])
        if cj:
            F[:j + 1] = (F[:j + 1] + cj * basis[:j + 1]) % p
        if j + 1 < M:
            xj = j + 1
            basis[1:j + 2] = (basis[0:j + 1] - xj * basis[1:j + 2]) % p
            basis[0] = (-xj * basis[0]) % p

    G = np.zeros(M + 1, dtype=np.int64)
    G[0] = 1
    for j in range(1, M + 1):
        G[1:j + 1] = (G[0:j] - j * G[1:j + 1]) % p
        G[0] = (-j * G[0]) % p

    def trim(a):
        nz = np.flatnonzero(a)
        return a[:nz[-1] + 1] if len(nz) else np.zeros(0, dtype=np.int64)

    def pdivmod(a, b):
        a = trim(a.copy())
        b = trim(b)
        db = len(b) - 1
        inv_lb = pow(int(b[-1]), -1, p)
        if len(a) - 1 < db:
            return np.zeros(0, dtype=np.int64), a
        q = np.zeros(len(a) - db, dtype=np.int64)
        while len(a) - 1 >= db and len(a):
            sh = len(a) - 1 - db
            c = (int(a[-1]) * inv_lb) % p
            q[sh] = c
            a[sh:sh + db + 1] = (a[sh:sh + db + 1] - c * b) % p
            a = trim(a)
        return trim(q), a

    def pmul(a, b):
        if len(a) == 0 or len(b) == 0:
            return np.zeros(0, dtype=np.int64)
        res = np.zeros(len(a) + len(b) - 1, dtype=np.int64)
        if len(a) > len(b):
            a, b = b, a
        for i, ai in enumerate(a):
            ai = int(ai)
            if ai:
                res[i:i + len(b)] = (res[i:i + len(b)] + ai * b) % p
        return trim(res)

    def psub(a, b):
        L = max(len(a), len(b))
        res = np.zeros(L, dtype=np.int64)
        res[:len(a)] = a
        res[:len(b)] = (res[:len(b)] - b) % p
        return trim(res)

    r0, r1 = trim(G), trim(F)
    t0, t1 = np.zeros(0, dtype=np.int64), np.array([1], dtype=np.int64)
    bound = deg_bound if deg_bound is not None else (M // 2)
    while len(r1) - 1 >= bound:
        q, r2 = pdivmod(r0, r1)
        t2 = psub(t0, pmul(q, t1))
        r0, r1 = r1, r2
        t0, t1 = t1, t2

    inv_lc = pow(int(t1[-1]), -1, p)
    return ((r1 * inv_lc) % p).tolist(), ((t1 * inv_lc) % p).tolist()


def eval_poly_mod_p_vec(poly, xs_np, p):
    acc = np.zeros_like(xs_np)
    for c in reversed(poly):
        acc = (acc * xs_np + (c % p)) % p
    return acc


def cauchy_hadamard_bounds(ch):
    """Deterministic integer upper bounds on max_{|z|=1} |det(M(z))| and |(n+1)det(M(z))Phi(z)|."""
    n, N, m = ch["n"], ch["N"], ch["m"]
    offsets = {}
    cur = 0
    for k in range(1, N):
        offsets[k] = cur
        cur += len(ch["blocks"][k])
    row_sq = [0] * m
    col_sq = [0] * m
    b_sq = 0
    for k in range(1, N):
        off = offsets[k]
        d0, d1, Lk, Uk, b1 = ch["D0"][k], ch["D1"][k], ch["L"][k], ch["U"][k], ch["B1"][k]
        for r in range(len(d0)):
            ri = off + r
            v = d0[r] + d1[r]
            row_sq[ri] += v * v
            col_sq[ri] += v * v
            if k > 1:
                off_p = offsets[k - 1]
                for c, val in enumerate(Lk[r]):
                    if val:
                        row_sq[ri] += val * val
                        col_sq[off_p + c] += val * val
            if k < N - 1:
                off_n = offsets[k + 1]
                for c, val in enumerate(Uk[r]):
                    if val:
                        row_sq[ri] += val * val
                        col_sq[off_n + c] += val * val
            if b1[r]:
                b_sq += b1[r] * b1[r]

    def isqrt_ceil(x):
        return 0 if x == 0 else isqrt(x - 1) + 1

    prod_row_sq = 1
    for v in row_sq:
        prod_row_sq *= v
    prod_col_sq = 1
    for v in col_sq:
        prod_col_sq *= v
    H_Q = min(isqrt_ceil(prod_row_sq), isqrt_ceil(prod_col_sq))
    H_P = isqrt_ceil((prod_col_sq // col_sq[0]) * b_sq) + n * isqrt_ceil((prod_col_sq // col_sq[1]) * b_sq)
    return H_Q, H_P


# --- Independent full 2^N-state Birth-death validation for N <= 14 --------------------------

def solve_reduced_exact_fraction(ch, r_val):
    """Exact Fraction block-tridiagonal solve returning map {canon_state: Fraction}."""
    n, N = ch["n"], ch["N"]
    blocks = ch["blocks"]
    E = [None] * N
    for k in range(1, N):
        sk = len(blocks[k])
        S = [[Fraction(0)] * sk for _ in range(sk)]
        for i in range(sk):
            S[i][i] = Fraction(ch["D0"][k][i]) + r_val * Fraction(ch["D1"][k][i])
        if k > 1:
            Lk, Ep, sk_p = ch["L"][k], E[k - 1], len(blocks[k - 1])
            for i in range(sk):
                for t in range(sk_p):
                    lval = Lk[i][t]
                    if lval:
                        for j in range(sk):
                            if Ep[t][j]:
                                S[i][j] -= lval * Ep[t][j]
        if k < N - 1:
            Uk, sk_n = ch["U"][k], len(blocks[k + 1])
            RHS = [[r_val * Fraction(Uk[i][j]) for j in range(sk_n)] for i in range(sk)]
        else:
            b1 = ch["B1"][k]
            RHS = [[r_val * Fraction(b1[i])] for i in range(sk)]
        ncols = len(RHS[0])
        for col in range(sk):
            piv = next(r2 for r2 in range(col, sk) if S[r2][col] != 0)
            if piv != col:
                S[col], S[piv] = S[piv], S[col]
                RHS[col], RHS[piv] = RHS[piv], RHS[col]
            pv = S[col][col]
            for j in range(col, sk):
                S[col][j] /= pv
            for j in range(ncols):
                RHS[col][j] /= pv
            for r2 in range(sk):
                if r2 != col and S[r2][col] != 0:
                    fac = S[r2][col]
                    for j in range(col, sk):
                        S[r2][j] -= fac * S[col][j]
                    for j in range(ncols):
                        RHS[r2][j] -= fac * RHS[col][j]
        E[k] = RHS
    x_map = {(0, 0, 0, 0): Fraction(0), (n, n, 1, 1): Fraction(1)}
    x_blk = [None] * N
    x_blk[N - 1] = [E[N - 1][i][0] for i in range(len(blocks[N - 1]))]
    for k in range(N - 2, 0, -1):
        Ek, xn = E[k], x_blk[k + 1]
        x_blk[k] = [sum(Ek[i][j] * xn[j] for j in range(len(xn))) for i in range(len(Ek))]
    for k in range(1, N):
        for s, val in zip(blocks[k], x_blk[k]):
            x_map[s] = val
    return x_map


def build_raw_ell_graph(n):
    """Explicit raw adjacency list of ell_{2n+2}: 0..n-1 = A, n..2n-1 = B, 2n = a, 2n+1 = b."""
    N = 2 * n + 2
    adj = [set() for _ in range(N)]
    for u in range(2 * n):
        for v in range(2 * n):
            if u != v:
                adj[u].add(v)
    a_v, b_v = 2 * n, 2 * n + 1
    for u in range(n):
        adj[a_v].add(u)
        adj[u].add(a_v)
    for u in range(n, 2 * n):
        adj[b_v].add(u)
        adj[u].add(b_v)
    adj[a_v].add(b_v)
    adj[b_v].add(a_v)
    return [sorted(s) for s in adj]


def verify_full_2n_chain(ch, P, Q, r_fracs):
    """Verify exact equality with the FULL 2^N-state Birth-death chain on raw graph ell_{2n+2}.

    For every r in r_fracs:
      - Lifts the exact Fraction reduced solution to all 2^N subsets S of V(ell_N) and checks
        ALL 2^N - 2 harmonic balance equations directly on the raw adjacency list in exact
        integer arithmetic (clearing denominators). Since the absorbing connected Bd chain has
        a unique harmonic solution, zero residual across all 2^N - 2 states rigorously proves
        exact equality with the full 2^N-state chain.
      - Checks that the uniform average over all N single-mutant vertices equals P(r)/Q(r).
    Additionally, for N = 6 (62 transient states), solves the full 62x62 raw system directly
    from scratch via Gaussian elimination over Q without using any symmetry reduction.
    """
    n, N = ch["n"], ch["N"]
    adj_list = build_raw_ell_graph(n)
    deg = [len(s) for s in adj_list]
    D_deg = 2 * n * (n + 1)
    deg_mult = [D_deg // d for d in deg]  # integer = D_deg / deg(u)

    mask_A = (1 << n) - 1
    mask_B = ((1 << n) - 1) << n
    bit_a = 1 << (2 * n)
    bit_b = 1 << (2 * n + 1)

    for r_val in r_fracs:
        x_map = solve_reduced_exact_fraction(ch, r_val)
        p_val = sum(Fraction(c) * (r_val ** k) for k, c in enumerate(P))
        q_val = sum(Fraction(c) * (r_val ** k) for k, c in enumerate(Q))
        phi_pq = p_val / q_val

        # Clear common denominator L across all x_map values for fast exact integer check
        L_den = 1
        for val in x_map.values():
            L_den = (L_den * val.denominator) // gcd(L_den, val.denominator)
        x_int_map = {s: val.numerator * (L_den // val.denominator) for s, val in x_map.items()}

        r_num, r_den = r_val.numerator, r_val.denominator
        # Precompute bitmask -> exact integer numerator x_full[mask] (common denom L_den)
        x_full = [0] * (1 << N)
        for mask in range(1 << N):
            i = (mask & mask_A).bit_count()
            j = (mask & mask_B).bit_count()
            a = 1 if (mask & bit_a) else 0
            b = 1 if (mask & bit_b) else 0
            x_full[mask] = x_int_map[canon_state(i, j, a, b)]

        assert x_full[0] == 0 and x_full[(1 << N) - 1] == L_den

        # Check ALL 2^N - 2 raw full-graph Bd harmonic equations in exact Python integers
        # Scaled by D_deg * r_den * L_den: mutant birth weight = r_num * deg_mult[u],
        # resident birth weight = r_den * deg_mult[u].
        for mask in range(1, (1 << N) - 1):
            lhs_rate = 0
            rhs_val = 0
            for u in range(N):
                u_mut = (mask >> u) & 1
                wt = (r_num if u_mut else r_den) * deg_mult[u]
                for v in adj_list[u]:
                    if ((mask >> v) & 1) != u_mut:
                        lhs_rate += wt
                        rhs_val += wt * x_full[mask ^ (1 << v)]
            assert lhs_rate * x_full[mask] == rhs_val, f"Full 2^N residual nonzero at N={N}, mask={mask}"

        phi_full = Fraction(sum(x_full[1 << v] for v in range(N)), N * L_den)
        assert phi_full == phi_pq, f"Full 2^N Phi mismatch at N={N}, r={r_val}"

    # Direct symmetry-free exact 62x62 full Gaussian elimination solve for N = 6 at r = 3/2
    if N == 6:
        r_val = Fraction(3, 2)
        T = (1 << N) - 2
        M = [[Fraction(0)] * (T + 1) for _ in range(T)]
        for idx_m in range(T):
            mask = idx_m + 1
            for u in range(N):
                u_mut = (mask >> u) & 1
                wt = (r_val if u_mut else Fraction(1)) / deg[u]
                for v in adj_list[u]:
                    if ((mask >> v) & 1) != u_mut:
                        nmask = mask ^ (1 << v)
                        M[idx_m][idx_m] += wt
                        if nmask == (1 << N) - 1:
                            M[idx_m][T] += wt
                        elif nmask > 0:
                            M[idx_m][nmask - 1] -= wt
        for col in range(T):
            piv = next(r2 for r2 in range(col, T) if M[r2][col] != 0)
            if piv != col:
                M[col], M[piv] = M[piv], M[col]
            pv = M[col][col]
            for j in range(col, T + 1):
                M[col][j] /= pv
            for r2 in range(T):
                if r2 != col and M[r2][col] != 0:
                    fac = M[r2][col]
                    for j in range(col, T + 1):
                        M[r2][j] -= fac * M[col][j]
        phi_direct = sum(M[(1 << v) - 1][T] for v in range(N)) / N
        p_val = sum(Fraction(c) * (r_val ** k) for k, c in enumerate(P))
        q_val = sum(Fraction(c) * (r_val ** k) for k, c in enumerate(Q))
        assert phi_direct == p_val / q_val


# --- Main exact certification loop ----------------------------------------------------------

def certify_order(n, primes_pool):
    t0 = time.monotonic()
    N = 2 * n + 2
    ch = build_reduced_chain(n)
    m = ch["m"]

    # Step 1: Prime 0 discovers exact degrees dP, dQ
    p_idx = 0
    while True:
        p0 = primes_pool[p_idx]; p_idx += 1
        xs0 = list(range(1, 2 * m + 3))
        ys0, ok = eval_phi_mod_p_batched(ch, xs0, p0)
        if not ok:
            continue
        P0, Q0 = cauchy_interp_consec_mod_p(ys0, p0)
        dP, dQ = len(P0) - 1, len(Q0) - 1
        break

    M_interp = dP + dQ + 2
    M_ver = m + max(dP, dQ) + 1
    M_eval = max(M_interp, M_ver)
    xs_eval = list(range(1, M_eval + 1))

    # Confirm Prime 0 matches all M_ver points
    assert len(xs0) >= M_ver
    xs0_ver = np.array(xs0[:M_ver], dtype=np.int64)
    p0_v = eval_poly_mod_p_vec(P0, xs0_ver, p0)
    q0_v = eval_poly_mod_p_vec(Q0, xs0_ver, p0)
    assert np.all(q0_v != 0) and np.all((p0_v - ys0[:M_ver] * q0_v) % p0 == 0)

    Ps, Qs, used_primes = [P0], [Q0], [p0]
    sentinels_prev = None
    P_int = Q_int = None

    # Step 2: Multi-prime CRT + rational reconstruction
    while P_int is None:
        p = primes_pool[p_idx]; p_idx += 1
        ys, ok = eval_phi_mod_p_batched(ch, xs_eval, p)
        if not ok:
            continue
        Pp, Qp = cauchy_interp_consec_mod_p(ys[:M_interp], p, deg_bound=dP + 1)
        if len(Pp) - 1 != dP or len(Qp) - 1 != dQ:
            continue
        xs_ver_np = np.array(xs_eval[:M_ver], dtype=np.int64)
        pv = eval_poly_mod_p_vec(Pp, xs_ver_np, p)
        qv = eval_poly_mod_p_vec(Qp, xs_ver_np, p)
        if not (np.all(qv != 0) and np.all((pv - ys[:M_ver] * qv) % p == 0)):
            continue

        Ps.append(Pp); Qs.append(Qp); used_primes.append(p)

        if len(used_primes) >= 3 and (len(used_primes) <= 12 or len(used_primes) % 4 == 0):
            M_mod = 1
            for pr in used_primes:
                M_mod *= pr
            s_now = []
            ok_s = True
            for arr, idx_c in ((Ps, 0), (Qs, 0), (Qs, dQ // 2)):
                x, _ = crt_combine([a[idx_c] for a in arr], used_primes)
                rr = rational_reconstruct(x, M_mod)
                if rr is None:
                    ok_s = False
                    break
                s_now.append(rr)
            if ok_s and s_now == sentinels_prev:
                P_rat, Q_rat = [], []
                full_ok = True
                for arr, target in ((Ps, P_rat), (Qs, Q_rat)):
                    for di in range(len(arr[0])):
                        x, _ = crt_combine([a[di] for a in arr], used_primes)
                        rr = rational_reconstruct(x, M_mod)
                        if rr is None:
                            full_ok = False
                            break
                        target.append(rr)
                    if not full_ok:
                        break
                if full_ok:
                    lcm_d = 1
                    for _, d in P_rat + Q_rat:
                        lcm_d = (lcm_d * d) // gcd(lcm_d, d)
                    P_cand = [num * (lcm_d // den) for num, den in P_rat]
                    Q_cand = [num * (lcm_d // den) for num, den in Q_rat]
                    g = 0
                    for c in P_cand + Q_cand:
                        g = gcd(g, abs(c))
                    if g > 1:
                        P_cand = [c // g for c in P_cand]
                        Q_cand = [c // g for c in Q_cand]
                    if Q_cand[-1] < 0:
                        P_cand = [-c for c in P_cand]
                        Q_cand = [-c for c in Q_cand]
                    P_int, Q_int = P_cand, Q_cand
            elif ok_s:
                sentinels_prev = s_now

    # Step 3: Deterministic zero-error Cauchy-Hadamard multi-prime proof of H(r) == 0 in Z[r]
    H_Q, H_P = cauchy_hadamard_bounds(ch)
    B_coeff = (n + 1) * sum(abs(c) for c in P_int) * H_Q + sum(abs(c) for c in Q_int) * H_P

    prod_cert = 1
    cert_primes = 0
    for p, Pp, Qp in zip(used_primes, Ps, Qs):
        lc_mod = Q_int[-1] % p
        if lc_mod == 0:
            continue
        inv_lc = pow(lc_mod, -1, p)
        if (all((c * inv_lc) % p == cp for c, cp in zip(P_int, Pp))
                and all((c * inv_lc) % p == cq for c, cq in zip(Q_int, Qp))):
            prod_cert *= p
            cert_primes += 1

    extra_p = 0
    xs_ver_list = list(range(1, M_ver + 1))
    xs_ver_np = np.array(xs_ver_list, dtype=np.int64)
    while prod_cert <= B_coeff:
        p = primes_pool[p_idx]; p_idx += 1
        if Q_int[-1] % p == 0:
            continue
        pv = eval_poly_mod_p_vec(P_int, xs_ver_np, p)
        qv = eval_poly_mod_p_vec(Q_int, xs_ver_np, p)
        if not np.all(qv != 0):
            continue
        ys, ok = eval_phi_mod_p_batched(ch, xs_ver_list, p)
        if not ok:
            continue
        assert np.all((pv - ys * qv) % p == 0), f"Identity check FAILED at N={N}, p={p}"
        prod_cert *= p
        cert_primes += 1
        extra_p += 1

    assert prod_cert > B_coeff

    # Step 4: Independent full 2^N-state raw graph verification for all N <= 14
    full_note = ""
    if N <= 14:
        verify_full_2n_chain(ch, P_int, Q_int, [Fraction(3, 2), Fraction(5, 3), Fraction(7, 2)])
        full_note = " | full-2^N OK (3 rationals)"

    # Step 5: Exact positivity of Q_N(1+t) and Num(Phi_0 - Phi_{ell_N})(1+t) for all t > 0
    # Phi_0(r) = r^(N-1) / (1 + r + ... + r^(N-1))
    dP_len = len(P_int)
    term1 = [0] * (N - 1) + Q_int
    term2 = [0] * (dP_len + N - 1)
    running = 0
    for idx_t in range(len(term2)):
        if idx_t < dP_len:
            running += P_int[idx_t]
        if idx_t - N >= 0:
            running -= P_int[idx_t - N]
        term2[idx_t] = running
    L_diff = max(len(term1), len(term2))
    diff_r = [(term1[i] if i < len(term1) else 0) - (term2[i] if i < len(term2) else 0) for i in range(L_diff)]
    diff_r = poly_trim(diff_r)

    Q_t = poly_shift_plus_one(Q_int)
    S_t = poly_shift_plus_one(diff_r)
    ok_Q, info_Q = certify_positive_on_pos_reals(Q_t)
    ok_S, info_S = certify_positive_on_pos_reals(S_t)
    assert ok_Q and info_Q["t_mult"] == 0, f"Q(1+t) positivity failed at N={N}: {info_Q}"
    assert ok_S and info_S["t_mult"] >= 1, f"S(1+t) positivity failed at N={N}: {info_S}"

    dt = time.monotonic() - t0
    print(
        f"[ell_{N:2d}] deg={dQ:3d} m={m:3d} | cert_p={cert_primes:3d} (extra={extra_p:2d}, "
        f"B_bits={B_coeff.bit_length():4d}) | Q:{info_Q['method']} S:{info_S['method']}(t^{info_S['t_mult']})"
        f"{full_note} | {dt:.2f}s",
        file=sys.stderr,
        flush=True,
    )


def main():
    t_all = time.monotonic()
    primes_pool = generate_primes_below(PRIME_LIMIT, 400)
    n_max = (N_MAX_TARGET - 2) // 2
    for n in range(2, n_max + 1):
        certify_order(n, primes_pool)
    print(
        f"Certified all ell_N for even N in 6..{N_MAX_TARGET} in {time.monotonic() - t_all:.2f}s",
        file=sys.stderr,
        flush=True,
    )
    print(json.dumps({"interval": [str(N_MAX_TARGET), str(N_MAX_TARGET)]}))


if __name__ == "__main__":
    main()
