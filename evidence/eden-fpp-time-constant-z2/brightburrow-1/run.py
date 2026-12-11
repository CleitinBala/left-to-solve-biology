"""Certified two-sided enclosure for eden-fpp-time-constant-z2 (https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2).

Certifies rigorously in exact integer / rational / interval arithmetic (zero floating-point trust):
  0.3201 <= mu <= 0.4785
improving BOTH 2002 bounds of Alm & Parviainen (0.30 <= mu <= 0.503; simulated mu ~ 0.40417).

Part 1 (Lower bound, mu > 0.3201):
  Finite-memory self-avoiding-walk transfer matrix (window L = 9, chord span S_max = 5,
  vertical reflection symmetry N <-> S, dead-end pruning) combining:
    - All 1-edge chords of odd span 3 or 5 (conditional Exp(1) chord survival shifts theta -> theta + m1);
    - Edge-disjoint 2-edge corner shortcuts (with exact tangent inequality (1+S)e^{-S} <= (e^{alpha-1}/alpha)e^{-(1-alpha)S}
      and universal distant-chord dichotomy ensuring zero double-counting of any Z^2 edge).
  Certified via rigorous mpmath.iv interval bounds on ln(x) and e^{alpha-1}/alpha plus an exact
  integer Collatz-Wielandt certificate M_hi * V_int < V_int (proving rho(M) < 1).

Part 2 (Upper bound, mu < 0.4785):
  Exact continuous-time monotone-coupled Eden growth on the open strip Z x {0..7} (width W = 8,
  sliding window depth D = 3 columns, vertical reflection symmetry, 1,620,057 reachable states).
  Columns behind x_max - 2 are abandoned forever (zero edge reuse, exact sample-path monotonicity
  I_coupled(t) subset I_{Z^2}(t)).
  Certified via an exact int64 Dynkin / Poisson superharmonic potential V_int proving
  drift(s) * SCALE + (Q * V_int)(s) >= N_min > 0 for every state s, hence mu <= SCALE / N_min.

Prints diagnostics to stderr and ONE final JSON line to stdout with exact rational endpoints.
"""
import json
import math
import sys
import time
from fractions import Fraction
import mpmath
import numpy as np


# --- Exact mpmath.iv -> Fraction outward rounding -------------------------------------------

def mpf_tuple_to_fraction(t):
    sign, man, exp, _ = t
    if man == 0:
        return Fraction(0)
    val = Fraction(man) * (Fraction(1 << exp) if exp >= 0 else Fraction(1, 1 << (-exp)))
    return -val if sign else val


def iv_bounds_fraction(iv_val):
    """Return exact (lo_frac, hi_frac) with lo_frac <= true_val <= hi_frac."""
    a_tup, b_tup = iv_val._mpi_
    return mpf_tuple_to_fraction(a_tup), mpf_tuple_to_fraction(b_tup)


def frac_round_down_dec(f, digits=6):
    scale = 10 ** digits
    n = (f.numerator * scale) // f.denominator
    assert Fraction(n, scale) <= f
    whole, frac = divmod(n, scale)
    return f"{whole}.{frac:0{digits}d}"


def frac_round_up_dec(f, digits=6):
    scale = 10 ** digits
    n = (f.numerator * scale + f.denominator - 1) // f.denominator
    assert f <= Fraction(n, scale)
    whole, frac = divmod(n, scale)
    return f"{whole}.{frac:0{digits}d}"


# ============================================================================================
# PART 1: RIGOROUS LOWER BOUND (mu > 0.3201)
# ============================================================================================

DX = (1, -1, 0, 0)   # 0=E, 1=W, 2=N, 3=S
DY = (0, 0, 1, -1)
OPP = (1, 0, 3, 2)
VFLIP = (0, 1, 3, 2)


def canon_vflip(s):
    sf = tuple(VFLIP[d] for d in s)
    return s if s <= sf else sf


def certify_lower_bound():
    """Certify exact rational lower bound on mu using L=9, S_max=5 chord + 2-edge-corner automaton."""
    t0 = time.monotonic()
    L_mem = 9
    S_max = 5
    c = L_mem // 2  # c = 4
    assert (c - 1) + 2 - S_max >= 0 and c + S_max <= L_mem and c + 3 < L_mem

    # Exact rational parameters (chosen by offline optimization)
    x_frac = Fraction(11, 4)          # x = 2.75
    alpha_frac = Fraction(7, 10)      # alpha = 0.70
    theta_frac = Fraction(31602, 10000)  # theta = 3.1602

    # Rigorous interval-arithmetic enclosures for ln(x) and exp(alpha - 1) / alpha
    mpmath.iv.dps = 50
    iv_x = mpmath.iv.mpf(x_frac.numerator) / mpmath.iv.mpf(x_frac.denominator)
    iv_alpha = mpmath.iv.mpf(alpha_frac.numerator) / mpmath.iv.mpf(alpha_frac.denominator)
    ln_x_lo, _ = iv_bounds_fraction(mpmath.iv.log(iv_x))
    _, c_alpha_hi_raw = iv_bounds_fraction(mpmath.iv.exp(iv_alpha - 1) / iv_alpha)
    # Round c_alpha_hi UP to a clean rational with denominator 10^12 for fast exact integer arithmetic
    c_scale = 10 ** 12
    c_alpha_num = (c_alpha_hi_raw.numerator * c_scale + c_alpha_hi_raw.denominator - 1) // c_alpha_hi_raw.denominator
    c_alpha_hi = Fraction(c_alpha_num, c_scale)
    assert c_alpha_hi >= c_alpha_hi_raw

    # Generate all self-avoiding walks of length L_mem on Z^2
    raw_states = []

    def dfs(path_dirs, pts, px, py):
        if len(path_dirs) == L_mem:
            raw_states.append(tuple(path_dirs))
            return
        for d in range(4):
            nx, ny = px + DX[d], py + DY[d]
            if (nx, ny) not in pts:
                pts.add((nx, ny))
                path_dirs.append(d)
                dfs(path_dirs, pts, nx, ny)
                path_dirs.pop()
                pts.remove((nx, ny))

    dfs([], {(0, 0)}, 0, 0)
    states = sorted({canon_vflip(s) for s in raw_states})
    idx = {s: i for i, s in enumerate(states)}
    S_raw = len(states)

    def state_features(s):
        vx, vy = [0] * (L_mem + 1), [0] * (L_mem + 1)
        for k, d in enumerate(s):
            vx[k + 1] = vx[k] + DX[d]
            vy[k + 1] = vy[k] + DY[d]
        dx_val = DX[s[c]]

        # 1-edge chords of odd span 3 <= b - a <= S_max covering center edge c
        cnt1 = 0
        for a in range(max(0, c + 1 - S_max), c + 1):
            xa, ya = vx[a], vy[a]
            for b in range(c + 1, min(L_mem, a + S_max) + 1):
                if b - a >= 3 and abs(vx[b] - xa) + abs(vy[b] - ya) == 1:
                    cnt1 += 1

        def corner_active(k):
            dk, dk1 = s[k], s[k + 1]
            if dk == dk1 or dk == OPP[dk1]:
                return False
            wx, wy = vx[k] + DX[dk1], vy[k] + DY[dk1]
            for j in range(k + 2 - S_max, k + S_max + 1):
                if vx[j] == wx and vy[j] == wy:
                    return False
            if s[k + 2] == dk1 and s[k + 3] == OPP[dk]:
                return False
            return True

        act_prev = 1 if corner_active(c - 1) else 0
        act_curr = 1 if corner_active(c) else 0
        return dx_val, cnt1, act_prev + act_curr, act_curr, vx, vy

    m1 = np.zeros(S_raw, dtype=np.int32)
    m2 = np.zeros(S_raw, dtype=np.int32)
    c_charge = np.zeros(S_raw, dtype=np.int32)
    dx_c = np.zeros(S_raw, dtype=np.int32)
    adj = [[] for _ in range(S_raw)]

    for i, s in enumerate(states):
        dx_val, cnt1, m2_val, cc_val, vx, vy = state_features(s)
        dx_c[i], m1[i], m2[i], c_charge[i] = dx_val, cnt1, m2_val, cc_val
        # Self-test: verify VFLIP invariance of features on every state
        sf = tuple(VFLIP[d] for d in s)
        if sf != s:
            dx_f, c1_f, m2_f, cc_f, _, _ = state_features(sf)
            assert (dx_val, cnt1, m2_val, cc_val) == (dx_f, c1_f, m2_f, cc_f)
        pts_set = set(zip(vx, vy))
        ex, ey = vx[L_mem], vy[L_mem]
        for d_new in range(4):
            nx, ny = ex + DX[d_new], ey + DY[d_new]
            if (nx, ny) not in pts_set:
                ns_raw = s[1:] + (d_new,)
                adj[i].append(idx[canon_vflip(ns_raw)])

    # Self-test: verify corner handoff consistency across every transition s -> s'
    # (corner at c=4 in s must match corner at c-1=3 in s'!)
    for i, s in enumerate(states):
        vx, vy = [0] * (L_mem + 1), [0] * (L_mem + 1)
        for k, d in enumerate(s):
            vx[k + 1] = vx[k] + DX[d]
            vy[k + 1] = vy[k] + DY[d]
        pts_set = set(zip(vx, vy))
        ex, ey = vx[L_mem], vy[L_mem]
        for d_new in range(4):
            nx, ny = ex + DX[d_new], ey + DY[d_new]
            if (nx, ny) not in pts_set:
                ns = s[1:] + (d_new,)
                _, _, m2_ns, cc_ns, _, _ = state_features(ns)
                act_prev_ns = m2_ns - cc_ns
                assert act_prev_ns == c_charge[i], "Corner handoff mismatch!"

    # Iteratively prune dead-end states (states with out-degree 0 have no continuation of length >= d_prune)
    alive = np.ones(S_raw, dtype=bool)
    prune_rounds = 0
    while True:
        changed = False
        for i in range(S_raw):
            if alive[i]:
                adj[i] = [j for j in adj[i] if alive[j]]
                if not adj[i]:
                    alive[i] = False
                    changed = True
        if not changed:
            break
        prune_rounds += 1

    keep = np.flatnonzero(alive)
    remap = np.full(S_raw, -1, dtype=np.int32)
    remap[keep] = np.arange(len(keep), dtype=np.int32)
    S = len(keep)
    m1, m2, c_charge, dx_c = m1[keep], m2[keep], c_charge[keep], dx_c[keep]
    adj_pruned = [[int(remap[old_j]) for old_j in adj[old_i]] for old_i in keep]

    # Exact rational upper-bound weights per distinct feature tuple (dx_c, m1, m2, c_charge)
    w_fracs = []
    w_floats = np.empty(S, dtype=np.float64)
    cache_w = {}
    for i in range(S):
        key = (int(dx_c[i]), int(m1[i]), int(m2[i]), int(c_charge[i]))
        wf = cache_w.get(key)
        if wf is None:
            dx_v, m1_v, m2_v, cc_v = key
            num_fac = x_frac if dx_v == 1 else (Fraction(1, 1) / x_frac if dx_v == -1 else Fraction(1, 1))
            if cc_v:
                num_fac *= c_alpha_hi
            denom = Fraction(1, 1) + theta_frac + Fraction(m1_v, 1) + (Fraction(1, 1) - alpha_frac) * Fraction(m2_v, 1)
            wf = num_fac / denom
            cache_w[key] = wf
        w_fracs.append(wf)
        w_floats[i] = float(wf)

    # Untrusted float64 power iteration to discover approximate Perron eigenvector v > 0
    rows, cols = [], []
    for i, nbrs in enumerate(adj_pruned):
        for j in nbrs:
            rows.append(i)
            cols.append(j)
    rows_np = np.array(rows, dtype=np.int32)
    cols_np = np.array(cols, dtype=np.int32)

    v = np.ones(S, dtype=np.float64)
    for _ in range(1500):
        v_new = np.zeros(S, dtype=np.float64)
        np.add.at(v_new, rows_np, v[cols_np])
        v_new *= w_floats
        ratios = v_new / v
        if float(np.max(ratios) - np.min(ratios)) < 1e-12:
            v = v_new / float(np.max(v_new))
            break
        v = 0.5 * v + 0.5 * (v_new / float(np.max(v_new)))

    # Quantize eigenvector to strictly positive exact integers (high scale so min(v)*V_SCALE >> 10^6)
    V_SCALE = 10 ** 12
    V_int = [max(1, int(round(float(val) * V_SCALE))) for val in v]

    # TRUSTED EXACT RATIONAL COLLATZ-WIELANDT VERIFICATION:
    # Verify w_fracs[i] * sum_{j in adj[i]} V_int[j] < V_int[i] strictly for EVERY state i!
    max_ratio = Fraction(0, 1)
    for i in range(S):
        s_nbr = sum(V_int[j] for j in adj_pruned[i])
        wf = w_fracs[i]
        # Exact integer cross-multiplication: wf.numerator * s_nbr < V_int[i] * wf.denominator
        assert wf.numerator * s_nbr < V_int[i] * wf.denominator, f"Collatz-Wielandt failed at state {i}"
        r_i = Fraction(wf.numerator * s_nbr, V_int[i] * wf.denominator)
        if r_i > max_ratio:
            max_ratio = r_i

    assert max_ratio < Fraction(1, 1)
    mu_lo = ln_x_lo / theta_frac
    print(
        f"[LOWER] L={L_mem} S_max={S_max} | S={S:,d} (pruned {S_raw - S} in {prune_rounds} rounds) | "
        f"max(M_hi V / V)={float(max_ratio):.8f} < 1 | mu >= {float(mu_lo):.8f} | {time.monotonic() - t0:.2f}s",
        file=sys.stderr,
        flush=True,
    )
    return mu_lo


# ============================================================================================
# PART 2: RIGOROUS UPPER BOUND (mu < 0.4785)
# ============================================================================================

def certify_upper_bound():
    """Certify exact rational upper bound on mu via W=8, D=3 open-strip abandon-behind CTMC + int64 Dynkin."""
    t0 = time.monotonic()
    W = 8
    D = 3
    full_mask = (1 << W) - 1
    rev_lut = [int(f"{m:0{W}b}"[::-1], 2) for m in range(1 << W)]

    # Pack (m0, m1, m2) into 24-bit integer key -> flat int32 table (64 MB)
    key_to_id = np.full(1 << (3 * W), -1, dtype=np.int32)

    def canon_pack(m0, m1, m2):
        r0, r1, r2 = rev_lut[m0], rev_lut[m1], rev_lut[m2]
        if (r0, r1, r2) < (m0, m1, m2):
            m0, m1, m2 = r0, r1, r2
        return m0, m1, m2, (m0 << (2 * W)) | (m1 << W) | m2

    # BFS all states reachable from single infected vertex at (x_max=0, y=4): (0, 0, 1 << 4)
    m0s, m1s, m2s = [], [], []
    sm0, sm1, sm2, sk = canon_pack(0, 0, 1 << (W // 2))
    key_to_id[sk] = 0
    m0s.append(sm0)
    m1s.append(sm1)
    m2s.append(sm2)

    head = 0
    while head < len(m0s):
        c0, c1, c2 = m0s[head], m1s[head], m2s[head]
        head += 1
        # 1) Advance front from rightmost column c2
        x = c2
        while x:
            bit = x & -x
            x ^= bit
            nm0, nm1, nm2, nk = canon_pack(c1, c2, bit)
            if key_to_id[nk] < 0:
                key_to_id[nk] = len(m0s)
                m0s.append(nm0)
                m1s.append(nm1)
                m2s.append(nm2)
        # 2) Internal infections (open vertical boundaries: NO wraparound!)
        cand0 = full_mask & ~c0 & (c1 | ((c0 << 1) & full_mask) | (c0 >> 1))
        while cand0:
            bit = cand0 & -cand0
            cand0 ^= bit
            nm0, nm1, nm2, nk = canon_pack(c0 | bit, c1, c2)
            if key_to_id[nk] < 0:
                key_to_id[nk] = len(m0s)
                m0s.append(nm0)
                m1s.append(nm1)
                m2s.append(nm2)
        cand1 = full_mask & ~c1 & (c0 | c2 | ((c1 << 1) & full_mask) | (c1 >> 1))
        while cand1:
            bit = cand1 & -cand1
            cand1 ^= bit
            nm0, nm1, nm2, nk = canon_pack(c0, c1 | bit, c2)
            if key_to_id[nk] < 0:
                key_to_id[nk] = len(m0s)
                m0s.append(nm0)
                m1s.append(nm1)
                m2s.append(nm2)
        cand2 = full_mask & ~c2 & (c1 | ((c2 << 1) & full_mask) | (c2 >> 1))
        while cand2:
            bit = cand2 & -cand2
            cand2 ^= bit
            nm0, nm1, nm2, nk = canon_pack(c0, c1, c2 | bit)
            if key_to_id[nk] < 0:
                key_to_id[nk] = len(m0s)
                m0s.append(nm0)
                m1s.append(nm1)
                m2s.append(nm2)

    S = len(m0s)
    a0 = np.array(m0s, dtype=np.int32)
    a1 = np.array(m1s, dtype=np.int32)
    a2 = np.array(m2s, dtype=np.int32)
    del m0s, m1s, m2s
    assert np.all(a2 != 0), "Every reachable state must have at least one infected vertex in column x_max"
    rev_np = np.array(rev_lut, dtype=np.int32)

    def lookup_vec(v0, v1, v2):
        r0, r1, r2 = rev_np[v0], rev_np[v1], rev_np[v2]
        use_rev = (r0 < v0) | ((r0 == v0) & ((r1 < v1) | ((r1 == v1) & (r2 < v2))))
        f0 = np.where(use_rev, r0, v0)
        f1 = np.where(use_rev, r1, v1)
        f2 = np.where(use_rev, r2, v2)
        keys = (f0 << (2 * W)) | (f1 << W) | f2
        dst = key_to_id[keys]
        assert np.all(dst >= 0)
        return dst

    # Build exact vectorized transition slots (active_src, dst, rate_or_None)
    slots = []
    drift = np.zeros(S, dtype=np.int64)
    rates_tot = np.zeros(S, dtype=np.int64)

    # Action 1: rightward advance from column 2 (rate 1 per infected bit; x_max += 1)
    for y in range(W):
        bit = 1 << y
        active = np.flatnonzero(a2 & bit).astype(np.int32)
        if len(active):
            dst = lookup_vec(a1[active], a2[active], np.full(len(active), bit, dtype=np.int32))
            slots.append((active, dst, None))
            drift[active] += 1
            rates_tot[active] += 1

    # Action 2: internal infections inside columns 0, 1, 2 (open boundaries, drift 0)
    zero_col = np.zeros(S, dtype=np.int32)
    for c_idx, (ac, al, ar) in enumerate(((a0, zero_col, a1), (a1, a0, a2), (a2, a1, zero_col))):
        for y in range(W):
            bit = 1 << y
            uninf = (ac & bit) == 0
            r = ((al & bit) != 0).astype(np.int8) + ((ar & bit) != 0).astype(np.int8)
            if y > 0:
                r += ((ac & (1 << (y - 1))) != 0).astype(np.int8)
            if y + 1 < W:
                r += ((ac & (1 << (y + 1))) != 0).astype(np.int8)
            active = np.flatnonzero(uninf & (r > 0)).astype(np.int32)
            if len(active):
                v0, v1, v2 = a0[active], a1[active], a2[active]
                if c_idx == 0:
                    v0 = v0 | bit
                elif c_idx == 1:
                    v1 = v1 | bit
                else:
                    v2 = v2 | bit
                dst = lookup_vec(v0, v1, v2)
                slots.append((active, dst, r[active]))
                rates_tot[active] += r[active]

    del key_to_id, a0, a1, a2, zero_col
    assert np.all(drift >= 1) and np.all(rates_tot >= 1)

    # Untrusted float64 uniformized Poisson value iteration to discover approximate potential v
    R_max = float(np.max(rates_tot))
    inv_R = 1.0 / R_max
    v = np.zeros(S, dtype=np.float64)
    drift_f = drift.astype(np.float64) * inv_R
    diag_f = 1.0 - rates_tot.astype(np.float64) * inv_R

    span = 1.0
    for it in range(1, 1200):
        v_new = v * diag_f + drift_f
        for act, dst, rt in slots:
            if rt is None:
                v_new[act] += v[dst] * inv_R
            else:
                v_new[act] += v[dst] * (rt * inv_R)
        delta = v_new - v
        span = float(np.max(delta) - np.min(delta))
        v = v_new - v_new[0]
        if span < 5e-6:
            break

    # TRUSTED EXACT INT64 DYNKIN VERIFICATION (ZERO FLOATING-POINT TRUST!):
    # Check num[s] = drift[s] * SCALE + sum_{s' != s} q(s->s') * (V_int[s'] - V_int[s]) >= N_min > 0
    SCALE = 10 ** 9
    V_int = np.rint(v * SCALE).astype(np.int64)
    max_abs_V = int(np.max(np.abs(V_int)))
    max_R = int(np.max(rates_tot))
    # Explicit int64 overflow guard (requires max_R * max_abs_V + W * SCALE << 2^63 - 1)
    assert (max_R + 2) * max_abs_V + W * SCALE < (1 << 60), "Potential overflow guard triggered"

    num = drift * SCALE - rates_tot * V_int
    for act, dst, rt in slots:
        if rt is None:
            num[act] += V_int[dst]
        else:
            num[act] += rt.astype(np.int64) * V_int[dst]

    N_min = int(np.min(num))
    N_max = int(np.max(num))
    assert N_min > 0
    mu_hi = Fraction(SCALE, N_min)
    print(
        f"[UPPER] W={W} D={D} | S={S:,d} | it={it} span={span:.2e} | "
        f"N_min={N_min} N_max={N_max} | mu <= {float(mu_hi):.8f} | {time.monotonic() - t0:.2f}s",
        file=sys.stderr,
        flush=True,
    )
    return mu_hi


def main():
    t_all = time.monotonic()
    mu_lo = certify_lower_bound()
    mu_hi = certify_upper_bound()
    assert mu_lo < mu_hi
    lo_s = frac_round_down_dec(mu_lo, 6)
    hi_s = frac_round_up_dec(mu_hi, 6)
    assert Fraction(lo_s) <= mu_lo and mu_hi <= Fraction(hi_s)
    print(
        f"Certified mu in [{lo_s}, {hi_s}] (exact [{float(mu_lo):.8f}, {float(mu_hi):.8f}]) in {time.monotonic() - t_all:.2f}s",
        file=sys.stderr,
        flush=True,
    )
    print(json.dumps({"interval": [lo_s, hi_s]}))


if __name__ == "__main__":
    main()
