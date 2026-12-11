"""A finite-memory geodesic bound for exponential FPP on the square lattice."""
from fractions import Fraction
import json
import sys

import numpy as np


LENGTH = 15
RADIUS = 7
X = Fraction(342, 125)
THETA = Fraction(3099, 1000)
# The packing is injective on all relative displacements seen in a window.
STEP = np.array([1, -1, 64, -64], dtype=np.int16)


def geometry(codes, length):
    shifts = np.arange(2 * (length - 1), -1, -2, dtype=np.int32)
    directions = ((codes[:, None] >> shifts) & 3).astype(np.int8)
    vertices = np.zeros((len(codes), length + 1), dtype=np.int16)
    np.cumsum(STEP[directions], axis=1, dtype=np.int16, out=vertices[:, 1:])
    return directions, vertices


def extend(codes, length):
    """Enumerate canonical self-avoiding words in increasing code order."""
    pieces = []
    for start in range(0, len(codes), 32768):
        block = codes[start:start + 32768]
        directions, vertices = geometry(block, length)
        straight_horizontal = (directions < 2).all(axis=1)
        ends = vertices[:, -1]
        legal = np.column_stack([
            ~np.any(vertices == (ends + step)[:, None], axis=1) for step in STEP
        ])
        # Vertical reflection selects the representative whose first vertical step is north.
        legal[straight_horizontal, 3] = False
        children = (block[:, None] << 2) + np.arange(4, dtype=np.int32)
        pieces.append(children[legal])
    return np.concatenate(pieces)


def eligible(d, p, k):
    opposite = p[:, k] + STEP[d[:, k + 1]]
    turn = (d[:, k] >> 1) != (d[:, k + 1] >> 1)
    nearby = np.any(p[:, k + 2 - RADIUS:k + RADIUS + 1] == opposite[:, None], axis=1)
    return turn & ~nearby


def make_graph():
    codes = np.array([0, 1, 2], dtype=np.int32)
    for length in range(1, LENGTH):
        codes = extend(codes, length)
    n = len(codes)
    links = np.full((3, n), n, dtype=np.int32)
    features = np.zeros((n, 4), dtype=np.int8)
    mid = LENGTH // 2
    for start in range(0, n, 32768):
        end = min(start + 32768, n)
        word = codes[start:end]
        d, p = geometry(word, LENGTH)
        older = eligible(d, p, mid - 1)
        newer = eligible(d, p, mid)
        count = np.zeros(len(word), dtype=np.int16)
        for i in range(mid + 1):
            for j in range(mid + 1, LENGTH + 1):
                span = j - i
                if span < 3 or span % 2 == 0:
                    continue
                distance = np.abs(p[:, i] - p[:, j])
                direct = (distance == 1) | (distance == 64)
                if span > RADIUS:
                    if mid < i + 2:
                        direct &= (p[:, i] + STEP[d[:, i + 1]] != p[:, j])
                    if mid >= j - 2:
                        direct &= (p[:, j] - STEP[d[:, j - 2]] != p[:, i])
                count += direct
        assert count.max() <= 120
        features[start:end] = np.column_stack([
            (d[:, mid] == 0).astype(np.int8) - (d[:, mid] == 1),
            count + older.astype(np.int16) + newer, older, newer,
        ])
        suffix = word & ((1 << (2 * (LENGTH - 1))) - 1)
        # Flip the low bit of each vertical direction to reflect the suffix.
        flip = suffix ^ ((suffix >> 1) & 0x15555555)
        slot = np.zeros(len(word), dtype=np.int8)
        for direction, step in enumerate(STEP):
            rows = np.flatnonzero(~np.any(p == (p[:, -1] + step)[:, None], axis=1))
            child = np.minimum((suffix[rows] << 2) + direction,
                               (flip[rows] << 2) + (direction ^ (direction >> 1)))
            ids = np.searchsorted(codes, child)
            assert np.array_equal(codes[ids], child)
            links[slot[rows], start + rows] = ids
            slot[rows] += 1
    assert n == 3_208_299
    for row in links:
        valid = row < n
        assert np.array_equal(features[row[valid], 2], features[valid, 3])
    return features, links


def coefficients(dx, penalty, active):
    base = X ** dx
    z = 1 / (1 + THETA + penalty)
    return (base*z*(1 + active*z), base*z*active,
            base*z*z*(1 + 2*active*z), base*z*z*active)


def tables(features):
    dx, penalty, _, active = features.T
    keys = ((penalty.astype(np.int16)*2 + active)*3 + (dx+1)).astype(np.int16)
    coeff = [coefficients(k % 3 - 1, k // 6, k // 3 % 2) for k in range(int(keys.max())+1)]
    return keys, coeff


def propose(keys, coeff, links):
    # Positive affine iteration also supplies slack in transient or dead states.
    a,b,c,d = np.asarray(coeff, dtype=np.float64).T[:, keys]
    n = len(keys)
    u = np.ones(n+1)
    v = np.ones(n+1)
    u[n] = v[n] = 0
    for it in range(240):
        s = u[links[0]] + u[links[1]] + u[links[2]]
        t = v[links[0]] + v[links[1]] + v[links[2]]
        new_u = a*s + b*t
        new_v = c*s + d*t
        if it % 8 == 7:
            ratio = max(np.max(new_u/u[:n]), np.max(new_v/v[:n]))
            if it % 32 == 31 or ratio < 0.99999:
                print(f"iteration {it+1}, maximum ratio {ratio:.9f}", file=sys.stderr, flush=True)
            if ratio < 0.99999:
                break
        normalizer = max(new_u.max(), new_v.max())
        u[:n] = new_u / normalizer + 1e-8
        v[:n] = new_v / normalizer + 1e-8
    return [np.rint(row * (1 << 35)).astype(np.int64) for row in (u,v)]


def check(keys, coeff, links, vectors):
    # Outward rounding of each rational transition coefficient.
    scale = 1 << 24
    upper = np.asarray([[-((-q.numerator*scale)//q.denominator) for q in row]
                        for row in coeff], dtype=np.int64)
    maximum = max(int(v.max()) for v in vectors)
    assert 6 * maximum * int(upper.max()) < 2**63 and maximum*scale < 2**63
    assert all(v[-1] == 0 and v[:-1].min() > 0 for v in vectors)
    margin = 2**63 - 1
    for start in range(0, len(keys), 32768):
        stop = min(start+32768,len(keys))
        js = links[:,start:stop]
        s,t = (v[js].sum(axis=0) for v in vectors)
        a,b,c,d = upper[keys[start:stop]].T
        first = scale*vectors[0][start:stop] - (a*s+b*t)
        second = scale*vectors[1][start:stop] - (c*s+d*t)
        margin = min(margin, int(first.min()), int(second.min()))
    if margin <= 0:
        raise ArithmeticError("the proposed vector failed the integer certificate")
    print(f"{2*len(keys)} strict inequalities, minimum integer slack {margin}",
          file=sys.stderr, flush=True)


def main():
    features, links = make_graph()
    print(f"{len(features)} windows",file=sys.stderr,flush=True)
    keys, coeff = tables(features)
    check(keys, coeff, links, propose(keys, coeff, links))
    t = (X-1)/(X+1)
    lower = sum(2*t**(2*j+1)/(2*j+1) for j in range(48)) / THETA
    floor = int(lower*10**6)
    # Published upper endpoint from Alm and Parviainen (2002), as in the contract.
    print(json.dumps({"interval": [f"{floor//10**6}.{floor%10**6:06d}", "0.503"]}))


if __name__ == "__main__":
    main()
