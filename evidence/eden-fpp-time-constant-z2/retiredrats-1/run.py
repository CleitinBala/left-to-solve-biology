"""A finite-window lower certificate for axial exponential first-passage percolation."""
from fractions import Fraction
from itertools import product
from math import comb, factorial
from functools import lru_cache
import json
import sys

import numpy as np


LENGTH = 17
RADIUS = LENGTH // 2 - 1
X = Fraction(269, 100)
THETA = Fraction(7533, 2500)
ENVELOPE = Fraction(607, 500)
THREE_CONTACT_FEE = Fraction(1089, 1000)
# The packing is injective on all relative displacements seen in a window.
STEP = np.array([1, -1, 64, -64], dtype=np.int16)


def geometry(codes, length):
    shifts = np.arange(2 * (length - 1), -1, -2, dtype=np.uint64)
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
        children = (block[:, None] << 2) + np.arange(4, dtype=np.uint64)
        pieces.append(children[legal])
    return np.concatenate(pieces)


def eligible(d, p, k):
    opposite = p[:, k] + STEP[d[:, k + 1]]
    turn = (d[:, k] >> 1) != (d[:, k + 1] >> 1)
    nearby = np.any(p[:, k + 2 - RADIUS:k + RADIUS + 1] == opposite[:, None], axis=1)
    return turn & ~nearby


def extra_detours(vertices, mid):
    """Count product factors, half-rate penalties and their one-time fees."""
    original = np.zeros(len(vertices), dtype=np.int16)
    enveloped = np.zeros_like(original)
    fee = np.zeros_like(original)
    reduced_fee = np.zeros_like(original)
    for i in range(mid+1):
        start = vertices[:, i]
        for step in STEP:
            center = start + step
            rows = np.flatnonzero(~np.any(vertices == center[:, None], axis=1))
            window = vertices[rows]
            distances = np.abs(window[:, i+1:] - center[rows, None])
            contact = (distances == 1) | (distances == 64)
            first = np.argmax(contact, axis=1)
            j = i + 1 + first
            crosses = contact[np.arange(len(rows)), first] & (j > mid)
            # With two contacts strictly inside each half-window, all four
            # neighbors of this absent center already have both path neighbors
            # in the word. The center is external and this is its middle gap.
            if i > 1:
                cross_rows = rows[crosses]
                inner = np.abs(vertices[cross_rows, 1:-1] - center[cross_rows, None])
                neighbors = (inner == 1) | (inner == 64)
                has_two_left = np.count_nonzero(neighbors[:, :mid], axis=1) == 2
                has_two_right = np.count_nonzero(neighbors[:, mid:], axis=1) == 2
                original[cross_rows[has_two_left & has_two_right]] += 1
            valid = crosses & (j-i >= 4)
            enhanced = valid & (j-i <= LENGTH-3)
            original[rows[valid & ~enhanced]] += 1
            enveloped[rows[enhanced]] += 1
            begin = (i==mid) | (j==LENGTH)
            here = np.flatnonzero(enhanced & begin)
            marked = rows[here]
            dist = np.abs(vertices[marked] - center[marked, None])
            many = np.count_nonzero((dist == 1) | (dist == 64), axis=1) >= 3
            fee[marked[~many]] += 1
            reduced_fee[marked[many]] += 1
    return original, enveloped, fee, reduced_fee


def make_graph():
    codes = np.array([0, 1, 2], dtype=np.uint64)
    for length in range(1, LENGTH):
        codes = extend(codes, length)
    n = len(codes)
    links = np.full((3, n), n, dtype=np.int32)
    features = np.zeros((n, 12), dtype=np.int8)
    mid = LENGTH // 2
    for start in range(0, n, 32768):
        end = min(start + 32768, n)
        word = codes[start:end]
        d, p = geometry(word, LENGTH)
        ks = range(mid-3, mid+3)
        possible = [eligible(d, p, k) for k in ks]
        opposites = [p[:, k] + STEP[d[:, k+1]] for k in ks]
        merge = [possible[k] & possible[k+2] & (opposites[k] == opposites[k+2])
                 for k in range(4)]
        older, newer = possible[2:4]
        merge_in, merge_out = merge[1:3]
        def sharpen_turn(k, left, right, active):
            center = p[:, k] + STEP[d[:, k+1]]
            # Both edges of this turn use exactly the same absolute window.
            around = p[:, k+1-mid:k+2+mid]
            distance = np.abs(around - center[:, None])
            third = np.count_nonzero((distance == 1) | (distance == 64), axis=1) >= 3
            return (left ^ right) | (active & ~left & ~right & third)

        older_end = sharpen_turn(mid-1, merge[0], merge_out, older)
        newer_end = sharpen_turn(mid, merge_in, merge[3], newer)
        extra, half, fee, reduced_fee = extra_detours(p, mid)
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
            count + older.astype(np.int16) + newer,
            older, newer, merge_in, merge_out, older_end, newer_end, extra, half, fee, reduced_fee,
        ])
        suffix = word & ((1 << (2 * (LENGTH - 1))) - 1)
        # Flip the low bit of each vertical direction to reflect the suffix.
        flip = suffix ^ ((suffix >> 1) & 0x5555555555555555)
        slot = np.zeros(len(word), dtype=np.int8)
        for direction, step in enumerate(STEP):
            rows = np.flatnonzero(~np.any(p == (p[:, -1] + step)[:, None], axis=1))
            child = np.minimum((suffix[rows] << 2) + direction,
                               (flip[rows] << 2) + (direction ^ (direction >> 1)))
            ids = np.searchsorted(codes, child)
            assert np.array_equal(codes[ids], child)
            links[slot[rows], start + rows] = ids
            slot[rows] += 1
    assert n == 23_233_339
    for start in range(0, n, 262144):
        stop = min(n, start + 262144)
        for row in links[:, start:stop]:
            valid = row < n
            next_features = features[row[valid]]
            current = features[start:stop][valid]
            assert np.array_equal(next_features[:, 2], current[:, 3])
            assert np.array_equal(next_features[:, 4], current[:, 5])
            assert np.array_equal(next_features[:, 6], current[:, 7])
    return features, links

N_STATES = 6
ONE, TIME, ONE_MINUS_EXP, EXP = range(4)


@lru_cache(maxsize=None)
def moment(a, b, rate, extra):
    terms = (a, b)
    times = terms.count(TIME)
    shifted = terms.count(EXP)
    differences = terms.count(ONE_MINUS_EXP)
    # Each extra center contributes exp(-t) * (1+t) at this step.
    return sum((-1)**j * comb(differences, j) * comb(extra, k) * factorial(times+k)
               / (rate + extra + shifted + j)**(times+k+1)
               for j in range(differences+1) for k in range(extra+1))


def options(old, status, active, endpoint):
    if not active:
        return [(0, ONE)] if status == 0 else []
    if status == 2:
        return [(1, ONE_MINUS_EXP)] if old and endpoint else []
    if status == 1:
        return [(1, ONE)]
    if not endpoint:
        return [(0, ONE), (1, TIME)]
    if old:
        return [(0, ONE)]
    return [(0, ONE), (1, ONE_MINUS_EXP), (2, EXP)]


def matrix(dx, penalty, old, new, merge_in, merge_out, old_end, new_end, extra, half, fee, reduced_fee):
    rate = 1 + THETA + penalty + Fraction(half,2)
    tilted = X ** dx * ENVELOPE ** fee * THREE_CONTACT_FEE ** reduced_fee
    moments = [[tilted*moment(a,b,rate,extra) for b in range(4)] for a in range(4)]
    table = [[Fraction(0) for _ in range(N_STATES)] for _ in range(N_STATES)]
    for row in range(N_STATES):
        previous, current = row % 3, row // 3
        if current and not merge_in:
            continue
        older = options(True, previous, old, old_end)
        newer = options(False, current, new, new_end)
        for (next_old, a), (next_new, b) in product(older, newer):
            col = next_new + (3*next_old if merge_out else 0)
            table[row][col] += moments[a][b]
    return table


def tables(features):
    # Compress small per-window feature records in batches to bound peak memory.
    n = len(features)
    packed = np.empty(n, dtype=np.int64)
    for start in range(0, n, 200_000):
        d, penalty, *rest = features[start:start+200_000].T.astype(np.int64)
        flags, counts = rest[:6], rest[6:]
        keys = penalty*3 + d + 1
        for count in counts:
            assert np.all((0 <= count) & (count < 32))
            keys = (keys << 5) + count
        for flag in reversed(flags):
            keys = (keys << 1) + flag
        packed[start:start+len(d)] = keys
    types = np.unique(packed)
    assert len(types) < 2**16
    inverse = np.empty(n, dtype=np.uint16)
    for start in range(0, n, 200_000):
        inverse[start:start+200_000] = np.searchsorted(types, packed[start:start+200_000])
    coeff = []
    for item in map(int, types):
        flags = [(item >> j) & 1 for j in range(6)]
        item >>= 6
        counts = []
        for _ in range(4):
            counts.append(item & 31)
            item >>= 5
        coeff.append(matrix(item % 3 - 1, item // 3, *flags, *reversed(counts)))
    return inverse, coeff


def propose(keys, coeff, links, max_iterations):
    weights = np.asarray(coeff, dtype=np.float32)
    n = len(keys)
    v = np.ones((n+1, N_STATES), dtype=np.float32)
    v[n] = 0
    out = np.empty_like(v)
    out[n] = 0
    ratio = float("inf")
    for it in range(1, max_iterations+1):
        assess = (it % 8 == 0 or it == max_iterations)
        if assess:
            ratio = 0.0
        for start in range(0, n, 65536):
            stop = min(start+65536, n)
            ids = links[:, start:stop]
            source = v[ids[0]] + v[ids[1]] + v[ids[2]]
            block = np.einsum("nrc,nc->nr", weights[keys[start:stop]], source)
            out[start:stop] = block
            if assess:
                ratio = max(ratio, np.max(block/v[start:stop]))
        if assess and (it % 32 == 0 or ratio < .999999 or it == max_iterations):
            print(f"iteration {it}, maximum ratio {ratio:.9f}", file=sys.stderr, flush=True)
        if assess and ratio < .999999:
            break
        maximum = out.max()
        v, out = out, v
        v[:n] /= maximum
        v[:n] += 1e-8
    return v


def check(keys, coeff, links, proposed):
    scale = 1 << 24

    def ceiling(q):
        return -((-q.numerator*scale)//q.denominator)

    upper = np.asarray([[[ceiling(q) for q in col] for col in row] for row in coeff],
                       dtype=np.int64)
    # Float32 is used only as a compact transport for the trial vector.
    # Quantize each block in float64 and verify every subsequent operation as int64.
    def integerize(values):
        return np.rint(values.astype(np.float64) * (1 << 33)).astype(np.int64)

    if not np.all(np.isfinite(proposed)) or proposed.min() < 0 or proposed.max() >= 4:
        raise ArithmeticError("invalid trial vector")
    assert np.all(upper >= 0)
    maximum = int(integerize(np.array(proposed.max())))
    assert (3*N_STATES) * maximum * int(upper.max()) < 2**63 and maximum*scale < 2**63
    assert np.all(proposed[-1] == 0)
    margin = 2**63 - 1
    for start in range(0, len(keys), 65536):
        stop = min(start+65536, len(keys))
        here = integerize(proposed[start:stop])
        assert here.min() > 0
        ids = links[:, start:stop]
        source = sum(integerize(proposed[row]) for row in ids)
        weighted = np.einsum("nrc,nc->nr", upper[keys[start:stop]], source)
        margin = min(margin, int((scale*here - weighted).min()))
    if margin <= 0:
        raise ArithmeticError("the proposed vector failed the integer certificate")
    print(f"{N_STATES*len(keys)} strict inequalities, minimum integer slack {margin}",
          file=sys.stderr, flush=True)





def main():
    ordinary = sum(Fraction(1, 2)**j/factorial(j) for j in range(8))
    assert ordinary*ENVELOPE > 2
    assert 27*THREE_CONTACT_FEE**2 > 32
    features, links = make_graph()
    keys, coeff = tables(features)
    del features
    potential = propose(keys, coeff, links, 80)
    check(keys, coeff, links, potential)
    t = (X-1)/(X+1)
    lower = sum(2*t**(2*j+1)/(2*j+1) for j in range(48)) / THETA
    assert lower > Fraction("0.328402")
    print(json.dumps({"interval": ["0.328402", "0.503"]}))


if __name__ == "__main__":
    main()
