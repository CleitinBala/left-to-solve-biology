"""Exact CTLN uniform-drive existence, support transitions and drive tolerances."""
from fractions import Fraction
from itertools import combinations
import json


# Factual missing-arc masks from Left To Solve PR 124, blob
# 1ec1ecc4e8576ae9d534ed0fc4a4c490851bb935. Bit j of row i marks j -> i missing.
WITNESSES = {
    9: [160, 24, 290, 128, 320, 130, 10, 272, 10],
    10: [128, 24, 10, 128, 260, 130, 35, 272, 3, 160],
    11: [130, 516, 320, 128, 41, 130, 514, 260, 514, 128, 64],
    12: [130, 24, 10, 128, 260, 130, 128, 272, 10, 41, 2048, 128],
    13: [130, 24, 10, 128, 260, 130, 0, 272, 10, 4137, 4, 128, 22],
    14: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 0, 22, 260],
    15: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 4],
    16: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 4, 66],
    17: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 256, 66, 66],
    18: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 10, 16384, 66, 4098],
    19: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 256, 66, 66, 4098, 128],
    20: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 66, 4098, 128, 66],
    21: [130, 24, 10, 128, 260, 130, 8192, 272, 10, 4137, 65540, 128, 22, 1048704, 256, 10, 2050, 4098, 128, 262146, 130],
    22: [130, 24, 10, 128, 260, 130, 8192, 272, 10, 4137, 65540, 128, 22, 1048704, 256, 10, 2050, 4098, 128, 262146, 130, 128],
    23: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 1048586, 81920, 66, 4098, 128, 10, 130, 128, 4098],
    24: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128],
    25: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 1048704, 4, 66, 66, 4098, 128, 66, 130, 128, 4098, 128, 2],
    26: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 2, 69634],
    27: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 1048586, 81920, 66, 4098, 128, 10, 130, 128, 4098, 128, 67108866, 20482, 128],
    28: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 2, 69634, 4098, 2],
    29: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 2, 69634, 4098, 268435458, 128],
    30: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2],
    31: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 1073741826, 128, 1073741826, 128],
    32: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 2],
    33: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 536870914, 69634, 4098, 1073741826, 1073741826, 128, 128, 4294967298, 1081360],
    34: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601],
    35: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 536870914, 69634, 4098, 1073741826, 1073741826, 128, 128, 4294967298, 524336, 1049601, 4294967313],
    36: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 536870914, 69634, 4098, 1073741826, 1073741826, 128, 128, 4294967298, 524336, 1049601, 4296015888, 2],
    37: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601, 4296015888, 68719476738, 128],
    38: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21],
    39: [130, 24, 10, 128, 260, 130, 128, 272, 10, 274877911081, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 34359738385, 130],
    40: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 274877907072, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16],
    41: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 274877907072, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 66],
    42: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 274877907072, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 68719476738, 80],
    43: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744],
    44: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128],
    45: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096],
    46: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 1073741840, 8388610, 128, 4096, 128],
    47: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2199023255552],
    48: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2, 2],
    49: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2, 2199023255552, 4096],
    50: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2, 2199023255552, 4096, 128],
    51: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2, 2199023255552, 4096, 128, 128],
    52: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2, 2, 4096, 128, 128, 2],
}


def determinant(matrix):
    """Integer determinant, using fraction-free elimination and row pivoting."""
    a = [row[:] for row in matrix]
    sign = previous = 1
    for k in range(len(a) - 1):
        p = next((i for i in range(k, len(a)) if a[i][k]), None)
        if p is None:
            return 0
        if p != k:
            a[k], a[p] = a[p], a[k]
            sign *= -1
        pivot = a[k][k]
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                a[i][j], rem = divmod(pivot*a[i][j] - a[i][k]*a[k][j], previous)
                assert rem == 0
        previous = pivot
    return sign * a[-1][-1] if a else 1


def principal(matrix, support):
    return [[matrix[i][j] for j in support] for i in support]


def inverse(matrix):
    n = len(matrix)
    a = [[Fraction(x) for x in row] + [Fraction(i == j) for j in range(n)]
         for i, row in enumerate(matrix)]
    for i in range(n):
        p = next(j for j in range(i, n) if a[j][i])
        a[i], a[p] = a[p], a[i]
        pivot = a[i][i]
        a[i] = [x / pivot for x in a[i]]
        for j in range(n):
            if j != i:
                factor = a[j][i]
                a[j] = [x-factor*y for x, y in zip(a[j], a[i])]
    out = [row[n:] for row in a]
    assert all(sum(matrix[i][k]*out[k][j] for k in range(n)) == (i == j)
               for i in range(n) for j in range(n))
    return out


def routh(matrix):
    """Coefficients of det(zI+matrix) and number of roots in the right half-plane."""
    n = len(matrix)
    coeffs = [1] + [sum(determinant(principal(matrix, subset))
                        for subset in combinations(range(n), k)) for k in range(1, n+1)]
    minors = [1]
    for k in range(1, n+1):
        minors.append(determinant([[coeffs[t] if 0 <= (t := 2*j+1-i) <= n else 0
                                    for j in range(k)] for i in range(k)]))
    assert all(minors)
    positive = [True] + [a*b > 0 for a, b in zip(minors, minors[1:])]
    count = sum(a != b for a, b in zip(positive, positive[1:]))
    return coeffs, ''.join('+' if yes else '-' for yes in positive), count


def dot(row, x):
    return sum(a*b for a, b in zip(row, x))


def signed_rows(matrix, support):
    """A row dotted with b is active x_i or minus the inactive pre-threshold input."""
    n = len(matrix)
    sub = principal(matrix, support)
    assert determinant(sub) != 0
    inv = inverse(sub)
    rows = [[Fraction(0)] * n for _ in range(n)]
    for k, i in enumerate(support):
        for l, j in enumerate(support):
            rows[i][j] = 4*inv[k][l]
    for i in range(n):
        if i not in support:
            rows[i][i] = -1
            for k, j in enumerate(support):
                rows[i][j] = sum(matrix[i][h]*inv[l][k] for l, h in enumerate(support))
    return rows


def label(support):
    return ','.join(str(i+1) for i in support)


def verify_nine():
    masks = WITNESSES[9]
    n = 9
    vertices = tuple(range(n))
    assert len(masks) == n and any(masks)
    assert all(0 <= mask < 2**n and not (mask >> i & 1) for i, mask in enumerate(masks))
    matrix = [[3 + (i == j) + 3*(masks[i] >> j & 1) for j in vertices] for i in vertices]
    feasible, excluded = {}, {}
    evidence = {}
    # At r<rho all 508 excluded supports retain a strictly violated inequality.
    # A nonzero center value of each signed row also certifies uniform-drive
    # nondegeneracy (including systems that do not define equilibria).
    for k in range(1, n+1):
        for support in combinations(vertices, k):
            rows = signed_rows(matrix, support)
            margins = [sum(row)/sum(map(abs, row)) for row in rows]
            assert all(margins)
            worst = min(margins)
            if worst > 0:
                feasible[support] = worst
                coeffs, signs, unstable = routh(principal(matrix, support))
                evidence[label(support)] = dict(radius=str(worst), unstable_dimension=unstable,
                                                routh_signs=signs, charpoly=coeffs)
            else:
                excluded[support] = -worst
            if support == vertices:
                full, full_margins = rows, margins
    assert (len(feasible), len(excluded)) == (3, 508)
    assert {label(s): (str(r), evidence[label(s)]['unstable_dimension']) for s, r in feasible.items()} == {
        '4,5,6': ('1/23', 0), '4,5,6,7,8,9': ('11/2251', 1),
        '1,2,3,4,5,6,7,8,9': ('1/5626', 0)}
    radius = Fraction(1, 5626)
    off = 5   # one-based vertex 6
    reduced = tuple(i for i in vertices if i != off)
    assert min(feasible.values()) == min(excluded.values()) == radius
    assert [s for s in feasible if feasible[s] == radius] == [vertices]
    assert [s for s in excluded if excluded[s] == radius] == [reduced]
    assert [i for i in vertices if full_margins[i] == radius] == [off]
    assert evidence[label(vertices)]['unstable_dimension'] == 0
    assert all(full[off])
    det_full = determinant(matrix)
    normal = [v*det_full/4 for v in full[off]]
    assert normal == [-12, 2937, -12, -543, 2319, 1789, -6969, -3714, 4209]
    direction = [1 if a < 0 else -1 for a in normal]
    corner = [1 + radius*x for x in direction]
    point = [dot(row, corner) for row in full]
    assert [x*2813 for x in point] == [436, 144, 700, 436, 198, 0, 310, 538, 306]
    neighbor = signed_rows(matrix, reduced)
    assert [dot(neighbor[i], corner) for i in vertices] == point
    det_reduced = determinant(principal(matrix, reduced))
    assert (det_full, det_reduced) == (1729, 1789)
    # Input h_6 in the reduced system equals nu.b / det_reduced for every b.
    assert [-a*det_reduced for a in neighbor[off]] == normal
    local_radius = min(point[i]/sum(map(abs, rows[i]))
                       for rows in (full, neighbor) for i in reduced)
    assert local_radius == Fraction(9919, 7572596)
    poly, signs, unstable = routh(principal(matrix, reduced))
    assert unstable == 2 and min(poly) > 0
    return dict(supports=evidence, excluded_nonempty=len(excluded),
                uniform_drive_all_systems_nondegenerate=True, open_box_radius=str(radius),
                contact_vertex=off+1, contact_direction=direction, separating_row=list(map(int, normal)),
                contact_state=list(map(str, point)), neighborhood_radius=str(local_radius),
                neighbor_routh_signs=signs, neighbor_charpoly=poly, neighbor_unstable_dimension=unstable)


# Certificate for the finite witnesses and infinite clique blow-ups.
from fractions import Fraction as _DriveFraction
from math import comb as _drive_comb


# Seven-class missing-arc masks of the graph in PRs #121 and #124.
_DRIVE_MASKS = [24, 4, 1, 32, 34, 3, 1]
_DRIVE_CORE = [1, 1, 1, 3, 4, 1]


def _drive_inverse(matrix):
    """Fraction-free Gauss-Jordan elimination; return determinant, inverse."""
    n = len(matrix)
    aug = [row[:] + [int(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    previous = sign = 1
    for k in range(n):
        p = next(i for i in range(k,n) if aug[i][k])
        if p != k:
            aug[p], aug[k] = aug[k], aug[p]
            sign = -sign
        pivot = aug[k][k]
        for i in range(n):
            if i == k:
                continue
            row, factor = aug[i], aug[i][k]
            for j in range(2*n):
                if j != k:
                    quot, rem = divmod(pivot*row[j] - factor*aug[k][j], previous)
                    if rem:
                        raise ArithmeticError("inexact elimination")
                    row[j] = quot
            row[k] = 0
        previous = pivot
    _drive_inverse = [[_DriveFraction(x, previous) for x in row[n:]] for row in aug]
    return sign*previous, _drive_inverse


def _drive_affine(first, second):
    return (first, second-first)


def _drive_at(poly, x):
    return sum(c*x**j for j,c in enumerate(poly))


def _drive_mul(p, q):
    out = [0] * (len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):
            out[i+j] += a*b
    return tuple(out)


def _drive_padadd(p, q):
    return tuple((p[i] if i<len(p) else 0) + (q[i] if i<len(q) else 0)
                 for i in range(max(len(p),len(q))))


def _drive_neg(p):
    return tuple(-a for a in p)


def _drive_strict_sign(p):
    if all(c>=0 for c in p):
        return tuple(p)
    if all(c<=0 for c in p):
        return _drive_neg(p)
    raise ArithmeticError(f"sign may vary for x>=0: {p}")


def _drive_quotient(k):
    C = [[3+3*((mask>>j)&1) for j in range(7)] for mask in _DRIVE_MASKS]
    sizes = _DRIVE_CORE+[k]
    B = [[int(a==b) + C[a][b]*sizes[b] for b in range(7)] for a in range(7)]
    determinant, inv = _drive_inverse(B)
    Hnum = [[-sum(inv[a][j]*C[j][b] for j in range(7))*determinant
             for b in range(7)] for a in range(7)]
    eqnum = [sum(row)*determinant for row in inv]
    return determinant, eqnum, Hnum


def _drive_tail():
    samples = [_drive_quotient(k) for k in (42,43,44)]
    det = _drive_affine(samples[0][0],samples[1][0])
    if min(det)<=0 or _drive_at(det,2)!=samples[2][0]:
        raise ArithmeticError("determinant proof failed")
    sizes = [(m,0) for m in _DRIVE_CORE]+[(42,1)]
    denominators=[]
    numerators=[]
    patterns=[]
    for a in range(7):
        eq = _drive_affine(samples[0][1][a],samples[1][1][a])
        h = [_drive_affine(samples[0][2][a][b],samples[1][2][a][b]) for b in range(7)]
        if _drive_at(eq,2)!=samples[2][1][a] or any(_drive_at(col,2)!=samples[2][2][a][b] for b,col in enumerate(h)):
            raise ArithmeticError("affine cofactor consistency check failed")
        diagonal = _drive_padadd(det,h[a])
        upper = tuple(map(abs,diagonal))
        if a==1:
            denominator=_drive_strict_sign(diagonal)
        for b,col in enumerate(h):
            count = _drive_padadd(sizes[b],(-int(a==b),))
            upper = _drive_padadd(upper,_drive_mul(count,tuple(map(abs,col))))
            if a==1:
                denominator = _drive_padadd(denominator,_drive_mul(count,_drive_strict_sign(col)))
        denominators.append(upper)
        numerators.append(eq)
        if a==1:
            assert denominator==upper and denominator==(70477,1518,0)
        patterns.append([diagonal]+h)
    assert numerators==[(x,0) for x in (349,7,520,70,49,499,520)]
    margins=[]
    for i in range(7):
        if i==1:
            continue
        difference=_drive_padadd(_drive_mul(numerators[i],denominators[1]),
                          _drive_neg(_drive_mul(numerators[1],denominators[i])))
        assert difference[0]>0 and all(c>=0 for c in difference)
        margins.append([int(c) for c in difference])
    return det,numerators,denominators,patterns,margins


def _drive_full_radius(masks):
    n=len(masks)
    matrix=[[int(i==j)+3+3*((masks[i]>>j)&1) for j in range(n)] for i in range(n)]
    _, inv=_drive_inverse(matrix)
    values=[sum(row)/sum(map(abs,row)) for row in inv]
    if min(values)<=0:
        raise ArithmeticError("fixed point loses positivity")
    return min(values), [i+1 for i,r in enumerate(values) if r==min(values)]


def _parameter_det(matrix):
    a=[row[:] for row in matrix]
    sign=last=1
    for k in range(len(a)-1):
        rows=[i for i in range(k,len(a)) if a[i][k]]
        if not rows:
            return 0
        pi=rows[0]
        if pi!=k:
            sign=-sign
            a[k],a[pi]=a[pi],a[k]
        pivot=a[k][k]
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                val,rem=divmod(pivot*a[i][j]-a[i][k]*a[k][j],last)
                if rem:
                    raise ArithmeticError("nonexact determinant division")
                a[i][j]=val
        last=pivot
    return sign*a[-1][-1]


def _parameter_minors(s,t,k):
    m=_DRIVE_CORE+[k]
    C=[[s+t*((mask>>j)&1) for j in range(7)] for mask in _DRIVE_MASKS]
    B=[[int(i==j)+C[i][j]*m[j] for j in range(7)] for i in range(7)]
    out={"D":_parameter_det(B)}
    for a in range(7):
        M=[row[:] for row in B]
        for i in range(7):
            M[i][a]=1
        out["Y",a]=_parameter_det(M)
        for b in range(7):
            for i in range(7):
                M[i][a]=C[i][b]
            out["H",a,b]=-_parameter_det(M)
    return out


def _parameter_interpolate(values):
    n=len(values)
    # Forward differences in the falling-factorial basis.
    out=[_DriveFraction(0)]*n
    basis=[_DriveFraction(1)]
    for j in range(n):
        for i,c in enumerate(basis):
            out[i]+=values[0]*c
        values=[b-a for a,b in zip(values,values[1:])]
        basis=[( (basis[k-1] if k else 0)-j*(basis[k] if k<len(basis) else 0) )/_DriveFraction(j+1)
               for k in range(len(basis)+1)]
    return out


def _parameter_polys():
    samples={(u,x):[_parameter_minors(u+3,j+3,x+42) for j in range(8)] for u in (0,1) for x in (0,1)}
    out={}
    for key in samples[0,0][0]:
        tmp={(u,x):_parameter_interpolate([row[key] for row in samples[u,x]]) for u,x in samples}
        terms=[]
        for x in range(2):
            by_s=(tmp[0,0] if not x else [b-a for a,b in zip(tmp[0,0],tmp[0,1])],
                  tmp[1,0] if not x else [b-a for a,b in zip(tmp[1,0],tmp[1,1])])
            table={}
            for j,(a,b) in enumerate(zip(*by_s)):
                if a: table[0,j]=a
                if b!=a: table[1,j]=b-a
            terms.append(table)
        out[key]=terms
    # One integer off-grid point tests all 57 reconstructed determinants.
    u,v,x=2,-1,19
    direct=_parameter_minors(3+u,3+v,42+x)
    assert all(direct[key]==sum(_parameter_evaluate(p,u,v)*x**j for j,p in enumerate(terms)) for key,terms in out.items())
    return out


def _parameter_add(a,b,scale=1):
    p=a.copy()
    for k,c in b.items():
        p[k]=p.get(k,0)+scale*c
    return {k:v for k,v in p.items() if v}


def _parameter_product(a,b):
    p={}
    for (u,v),c in a.items():
        for (i,j),d in b.items():
            k=u+i,v+j
            p[k]=p.get(k,0)+c*d
    return {k:v for k,v in p.items() if v}


def _parameter_diff(p,dimension):
    r={}
    for key,val in p.items():
        k=list(key)
        if k[dimension]:
            mult=k[dimension]
            k[dimension]-=1
            r[tuple(k)]=val*mult
    return r


def _parameter_evaluate(p,u,v):
    return sum(c*u**i*v**j for (i,j),c in p.items())


def _parameter_interval(p):
    c=p.get((0,0),0)
    rad=sum(abs(a)*_DriveFraction(1, 256)**(i+j) for (i,j),a in p.items() if i+j)
    return c-rad,c+rad


def _parameter_drive_sign(p):
    if not p:
        return 0
    a,b=_parameter_interval(p)
    if a>0: return 1
    if b<0: return -1
    raise ArithmeticError(f"unresolved sign [{a},{b}]")


def _parameter_maxabs(p):
    return max(map(abs,_parameter_interval(p)))


def _parameter_main():
    pol=_parameter_polys()
    d=pol["D"]
    assert all(_parameter_drive_sign(piece)==1 for piece in d)
    Y=[pol["Y",i][0] for i in range(7)]
    assert all(not pol["Y",i][1] and _parameter_interval(Y[i])[0]>0 for i in range(7))
    exact_den=[{}, {}, {}]
    upper=[]
    for i in range(7):
        coeff=[0,0,0]
        for j in range(7):
            h=pol["H",i,j]
            diag=[_parameter_add(a,b) for a,b in zip(d,h)]
            items=[(h,[(_DRIVE_CORE+[42])[j]-int(i==j),int(j==6)])]
            if i==j: items.append((diag,[1,0]))
            for pair,counts in items:
                for l,p in enumerate(pair):
                    for k,n in enumerate(counts):
                        coeff[l+k]+=n*_parameter_maxabs(p)
                if i==1 and any(counts):
                    signs=[_parameter_drive_sign(p) for p in pair]
                    assert min(signs)>=0 or max(signs)<=0
                    sign=next((v for v in signs if v),0)
                    assert sign==(1,1,-1,-1,-1,1,-1)[j]
                    for l,p in enumerate(pair):
                        for k,n in enumerate(counts):
                            exact_den[l+k]=_parameter_add(exact_den[l+k],p,sign*n)
        upper.append(coeff)
    assert not exact_den[2] and all(row[2]==0 for row in upper)
    for i in range(7):
        if i==1:continue
        # Compare Y_i / upper_i to Y_2 / lower_2. The denominators are affine in x=k-42.
        test=[_parameter_interval(Y[i])[0]*_parameter_interval(p)[0] - _parameter_interval(Y[1])[1]*b
              for p,b in zip(exact_den[:2],upper[i][:2])]
        assert min(test)>0, (i,test)
    der_signs=[]
    for dim in (0,1):
        derivs=[_parameter_add(_parameter_product(_parameter_diff(Y[1],dim),den), _parameter_product(Y[1],_parameter_diff(den,dim)),-1) for den in exact_den[:2]]
        signs=[_parameter_drive_sign(p) for p in derivs]
        assert signs[0]==signs[1] and signs[0]
        der_signs.append(signs[0])
    vertex=[-s*_DriveFraction(1, 256) for s in der_signs]
    num=_parameter_evaluate(Y[1],*vertex)
    den=[_parameter_evaluate(p,*vertex) for p in exact_den[:2]]
    assert der_signs==[-1,-1]
    assert (den[0]-42*den[1])/num==_DriveFraction(14505540270115,15074361344)
    assert den[1]/num==_DriveFraction(3275780348679,15074361344)
    return vertex, num, den


def _finite_shifted_bounds(coefficients):
    while len(coefficients)>1 and coefficients[-1]==0:
        coefficients.pop()
    # Coefficients in v=t-3. A symmetric absolute-sum enclosure in |v|<=1/448.
    d=len(coefficients)-1
    middle=sum(c*3**i for i,c in enumerate(coefficients))
    radius_num=0
    for i in range(1,d+1):
        term=sum(coefficients[j]*_drive_comb(j,i)*3**(j-i) for j in range(i,d+1))
        radius_num=448*radius_num+abs(term)
    rad=_DriveFraction(radius_num,448**d)
    return middle-rad,middle+rad


def _finite_times(a,b):
    terms=[u*v for u in a for v in b]
    return min(terms),max(terms)


def _finite_plus(a,b):
    return a[0]+b[0], a[1]+b[1]


def _finite_min_abs(a):
    if a[0]*a[1]<=0:
        raise ArithmeticError("unresolved sign")
    return min(map(abs,a))


def _finite_maximum(a):
    return max(map(abs,a))


def _finite_poly_product(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                out[i+j]+=x*y
    return out


def _finite_poly_sum(a,b,scale=1):
    return [(a[i] if i<len(a) else 0)+scale*(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]


def _finite_bounds_for_graph(graph):
    n=len(graph)
    identity=[[int(i==j) for j in range(n)] for i in range(n)]
    missing=[[j for j in range(n) if mask>>j&1] for mask in graph]
    q=[1]
    coeff=[identity]
    for k in range(1,n+1):
        prev=coeff[-1]
        np=[[sum(prev[b][j] for b in row) for j in range(n)] for row in missing]
        ck,rem=divmod(sum(np[j][j] for j in range(n)),k)
        assert rem==0
        q.append(ck)
        nxt=[[ck*identity[i][j]-np[i][j] for j in range(n)] for i in range(n)]
        if not any(any(row) for row in nxt):
            break
        assert k<n
        coeff.append(nxt)
    polys_u=[[sum(mat[i]) for mat in coeff] for i in range(n)]
    polys_v=[[sum(row[j] for row in mat) for mat in coeff] for j in range(n)]
    total=[sum(sum(row) for row in mat) for mat in coeff]
    SS=_finite_shifted_bounds(total.copy())
    U=[_finite_shifted_bounds(p.copy()) for p in polys_u]
    qbounds=_finite_shifted_bounds(q.copy())
    sbounds=(3-_DriveFraction(1, 448),3+_DriveFraction(1, 448))
    Q=_finite_plus(qbounds,_finite_times(sbounds,SS))
    assert _finite_min_abs(Q)>0
    ratios=[]
    for i in range(n):
        upper=0
        for j in range(n):
            p=[mat[i][j] for mat in coeff]
            # Keep cancellations exact before enclosing t and s.
            slope=_finite_poly_sum(_finite_poly_product(total,p),_finite_poly_product(polys_u[i],polys_v[j]),-1)
            middle=_finite_poly_sum(_finite_poly_product(q,p),slope,3)
            upper+=_finite_maximum(_finite_shifted_bounds(middle))+_DriveFraction(1, 448)*_finite_maximum(_finite_shifted_bounds(slope))
        # Only the positive equilibrium ratio is relevant in each row.
        assert U[i][0]*Q[0]>0
        ratios.append(_finite_min_abs(qbounds)*_finite_min_abs(U[i])/upper)
    return min(ratios)


def verify_family():
    """Certify relative drive-box robustness of the supplied published witnesses."""
    if not __debug__:
        raise RuntimeError("Run the exact checks without -O")
    _drive_tail()
    vertex, numerator, denom = _parameter_main()
    assert vertex == [_DriveFraction(1, 256)]*2
    assert set(WITNESSES) == set(range(9, 53))
    finite = {}
    scaled_floor = None
    for n, graph in sorted(WITNESSES.items()):
        assert len(graph) == n and any(graph)
        assert all(0 <= r < 2**n and not (r >> i & 1) for i, r in enumerate(graph))
        radius, minimizers = _drive_full_radius(graph)
        robust_lower = _finite_bounds_for_graph(graph)
        assert radius >= robust_lower > _DriveFraction(1, 10**6*n)
        if scaled_floor is None or n*robust_lower < scaled_floor[0]:
            scaled_floor = (n*robust_lower, n)
        finite[n] = {
            "standard_exact": str(radius),
            "first_neuron_indices_1based": minimizers,
            "full_parameter_square_lower": str(robust_lower),
        }
    assert _DriveFraction(15074361344, 3275780348679) > _DriveFraction(1, 10**6)
    return {
        "finite": finite,
        "minimum_n_times_finite_lower": [str(scaled_floor[0]), scaled_floor[1]],
        "tail_standard": "7/(1518*n-9977)",
        "tail_full_parameter_square": "15074361344/(3275780348679*n-21528043565354)",
        "tail_minimizer_class_1based": 2,
        "worst_s_and_t": "769/256",
        "sufficient_all_n_box": "1/(1000000*n)",
    }


def verify_small_graph_drive_bound():
    """Check the squared adjugate-row bounds in the universal n<=8 proof."""
    maxima = {1: Fraction(1), 2: Fraction(12**2)}
    for n in range(3, 9):
        other_columns = n-1
        factor = Fraction(n*other_columns, n-2)
        bounds = [n*n*other_columns*25*(factor*Fraction(9, 4))**(n-2),
                  n*n*other_columns*36*(factor*2)**(n-2)]
        maxima[n] = max(bounds)
    assert max(maxima.values()) < 10**12
    assert Fraction(1, 10**6) < Fraction(1, 5626)
    return {'closed_drive_radius': '1/1000000',
            'squared_bounds_by_active_order': {n: str(b) for n, b in maxima.items()}}


def main():
    if not __debug__:
        raise RuntimeError('Run without -O to retain all exact checks')
    nine = verify_nine()
    print(json.dumps({'nine_vertex': nine}), flush=True)
    print(json.dumps({'all_small_graphs': verify_small_graph_drive_bound()}), flush=True)
    family = verify_family()
    assert family['finite'][9]['standard_exact'] == nine['open_box_radius']
    # k=n-11 and x=k-42. Check the conversion to the stated n formula and
    # the strict all-orders margin, including the first admissible n=53.
    alpha, beta, gamma = 15074361344, 3275780348679, 14505540270115
    assert 11*beta-gamma == 21528043565354 > 0
    assert 53*beta-21528043565354 > 0 and 10**6*alpha > beta
    print(json.dumps({'full_support_family': family}), flush=True)
    # The numeric contract is the affirmative answer to uniform-drive existence.
    print(json.dumps({'interval': ['1', '1']}))


if __name__ == '__main__':
    main()
