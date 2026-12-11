"""Full-support CTLN certificates at epsilon=1/4, delta=1/2 and theta=1."""

from collections import Counter
from fractions import Fraction
import json


# Row i, bit j: the directed edge j -> i is absent. Vertices are zero-based.
NINE = (160, 24, 290, 128, 320, 130, 10, 272, 10)
TEN = (8, 517, 673, 2, 34, 3, 6, 8, 20, 8)
OBSTRUCTION_TAIL = 60


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def exact_div(a, b):
    quotient, remainder = divmod(a, b)
    require(remainder == 0, "integer division was inexact")
    return quotient


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def matvec(a, v):
    return [dot(row, v) for row in a]


def core_matrix(masks):
    n = len(masks)
    require(any(masks), "the core must be a nonclique")
    require(all(0 <= row < 1 << n and not (row >> i & 1)
                for i, row in enumerate(masks)), "invalid graph masks")
    return [[int(i == j) + 3 + 3*(row >> j & 1) for j in range(n)]
            for i, row in enumerate(masks)]


def determinant(matrix):
    """Integer determinant, using fraction-free elimination and row pivoting."""
    a = [row[:] for row in matrix]
    n = len(a)
    sign = previous = 1
    for i in range(n-1):
        if not a[i][i]:
            pivot_row = next((j for j in range(i+1, n) if a[j][i]), None)
            if pivot_row is None:
                return 0
            a[i], a[pivot_row] = a[pivot_row], a[i]
            sign = -sign
        pivot = a[i][i]
        for j in range(i+1, n):
            for k in range(i+1, n):
                a[j][k] = exact_div(pivot*a[j][k] - a[j][i]*a[i][k], previous)
        previous = pivot
    return sign*a[-1][-1]


def characteristic_and_adjugate(a):
    """Descending coefficients of det(zI+A) and adj(zI+A), by Faddeev–LeVerrier."""
    n = len(a)
    poly = [1]
    adj = [[[int(i == j) for j in range(n)] for i in range(n)]]
    for k in range(1, n+1):
        columns = list(zip(*adj[-1]))
        product = [[dot(row, col) for col in columns] for row in a]
        coefficient = exact_div(sum(product[i][i] for i in range(n)), k)
        poly.append(coefficient)
        if k < n:
            adj.append([[coefficient*int(i == j) - product[i][j] for j in range(n)]
                        for i in range(n)])
    require(poly[-1] == determinant(a), "characteristic constant-term mismatch")
    return poly, adj


def hurwitz_matrix(poly, order):
    n = len(poly)-1
    return [[poly[t] if 0 <= (t := 2*j-i+1) <= n else 0 for j in range(order)]
            for i in range(order)]


def first_failed_hurwitz(poly):
    """Leading minors are the successive no-swap Bareiss pivots until failure."""
    n = len(poly)-1
    a = hurwitz_matrix(poly, n)
    previous = 1
    for i in range(n):
        pivot = a[i][i]
        if pivot <= 0:
            return i+1
        for j in range(i+1, n):
            for k in range(i+1, n):
                a[j][k] = exact_div(pivot*a[j][k] - a[j][i]*a[i][k], previous)
        previous = pivot
    return 0


def forward_differences(values):
    while values:
        yield values[0]
        values = [right-left for left, right in zip(values, values[1:])]


def quotient(a, c, r, k):
    return [row + [k*val] for row, val in zip(a, c)] + [r + [1+3*k]]


def at_size(intercept, slope, k):
    return [x+k*y for x, y in zip(intercept, slope)]


def differences_of_minor(intercept, slope, start, order):
    samples = [determinant(hurwitz_matrix(at_size(intercept, slope, k), order))
               for k in range(start, start+order+1)]
    return list(forward_differences(samples))


def validate_core(masks):
    a = core_matrix(masks)
    poly, adj = characteristic_and_adjugate(a)
    det = poly[-1]
    activity = matvec(adj[-1], [1]*len(a))
    require(det > 0 and all(x > 0 for x in activity), "core positivity failed")
    require(matvec(a, activity) == [det]*len(a), "core equilibrium residual")
    require(first_failed_hurwitz(poly) == 0, "unstable core")
    return a, poly, adj, activity


def certify_ten_core_family():
    a, poly, _, activity = validate_core(TEN)
    x = [Fraction(4*b, poly[-1]) for b in activity]
    # The first three new vertices receive no edge from core vertex 4.
    # All later vertices receive no edge from core vertex 3 (one-based).
    early = [6 if i == 3 else 3 for i in range(len(a))]
    later = [6 if i == 2 else 3 for i in range(len(a))]
    require(1-dot(early, x)/4 == Fraction(1,61), "early clique drive mismatch")
    require(1-dot(later, x)/4 == Fraction(1,7), "later clique drive mismatch")

    def compressed(early_count, later_count):
        # Keep each original coordinate and the SUM of all added coordinates.
        # The complementary differences have eigenvalue 1 for 4(I-W).
        q = [row+[3] for row in a]
        last = [early_count*u + later_count*v for u, v in zip(early, later)]
        return q + [last + [1+3*(early_count+later_count)]]

    for early_count in (1, 2, 3):
        p, _ = characteristic_and_adjugate(compressed(early_count, 0))
        require(first_failed_hurwitz(p) == 0, "unstable early extension")
    # With three early vertices fixed only the last row varies. The
    # characteristic coefficients are affine in the number of later vertices.
    p0, _ = characteristic_and_adjugate(compressed(3, 0))
    p1, _ = characteristic_and_adjugate(compressed(3, 1))
    slope = [y-x0 for x0, y in zip(p0, p1)]
    for order in range(1, len(p0)):
        values = differences_of_minor(p0, slope, 0, order)
        require(values[0] > 0 and min(values) >= 0, "unbounded construction failed")
    print("Stable induced extensions of the ten-neuron core at every larger order.")


def obstruct_tail(intercept, slope):
    start = OBSTRUCTION_TAIL
    first = first_failed_hurwitz(at_size(intercept, slope, start))
    require(first != 0, "stable quotient at the tail boundary")
    orders = [first] + [j for j in range(1, len(intercept)) if j != first]
    for order in orders:
        if max(differences_of_minor(intercept, slope, start, order)) <= 0:
            return order
    raise ArithmeticError("no uniform Hurwitz obstruction for the integer tail")


def cross_check(a, c, r, k, polynomial, den, new_numerator, old_numerators, core_det):
    q = quotient(a, c, r, k)
    for z in range(len(q)+1):
        shifted = [[v+z*int(i == j) for j, v in enumerate(row)] for i, row in enumerate(q)]
        value = 0
        for coefficient in polynomial:
            value = value*z + coefficient
        require(determinant(shifted) == value, "block polynomial mismatch")
    require(determinant(q) == den, "block determinant mismatch")
    for j in range(len(q)):
        replaced = [[1 if col == j else v for col, v in enumerate(row)] for row in q]
        numerator = determinant(replaced)
        if j == len(a):
            require(numerator == new_numerator, "new-class numerator mismatch")
        else:
            require(numerator*core_det == old_numerators[j], "core numerator mismatch")


def certify_nine_core_obstruction():
    a, core_poly, adj, activity = validate_core(NINE)
    det = core_poly[-1]
    require(det == 1729 and activity == [58,22,100,70,31,4,49,85,49],
            "unexpected nine-neuron core")
    n = len(a)
    choices = [[3 + 3*(mask >> i & 1) for i in range(n)] for mask in range(1 << n)]
    # det(zI+Q(k)) = (z+1+3k) det(zI+A) - k r^T adj(zI+A)c.
    intercept = [x+y for x, y in zip(core_poly+[0], [0]+core_poly)]
    base_slope = [0]+[3*x for x in core_poly]
    tail = Counter()
    positive_at_one = 0
    checked_directly = 0
    for cmask, c in enumerate(choices):
        adj_c = [matvec(matrix, c) for matrix in adj]
        for rmask, r in enumerate(choices):
            new_num = det-dot(r, activity)
            selected = (cmask,rmask) in ((0,0),(3,48),(65,2),(511,511))
            if new_num <= 0 and not selected:
                tail["new activity"] += 1
                continue
            det_slope = 3*det-dot(r, adj_c[-1])
            old_intercepts = [b*det for b in activity]
            old_slopes = [b*det_slope-u*new_num for b, u in zip(activity,adj_c[-1])]
            block_term = [0,0]+[dot(r, vec) for vec in adj_c]
            slope = [x-y for x, y in zip(base_slope,block_term)]
            if selected:
                for k in (1, 7, OBSTRUCTION_TAIL):
                    cross_check(a, c, r, k, at_size(intercept,slope,k), det+k*det_slope,
                                new_num, at_size(old_intercepts,old_slopes,k), det)
                    checked_directly += 1
            if new_num <= 0:
                tail["new activity"] += 1
                continue
            for k in range(1, OBSTRUCTION_TAIL):
                if det+k*det_slope <= 0:
                    continue
                if any(x+k*y <= 0 for x, y in zip(old_intercepts, old_slopes)):
                    continue
                if k == 1:
                    positive_at_one += 1
                failed = first_failed_hurwitz(at_size(intercept, slope, k))
                require(failed != 0, "stable extension of nine-neuron core detected")
            # These affine polynomials start strictly positive at k=0.
            # If nonpositive at this boundary, they stay nonpositive thereafter.
            if det+OBSTRUCTION_TAIL*det_slope <= 0:
                tail["determinant"] += 1
            elif min(at_size(old_intercepts, old_slopes, OBSTRUCTION_TAIL)) <= 0:
                tail["core activity"] += 1
            else:
                order = obstruct_tail(intercept, slope)
                tail[f"Hurwitz minor {order}"] += 1
    require(checked_directly == 12, "direct block cross-check count")
    require(positive_at_one == 2642, "one-neuron feasibility count")
    require(sum(tail.values()) == len(choices)**2 == 262144, "incomplete mask coverage")
    print("Nine-neuron core checked against all 262144 one-clique patterns for every k >= 1.")
    print("Tail obstructions from k=60:", dict(sorted(tail.items())))


if __name__ == "__main__":
    certify_ten_core_family()
    certify_nine_core_obstruction()
    print(json.dumps({"interval": ["1", "1"]}))
