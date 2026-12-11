"""Exact parameter interval for the nine-vertex standard CTLN witness of PR 54."""

import json
from fractions import Fraction as F
from itertools import combinations
from math import ceil, comb, factorial, floor


MASKS = (160, 24, 290, 128, 320, 130, 10, 272, 10)
N = len(MASKS)


def determinant(matrix):
    """Bareiss elimination over the integers, with exact division and row swaps."""
    a = [row[:] for row in matrix]
    n = len(a)
    previous = sign = 1
    for j in range(n - 1):
        if a[j][j] == 0:
            pivot = next((i for i in range(j + 1, n) if a[i][j]), None)
            if pivot is None:
                return 0
            a[pivot], a[j] = a[j], a[pivot]
            sign = -sign
        for i in range(j + 1, n):
            for k in range(j + 1, n):
                num = a[i][k] * a[j][j] - a[i][j] * a[j][k]
                a[i][k], rem = divmod(num, previous)
                assert rem == 0
        previous = a[j][j]
    return sign * a[-1][-1]


def interpolate(values):
    """Recover ascending monomial coefficients from f(0), ..., f(d)."""
    values = list(values)
    result = [F(0)] * len(values)
    falling = [1]
    for k in range(len(values)):
        coefficient = F(values[0], factorial(k))
        for i, val in enumerate(falling):
            result[i] += coefficient * val
        falling = [a - k * b for a, b in zip([0] + falling, falling + [0])]
        values = [b - a for a, b in zip(values, values[1:])]
    assert all(x.denominator == 1 for x in result)
    while len(result) > 1 and result[-1] == 0:
        result.pop()
    return tuple(map(int, result))


def evaluate_one(t, s=3):
    a = [[int(i == j) + s + t * ((mask >> j) & 1) for j in range(N)]
         for i, mask in enumerate(MASKS)]
    char_at = []
    for s in range(N + 1):
        matrix = [[val + s * (i == j) for j, val in enumerate(row)]
                  for i, row in enumerate(a)]
        char_at.append(determinant(matrix))
    char = interpolate(char_at)[::-1]
    assert len(char) == N + 1 and char[0] == 1
    # H_N equals char[N] * H_(N-1), so retain char[N] separately.
    values = {'det': char[N]}
    for k in range(1, N):
        hurwitz = [[char[h] if 0 <= (h := 2*j - i + 1) <= N else 0
                    for j in range(k)] for i in range(k)]
        values['H' + str(k)] = determinant(hurwitz)
    for k in range(N):
        cramer = [row[:] for row in a]
        for row in cramer:
            row[k] = 4
        values['X' + str(k)] = determinant(cramer)
    return values


def polynomials():
    # The coefficient of s^(N-h) is a sum of h-by-h principal minors,
    # hence has degree <= h in t. A term of H_k has total degree at most
    # sum_{i=0}^{k-1}(2*perm(i)-i+1) = k(k+1)/2. Replacing a column by
    # a constant gives a Cramer numerator of degree <= N-1. The full
    # matrix determinant has degree <= N. The common bound below covers all.
    points = [evaluate_one(t) for t in range(N*(N + 1)//2 + 1)]
    return {key: interpolate([row[key] for row in points]) for key in points[0]}


def value(p, t):
    v = 0
    for c in reversed(p):
        v = v*t + c
    return v


def variations(p, a, b):
    """Descartes variations after mapping (0, infinity) exactly onto (a,b)."""
    d = len(p) - 1
    # q(z)=(1+z)^d p(a+(b-a)z/(1+z)).
    h = [(b-a)**k * sum(p[i]*comb(i, k)*a**(i-k) for i in range(k, d+1))
         for k in range(d+1)]
    coeff = [sum(h[k]*comb(d-k, j-k) for k in range(j+1)) for j in range(d+1)]
    signs = [x > 0 for x in coeff if x != 0]
    return sum(x != y for x, y in zip(signs, signs[1:]))


def isolate_delta(p, t_left, t_right, places=15):
    """Consecutive decimal grid points bracketing a simple root in delta."""
    scale = 10**places
    left = floor((t_left - 1) * scale / 4)
    right = ceil((t_right - 1) * scale / 4)

    def sign(numerator):
        return value(p, 1 + 4*F(numerator, scale)) > 0

    first_sign = sign(left)
    assert sign(right) != first_sign
    while right - left > 1:
        mid = (left + right) // 2
        if sign(mid) == first_sign:
            left = mid
        else:
            right = mid
    assert value(p, 1 + 4*F(left, scale)) * value(p, 1 + 4*F(right, scale)) < 0
    return [f'{n // scale}.{n % scale:0{places}d}' for n in (left, right)]


def certificate():
    polys = polynomials()
    a, b = F(2639,1000), F(3011,1000)
    assert a > F(7,3)  # epsilon=1/4 and delta legal iff t > 7/3.
    assert any(MASKS) and all((mask >> i) & 1 == 0 for i, mask in enumerate(MASKS))
    for key, p in polys.items():
        assert value(p, 3) > 0  # delta=1/2
        assert (value(p,a) > 0) == (key != 'X0')
        assert (value(p,b) > 0) == (key != 'H8')
        assert value(p, a) != 0 and value(p, b) != 0
        assert variations(p, a, b) == int(key in ('X0', 'H8'))
    return {
        'epsilon': '1/4',
        'vertex_count': N,
        'delta_lower_endpoint_enclosure': isolate_delta(polys['X0'], a, F(3)),
        'delta_upper_endpoint_enclosure': isolate_delta(polys['H8'], F(3), b),
        'component': 'open between the two isolated algebraic endpoints',
    }


def bivariate_polynomials():
    """Coefficients in u=t-3, v=s-3 of det, Hurwitz minors and Cramer numerators."""
    # Each characteristic coefficient has degree at most one in s:
    # its principal minors contain the rank-one matrix sJ. Each H_k has
    # s degree <= k, while its t degree is bounded by k(k+1)/2.
    t_degree = (N-1)*N//2
    s_degree = N-1
    by_s = []
    for v in range(s_degree+1):
        samples = [evaluate_one(3+u, 3+v) for u in range(t_degree+1)]
        by_s.append({key: interpolate([sample[key] for sample in samples])
                     for key in samples[0]})
    result = {}
    for key in by_s[0]:
        rows = [row[key] for row in by_s]
        result[key] = [interpolate([row[i] if i < len(row) else 0 for row in rows])
                       for i in range(max(map(len, rows)))]
    return result


def multiply_intervals(left, right):
    products = [a*b for a in left for b in right]
    return min(products), max(products)


def interval_horner(coefficients, variable):
    left = right = 0
    for lower, upper in reversed(coefficients):
        left, right = multiply_intervals((left, right), variable)
        left += lower
        right += upper
    return left, right


def certify_rectangle(polys, tbounds, sbounds, depth=0):
    """Cover the entire closed box by exact interval evaluations."""
    u = tuple(t-3 for t in tbounds)
    v = tuple(s-3 for s in sbounds)
    for key, rows in polys.items():
        vals = [interval_horner([(c,c) for c in row], v) for row in rows]
        if interval_horner(vals, u)[0] <= 0:
            if depth == 16:
                raise ArithmeticError(f'{key} could not be certified at {tbounds}, {sbounds}')
            if u[1]-u[0] >= v[1]-v[0]:
                mid = sum(tbounds)/2
                return (certify_rectangle(polys, (tbounds[0], mid), sbounds, depth+1)
                        + certify_rectangle(polys, (mid, tbounds[1]), sbounds, depth+1))
            mid = sum(sbounds)/2
            return (certify_rectangle(polys, tbounds, (sbounds[0], mid), depth+1)
                    + certify_rectangle(polys, tbounds, (mid, sbounds[1]), depth+1))
    return 1


def ray_certificate(polys):
    # Along delta=2 epsilon, t=3 and v=s-3. This is the legal ray s>1.
    ray = {key: rows[0] for key, rows in polys.items()}
    a, b = F('-0.06'), F('0.11')
    for key, p in ray.items():
        assert value(p, 0) > 0
        for left, right in [(a, F(0)), (F(0), b)]:
            assert variations(p, left, right) == int(key == 'H8')
        for endpoint in (a,b):
            assert value(p, endpoint) != 0
            assert (value(p, endpoint) < 0) == (key == 'H8')
    def isolate(left, right):
        # Epsilon increases as v decreases; isolate the root directly in epsilon.
        def in_v(e):
            return 1/e-4
        left_e, right_e = 1/(4+right), 1/(4+left)
        scale = 10**15
        low, high = floor(left_e*scale), ceil(right_e*scale)
        poly = ray['H8']
        def at(i):
            return value(poly, in_v(F(i, scale)))
        sign = at(low) > 0
        assert sign != (at(high) > 0)
        while high-low > 1:
            mid = (low+high)//2
            if (at(mid) > 0) == sign:
                low = mid
            else:
                high = mid
        assert at(low)*at(high) < 0
        return [f'{n//scale}.{n%scale:015d}' for n in (low,high)]
    return [isolate(F(0),b), isolate(a,F(0))]


def global_nondegeneracy(tbox, sbox):
    """Every restricted system and uniform-input Cramer determinant is nonsingular."""
    def has_constant_sign(poly):
        a, b = (t-3 for t in tbox)
        interval = interval_horner([(c,c) for c in poly], (a,b))
        if interval[0] > 0 or interval[1] < 0:
            return True
        return value(poly,a)*value(poly,b) > 0 and variations(poly,a,b) == 0

    count = 0
    for k in range(1, N+1):
        for indices in combinations(range(N), k):
            samples = []
            for u in range(k+1):
                b = [[int(i==j)+(3+u)*((MASKS[i]>>j)&1) for j in indices]
                     for i in indices]
                cramer = []
                for col in range(k):
                    matrix = [row[:] for row in b]
                    for row in matrix:
                        row[col] = 1
                    cramer.append(determinant(matrix))
                samples.append((determinant(b), sum(cramer), *cramer))
            intercept, slope, *numerators = [interpolate(vals) for vals in zip(*samples)]
            assert all(has_constant_sign(poly) for poly in numerators)
            # det(B+sJ) is affine in s. Check both s faces have the same sign.
            corner_signs = []
            for s in sbox:
                m = max(len(intercept),len(slope))
                p = [(intercept[i] if i<len(intercept) else 0)
                     + s*(slope[i] if i<len(slope) else 0) for i in range(m)]
                assert has_constant_sign(p)
                corner_signs.append(value(p,tbox[0]-3)>0)
            assert corner_signs[0] == corner_signs[1]
            count += 1
    assert count == 2**N-1
    return count


if __name__ == '__main__':
    print(json.dumps(certificate()))
    polys = bivariate_polynomials()
    print('On delta=2*epsilon, open epsilon component boundaries:',
          ray_certificate(polys))
    tbox = (F('2.76'), F('3.001'))
    sbox = (F('2.985'), F('3.02'))
    # t=1+delta/epsilon and s=1/epsilon-1. Legality is (t-2)*s>1.
    assert (tbox[0]-2)*sbox[0] > 1
    boxes = certify_rectangle(polys, tbox, sbox)
    print('Closed box in (t,s):', [str(x) for x in tbox], [str(x) for x in sbox],
          'verified in', boxes, 'subboxes')
    inner_t = (F('2.995'), tbox[1])
    print('Globally nondegenerate principal systems:', global_nondegeneracy(inner_t, sbox),
          'for t between', *(str(x) for x in inner_t), 'and the same s bounds')
    # The problem's separate yes/no target (b), evaluated at t=s=3.
    assert tbox[0] < 3 < tbox[1] and sbox[0] < 3 < sbox[1]
    print(json.dumps({'interval': ['1', '1']}))
