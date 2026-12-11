"""Refined current, least period and transverse spectrum of the HH firing fold.

Original fixed-time shooting certificate and dyadic seed by Jean-Michel Bouchard
(woud420), PR #122, commit 69f8f5533d39ca5917d6c55c7c08338d6d2a00f8.
Modified by CleitinBala with Codex for left-to-solve-biology, 2026-12-11.
The extensions implement desk notes #646 and #693. See README.md for provenance.
"""
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from itertools import combinations, permutations
import io
import json
import math
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np


# Interval
def down(x):
    return np.nextafter(x, -np.inf)


def up(x):
    return np.nextafter(x, np.inf)


class Interval:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = np.asarray(lo, dtype=np.float64)
        self.hi = self.lo if hi is None else np.asarray(hi, dtype=np.float64)

    def __add__(self, other):
        b = interval(other)
        return Interval(down(self.lo + b.lo), up(self.hi + b.hi))

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -interval(other)

    def __rsub__(self, other):
        return interval(other) + -self

    def __mul__(self, other):
        b = interval(other)
        a0b0 = self.lo * b.lo
        a0b1 = self.lo * b.hi
        a1b0 = self.hi * b.lo
        a1b1 = self.hi * b.hi
        return Interval(
            down(np.minimum(np.minimum(a0b0, a0b1), np.minimum(a1b0, a1b1))),
            up(np.maximum(np.maximum(a0b0, a0b1), np.maximum(a1b0, a1b1))),
        )

    __rmul__ = __mul__

    def reciprocal(self):
        if np.any((self.lo <= 0) & (self.hi >= 0)):
            raise ArithmeticError("division by an interval containing zero")
        return Interval(down(1 / self.hi), up(1 / self.lo))

    def __truediv__(self, other):
        return self * interval(other).reciprocal()

    def __getitem__(self, key):
        return Interval(self.lo[key], self.hi[key])

    def magnitude(self):
        return np.maximum(-self.lo, self.hi)

    def center(self):
        return (self.lo + self.hi) * 0.5

    def strict_contains(self, other):
        return (other.lo > self.lo) & (other.hi < self.hi)

    def finite(self):
        return np.all(np.isfinite(self.lo) & np.isfinite(self.hi) & (self.lo <= self.hi))


def interval(x):
    return x if isinstance(x, Interval) else Interval(x)


def q(numerator, denominator=1):
    if int(float(numerator)) != numerator or int(float(denominator)) != denominator:
        raise ArithmeticError("rational constants must start from exact integer operands")
    return Interval(numerator) / denominator


def stack(xs, axis=0):
    return Interval(
        np.stack([x.lo for x in xs], axis=axis),
        np.stack([x.hi for x in xs], axis=axis),
    )


def _directed_sum(xs, axis, rounding):
    values = np.moveaxis(xs, axis, -1)
    if values.shape[-1] == 0:
        return np.zeros(values.shape[:-1])
    while values.shape[-1] > 1:
        pairs = values.shape[-1] // 2
        summed = rounding(values[..., :2*pairs:2] + values[..., 1:2*pairs:2])
        if values.shape[-1] % 2:
            values = np.concatenate((summed, values[..., -1:]), axis=-1)
        else:
            values = summed
    return values[..., 0]


def sum_upper(xs, axis=-1):
    return _directed_sum(xs, axis, up)


def sum_interval(a, axis=-1):
    return Interval(_directed_sum(a.lo, axis, down), _directed_sum(a.hi, axis, up))


def exp_thin(x):
    """exp at point arrays. Halving gives an argument of magnitude at most one."""
    divisions = max(0, math.ceil(math.log2(max(1.0, np.max(np.abs(x))))))
    if divisions > 18:
        raise ArithmeticError("exponential exceeds the implemented range")
    z = Interval(x) / (1 << divisions)
    if np.any(z.magnitude() > 1 + 2**-20):
        raise ArithmeticError("bad exp scaling")
    # For |z| <= 1 + 2^-20, the Taylor error after degree 19 is < 4/20!.
    terms = THIN_EXP_COEFFS
    result = terms[-1]
    for coeff in reversed(terms[:-1]):
        result = coeff + z * result
    result = result + EXP_TAIL
    for _ in range(divisions):
        result *= result
    return result


def exp(x):
    x = interval(x)
    low = exp_thin(x.lo)
    high = exp_thin(x.hi)
    return Interval(low.lo, high.hi)


def exprel_coefficients(x, order):
    """The coefficients E^(j)(x)/j! are increasing for all real x."""
    endpoint = np.concatenate((x.lo, x.hi), axis=0)
    near = np.abs(endpoint) < 1
    far_argument = Interval(np.where(near, 1, endpoint))
    near_argument = Interval(np.where(near, endpoint, 0))
    efar = exp(far_argument)
    previous = (efar - 1) / far_argument
    out = []
    for k in range(order + 1):
        if k:
            previous = (efar * THIN_EXP_COEFFS[k] - previous) / far_argument
        # E^(k)(x)/k! = sum_l (x^l / (l! k! (k+l+1))).
        coeffs = REL_COEFFS[k]
        value = coeffs[-1]
        for coeff in reversed(coeffs[:-1]):
            value = coeff + near_argument * value
        value += EXP_TAIL * THIN_EXP_COEFFS[k]
        mid = len(x.lo)
        out.append(Interval(
            np.where(near, value.lo, previous.lo)[:mid],
            np.where(near, value.hi, previous.hi)[mid:],
        ))
    return out


# These factorials are represented exactly up to 22!, and the value 20!
# is an exact binary64 integer. Every reciprocal is rounded outward.
THIN_EXP_COEFFS = tuple(q(1, math.factorial(k)) for k in range(23))
EXP_RADIUS = q(4, math.factorial(20)).hi
EXP_TAIL = Interval(-EXP_RADIUS, EXP_RADIUS)
REL_COEFFS = tuple(
    tuple(THIN_EXP_COEFFS[k] * THIN_EXP_COEFFS[l] / (k + l + 1) for l in range(23))
    for k in range(23)
)


# Taylor
class Jet:
    """Value, period tangent, full initial derivative, and mixed derivative."""
    __slots__ = ("x", "u", "dx", "du")

    def __init__(self, x, u=0, dx=0, du=0):
        self.x, self.u, self.dx, self.du = map(interval, (x, u, dx, du))

    def __add__(self, other):
        if not isinstance(other, Jet):
            return Jet(self.x + other, self.u, self.dx, self.du)
        return Jet(self.x + other.x, self.u + other.u, self.dx + other.dx, self.du + other.du)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.x, -self.u, -self.dx, -self.du)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Jet):
            return Jet(self.x * other, self.u * other, self.dx * other, self.du * other)
        return Jet(
            self.x * other.x,
            self.x * other.u + self.u * other.x,
            self.x * other.dx + self.dx * other.x,
            self.x * other.du + self.u * other.dx + self.dx * other.u + self.du * other.x,
        )

    __rmul__ = __mul__

    def lift(self, value, first, second):
        return Jet(value, first * self.u, first * self.dx,
                   first * self.du + second * self.u * self.dx)

    def recip(self):
        inverse = self.x.reciprocal()
        inv2 = inverse * inverse
        return self.lift(inverse, -inv2, 2 * inv2 * inverse)

    def __truediv__(self, other):
        return self * (other.recip() if isinstance(other, Jet) else interval(other).reciprocal())


class Series:
    """A lazy power series whose nodes cache every calculated coefficient."""

    def __init__(self, coefficient=None, initials=()):
        self.coefficient = coefficient
        self.values = list(initials)

    def __getitem__(self, k):
        while k >= len(self.values):
            self.values.append(self.coefficient(len(self.values)))
        return self.values[k]

    def append(self, value):
        self.values.append(value)

    def __add__(self, other):
        if isinstance(other, Series):
            return Series(lambda k: self[k] + other[k])
        return Series(lambda k: self[k] + other if k == 0 else self[k])

    __radd__ = __add__

    def __neg__(self):
        return Series(lambda k: -self[k])

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, Series):
            return Series(lambda k: sum(self[j] * other[k-j] for j in range(k+1)))
        return Series(lambda k: self[k] * other)

    __rmul__ = __mul__

    def recip(self):
        zero = self[0].recip()
        out = Series(lambda k: -(sum(self[j] * out[k-j] for j in range(1, k+1)) * zero),
                     [zero])
        return out

    def exp(self):
        c0 = exp(self[0].x)
        out = Series(
            lambda k: sum(self[j] * out[k-j] * j for j in range(1, k+1)) / k,
            [self[0].lift(c0, c0, c0)],
        )
        return out

    def exprel(self, order):
        initial = self[0]
        ranges = exprel_coefficients(initial.x, order + 2)
        seq = [initial.lift(ranges[k], (k+1)*ranges[k+1], ((k+1)*(k+2))*ranges[k+2])
               for k in range(order+1)]
        if not order:
            return Series(initials=[seq[0]])
        powers = [None, self]
        for j in range(2, order+1):
            source = powers[-1]
            def term(k, source=source, j=j):
                return sum(self[i] * source[k-i] for i in range(1, k-j+2))
            powers.append(Series(lambda k, r=term, j=j: r(k) if k >= j else Jet(0)))
        return Series(lambda k: sum(powers[j][k] * seq[j] for j in range(1, k+1)), [seq[0]])


def units(index, columns, box):
    out = np.zeros((len(box.lo), columns))
    out[:, index] = 1
    return out


def series(box, order):
    """Expects columns (u/100,m,n,h,u_T/100,m_T,n_T,h_T,J,T)."""
    if box.lo.shape[1] != 10:
        raise ValueError("expected ten coordinates")
    dimensions = box.lo.shape[1]
    states = [
        Series(initials=[Jet(box[:, i:i+1], box[:, i+4:i+5],
                             units(i, dimensions, box), units(i+4, dimensions, box))])
        for i in range(4)
    ]
    a, m, n, h = states
    J = Jet(box[:, 8:9], dx=units(8, dimensions, box))
    ratio = Jet(box[:, 9:10], 1, units(9, dimensions, box)) / 20
    u = a * 100
    an = ((10 - u) * q(1, 10)).exprel(order).recip() * q(1, 10)
    am = ((25 - u) * q(1, 10)).exprel(order).recip()
    bn = (u * q(-1, 80)).exp() * q(1, 8)
    bm = (u * q(-1, 18)).exp() * 4
    ah = (u * q(-1, 20)).exp() * q(7, 100)
    bh = (((30 - u) * q(1, 10)).exp() + 1).recip()
    m2, n2 = m*m, n*n
    u_rhs = (-(m2*m*h*(u-115)*120) - n2*n2*(u+12)*36 - (u-q(10613, 1000))*q(3, 10) + J)
    rhs = [
        u_rhs * q(1, 100) * ratio,
        (am - (am+bm)*m) * ratio,
        (an - (an+bn)*n) * ratio,
        (ah - (ah+bh)*h) * ratio,
    ]
    for k in range(order):
        for state, field in zip(states, rhs):
            state.append(field[k] / (k+1))
    values = []
    derivatives = []
    for k in range(order+1):
        jet = [state[k] for state in states]
        values.append(stack([v.x[:, 0] for v in jet] + [v.u[:, 0] for v in jet], axis=1))
        derivatives.append(stack([v.dx for v in jet] + [v.du for v in jet], axis=1))
    return values, derivatives


# Taylor Step
def inflate(x, relative, padding):
    width = up(x.hi - x.lo)
    extra = up(up(width * relative) + padding)
    return Interval(down(x.lo - extra), up(x.hi + extra))


def horner(coeffs, h):
    result = coeffs[-1]
    for term in reversed(coeffs[:-1]):
        result = result * h + term
    return result


def hull(a, b):
    return Interval(np.minimum(a.lo, b.lo), np.maximum(a.hi, b.hi))


def power(h, degree):
    product = Interval(np.ones_like(h.lo))
    for _ in range(degree):
        product *= h
    return product


def validate_step(x, steps, order, *, thin_center=False):
    h = Interval(steps[:, None])
    times = Interval(np.zeros_like(h.lo), h.hi)
    end_multiplier = power(h, order+1)
    range_multiplier = power(times, order+1)
    coefficients, derivative = series(x, order)
    base = horner(coefficients, times)
    rough = inflate(base, 0.25, 2**-24)
    for _ in range(4):
        y = Interval(
            np.column_stack((rough.lo, x.lo[:, 8:])),
            np.column_stack((rough.hi, x.hi[:, 8:])),
        )
        coarse_coefficients, coarse_derivatives = series(y, order+1)
        enclosure = base + range_multiplier * coarse_coefficients[-1]
        if not enclosure.finite():
            raise ArithmeticError("nonfinite enclosure")
        if np.all(rough.strict_contains(enclosure)):
            break
        failing = np.flatnonzero(~np.all(rough.strict_contains(enclosure), axis=1))
        if thin_center:
            print("rough enclosure failed at", failing.tolist(), flush=True)
        rough = inflate(hull(rough, enclosure), 0.125, 2**-24)
    else:
        raise ArithmeticError("could not enclose a time segment")

    result = horner(coefficients, h) + end_multiplier * coarse_coefficients[-1]
    norm = np.max(sum_upper(coarse_derivatives[1].magnitude(), axis=2), axis=1)
    flow_bound = exp(Interval(norm) * Interval(steps)).hi
    remainder_norm = sum_upper(coarse_derivatives[-1].magnitude(), axis=2)
    remainder = up(up(end_multiplier.hi * remainder_norm) * flow_bound[:, None])
    derivative_enclosure = horner(derivative, Interval(steps[:, None, None]))
    derivative_enclosure = derivative_enclosure + Interval(-remainder[:, :, None], remainder[:, :, None])
    if not result.finite() or not derivative_enclosure.finite():
        raise ArithmeticError("nonfinite Taylor flow")
    matching_residual = None
    if thin_center:
        if not np.array_equal(x.lo, x.hi):
            raise ArithmeticError("the compensated residual needs exact centers")
        next_centers = Interval(np.roll(x.lo[:, :8], -1, axis=0))
        # Subtract consecutive centers before adding the Taylor increment.
        compensated = ((coefficients[0] - next_centers)
                       + h * horner(coefficients[1:], h)
                       + end_multiplier * coarse_coefficients[-1])
        direct = result - next_centers
        matching_residual = Interval(np.maximum(direct.lo, compensated.lo),
                                     np.minimum(direct.hi, compensated.hi))
        if not matching_residual.finite():
            raise ArithmeticError("the two independent residual enclosures disagree")
    return derivative_enclosure, rough, coarse_coefficients[1], matching_residual


# Shooting
def as_box(center, amount):
    return Interval(down(center - amount), up(center + amount))


def matmul(a, b):
    return sum_interval(a[..., :, :, None] * b[..., None, :, :], axis=-2)


def matvec(a, b):
    return sum_interval(a * b[..., None, :], axis=-1)


class CyclicPreconditioner:
    """Produce exact binary64 rows of an approximate inverse, one node at a time."""

    def __init__(self, a, b, fixed):
        self.a, self.b = a, b
        self.m, self.d, _ = a.shape
        self.fixed = list(fixed)
        self.free = [j for j in range(self.d) if j not in self.fixed]
        self.width = self.d*self.m
        self.unit = np.eye(self.d)
        self.start = self.unit.copy()
        self.start[:, self.fixed] = 0
        sensitivity, residual = self.start.copy(), self.zero()
        for j in range(self.m):
            sensitivity, residual = self.advance(sensitivity, residual, j)
        self.root = np.linalg.solve(sensitivity - self.start, -residual)

    def zero(self):
        return np.zeros((self.d, self.width))

    def advance(self, sensitivity, residual, j):
        sensitivity = self.a[j] @ sensitivity
        sensitivity[:, self.fixed] += self.b[j]
        residual = self.a[j] @ residual
        residual[:, self.d*j:self.d*(j+1)] -= self.unit
        return sensitivity, residual

    def blocks(self):
        sensitivity, residual = self.start.copy(), self.zero()
        for j in range(self.m):
            rows = sensitivity @ self.root + residual
            if j == 0:
                rows[self.fixed] = self.root[self.fixed]
            yield rows
            sensitivity, residual = self.advance(sensitivity, residual, j)

    def solve(self, rhs):
        return np.concatenate([rows @ rhs.ravel() for rows in self.blocks()])


def inverse_errors(preconditioner, a, b, values, *, keep_rows=()):
    """Enclose R*values and bound ||I-R*D|| with no unvalidated matrix products."""
    m, d = preconditioner.m, preconditioner.d
    fixed = preconditioner.fixed
    contractions = []
    residuals = []
    defect_rows = {}
    for i, rows in enumerate(preconditioner.blocks()):
        r = Interval(rows.reshape(d, m, d).transpose(1, 0, 2))
        target = sum_interval(matvec(r, values), axis=0)
        residuals.append(target)

        shift = Interval(np.roll(r.lo, 1, axis=0))
        product = matmul(r, a) - shift
        parameter_columns = sum_interval(matmul(r, b), axis=0)
        error_lo = product.lo.copy()
        error_hi = product.hi.copy()
        error_lo[0][:, fixed] = parameter_columns.lo
        error_hi[0][:, fixed] = parameter_columns.hi
        error_lo[i] = down(error_lo[i] - preconditioner.unit)
        error_hi[i] = up(error_hi[i] - preconditioner.unit)
        if i == 0:
            for index in keep_rows:
                defect_rows[index] = Interval(-error_hi[:, index, :], -error_lo[:, index, :])
        abs_error = Interval(error_lo, error_hi).magnitude()
        contractions.extend(sum_upper(sum_upper(abs_error, axis=2), axis=0))
    signed_residual = Interval(np.stack([x.lo for x in residuals]),
                               np.stack([x.hi for x in residuals]))
    return max(contractions), signed_residual, defect_rows


def fold_enclosure(data, radius, order):
    center = data[:, :10]
    steps = data[:, -1]
    radii = np.full_like(center, radius)
    # The phase equation fixes the section voltage, and its derivative is zero.
    radii[0, [0, 4]] = 0
    box = as_box(center, radii)
    box.lo[0, [0, 4]] = center[0, [0, 4]]
    box.hi[0, [0, 4]] = center[0, [0, 4]]
    print("computing thin center residual", flush=True)
    thin_derivative, _, _, residual = validate_step(Interval(center), steps, order, thin_center=True)
    print("computing interval box derivative", flush=True)
    derivative, ranges, velocities, _ = validate_step(box, steps, order)
    a, b = derivative[:, :, :8], derivative[:, :, 8:]
    preconditioner = CyclicPreconditioner(thin_derivative[:, :, :8].center(),
                                         thin_derivative[:, :, 8:].center(), [0, 4])
    bound, applied_residual, defects = inverse_errors(preconditioner, a, b, residual, keep_rows=(0, 4))
    correction = np.max(applied_residual.magnitude())
    contraction_test = up(correction + up(radius*bound))
    print("max residual", np.max(residual.magnitude()), "preconditioned", correction,
          "contraction", bound, "total radius", contraction_test, "box radius", radius, flush=True)
    if not (bound < 1 and contraction_test < radius):
        raise ArithmeticError("the shooting Krawczyk inclusion did not close")
    displacement = (Interval(correction) / (1-Interval(bound))).hi
    slack = up(bound*displacement)
    step = -applied_residual + Interval(-slack, slack)
    parameters = []
    for row, center_column in [(0, 8), (4, 9)]:
        correction = sum_interval(sum_interval(defects[row]*step, axis=1), axis=0)
        refined = Interval(center[0, center_column]) - applied_residual[0, row] + correction
        if not refined.finite():
            raise ArithmeticError("invalid signed parameter row")
        parameters.append(refined)
    return box, derivative, ranges, velocities, parameters


# Fold Checks
def fold_curvature(box, derivative):
    a, b = derivative[:, :4, :4], derivative[:, :4, 8:9]
    second = matvec(derivative[:, 4:8, :4], box[:, 4:8]) + derivative[:, 4:8, 9]
    rhs = -second
    preconditioner = CyclicPreconditioner(a.center(), b.center(), [0])
    approx = preconditioner.solve(rhs.center()).reshape(-1, 4)
    nodes = approx.copy()
    nodes[0, 0] = 0
    residual = rhs - (
        matvec(a, Interval(nodes)) + b[:, :, 0] * approx[0, 0]
        - np.roll(nodes, -1, axis=0)
    )
    contraction, errors, _ = inverse_errors(preconditioner, a, b, residual)
    if contraction >= 1:
        raise ArithmeticError("could not validate the branch Jacobian")
    maximum_error = (Interval(np.max(errors.magnitude())) / (1-Interval(contraction))).hi
    current_curvature = Interval(approx[0, 0]) + Interval(-maximum_error, maximum_error)
    print("branch Jacobian contraction", contraction, "J curvature", current_curvature.lo,
          current_curvature.hi, flush=True)
    if current_curvature.lo <= 0:
        raise ArithmeticError("the test did not establish positive current curvature")


def prove_least_period(box, ranges, velocities):
    section_voltage = box.lo[0, 0]
    section_possible = (ranges.lo[:, 0] <= section_voltage) & (ranges.hi[:, 0] >= section_voltage)
    up_possible = section_possible & (velocities.lo[:, 0] > 0)
    down_possible = section_possible & (velocities.hi[:, 0] < 0)
    print("possible crossings (up, down)", np.flatnonzero(up_possible).tolist(),
          np.flatnonzero(down_possible).tolist(), flush=True)
    if not up_possible[0] or not up_possible[-1] or np.any(section_possible & ~(up_possible | down_possible)):
        raise ArithmeticError("unclassified or nontransverse section crossing")
    if np.count_nonzero(up_possible & ~np.roll(up_possible, 1)) != 1:
        raise ArithmeticError("could not separate the single upward-crossing arc")


def monodromy_enclosure(step_matrices):
    """Validate the entire forward linear solve without interval wrapping."""
    center = step_matrices.center()
    points = [np.eye(4)]
    for step in center:
        points.append(step @ points[-1])
    points = np.array(points)
    residual = matmul(step_matrices, Interval(points[:-1])) - points[1:]
    weights = np.zeros((len(center), 4, 4))
    worst_contraction = worst_residual = 0.0
    for i, step in enumerate(center):
        weights[:i] = step @ weights[:i]
        weights[i] = np.eye(4)
        action = sum_interval(matmul(Interval(weights[:i+1]), residual[:i+1]), axis=0)
        worst_residual = max(worst_residual, np.max(action.magnitude()))
        product_error = Interval(weights[:i]) - matmul(
            Interval(weights[1:i+1]), step_matrices[1:i+1]
        )
        row_error = sum_upper(sum_upper(product_error.magnitude(), axis=2), axis=0)
        worst_contraction = max(worst_contraction, np.max(row_error))
    if worst_contraction >= 1:
        raise ArithmeticError("could not enclose the periodic variational solve")
    error = (Interval(worst_residual) / (1-Interval(worst_contraction))).hi
    print("variational preconditioner contraction", worst_contraction,
          "uniform error", error, flush=True)
    final_error = Interval(-error, error) * Interval(row_error[:, None])
    return Interval(points[-1]) + action + final_error


def determinant_batch(matrices, rows, columns):
    """Interval Leibniz determinant of the same minor on every time segment."""
    size = len(rows)
    result = Interval(0)
    for permutation in permutations(range(size)):
        inversions = sum(permutation[i] > permutation[j] for i in range(size) for j in range(i+1, size))
        term = Interval((-1)**inversions)
        for i, row in enumerate(rows):
            term = term * matrices[:, row, columns[permutation[i]]]
        result = result + term
    return result


def liouville_product(tube, durations, period):
    voltage, m, n, h = 100*tube[:, 0], tube[:, 1], tube[:, 2], tube[:, 3]
    am = exprel_coefficients((25-voltage)/10, 0)[0].reciprocal()
    an = q(1, 10)*exprel_coefficients((10-voltage)/10, 0)[0].reciprocal()
    bm, bn = 4*exp(-voltage/18), exp(-voltage/80)/8
    ah, bh = q(7, 100)*exp(-voltage/20), (1+exp((30-voltage)/10)).reciprocal()
    conductance = 120*m*m*m*h + 36*n*n*n*n + q(3, 10)
    divergence = -(conductance + am + an + ah + bm + bn + bh)
    integral = sum_interval(divergence*Interval(durations)*period/20, axis=0)
    return exp(integral)


def exact_bounds(x):
    if not x.finite():
        raise ArithmeticError("nonfinite output enclosure")
    return Fraction.from_float(float(x.lo)), Fraction.from_float(float(x.hi))


def verify_other_multipliers(derivative, initial_velocity, tube, durations, period):
    monodromy = monodromy_enclosure(derivative[:, :4, :4])
    print("monodromy width", np.max(monodromy.hi-monodromy.lo), flush=True)
    slope = initial_velocity[1:4] / initial_velocity[0]
    section = monodromy[1:4, 1:4] - slope[:, None] * monodromy[0:1, 1:4]
    trace = sum(section[j, j] for j in range(3))
    second = sum(section[i, i] * section[j, j] - section[i, j] * section[j, i]
                 for i in range(3) for j in range(i+1, 3))
    linear = trace - 1
    constant = second - linear
    if not (linear.finite() and constant.finite()):
        raise ArithmeticError("nonfinite multiplier bounds")
    total = up(linear.magnitude() + constant.magnitude())
    print("other multiplier quadratic: |linear| + |constant| <=", total, flush=True)
    if total >= 1:
        raise ArithmeticError("could not exclude other multipliers outside the unit disk")

    matrices = derivative[:, :4, :4]
    indices = range(4)
    segment_dets = determinant_batch(matrices, indices, indices)
    if not np.all(segment_dets.lo > 0):
        raise ArithmeticError("positive short-step determinants required")
    product = Interval(1)
    for i in range(len(durations)):
        product = product * segment_dets[i]
    d_low, d_high = exact_bounds(product)
    liouville = exact_bounds(liouville_product(tube, durations, period))
    if not (0 < d_low <= d_high and max(d_low, liouville[0]) <= min(d_high, liouville[1])):
        raise ArithmeticError("the two monodromy determinant bounds disagree")

    triples = list(combinations(indices, 3))
    minor_low, minor_high = np.empty_like(matrices.lo), np.empty_like(matrices.hi)
    for i, rows in enumerate(triples):
        for j, cols in enumerate(triples):
            minor = determinant_batch(matrices, rows, cols)
            minor_low[:, i, j], minor_high[:, i, j] = minor.lo, minor.hi
    third_power = monodromy_enclosure(Interval(minor_low, minor_high))
    # The full four-dimensional flow has multipliers 1,1,mu,nu at the fold.
    # The trace on its third exterior power is mu+nu+2*mu*nu.
    trace3 = sum(third_power[i, i] for i in indices)
    flow_sum = sum(monodromy[i, i] for i in indices) - 2
    candidates = [exact_bounds(x) for x in (flow_sum, linear, trace3-2*product)]
    s_low = max(bounds[0] for bounds in candidates)
    s_high = min(bounds[1] for bounds in candidates)
    if not (0 < s_low <= s_high and s_low**2 > 4*d_high):
        raise ArithmeticError("two distinct positive real transverse roots required")
    big_low, big_high = s_low - 2*d_high/s_low, s_high - d_low/s_high
    small_low, small_high = d_low/big_high, d_high/big_low
    if not (0 < small_low <= small_high < big_low <= big_high < 1):
        raise ArithmeticError("transverse eigenvalue separation failed")
    return {"multiplier_product": (d_low, d_high), "liouville_product": liouville,
            "multiplier_sum": (s_low, s_high), "larger_multiplier": (big_low, big_high),
            "smaller_multiplier": (small_low, small_high)}


def outward_decimals(bounds, places=14):
    low, high = bounds
    if not 0 < low <= high:
        raise ArithmeticError("invalid positive parameter interval")
    scale = 10**places
    left, right = math.floor(low*scale), math.ceil(high*scale)
    return [f"{n//scale}.{n%scale:0{places}d}" for n in (left, right)]


def outward_scientific(bounds, digits=7):
    result = []
    with localcontext() as ctx:
        ctx.prec = digits
        for x, rounding in zip(bounds, (ROUND_FLOOR, ROUND_CEILING)):
            ctx.rounding = rounding
            result.append(str(Decimal(x.numerator)/Decimal(x.denominator)))
    return result

def waveform_decimals(bounds, places=8):
    scale = 10**places
    a, b = [Fraction.from_float(float(x)) for x in (bounds.lo, bounds.hi)]
    assert a <= b
    endpoints = [(a*scale).__floor__(), (b*scale).__ceil__()]
    return [f"{'-' if v < 0 else ''}{abs(v)//scale}.{abs(v)%scale:0{places}d}" for v in endpoints]


def measure(api, box, rough, velocities, steps, degree):
    import numpy as np

    interval, series, horner = api['Interval'], api['series'], api['horner']
    # Computation uses u/100. A threshold of one half is exactly 50 mV.
    threshold = 0.5
    node_min_hi = float(np.min(box.hi[:, 0]))
    node_max_lo = float(np.max(box.lo[:, 0]))
    peak = rough.hi[:, 0] >= node_max_lo
    trough = rough.lo[:, 0] <= node_min_hi
    crossing = (rough.lo[:, 0] <= threshold) & (rough.hi[:, 0] >= threshold)
    candidates = np.flatnonzero(peak | trough | crossing)
    thin, _ = series(box[candidates], degree)
    wide = interval(np.column_stack((rough.lo[candidates], box.lo[candidates, 8:])),
                    np.column_stack((rough.hi[candidates], box.hi[candidates, 8:])))
    coarse, _ = series(wide, degree+1)
    # Normalized step durations are dyadic and sum to 20 exactly.
    times = [Fraction(0)]
    for h in steps:
        times.append(times[-1] + Fraction.from_float(float(h)))
    assert times[-1] == 20
    events = {}
    peak_upper, trough_lower = [], []
    max_witness, min_witness = node_max_lo, node_min_hi
    for row, i in enumerate(candidates):
        vals = [term[row, 0] for term in thin] + [coarse[-1][row, 0]]
        derivs = [j*vals[j] for j in range(1, len(vals))]
        step = float(steps[i])
        # The derivative's Taylor remainder on this slab is (degree+1)*a_(degree+1)(Y)*t^degree.
        if peak[i] or trough[i]:
            search = [(0., step, 0)]
            while search:
                a, b, depth = search.pop()
                t = interval(a, b)
                slope = horner(derivs, t)
                if slope.lo > 0 or slope.hi < 0:
                    continue
                mid = (a+b)/2
                if depth < 12:
                    search.extend([(a, mid, depth+1), (mid, b, depth+1)])
                    continue
                value = horner(vals, t)
                witness = horner(vals, interval(mid))
                if peak[i]:
                    peak_upper.append(float(value.hi))
                    max_witness = max(max_witness, float(witness.lo))
                if trough[i]:
                    trough_lower.append(float(value.lo))
                    min_witness = min(min_witness, float(witness.hi))
        if crossing[i]:
            # Require strict monotonicity over each original candidate slab.
            slope = velocities[i, 0]
            sign = 1 if slope.lo > 0 else -1 if slope.hi < 0 else 0
            if sign == 0:
                raise ArithmeticError('unresolved threshold-crossing direction')
            def side(value):
                if value.hi < threshold:
                    return -1
                if value.lo > threshold:
                    return 1
                raise ArithmeticError('node value straddles threshold')
            start_side, end_side = side(box[i, 0]), side(box[(i+1)%len(steps), 0])
            if start_side == end_side:
                continue
            assert end_side == sign and sign not in events
            a, b = 0., step
            for _ in range(46):
                mid = (a+b)/2
                v = horner(vals, interval(mid))
                if v.lo <= threshold <= v.hi:
                    # Interval Newton by the mean value theorem, using the original slab's signed slope.
                    enclosure = interval(mid) + (interval(threshold)-v)/slope
                    a,b = max(a, float(enclosure.lo)), min(b, float(enclosure.hi))
                    assert a <= b
                    break
                if (v.hi < threshold) == (sign > 0):
                    a = mid
                else:
                    b = mid
            origin = float(times[i])
            assert Fraction.from_float(origin) == times[i]
            events[sign] = interval(origin) + interval(a,b)
    assert set(events) == {-1,1} and peak_upper and trough_lower
    peak_value = interval(max_witness, max(peak_upper))*100
    trough_value = interval(min(trough_lower), min_witness)*100
    assert peak_value.finite() and trough_value.finite()
    duration = events[-1] - events[1]
    if duration.hi < 0:
        duration = duration+20
    assert 0 < duration.lo <= duration.hi < 20
    return {'peak_mV':waveform_decimals(peak_value), 'trough_mV':waveform_decimals(trough_value),
            'amplitude_mV':waveform_decimals(peak_value-trough_value),
            'duration_above_50_mV_ms':waveform_decimals(duration*box[0,9]/20),
            'fraction_above_50_mV':waveform_decimals(duration/20),
            'upcrossings':1, 'downcrossings':1, 'validated_slabs':len(steps)}


# Untrusted centers, encoded as integer multiples of 2^-52.
SEED = """
900719925474099 1156170640783593 2012521940233590 1579988675927728 0 37698690382539 52786068202769 -100950084952024
905156552971004 1160306392290426 2013295193271154 1578624185726174 -221282024697 37599256315994 52772289464514 -100902409223794
909656251472734 1164494975038090 2014074980038975 1577247809857513 -444661626958 37499421811382 52758378658521 -100853995952349
914220230217968 1168737320231053 2014861408249418 1575859341784543 -670177846982 37399183726065 52744334841288 -100804832830067
918849726444874 1173034378904846 2015654587928802 1574458570494855 -897870737040 37298538796368 52730157042343 -100754907264009
923546006113494 1177387122394714 2016454631476925 1573045280398948 -1127781391445 37197483632203 52715844263283 -100704206370319
928310364646740 1181796542815049 2017261653728280 1571619251226796 -1359951977479 37096014711462 52701395476772 -100652716968679
933144127690380 1186263653549744 2018075772015010 1570180257922951 -1594425767265 36994128374173 52686809625509 -100600425576837
938048651892334 1190789489753626 2018897106231647 1568728070540259 -1831247170652 36891820816410 52672085621165 -100547318405244
943025325701656 1195375108865072 2019725778901700 1567262454132282 -2070461769108 36789088083941 52657222343270 -100493381351797
948075570187508 1200021591129955 2020561915246118 1565783168644557 -2312116350670 36685926065611 52642218638074 -100438599996746
953200839878446 1204730040137011 2021405643253699 1564289968804795 -2556258945979 36582330486457 52627073317363 -100382959597776
958402623622345 1209501583364723 2022257093753493 1562782604012190 -2802938865419 36478296900524 52611785157234 -100326445085298
963682445467216 1214337372739799 2023116400489244 1561260818225981 -3052206737401 36373820683396 52596352896830 -100269041057996
969041865563202 1219238585207308 2023983700195939 1559724349853472 -3304114547820 36268897024413 52580775237031 -100210731778651
974482481086000 1224206423312501 2024859132678504 1558172931637695 -3558715680713 36163520918582 52565050839101 -100151501170310
980005927181907 1229242115794346 2025742840892714 1556606290544972 -3816064960149 36057687158152 52549178323290 -100091332812810
985613877934694 1234346918190754 2026634971028363 1555024147652609 -4076218693387 35951390323854 52533156267388 -100030209939753
991308047354455 1239522113455468 2027535672594766 1553426218037032 -4339234715324 35844624775807 52516983205232 -99968115435946
997090190388549 1244769012586552 2028445098508626 1551812210662661 -4605172434269 35737384644046 52500657625163 -99905031835385
1002962103954708 1250088955266358 2029363405184345 1550181828271892 -4874092879080 35629663818706 52484177968431 -99840941319854
1008925627996329 1255483310512858 2030290752626829 1548534767276554 -5146058747671 35521455939813 52467542627552 -99775825718194
1014982646559945 1260953477342134 2031227304526833 1546870717651290 -5421134456946 35412754386699 52450749944608 -99709666506321
1021135088894760 1266500885441823 2032173228358922 1545189362829307 -5699386194170 35303552267019 52433798209494 -99642444808085
1027384930574120 1272126995855227 2033128695482092 1543490379601025 -5980881969807 35193842405369 52416685658110 -99574141397049
1033734194638693 1277833301675759 2034093881243102 1541773438016178 -6265691671852 35083617331488 52399410470497 -99504736699283
1040184952761037 1283621328751343 2035068965082594 1540038201289986 -6553887121689 34972869268046 52381970768908 -99434210797278
1046739326431202 1289492636398303 2036054130644026 1538284325714068 -6845542131480 34861590118011 52364364615833 -99362543435091
1053399488162836 1295448818124219 2037049565885491 1536511460572822 -7140732563120 34749771451576 52346590011952 -99289714024840
1060167662719244 1301491502359148 2038055463194466 1534719248066070 -7439536388771 34637404492667 52328644894031 -99215701654659
1067046128358657 1307622353194511 2039072019505540 1532907323238833 -7742033752988 34524480105003 52310527132759 -99140485098278
1074037218097896 1313843071128884 2040099436421164 1531075313919171 -8048307036450 34410988777727 52292234530515 -99064042826340
1081143320993447 1320155393819785 2041137920335469 1529222840665098 -8358440921303 34296920610596 52273764819081 -98986353019630
1088366883438820 1326561096840493 2042187682561196 1527349516721670 -8672522458119 34182265298737 52255115657281 -98907393584366
1095710410476895 1333061994440769 2043248939459766 1525454947989439 -8990641134467 34067012116978 52236284628561 -98827142169735
1103176467125790 1339659940310262 2044321912574522 1523538733005525 -9312888945091 33951149903754 52217269238502 -98745576187842
1110767679716560 1346356828343199 2045406828767184 1521600462938712 -9639360463686 33834667044606 52198066912270 -98662672836281
1118486737240860 1353154593402868 2046503920357513 1519639721600010 -9970152916233 33717551455275 52178674991995 -98578409123521
1126336392706440 1360055212084168 2047613425266220 1517656085470290 -10305366255891 33599790564430 52159090734093 -98492761897316
1134319464498096 1367060703472387 2048735587161121 1515649123746670 -10645103239382 33481371296027 52139311306514 -98405707876379
1142438837741438 1374173129896148 2049870655606528 1513618398409474 -10989469504846 33362280051342 52119333785932 -98317223685533
1150697465666529 1381394597672266 2051018886215882 1511563464311685 -11338573651084 33242502690701 52099155154874 -98227285894589
1159098370968112 1388727257840023 2052180540807595 1509483869292953 -11692527318134 33122024514951 52078772298778 -98135871061209
1167644647158835 1396173306882176 2053355887564081 1507379154320342 -12051445269086 33000830246709 52058182002996 -98042955777991
1176339459911460 1403734987429695 2054545201193923 1505248853658133 -12415445473040 32878904011435 52037380949743 -97948516724071
1185186048385664 1411414588946998 2055748763097131 1503092495069111 -12784649189092 32756229318408 52016365714980 -97852530721475
1194187726534603 1419214448394161 2056966861533411 1500909600049950 -13159181051195 32632789041634 51995132765252 -97754974796520
1203347884385916 1427136950862210 2058199791793362 1498699684103368 -13539169153761 32508565400801 51973678454468 -97655826246534
1212669989291363 1435184530177339 2059447856372498 1496462257049936 -13924745137807 32383539942336 51951999020645 -97555062712152
1222157587138717 1443359669469475 2060711365147969 1494196823382473 -14316044277435 32257693520672 51930090582597 -97452662255472
1231814303518971 1451664901700258 2061990635557831 1491902882666162 -14713205566422 32131006279828 51907949136597 -97348603444320
1241643844841259 1460102810145076 2063285992782711 1489579929987557 -15116371804650 32003457635426 51885570553007 -97242865442885
1251649999387232 1468676028823369 2064597769929658 1487227456455821 -15525689684061 31875026257273 51862950572870 -97135428108938
1261836638295894 1477387242870922 2065926308217966 1484844949759589 -15941309873811 31745690052662 51840084804503 -97026272097858
1272207716469120 1486239188847404 2067271957166720 1482431894782939 -16363387104234 31615426150543 51816968720064 -96915378973647
1282767273387254 1495234654971846 2068635074783782 1479987774284002 -16792080249176 31484210886763 51793597652127 -96802731327071
1293519433823290 1504376481278214 2070016027755901 1477512069639784 -17227552406239 31352019790562 51769966790260 -96688312901057
1304468408443160 1513667559682640 2071415191639589 1475004261660763 -17669970974364 31218827572546 51746071177622 -96572108723371
1315618494278702 1523110833953220 2072832951052370 1472463831478796 -18119507728182 31084608114375 51721905707599 -96454105246611
1326974075058706 1532709299572667 2074269699863971 1469890261511821 -18576338888441 30949334460432 51697465120472 -96334290495423
1338539621382368 1542466003483388 2075725841386957 1467283036508676 -19040645187772 30812978811759 51672744000155 -96212654220804
1350319690718197 1552384043703825 2077201788566290 1464641644677259 -19512611930960 30675512522555 51647736771000 -96089188061255
1362318927210143 1562466568804159 2078697964167217 1461965578898960 -19992429048802 30536906099594 51622437694699 -95963885710446
1374542061271332 1572716777228649 2080214800960835 1459254338032077 -20480291144534 30397129204904 51596840867291 -95836743090948
1386993908944310 1583137916451080 2081752741906641 1456507428306505 -20976397531695 30256150662109 51570940216306 -95707758533461
1399679371005174 1593733281948914 2083312240331289 1453724364811614 -21480952262182 30113938466850 51544729498062 -95576932960820
1412603431787317 1604506215980873 2084893760102705 1450904673078668 -21994164143127 29970459801734 51518202295132 -95444270075920
1425771157698800 1615460106151734 2086497775798661 1448047890758537 -22516246741062 29825681056287 51491352014024 -95309776552548
1439187695405535 1626598383747228 2088124772868806 1445153569394766 -23047418371730 29679567852423 51464171883087 -95173462227911
1452858269650586 1637924521820943 2089775247789080 1442221276291217 -23587902073684 29532085075972 51436654950680 -95035340295490
1466788180677877 1649442033014191 2091449708207349 1439250596472617 -24137925563679 29383196914831 51408794083641 -94895427496648
1480982801226516 1661154467088805 2093148673079021 1436241134735272 -24697721171641 29232866904339 51380581966077 -94753744309218
1495447573059809 1673065408151894 2094872672791268 1433192517784105 -25267525752824 29081057980516 51352011098527 -94610315131100
1510188002990723 1685178471550595 2096622249274430 1430104396450876 -25847580574501 28927732541799 51323073797535 -94465168456692
1525209658363299 1697497300413940 2098397956099032 1426976447987101 -26438131174352 28772852519975 51293762195671 -94318337043781
1540518161947060 1710025561818063 2100200358556751 1423808378423687 -27039427187423 28616379460997 51264068242049 -94169858068313
1556119186199034 1722766942550084 2102030033723560 1420599924987746 -27651722138289 28458274616405 51233983703396 -94019773264318
1572018446845495 1735725144445259 2103887570503146 1417350858565355 -28275273194781 28298499046078 51203500165716 -93868129046060
1588221695732987 1748903879271232 2105773569648590 1414060986197331 -28910340879343 28137013733048 51172609036611 -93714976609384
1604734712895658 1762306863132660 2107688643760167 1410730153593278 -29557188733797 27973779711112 51141301548316 -93560372009117
1621563297783380 1775937810368954 2109633417256986 1407358247647347 -30216082932998 27808758205959 51109568761513 -93404376209314
1638713259592667 1789800426917586 2111608526320094 1403945198937358 -30887291842549 27641910790505 51077401569981 -93247055103142
1656190406639955 1803898403115218 2113614618804486 1400490984187121 -31571085515458 27473199555119 51044790706163 -93088479499217
1674000534714555 1818235405908997 2115652354117380 1396995628670112 -32267735122306 27302587293345 51011726747721 -92928725071336
1692149414346434 1832815070450609 2117722403059963 1393459208531053 -32977512309238 27130037703689 50978200125140 -92767872268713
1710642776922101 1847640991046291 2119825447629670 1389881853000516 -33700688477802 26955515607952 50944201130492 -92606006184068
1729486299580277 1862716711436844 2121962180779967 1386263746476439 -34437533980445 26778987186492 50909719927406 -92443216377290
1748685588817772 1878045714382948 2124133306134462 1382605130445500 -35188317225280 26600420230698 50874746562357 -92279596652758
1768246162735256 1893631410532704 2126339537652040 1378906305216618 -35953303683586 26419784412786 50839270977353 -92115244788975
1788173431852343 1909477126550376 2128581599239664 1375167631438587 -36732754793425 26237051572906 50803283024109 -91950262219693
1808472678421918 1925586092487910 2130860224309304 1371389531373976 -37526926752773 26052196023326 50766772479806 -91784753666443
1829149034174807 1941961428383846 2133176155275458 1367572489901996 -38336069195620 25865194869265 50729729064518 -91618826723070
1850207456428112 1958606130077942 2135530142989590 1363717055224152 -39160423744726 25676028345693 50692142460413 -91452591393739
1871652702493741 1975523054234117 2137922946107798 1359823839248088 -40000222435029 25484680169147 50654002332821 -91286159586687
1893489302328154 1992714902569269 2140355330387987 1355893517627216 -40855686002179 25291137903319 50615298353238 -91119644566929
1915721529370212 2010184205291221 2142828067912798 1351926829436430 -41727022031301 25095393336826 50576020224393 -90953160372024
1938353369521505 2027933303755460 2145341936234596 1347924576467494 -42614422961953 24897442871243 50536157707426 -90786821195891
1961388488232784 2045964332357509 2147897717438866 1343887622131486 -43518063946220 24697287917073 50495700651272 -90620740746553
1984830195671322 2064279199685818 2150496197122435 1339816889959986 -44438100558185 24494935294946 50454639024325 -90455031584487
2008681409957452 2082879568968802 2153138163283122 1335713361701417 -45374666354513 24290397638925 50412962948427 -90289804448976
2032944618474228 2101766837859324 2155824405117541 1331578075014076 -46327870287598 24083693798337 50370662735244 -90125167580466
2057621837272498 2120942117610318 2158555711724065 1327412120762719 -47297793974802 23874849234162 50327728925051 -89961226047412
2082714568614592 2140406211706404 2161332870708204 1323216639931152 -48284488829588 23663896405528 50284152327953 -89798081086391
2108223756723722 2160159594028294 2164156666688026 1318992820168862 -49287973062929 23450875141490 50239924067527 -89635829464410
2134149741832922 2180202386639298 2167027879697629 1314741891995263 -50308228566270 23235832992843 50195035626861 -89474562872256
2160492212657212 2200534337296349 2169947283487202 1310465124690471 -51345197690435 23018825558380 50149478896938 -89314367357497
2187250157445444 2221154796801527 2172915643718699 1306163821906538 -52398779938287 22799916779676 50103246227282 -89155322805270
2214421813804186 2242062696323861 2175933716056835 1301839317037622 -53468828592566 22579179198258 50056330478749 -88997502474320
2242004617524640 2263256524835170 2179002244155797 1297492968391549 -54555147304189 22356694168804 50008725078309 -88840972594943
2269995150684950 2284734306817562 2182121957542856 1293126154208531 -55657486670246 22132552021996 49960424075640 -88685792034454
2298389089343978 2306493580413806 2185293569400934 1288740267575286 -56775540835049 21906852170585 49911422201295 -88532012034653
2327181151188208 2328531376204764 2188517774253141 1284336711284518 -57908944151698 21679703152462 49861714926164 -88379676024521
2356365043540530 2350844196810316 2191795245553335 1279916892690440 -59057267945720 21451222604706 49811298521933 -88228819510018
2385933412187380 2373427997521218 2195126633187853 1275482218610904 -60220017426269 21221537163045 49760170122143 -88079470041507
2415877791528510 2396278168178962 2198512560894772 1271034090325614 -61396628794119 20990782281672 49708327783460 -87931647257937
2446188556600426 2419389516528568 2201953623608272 1266573898717946 -62586466599031 20759101969083 49655770546674 -87785363005585
2476854877569349 2442756253274989 2205450384737033 1262103019605100 -63788821402021 20526648436413 49602498496921 -87640621527898
2507864677331228 2466371979077143 2209003373386888 1257622809297749 -65002907800356 20293581655744 49548512822566 -87497419721833
2539204592893513 2490229673714220 2212613081539388 1253134600426138 -66227862874754 20060068826979 49493815872138 -87355747455043
2570859941244890 2514321687656479 2216279961199312 1248639698064829 -67462745119008 19826283753064 49438411208662 -87215587937441
2602814690443410 2538639736267098 2220004421525542 1244139376183054 -68706533912084 19592406124730 49382303660704 -87076918139958
2635051436668968 2563174896852416 2223786825961137 1239634874442222 -69958129591421 19358620717266 49325499369403 -86939709252831
2667551387991599 2587917608765102 2227627489379706 1235127395356416 -71216354183692 19125116503346 49268005830728 -86803927175468
2700294355600888 2612857676748106 2231526675266503 1230618101826105 -72479952845467 18892085687337 49209831932197 -86669533029785
2733258753222889 2637984277686872 2235484592953773 1226108115049712 -73747596061071 18659722668044 49150987983270 -86536483689026
2766421605417924 2663285970912988 2239501394930949 1221598512812361 -75017882638339 18428222938184 49091485738614 -86404732314271
2799758565404682 2688750712174664 2243577174251162 1217090328146098 -76289343534965 18197781930252 49031338413479 -86274228891244
2833243942992293 2714365871358010 2247711962056233 1212584548351310 -77560446538697 17968593819625 48970560690408 -86144920760537
2866850743122328 2740118254008618 2251905725242807 1208082114364946 -78829601813880 17740850296824 48909168716566 -86016753134985
2900550715426648 2765994126665674 2256158364292540 1203583920457598 -80095168314806 17514739321709 48847180091001 -85889669598632
2934314415095429 2791979245981188 2260469711289241 1199090814238494 -81355461053230 17290443873105 48784613841220 -85763612582465
2968111275223008 2818058891555528 2264839528145576 1194603596945073 -82608759193378 17068140707780 48721490388535 -85638523812914
3001909690659049 2844217902377900 2269267505061341 1190123023992027 -83853314933097 16847999142961 48657831501742 -85514344729870
3035677113240450 2870440716717286 2273753259234414 1185649805753438 -85087363114748 16630179876549 48593660238762 -85391016871795
3069380158117863 2896711415266554 2278296333844217 1181184608551024 -86309131494308 16414833858943 48529000876044 -85268482226237
3102984720722340 2923013767300460 2282896197325986 1176728055821294 -87516851582313 16202101229935 48463878825618 -85146683544779
3136456103745566 2949331279568150 2287552242952220 1172280729434774 -88708769956106 15992110333384 48398320539857 -85025564622116
3169759153334961 2975647247603004 2292263788735489 1167843171141148 -89883159929702 15784976821498 48332353404156 -84905070539521
3202858403536364 3001944809098215 2297030077664220 1163415884115240 -91038333455860 15580802859436 48266005617881 -84785147873519
3235718227855978 3028206998965878 2301850278280364 1158999334580128 -92172653125022 15379676439665 48199306064143 -84665744870998
3268302996663804 3054416805671412 2306723485604740 1154593953485261 -93284544117960 15181670814094 48132284169076 -84546811592368
3300577239026822 3080557228414183 2311648722412666 1150200138219214 -94372505963600 14986844050491 48064969751508 -84428300024676
3332505807445432 3106611334709946 2316624940859106 1145818254338602 -95435123950784 14795238718046 47997392864050 -84310164166794
3364054043874646 3132562317921390 2321651024449014 1141448637296599 -96471080042901 14606881705306 47929583626784 -84192360088966
3395187945345009 3158393554279944 2326725790345086 1137091594156482 -97479163147479 14421784171969 47861572054905 -84074845969074
3425874327459857 3184088658945262 2331847992001552 1132747405277550 -98458278598949 14239941634356 47793387881745 -83957582108036
3456080984036840 3209631540658356 2337016322109191 1128416325962651 -99407456721963 14061334182660 47725060378774 -83840530926723
3485776841183672 3235006454560124 2342229415833451 1124098588058352 -100325860354556 13885926826491 47656618174225 -83723656946742
3514932104151100 3260198052768730 2347485854324384 1119794401500465 -101212791224994 13713669963629 47588089072056 -83606926757330
3543518395389270 3285191432336510 2352784168474273 1115503955799219 -102067695093000 13544499965486 47519499873021 -83490308970501
3571508882345760 3309972180239370 2358122842896204 1111227421459807 -102890165584795 13378339871405 47450876199606 -83373774166450
3598878393682094 3334526415088290 2363500320094657 1106964951335303 -103679946671666 13215100182733 47382242326584 -83257294831072
3625603522747708 3358840825292986 2368915004797314 1102716681910121 -104436933763042 13054679746549 47313621018881 -83140845287275
3651662717332407 3382902703451064 2374365268415898 1098482734513180 -105161173406821 12896966718035 47245033378394 -83024401621636
3677036354916294 3406699976781554 2379849453602864 1094263216460804 -105852861611506 12741839589777 47176498701263 -82907941607767
3701706802845390 3430221233468414 2385365878870270 1090058222130126 -106512340825888 12589168275727 47108034347009 -82791444627582
3725658463076995 3453455744826838 2390912843237089 1085867833964395 -107140095632321 12438815237265 47039655620771 -82674891591537
3748877801356523 3476393483252052 2396488630871592 1081692123412044 -107736747228320 12290636638588 46971375669730 -82558264858742
3771353360902178 3499025135955874 2402091515696326 1077531151801814 -108303046788160 12144483518760 46903205394606 -82441548157704
3793075760881108 3521342114540124 2407719765924374 1073384971156511 -108839867810791 12000202967912 46835153376928 -82324726508368
3814037680156207 3543336560497094 2413371648497240 1069253624948198 -109348197572597 11857639295543 46767225822576 -82207786145942
3834233826962992 3565001346765282 2419045433396650 1065137148797757 -109829127813073 11716635179365 46699426521882 -82090714446969
3853660895337676 3586330075503036 2424739397804752 1061035571121878 -110283844788240 11577032783898 46631756826371 -81973499857944
3872317509258244 3607317072273014 2430451830089751 1056948913730528 -110713618830605 11438674838807 46564215642034 -81856131826731
3890204155578106 3627957376856530 2436181033596590 1052877192377956 -111119793555678 11301405667946 46496799438817 -81738600736956
3907323106925578 3648246730938390 2441925330225160 1048820417270257 -111503774853682 11165072161092 46429502275836 -81620897845482
3923678335811508 3668181562919978 2447683063781354 1044778593532431 -111867019801215 11029524681434 46362315841676 -81503015223032
3939275421231951 3687758970130892 2453452603089221 1040751721637757 -112211025621612 10894617903049 46295229508945 -81384945697963
3954121449073627 3706976698717716 2459232344855339 1036739797802241 -112537318814745 10760211573721 46228230402177 -81266682803185
3968224907628170 3725833121492547 2465020716279383 1032742814346706 -112847444567414 10626171199636 46161303478019 -81148220726155
3981595579498664 3744327214024082 2470816177407556 1028760760029008 -113142956544595 10492368649626 46094431616571 -81029554261884
3994244431140611 3762458529250602 2476617223228164 1024793620348696 -113425407149906 10358682677691 46027595722687 -80910678768860
4006183501221686 3780227170887614 2482422385511000 1020841377826303 -113696338331196 10224999363623 45960774835975 -80791590127768
4017425788912806 3797633765893368 2488230234394451 1016904012259311 -113957272994273 10091212472468 45893946248224 -80672284702906
4027985143139910 3814679436243620 2494039379726222 1012981500956701 -114209707074958 9957223734495 45827085626980 -80552759306156
4037876153733808 3831365770253060 2499848472165364 1009073818953854 -114455102306980 9822943048098 45760167143982 -80433011163391
4047114045317294 3847694793665338 2505656204054853 1005180939209452 -114694879711071 9688288608774 45693163607238 -80313037883178
4055714574666594 3863668940716906 2511461310075244 1001302832785887 -114930413819074 9553186967934 45626046595502 -80192837427657
4063693932180668 3879291025362316 2517262567691052 997439469014601 -115163027636231 9417573025766 45558786594030 -80072408085461
4071068647988674 3894564212830588 2523058797402314 993590815647616 -115393988335003 9281389962798 45491353130517 -79951748446544
4077855503125066 3909491991664108 2528848862814468 989756838996475 -115624503665150 9144589115100 45423714910201 -79830857378813
4084071446104716 3924078146373334 2534631670540076 985937504059646 -115855719057106 9007129798257 45355839949205 -79709734006425
4089733515138559 3938326730822970 2540406169946173 982132774639418 -116088715389250 8868979085402 45287695705276 -79588377689653
4094858766144458 3952242042448046 2546171352761096 978342613449178 -116324507384252 8730111544592 45219249205154 -79466788006209
4099464206629108 3965828597381980 2551926252554544 974566982211918 -116564042595403 8590508940822 45150467167906 -79344964733908
4103566735445458 3979091106563165 2557669944104377 970805841750719 -116808200940570 8450159907846 45081316123652 -79222907834611
4107183088366414 3992034452872116 2563401542663351 967059152071922 -117057794739143 8309059594843 45011762527187 -79100617439309
4110329789359967 4004663669337766 2569120203138478 963326872441611 -117313569205970 8167209292756 44941772866089 -78978093834314
4113023107402930 4016983918439150 2574825119195206 959608961455981 -117576203355696 8024616044889 44871313763014 -78855337448432
4115279018630286 4029000472517545 2580515522297988 955905377106134 -117846311271091 7881292246110 44800352071901 -78732348841076
4117113173584274 4040718695304076 2586190680698142 952216076837754 -118124443689762 7737255234664 44728854967948 -78609128691231
4118540869301334 4052144024558870 2591849898379239 948541017606130 -118411089864934 7592526880348 44656790031234 -78485677787218
4119577025955548 4063281955810026 2597492513969482 944880155926895 -118706679657809 7447133172431 44584125323956 -78361997017190
4120236167763548 4074138027173883 2603117899629876 941233447922857 -119011585821106 7301103810411 44510829461290 -78238087360301
4120532407847554 4084717805232253 2608725459926180 937600849367251 -119326126435852 7154471800376 44436871675957 -78113949878512
4120479436749674 4095026871937498 2614314630691966 933982315723700 -119650567466069 7007273059385 44362221876575 -77989585708966
4120090514291128 4105070812512268 2619884877889352 930377802183175 -119985125398786 6859546030023 44286850699971 -77864996056904
4119378464474284 4114855204307576 2625435696473323 926787263698178 -120329969939630 6711331306951 44210729557623 -77740182189073
4118355673132558 4124385606580414 2630966609264844 923210655014400 -120685226737098 6562671276997 44133830676440 -77615145427590
4117034088042964 4133667551150272 2636477165837394 919647930700038 -121050980111450 6413609774067 44056127134107 -77489887144228
4115425221227823 4142706533892731 2641966941420895 916099045172974 -121427275766898 6264191749911 43977592889256 -77364408755088
4113540153185432 4151508007027592 2647435535826488 912563952725975 -121814123468482 6114462961527 43898202806711 -77238711715639
4111389538804022 4160077372158702 2652882572395062 909042607550082 -122211499667520 5964469675788 43817932678082 -77112797516081
4108983614728569 4168419974022842 2658307696971974 905534963756319 -122619350061948 5814258391674 43736759237997 -76986667677021
4106332207965804 4176541094905458 2663710576909932 902040975395861 -123037592080137 5663875580321 43654660176224 -76860323745432
4103444745528788 4184445949681812 2669090900101622 898560596478778 -123466117278809 5513367442929 43571614146002 -76733767290875
4100330264938312 4192139681443101 2674448374043302 895093780991461 -123904793647650 5362779686435 43487600768820 -76606999901962
4096997425414138 4199627357668288 2679782724930191 891640482912836 -124353467814924 5212157316753 43402600635938 -76480023183049
4093454519604416 4206913966903716 2685093696784286 888200656229448 -124811967149986 5061544449234 43316595306920 -76352838751134
4089709485716360 4214004415914052 2690381050614870 884774254949511 -125280101759993 4910984135948 43229567305410 -76225448232948
4085769919925492 4220903527269612 2695644563611804 881361233115996 -125757666379372 4760518209294 43141500112441 -76097853262226
4081643088954108 4227616037336785 2700884028371481 877961544818820 -126244442151688 4610187141379 43052378157473 -75970055477145
4077335942722369 4234146594639816 2706099252155118 874575144206218 -126740198304522 4460029918561 42962186807415 -75842056517915
4072855126987190 4240499758563964 2711290056178943 871201985495344 -127244693718757 4310083930501 42870912353849 -75713858024514
4068206995895206 4246679998371618 2716456274935678 867842022982157 -127757678394392 4160384873057 42778541998635 -75585461634555
4063397624386218 4252691692504638 2721597755546631 864495211050660 -128278894815558 4010966664306 42685063838117 -75456868981274
4058432820392942 4258539128147758 2726714357143600 861161504181513 -128808079217872 3861861372990 42590466846098 -75328081691638
4053318136791394 4264226501029494 2731805950279753 857840856960084 -129344962761666 3713099158653 42494740855753 -75199101384559
4048058883064090 4269757915438470 2736872416368552 854533224083973 -129889272614879 3564708222763 42397876540638 -75069929669201
4042660136645198 4275137384434576 2741913647149778 851238560370035 -130440732949638 3416714770089 42299865394941 -74940568143386
4037126753923140 4280368830235775 2746929544181676 847956820760959 -130999065856682 3269142979644 42200699713110 -74811018392084
4031463380881790 4285456084762702 2751920018358206 844687960331412 -131563992181874 3122014984483 42100372568977 -74681281985987
4025674463366377 4290402890324518 2756884989450406 841431934293791 -132135232289069 2975350859699 41998877794499 -74551360480148
4019764256964679 4295212900430660 2761824385670826 838188698003605 -132712506753616 2829168617957 41896209958211 -74421255412702
4013736836497949 4299889680714321 2766738143260070 834958206964520 -133295536990689 2683484211938 41792364343490 -74290968303643
4007596105119374 4304436709954563 2771626206094390 831740416833072 -133884045822608 2538311543079 41687336926711 -74160500653672
4001345803020802 4308857381184996 2776488525313414 828535283423102 -134477757989156 2393662476043 41581124355379 -74029853943086
3994989515750980 4313155002877932 2781325058967002 825342762709894 -135076400604820 2249546858352 41473723926297 -73899029630740
3988530682150606 4317332800193818 2786135771680325 822162810834069 -135679703566700 2105972544662 41365133563838 -73768029153044
3981972601911354 4321393916286598 2790920634336244 818995384105231 -136287399916716 1962945425177 41255351798370 -73636853923011
3975318442767410 4325341413656458 2795679623774116 815840439005395 -136899226161544 1820469457745 41144377744886 -73505505329354
3968571247329299 4329178275542134 2800412722504184 812697932192202 -137514922553569 1678546703166 41032211081889 -73373984735613
3961733939570732 4332907407345644 2805119918436722 809567820501939 -138134233335957 1537177363324 40918852030547 -73242293479335
3954809330979866 4336531638082956 2809801204625172 806450060952381 -138756906954780 1396359821730 40804301334175 -73110432871273
3947800126387010 4340053721854698 2814456579022496 803344610745462 -139382696240960 1256090686129 40688560238057 -72978404194634
3940708929481068 4343476339331538 2819086044250052 800251427269787 -140011358564614 1116364832817 40571630469632 -72846208704350
3933538248027354 4346802099249396 2823689607378292 797170468103000 -140642655964231 977175452372 40453514219075 -72713847626383
3926290498799414 4350033539910114 2828267279718638 794101691014014 -141276355252940 838514096490 40334214120269 -72581322157050
3918968012237556 4353173130683612 2832819076625914 791045053965111 -141912228103980 700370725668 40213733232202 -72448633462391
3911573036846682 4356223273508019 2837345017310736 788000515113924 -142550051117319 562733757489 40092075020787 -72315782677538
3904107743345810 4359186304384560 2841845124661322 784968032815314 -143189605869239 425590115277 39969243341112 -72182770906134
3896574228581516 4362064494864373 2846319425074166 781947565623132 -143830678946564 288925276918 39845242420132 -72049599219748
3888974519217159 4364860053524707 2850767948293102 778939072291890 -144473061967071 152723323666 39720076839805 -71916268657331
3881310575209496 4367575127432270 2855190727256258 775942511778349 -145116551587505 16966988749 39593751520666 -71782780224679
3873584293083904 4370211803591712 2859587797950473 772957843243011 -145760949500507 -118362294358 39466271705852 -71649134893922
3865797509019044 4372772110377498 2863959199272748 769985026051538 -146406062421653 -253284344155 39337642945559 -71515333603024
3857952001751422 4375258018947648 2868304972898325 767024019776102 -147051702067698 -387820183929 39207871081952 -71381377255302
3850049495309872 4377671444637990 2872625163155031 764074784196659 -147697685127017 -521991995298 39076962234494 -71247266718962
3842091661589574 4380014248335781 2876919816903528 761137279302166 -148343833223181 -655823072555 38944922785726 -71113002826648
3834080122774804 4382288237831709 2881188983423130 758211465291734 -148989972872459 -789337777910 38811759367453 -70978586375006
3826016453619186 4384495169149440 2885432714302893 755297302575732 -149635935436037 -922561497711 38677478847363 -70844018124257
3817902183591790 4386636747852000 2889651063337656 752394751776833 -150281557067615 -1055520599691 38542088316052 -70709298797786
3809738798897053 4388714630324432 2893844086428782 749503773731015 -150926678657009 -1188242391305 38405595074457 -70574429081745
3801527744376016 4390730425032256 2898011841489327 746624329488518 -151571145770314 -1320755079209 38268006621688 -70439409624661
3793270425296078 4392685693755368 2902154388353386 743756380314759 -152214808587131 -1453087729898 38129330643246 -70304241037059
3784968209036012 4394581952797130 2906271788689410 740899887691204 -152857521835318 -1585270231557 37989574999626 -70168923891092
3776622426672644 4396420674168443 2910364105917246 738054813316213 -153499144723665 -1717333257131 37848747715291 -70033458720186
3768234374475260 4398203286746719 2914431405128732 735221119105840 -154139540872859 -1849308228636 37706856968016 -69897846018688
3759805315313437 4399931177409688 2918473753011628 732398767194611 -154778578245070 -1981227282729 37563911078581 -69762086241523
3751336479983689 4401605692144086 2922491217776722 729587719936268 -155416129072448 -2113123237529 37419918500816 -69626179803868
3742829068459982 4403228137129272 2926483869087938 726787939904482 -156052069784792 -2245029560707 37274887811986 -69490127080821
3734284251072906 4404799779795925 2930451777995296 723999389893552 -156686280936613 -2376980338829 37128827703503 -69353928407089
3725703169621985 4406321849859969 2934395016870560 721222032919068 -157318647133819 -2509010247949 36981746971963 -69217584076673
3717086938425334 4407795540331936 2938313659345452 718455832218557 -157949056960173 -2641154525455 36833654510491 -69081094342574
3708436645310635 4409222008502012 2942207780252300 715700751252109 -158577402903713 -2773448943129 36684559300401 -68944459416490
3699753352551144 4410602376901032 2946077455566987 712956753702982 -159203581283251 -2905929781431 36534470403141 -68807679468530
3691038097750214 4411937734237717 2949922762354100 710223803478190 -159827492175096 -3038633804979 36383396952534 -68670754626934
3682291894677618 4413229136312477 2953743778714162 707501864709075 -160449039340093 -3171598239195 36231348147296 -68533684977792
3673515734060710 4414477606908119 2957540583732846 704790901751859 -161068130151080 -3304860748120 36078333243830 -68396470564778
3664710584333325 4415684138657806 2961313257432088 702090879188184 -161684675520845 -3438459413346 35924361549278 -68259111388883
3655877392345093 4416849693890650 2965061880722994 699401761825643 -162298589830649 -3572432714062 35769442414839 -68121607408160
3647017084033678 4417975205455309 2968786535360461 696723514698288 -162909790859383 -3706819508182 35613585229328 -67983958537466
3638130565062316 4419061577521993 2972487303899445 694056103067134 -163518199713404 -3841659014518 35456799412985 -67846164648222
3629218721424832 4420109686363266 2976164269652783 691399492420649 -164123740757100 -3976990795992 35299094411514 -67708225568163
3620282420020224 4421120381114054 2979817516650514 688753648475232 -164726341544218 -4112854743835 35140479690352 -67570141081107
3611322509198722 4422094484511288 2983447129600621 686118537175686 -165325932749985 -4249291062768 34980964729163 -67431910926725
3602339819281126 4423032793613557 2987053193851146 683494124695674 -165922448104051 -4386340257109 34820559016540 -67293534800309
3593335163053116 4423936080501238 2990635795353605 680880377438169 -166515824324277 -4524043117811 34659272044924 -67155012352559
3584309336236107 4424805092957473 2994195020627652 678277262035902 -167106001051374 -4662440710370 34497113305716 -67016343189360
3575263117936111 4425640555130452 2997730956726950 675684745351795 -167692920784423 -4801574363596 34334092284600 -66877526871581
3566197271071984 4426443168177384 3001243691206182 673102794479384 -168276528817264 -4941485659203 34170218457037 -66738562914860
3557112542784348 4427213610890596 3004733312089174 670531376743245 -168856773175788 -5082216422205 34005501283960 -66599450789412
3548009664826374 4427952540306166 3008199907838064 667970459699404 -169433604556109 -5223808712073 33839950207643 -66460189919832
3538889353937566 4428660592295482 3011643567323504 665420011135744 -170006976263644 -5366304814640 33673574647739 -66320779684903
3529752312201562 4429338382140163 3015064379795823 662879999072408 -170576844153074 -5509747234716 33506383997493 -66181219417417
3520599227388960 4429986505090722 3018462434857144 660350391762189 -171143166569222 -5654178689388 33338387620115 -66041508403994
3511430773286059 4430605536909368 3021837822434398 657831157690924 -171705904288803 -5799642101984 33169594845313 -65901645884906
3502247610010370 4431196034397346 3025190632753205 655322265577874 -172265020463077 -5946180596665 33000014965976 -65761631053916
3493050384313706 4431758535907207 3028520956312610 652823684376102 -172820480561391 -6093837493631 32829657235010 -65621463058108
3483839729873576 4432293561840361 3031828883860608 650335383272846 -173372252315592 -6242656304903 32658530862314 -65481140997738
3474616267573580 4432801615130320 3035114506370469 647857331689887 -173920305665321 -6392680730665 32486645011903 -65340663926077
3465380605773463 4433283181711982 3038377915017796 645389499283909 -174464612704184 -6543954656147 32314008799153 -65200030849269
3456133340569420 4433738730977310 3041619201158323 642931855946857 -175005147626770 -6696522149001 32140631288192 -65059240726191
3446875056045223 4434168716217782 3044838456306416 640484371806290 -175541886676543 -6850427457187 31966521489410 -64918292468320
3437606324514690 4434573575053942 3048035772114242 638047017225726 -176074808094571 -7005715007307 31791688357088 -64777184939608
3428327706755997 4434953729852404 3051211240351600 635619762804983 -176603892069100 -7162429403390 31616140787158 -64635916956357
3419039752238295 4435309588130628 3054364952886390 633202579380522 -177129120685966 -7320615426102 31439887615068 -64494487287108
3409742999341042 4435641542949828 3057497001665689 630795438025770 -177650477879827 -7480318032354 31262937613764 -64352894652534
3400437975566473 4435949973296289 3060607478697420 628398310051454 -178167949386219 -7641582355298 31085299491776 -64211137725334
3391125197745570 4436235244451446 3063696476032608 626011167005916 -178681522694423 -7804453704686 30906981891415 -64069215130146
3381805172237892 4436497708351006 3066764085748179 623633980675437 -179191187001128 -7968977567571 30727993387065 -63927125443454
3372478395125577 4436737703933430 3069810399930306 621266723084541 -179696933164901 -8135199609341 30548342483577 -63784867193509
3363145352401835 4436955557478056 3072835510658282 618909366496303 -180198753661434 -8303165675067 30368037614753 -63642438860261
3353806520154212 4437151582933153 3075839509988892 616561883412648 -180696642539581 -8472921791132 30187087141932 -63499838875286
3344462364742896 4437326082234190 3078822489941286 614224246574648 -181190595378156 -8644514167158 30005499352654 -63357065621737
3335113342974304 4437479345612590 3081784542482328 611896428962805 -181680609243509 -8817989198177 29823282459413 -63214117434287
3325759902270200 4437611651895234 3084725759512402 609578403797337 -182166682647848 -8993393467066 29640444598498 -63070992599094
3316402480832540 4437723268794970 3087646232851680 607270144538453 -182648815508322 -9170773747202 29456993828907 -62927689353763
3307041507804276 4437814453192401 3090546054226820 604971624886621 -183127009106836 -9350177005352 29272938131345 -62784205887326
3297677403426278 4437885451409168 3093425315258087 602682818782831 -183601266050611 -9531650404756 29088285407291 -62640540340222
3288310579190582 4437936499472992 3096284107446900 600403700408852 -184071590233469 -9715241308413 28903043478143 -62496690804293
3278941437990110 4437967823374710 3099122522163762 598134244187479 -184537986797840 -9900997282547 28717220084430 -62352655322787
3269570374265030 4437979639317506 3101940650636599 595874424782776 -185000462097484 -10088966100241 28530822885091 -62208431890367
3260197774145888 4437972153958606 3104738583939460 593624217100308 -185459023660924 -10279195745232 28343859456821 -62064018453136
3250824015593676 4437945564643602 3107516412981604 591383596287369 -185913680155578 -10471734415856 28156337293481 -61919412908665
3241449468536932 4437900059633665 3110274228496931 589152537733196 -186364441352586 -10666630529126 27968263805561 -61774613106038
3232074495006012 4437835818325806 3113012121033775 586931017069184 -186811318092329 -10863932724939 27779646319716 -61629616845903
3222699449264643 4437753011466429 3115730180945025 584719010169080 -187254322250626 -11063689870408 27590492078344 -61484421880534
3213324677938858 4437651801358334 3118428498378586 582516493149180 -187693466705612 -11265951064291 27400808239225 -61339025913906
3203950520143418 4437532342061387 3121107163268154 580323442368506 -188128765305284 -11470765641530 27210601875213 -61193426601780
3194577307605798 4437394779587016 3123766265324317 578139834428986 -188560232835711 -11678183177877 27019879973980 -61047621551800
3185205364787860 4437239252086738 3126405894025942 575965646175607 -188987884989900 -11888253494607 26828649437801 -60901608323598
3175835009005238 4437065890034871 3129026138611876 573800854696574 -189411738337320 -12101026663303 26636917083392 -60755384428921
3166466550544570 4436874816405612 3131627088072929 571645437323450 -189831810294069 -12316553010714 26444689641795 -60608947331759
3157100292778606 4436666146844636 3134208831144138 569499371631285 -190248119093680 -12534883123670 26251973758299 -60462294448493
3147736532279282 4436439989835386 3136771456297308 567362635438733 -190660683758566 -12756067854057 26058775992410 -60315423148049
3138375558928814 4436196446860204 3139315051733817 565235206808165 -191069524072098 -12980158323835 25865102817854 -60168330752080
3129017656028870 4435935612556458 3141839705377683 563117064045756 -191474660551294 -13207205930101 25670960622625 -60021014535140
3119663100407887 4435657574867808 3144345504868886 561008185701575 -191876114420146 -13437262350192 25476355709064 -59873471724893
3110312162526566 4435362415190748 3146832537556932 558908550569645 -192273907583546 -13670379546809 25281294293978 -59725699502318
3100965106581616 4435050208516588 3149300890494667 556818137688007 -192668062601830 -13906609773175 25085782508790 -59577695001948
3091622190607771 4434721023568974 3151750650432309 554736926338754 -193058602665920 -14146005578210 24889826399718 -59429455312101
3082283666578150 4434374922937112 3154181903811726 552664896048065 -193445551573070 -14388619811721 24693431927996 -59280977475151
3072949780502972 4434011963204792 3156594736760924 550602026586211 -193828933703203 -14634505629600 24496604970113 -59132258487792
3063620772526680 4433632195075371 3158989235088758 548548297967555 -194208773995840 -14883716499036 24299351318081 -58983295301333
3054296877023521 4433235663492794 3161365484279852 546503690450532 -194585097927609 -15136306203717 24101676679742 -58834084822003
3044978322691588 4432822407758810 3163723569489722 544468184537615 -194957931490345 -15392328849041 23903586679084 -58684623911275
3035665332645379 4432392461646464 3166063575540105 542441760975262 -195327301169752 -15651838867312 23705086856595 -58534909386205
3026358124506897 4431945853509992 3168385586914474 540424400753847 -195693233924648 -15914891022931 23506182669629 -58384938019787
3017056910495318 4431482606391234 3170689687753757 538416085107572 -196055757166772 -16181540417570 23306879492805 -58234706541332
3007761897515253 4431002738122634 3172975961852224 536416795514363 -196414898741157 -16451842495337 23107182618419 -58084211636855
2998473287243628 4430506261426976 3175244492653569 534426513695746 -196770686907057 -16725853047904 22907097256879 -57933449949493
2989191276215222 4429993184013908 3177495363247158 532445221616700 -197123150319441 -17003628219635 22706628537155 -57782418079928
2979916055906852 4429463508673388 3179728656364454 530472901485501 -197472318011021 -17285224512664 22505781507255 -57631112586839
2970647812820270 4428917233366112 3181944454375602 528509535753530 -197818219374849 -17570698791964 22304561134706 -57479529987370
2961386728563752 4428354351311034 3184142839286186 526555107115074 -198160884147438 -17860108290371 22102972307061 -57327666757615
2952132979932418 4427774851070058 3186323892734132 524609598507096 -198500342392438 -18153510613582 21901019832415 -57175519333131
2942886738987312 4427178716629992 3188487695986772 522672993108989 -198836624484847 -18450963745108 21698708439935 -57023084109460
2933648173133224 4426565927481828 3190634329938061 520745274342306 -199169761095747 -18752526051203 21496042780404 -56870357442681
2924417445195310 4425936458697462 3192763875105926 518826425870460 -199499783177584 -19058256285733 21293027426778 -56717335649981
2915194713494496 4425290281003883 3194876411629771 516916431598413 -199826721949968 -19368213595018 21089666874748 -56564015010244
2905980131921698 4424627360854960 3196972019268115 515015275672328 -200150608886001 -19682457522623 20885965543320 -56410391764664
2896773850010855 4423947660500856 3199050777396360 513122942479204 -200471475699127 -20001048014100 20681927775399 -56256462117382
2887576013010812 4423251138055158 3201112765004695 511239416646482 -200789354330499 -20324045421689 20477557838381 -56102222236141
2878386761956036 4422537747559803 3203158060696123 509364683041626 -201104276936868 -20651510508962 20272859924757 -55947668252969
2869206233736204 4421807439047834 3205186742684616 507498726771675 -201416275878983 -20983504455417 20067838152719 -55792796264879
2860034561164652 4421060158604089 3207198888793383 505641533182771 -201725383710504 -21320088861028 19862496566771 -55637602334597
2850871873045708 4420295848423854 3209194576453264 503793087859657 -202031633167424 -21661325750728 19656839138352 -55482082491312
2841718294240918 4419514446869564 3211173882701230 501953376625146 -202335057158005 -22007277578847 19450869766458 -55326232731447
2832573945734170 4418715888525593 3213136884178990 500122385539559 -202635688753205 -22358007233488 19244592278266 -55170049019462
2823438944695722 4417900104251204 3215083657131722 498300100900139 -202933561177632 -22713578040852 19038010429766 -55013527288670
2814313404545151 4417067021231708 3217014277406886 496486509240428 -203228707800973 -23074053769499 18831127906391 -54856663442089
2805197435013227 4416216563027887 3218928820453153 494681597329618 -203521162129948 -23439498634554 18623948323653 -54699453353309
2796091142202716 4415348649623734 3220827361319425 492885352171863 -203810957800746 -23809977301855 18416475227774 -54541892867391
2786994628648122 4414463197472561 3222709974653956 491097761005568 -204098128571968 -24185554892034 18208712096321 -54383977801790
2777907993374372 4413560119541522 3224576734703556 489318811302638 -204382708318058 -24566296984548 18000662338840 -54225703947299
2768831331954462 4412639325354606 3226427715312896 487548490767694 -204664731023237 -24952269621646 17792329297490 -54067067069022
2759764736566042 4411700721034136 3228262989923889 485786787337260 -204944230775924 -25343539312265 17583716247671 -53908062907376
2750708296046980 4410744209340828 3230082631575162 484033689178908 -205221241763652 -25740173035884 17374826398652 -53748687179111
2741662095949885 4409769689712449 3231886712901607 482289184690373 -205495798268477 -26142238246300 17165662894201 -53588935578363
2732626218595606 4408777058301122 3233675306134008 480553262498627 -205767934662872 -26549802875351 16956228813200 -53428803777729
2723600743125700 4407766208009302 3235448483098752 478825911458922 -206037685406116 -26962935336581 16746527170268 -53268287429370
2714585745553894 4406737028524500 3237206315217606 477107120653791 -206305085041168 -27381704528836 16536560916369 -53107382166140
2705581298816516 4405689406352740 3238948873507566 475396879392013 -206570168192035 -27806179839807 16326332939425 -52946083602738
2696587472821922 4404623224850844 3240676228580784 473695177207539 -206832969561616 -28236431149512 16115846064908 -52784387336894
2687604334498922 4403538364257530 3242388450644549 472002003858382 -207093523930046 -28672528833718 15905103056445 -52622288950571
2678631947844184 4402434701723406 3244085609501340 470317349325460 -207351866153521 -29114543767307 15694106616399 -52459784011199
2669670373968646 4401312111339844 3245767774548938 468641203811407 -207608031163601 -29562547327579 15482859386450 -52296868072938
2660719671142927 4400170464166818 3247435014780606 466973557739341 -207862053967014 -30016611397513 15271363948169 -52133536677957
2651779894841738 4399009628259696 3249087398785306 465314401751586 -208113969645935 -30476808368956 15059622823577 -51969785357749
2642851097787298 4397829468695042 3250724994748002 463663726708360 -208363813358746 -30943211145768 14847638475705 -51805609634466
2633933329991754 4396629847595452 3252347870449984 462021523686415 -208611620341297 -31415893146919 14635413309130 -51641005022278
2625026638798618 4395410624153448 3253956093269270 460387783977639 -208857425908632 -31894928309524 14422949670517 -51475967028762
2616131068923198 4394171654654461 3255549730181040 458762499087607 -209101265457211 -32380391091841 14210249849136 -51310491156309
2607246662492060 4392912792498941 3257128847758126 457145660734102 -209343174467614 -32872356476215 13997316077377 -51144572903566
2598373459081477 4391633888223598 3258693512171544 455537260845576 -209583188507726 -33370899971981 13784150531249 -50978207766888
2589511495754920 4390334789521822 3260243789191067 453937291559583 -209821343236404 -33876097618323 13570755330866 -50811391241823
2580660807099536 4389015341263291 3261779744185849 452345745221152 -210057674407635 -34388025987097 13357132540927 -50644118824621
2571821425261661 4387675385512802 3263301442125074 450762614381126 -210292217875167 -34906762185613 13143284171171 -50476386013758
2562993379981337 4386314761548339 3264808947578657 449187891794454 -210525009597627 -35432383859383 12929212176830 -50308188311486
2554176698625847 4384933305878408 3266302324717968 447621570418430 -210756085644123 -35964969194840 12714918459059 -50139521225409
2545371406222268 4383530852258652 3267781637316602 446063643410900 -210985482200325 -36504596922029 12500404865361 -49970380270071
2536577525489038 4382107231707774 3269246948751171 444514104128405 -211213235575024 -37051346317274 12285673189984 -49800760968570
2527795076866541 4380662272522788 3270698322002134 442972946124298 -211439382207181 -37605297205818 12070725174312 -49630658854188
2519024078546708 4379195800293610 3272135819654650 441440163146795 -211663958673445 -38166529964456 11855562507241 -49460069472044
2510264546501630 4377707637917006 3273559503899465 439915749136997 -211887001696160 -38735125524145 11640186825528 -49288988380758
2501516494511194 4376197605609942 3274969436533815 438399698226853 -212108548151842 -39311165372615 11424599714137 -49117411154138
2492779934189726 4374665520922302 3276365678962362 436892004737081 -212328635080139 -39894731556965 11208802706554 -48945333382879
2484054875011658 4373111198749042 3277748292198146 435392663175045 -212547299693269 -40485906686271 10992797285096 -48772750676276
2475341324336198 4371534451341764 3279117336863560 433901668232580 -212764579385926 -41084773934188 10776584881192 -48599658663954
2466639287431030 4369935088319736 3280472873191346 432419014783778 -212980511745667 -41691417041574 10560166875656 -48426052997609
2457948767495011 4368312916680367 3281814961025599 430944697882718 -213195134563769 -42305920319121 10343544598925 -48251929352759
2449269765679894 4366667740809162 3283143659822804 429478712761159 -213408485846557 -42928368650010 10126719331297 -48077283430505
2440602281111052 4364999362489150 3284459028652867 428021054826181 -213620603827199 -43558847492601 9909692303134 -47902110959303
2431946310907222 4363307580909816 3285761126200177 426571719657785 -213831526977975 -44197442883146 9692464695049 -47726407696742
2423301850199262 4361592192675544 3287050010764666 425130703006446 -214041294023004 -44844241438550 9475037638077 -47550169431328
2414668892147900 4359852991813572 3288325740262886 423698000790616 -214249943951434 -45499330359179 9257412213817 -47373391984269
2406047427960524 4358089769781482 3289588372229092 422273609094196 -214457516031096 -46162797431720 9039589454560 -47196071211272
2397437446906950 4356302315474225 3290837963816335 420857524163944 -214664049822617 -46834731032104 8821570343389 -47018203004330
2388838936334216 4354490415230698 3292074571797554 419449742406863 -214869585193977 -47515220128498 8603355814260 -46839783293516
2380251881680380 4352653852839878 3293298252566678 418050260387525 -215074162335525 -48204354284377 8384946752060 -46660808048773
2371676266487324 4350792409546514 3294509062139732 416659074825366 -215277821775445 -48902223661679 8166343992642 -46481273281698
2363112072412569 4348905864056399 3295707056155939 415276182591936 -215480604395656 -49608919024057 7947548322834 -46301175047325
2354559279240089 4346993992541216 3296892289878823 413901580708108 -215682551448157 -50324531740230 7728560480429 -46120509445892
2346017864890138 4345056568642965 3298064818197316 412535266341246 -215883704571807 -51049153787450 7509381154148 -45939272624609
2337487805428084 4343093363477987 3299224695626860 411177236802337 -216084105809533 -51782877755091 7290010983579 -45757460779404
2328969075072240 4341104145640574 3300371976310498 409827489543084 -216283797625968 -52525796848367 7070450559089 -45575070156663
2320461646200714 4339088681206183 3301506714019973 408486022152960 -216482822925497 -53278004892194 6850700421718 -45392097054947
2311965489357252 4337046733734250 3302628962156812 407152832356232 -216681225070733 -54039596335204 6630761063039 -45208537826698
2303480573256100 4334978064270604 3303738773753404 405827918008942 -216879047901388 -54810666253919 6410632924998 -45024388879920
2295006864785865 4332882431349500 3304836201474068 404511277095864 -217076335753551 -55591310357103 6190316399727 -44839646679836
2286544329012385 4330759590995244 3305921297616114 403202907727425 -217273133479363 -56381624990296 5969811829331 -44654307750526
2278092929180609 4328609296723442 3306994114110894 401902808136590 -217469486467075 -57181707140549 5749119505645 -44468368676530
2269652626715487 4326431299541854 3308054702524834 400610976675730 -217665440661488 -57991654441363 5528239669971 -44281826104425
2261223381221870 4324225347950852 3309103114060457 399327411813452 -217861042584769 -58811565177853 5307172512782 -44094676744373
2252805150483418 4321991187943500 3310139399557394 398052112131409 -218056339357626 -59641538292142 5085918173402 -43906917371625
2244397890460535 4319728563005234 3311163609493375 396785076321081 -218251378720840 -60481673389010 4864476739658 -43718544827997
2236001555287298 4317437214113146 3312175793985200 395526303180542 -218446209057149 -61332070741793 4642848247505 -43529556023296
2227616097267426 4315116879734883 3313176002789699 394275791611196 -218640879413462 -62192831298562 4421032680624 -43339947936714
2219241466869256 4312767295827130 3314164285304673 393033540614502 -218835439523403 -63064056688589 4199029969985 -43149717618170
2210877612719744 4310388195833711 3315140690569806 391799549288679 -219029939830178 -63945849229111 3976839993397 -42958862189601
2202524481597493 4307979310683262 3316105267267566 390573816825399 -219224431509735 -64838311932418 3754462575012 -42767378846212
2194182018424814 4305540368786509 3317058063724074 389356342506462 -219418966494238 -65741548513260 3531897484816 -42575264857661
2185850166258811 4303071096033118 3317999127909960 388147125700472 -219613597495808 -66655663396614 3309144438082 -42382517569197
2177528866281508 4300571215788124 3318928507441187 386946165859488 -219808378030549 -67580761725800 3086203094796 -42189134402734
2169218057789018 4298040448887938 3319846249579852 385753462515687 -220003362442826 -68516949370980 2863073059062 -41995112857860
2160917678179750 4295478513635906 3320752401234960 384569015278015 -220198605929795 -69464332938051 2639753878465 -41800450512794
2152627662941675 4292885125797426 3321647008963176 383392823828833 -220394164566165 -70423019777939 2416245043420 -41605145025259
2144347945638640 4290259998594618 3322530118969536 382224887920575 -220590095329184 -71393117996328 2192545986481 -41409194133296
2136078457895746 4287602842700524 3323401777108148 381065207372407 -220786456123828 -72374736463821 1968656081626 -41212595656002
2127819129383794 4284913366232844 3324262028882844 379913782066886 -220983305808185 -73367984826566 1744574643517 -41015347494193
2119569887802800 4282191274747186 3325110919447810 378770611946641 -221180704219017 -74372973517353 1520300926724 -40817447630984
2111330658864593 4279436271229820 3325948493608188 377635697011054 -221378712197482 -75389813767201 1295834124923 -40618894132299
2103101366274500 4276648056089938 3326774795820641 376509037312971 -221577391615011 -76418617617465 1071173370074 -40419685147283
2094881931712123 4273826327151394 3327589870193878 375390632955415 -221776805399306 -77459497932453 846317731556 -40219818908638
2086672274811223 4270970779643916 3328393760489158 374280484088337 -221977017560460 -78512568412603 621266215287 -40019293732867
2078472313138710 4268081106193774 3329186510120752 373178590905378 -222178093217178 -79577943608208 396017762808 -39818108020426
2070281962172756 4265156996813910 3329968162156366 372084953640666 -222380098623068 -80655738933732 170571250345 -39616260255785
2062101135280038 4262198138893476 3330738759317534 370999572565643 -222583101193013 -81746070682719 -55074512161 -39413749007386
2053929743692114 4259204217186818 3331498343979969 369922447985922 -222787169529572 -82849056043310 -280920782052 -39210572927511
2045767696480958 4256174913801836 3332246958173882 368853580238189 -222992373449423 -83964813114404 -506968884969 -39006730752042
2037614900533641 4253109908187753 3332984643584253 367792969687134 -223198784009811 -85093460922464 -733220215907 -38802221300123
2029471260526202 4250008877122244 3333711441551074 366740616722437 -223406473534984 -86235119438990 -959676240286 -38597043473713
2021336678896680 4246871494697922 3334427393069540 365696521755793 -223615515642606 -87389909598682 -1186338495056 -38391196257035
2013211055817356 4243697432308167 3335132538790214 364660685217991 -223825985270122 -88557953318307 -1413208589823 -38184678715912
2005094289166194 4240486358632272 3335826919019134 363633107556045 -224037958701057 -89739373516283 -1640288207998 -37977489996997
1996986274497511 4237237939619892 3336510573717895 362613789230385 -224251513591221 -90934294133009 -1867579107977 -37769629326883
1988886905011865 4233951838474774 3337183542503676 361602730712103 -224466728994819 -92142840151942 -2095083124344 -37561096011108
1980796071525210 4230627715637766 3337845864649231 360599932480269 -224683685390422 -93365137621462 -2322802169091 -37351889433034
1972713662437295 4227265228769058 3338497579082838 359605395019309 -224902464706801 -94601313677511 -2550738232869 -37142009052618
1964639563699355 4223864032729654 3339138724388200 358619118816458 -225123150348576 -95851496567050 -2778893386260 -36931454405057
1956573658781082 4220423779562062 3339769338804303 357641104359283 -225345827221693 -97115815672340 -3007269781068 -36720225099316
1948515828636916 4216944118470152 3340389460225232 356671352133286 -225570581758672 -98394401536053 -3235869651636 -36508320816537
1940465951671652 4213424695798199 3340999126199942 355709862619587 -225797501943630 -99687385887248 -3464695316179 -36295741308322
1932423903705394 4209865155009056 3341598373931980 354756636292694 -226026677337047 -100994901668215 -3693749178141 -36082486394898
1924389557937866 4206265136661465 3342187240279172 353811673618353 -226258199100245 -102317083062200 -3923033727572 -35868555963156
1916362784912104 4202624278386454 3342765761753244 352874975051500 -226492160019580 -103654065522035 -4152551542518 -35653949964566
1908343452477538 4198942214862832 3343333974519426 351946541034299 -226728654530295 -105005985799678 -4382305290437 -35438668412970
1900331425752500 4195218577791727 3343891914395982 351026371994277 -226967778740033 -106372981976682 -4612297729626 -35222711382251
1892326567086149 4191452995870171 3344439616853714 350114468342566 -227209630451980 -107755193495598 -4842531710667 -35006079003873
1884328736019873 4187645094763692 3344977117015404 349210830472247 -227454309187611 -109152761192341 -5073010177889 -34788771464305
1876337789248146 4183794497077900 3345504449655230 348315458756795 -227701916209015 -110565827329502 -5303736170841 -34570789002312
1868353580578893 4179900822329040 3346021649198107 347428353548642 -227952554540781 -111994535630644 -5534712825784 -34352131906131
1860375960893371 4175963686913486 3346528749719012 346549515177852 -228206328991419 -113439031315580 -5765943377191 -34132800510520
1852404778105588 4171982704076168 3347025784942237 345678943950904 -228463346174281 -114899461136633 -5997431159262 -33912795193682
1844439877121287 4167957483877882 3347512788240615 344816640149610 -228723714527969 -116375973415907 -6229179607445 -33692116374076
1836481099796514 4163887633161494 3347989792634684 343962604030137 -228987544336202 -117868718083554 -6461192259973 -33470764507099
1828528284895798 4159772755516980 3348456830791816 343116835822164 -229254947747110 -119377846717055 -6693472759404 -33248740081653
1820581268049962 4155612451245304 3348913935025296 342279335728171 -229526038791936 -120903512581520 -6926024854168 -33026043616598
1812639881713600 4151406317321110 3349361137293350 341450103922842 -229800933403111 -122445870671000 -7158852400128 -32802675657082
1804703955122230 4147153947354179 3349798469198137 340629140552620 -230079749431682 -124005077750830 -7391959362132 -32578636770759
1796773314249162 4142854931549668 3350225961984689 339816445735377 -230362606664066 -125581292400984 -7625349815584 -32353927543900
1788847781762106 4138508856667074 3350643646539806 339012019560242 -230649626838091 -127174675060456 -7859027948002 -32128548577381
1780927176979536 4134115305977925 3351051553390910 338215862087550 -230940933658305 -128785388072663 -8092998060591 -31902500482576
1773011315826856 4129673859222162 3351449712704850 337427973348945 -231236652810521 -130413595731858 -8327264569804 -31675783877137
1765100010792378 4125184092563192 3351838154286667 336648353347621 -231536911975564 -132059464330556 -8561832008907 -31448399380664
1757193070883162 4120645578541602 3352216907578312 335877002058709 -231841840842196 -133723162207966 -8796705029540 -31220347610289
1749290301580719 4116057886027504 3352586001657326 335113919429817 -232151571119172 -135404859799409 -9031888403271 -30991629176143
1741391504796640 4111420580171480 3352945465235472 334359105381708 -232466236546414 -137104729686729 -9267387023147 -30762244676743
1733496478828160 4106733222354148 3353295326657329 333612559809142 -232785972905254 -138822946649670 -9503205905229 -30532194694273
1725605018313694 4101995370134274 3353635613898844 332874282581859 -233110918027712 -140559687718205 -9739350190128 -30301479789780
1717716914188382 4097206577195456 3353966354565842 332144273545723 -233441211804782 -142315132225813 -9975825144521 -30070100498288
1709831953639677 4092366393291350 3354287575892502 331422532524016 -233776996193674 -144089461863666 -10212636162658 -29838057323811
1701949920062999 4087474364189410 3354599304739786 330709059318892 -234118415223988 -145882860735719 -10449788767849 -29605350734309
1694070593017510 4082530031613146 3354901567593836 330003853712984 -234465615002765 -147695515414666 -10687288613941 -29371981156539
1686193748182028 4077532933182861 3355194390564332 329306915471175 -234818743718382 -149527614998750 -10925141486771 -29137948970858
1678319157311127 4072482602354892 3355477799382818 328618244342517 -235177951643245 -151379351169379 -11163353305598 -28903254505932
1670446588191457 4067378568359292 3355751819400982 327937840062320 -235543391135228 -153250918249532 -11401930124515 -28667898033395
1662575804598332 4062220356135992 3356016475588918 327265702354395 -235915216637818 -155142513262903 -11640878133832 -28431879762430
1654706566252609 4057007486269395 3356271792533344 326601830933460 -236293584678913 -157054335993759 -11880203661438 -28195199834300
1646838628777924 4051739474921420 3356517794435788 325946225507703 -236678653868214 -158986589047453 -12119913174124 -27957858316816
1638971743658305 4046415833762970 3356754505110754 325298885781507 -237070584893168 -160939477911562 -12360013278884 -27719855198753
1631105658196218 4041036069903840 3356981947983844 324659811458338 -237469540513392 -162913211017586 -12600510724175 -27481190384213
1623240115471096 4035599685821030 3357200146089870 324029002243791 -237875685553528 -164907999803159 -12841412401146 -27241863686948
1615374854298385 4030106179285506 3357409122070924 323406457848796 -238289186894450 -166924058774714 -13082725344819 -27001874824634
1607509609189171 4024555043287362 3357608898174434 322792177992985 -238710213462780 -168961605570543 -13324456735241 -26761223413108
1599644110310423 4018945765959424 3357799496251192 322186162408220 -239138936218616 -171020861024171 -13566613898581 -26519908960568
1591778083445918 4013277830499272 3357980937753362 321588410842276 -239575528141419 -173102049227986 -13809204308182 -26277930861741
1583911249957896 4007550715089716 3358153243732466 320998923062687 -240020164213972 -175205397597046 -14052235585569 -26035288392021
1576043326749502 4001763892817704 3358316434837362 320417698860749 -240473021404322 -177331136932964 -14295715501396 -25791980701579
1568174026228071 3995916831591697 3358470531312190 319844738055676 -240934278645641 -179479501487806 -14539651976344 -25548006809458
1560303056269321 3990008994057520 3358615552994316 319280040498917 -241404116813890 -181650729027893 -14784053081955 -25303365597633
1552430120182514 3984039837512706 3358751519312266 318723606078625 -241882718703208 -183845060897410 -15028927041403 -25058055805072
1544554916676652 3978008813819349 3358878449283636 318175434724282 -242370268998917 -186062742081711 -15274282230206 -24812076021769
1536677139827776 3971915369315498 3358996361513010 317635526411476 -242866954248042 -188304021270219 -15520127176864 -24565424682769
1528796479047430 3965758944725120 3359105274189866 317103881166830 -243372962827233 -190569150918785 -15766470563421 -24318100062191
1520912619052388 3959538975066656 3359205205086476 316580499073078 -243888484907966 -192858387311384 -16013321225959 -24070100267235
1513025239835685 3953254889560210 3359296171555810 316065380274297 -244413712418917 -195171990621017 -16260688155004 -23821423232190
1505134016639066 3946906111533415 3359378190529442 315558524981284 -244948839005354 -197510224969667 -16508580495854 -23572066712441
1497238619926912 3940492058326002 3359451278515462 315059933477074 -245494059985435 -199873358487157 -16757007548814 -23322028278469
1489338715361747 3934012141193150 3359515451596387 314569606122608 -246049572303250 -202261663368749 -17005978769338 -23071305309865
1481433963781405 3927465765207636 3359570725427096 314087543362549 -246615574478474 -204675415931314 -17255503768082 -22819894989332
1473524021177954 3920852329160869 3359617115232766 313613745731225 -247192266552448 -207114896667892 -17505592310844 -22567794296706
1465608538678488 3914171225462860 3359654635806835 313148213858730 -247779850030548 -209580390300440 -17756254318407 -22315000002971
1457687162527866 3907421840041191 3359683301508974 312690948477150 -248378527820651 -212072185830577 -18007499866266 -22061508664289
1449759534073533 3900603552239075 3359703126263091 312241950426935 -248988504167517 -214590576588101 -18259339184241 -21807316616031
1441825289752518 3893715734712568 3359714123555361 311801220663399 -249609984582893 -217135860277064 -18511782655970 -21552419966821
1433884061080732 3886757753327036 3359716306432279 311368760263360 -250243175771148 -219708339019139 -18764840818268 -21296814592586
1425935474644690 3879728967052956 3359709687498754 310944570431913 -250888285550205 -222308319394061 -19018524360365 -21040496130610
1417979152095786 3872628727861169 3359694278916240 310528652509328 -251545522767575 -224936112476843 -19272844122996 -20783459973601
1410014710147260 3865456380617678 3359670092400904 310121007978080 -252215097211233 -227592033871501 -19527811097350 -20525701263767
1402041760573979 3858211262978118 3359637139221844 309721638470013 -252897219515116 -230276403740986 -19783436423874 -20267214886888
1394059910215213 3850892705282018 3359595430199363 309330545773622 -253592101058970 -232989546833009 -20039731390908 -20007995466404
1386068760980525 3843500030446987 3359544975703282 308947731841466 -254299953862293 -235731792501427 -20296707433171 -19748037357501
1378067909858960 3836032553862972 3359485785651329 308573198797702 -255020990472082 -238503474722839 -20554376130062 -19487334641203
1370056948931688 3828489583286740 3359417869507583 308206948945743 -255755423844105 -241304932108032 -20812749203797 -19225881118460
1362035465388292 3820870418736736 3359341236280990 307848984776042 -256503467217390 -244136507907881 -21071838517350 -18963670304239
1354003041546859 3813174352388506 3359255894523954 307499308973987 -257265333981606 -246998550013292 -21331656072206 -18700695421606
1345959254878098 3805400668470862 3359161852331004 307157924427926 -258041237537021 -249891410948775 -21592214005916 -18436949395808
1337903678033661 3797548643162972 3359059117337557 306824834237306 -258831391146673 -252815447859177 -21853524589439 -18172424848338
1329835878878892 3789617544492618 3358947696718755 306500041720932 -259636007780416 -255771022489108 -22115600224263 -17907114090992
1321755420530213 3781606632235796 3358827597188416 306183550425340 -260455299950449 -258758501154559 -22378453439314 -17641009119907
1313661861397380 3773515157817942 3358698824998080 305875364133293 -261289479537949 -261778254706184 -22642096887612 -17374101609584
1305554755230854 3765342364216986 3358561385936162 305575486872391 -262138757610408 -264830658483700 -22906543342698 -17106382906877
1297433651174524 3757087485868537 3358415285327232 305283922923796 -263003344229245 -267916092260807 -23171805694793 -16837844024967
1289298093824050 3748749748573458 3358260528031404 305000676831078 -263883448247259 -271034940180044 -23437896946708 -16568475637291
1281147623291099 3740328369408128 3358097118443870 304725753409172 -264779277095486 -274187590676912 -23704830209466 -16298268071445
1272981775273751 3731822556637702 3357925060494561 304459157753460 -265691036558974 -277374436392617 -23972618697648 -16027211303037
1264800081133368 3723231509632720 3357744357647956 304200895248959 -266618930541002 -280595874074703 -24241275724440 -15755294949500
1256602067978243 3714554418789383 3357555012903048 303950971579640 -267563160815248 -283852304464856 -24510814696373 -15482508263844
1248387258754342 3705790465453885 3357357028793466 303709392737851 -268523926765375 -287144132173088 -24781249107743 -15208840128364
1240155172343467 3696938821851192 3357150407387772 303476165033876 -269501425111517 -290471765537494 -25052592534709 -14934279048275
1231905323669194 3687998651018670 3356935150289930 303251295105596 -270495849623099 -293835616468722 -25324858629037 -14658813145284
1223637223810945 3678969106744995 3356711258639970 303034789928290 -271507390817442 -297236100278274 -25598061111497 -14382430151088
1215350380126559 3669849333514814 3356478733114838 302826656824541 -272536235643556 -300673635489692 -25872213764890 -14105117400796
1207044296383763 3660638466459624 3356237573929468 302626903474283 -273582567150528 -304148643631654 -26147330426695 -13826861826265
1198718472900939 3651335631315388 3355987780838055 302435537924959 -274646564139885 -307661549011958 -26423424981322 -13547649949344
1190372406697601 3641939944387406 3355729353135560 302252568601819 -275728400801311 -311212778471320 -26700511351956 -13267467875033
1182005591655025 3632450512523028 3355462289659454 302078004318341 -276828246331057 -314802761115867 -26978603491977 -12986301284533
1173617518687481 3622866433092770 3355186588791710 301911854286782 -277946264532400 -318431928027163 -27257715375954 -12704135428196
1165207675924519 3613186793980474 3354902248461047 301754128128874 -279082613397466 -322100711948537 -27537860990176 -12420955118370
1156775548904809 3603410673583156 3354609266145454 301604835886640 -280237444669728 -325809546946453 -27819054322723 -12136744722124
1148320620782019 3593537140821227 3354307638874986 301463988033361 -281410903386492 -329558868045580 -28101309353059 -11851488153861
1139842372543256 3583565255159812 3353997363234864 301331595484685 -282603127400651 -333349110836193 -28384640041126 -11565168867814
1131340283240591 3573494066641904 3353678435368878 301207669609866 -283814246880986 -337180711052456 -28669060315926 -11277769850411
1122813830236226 3563322615934173 3353350850983106 301092222243171 -285044383790298 -341054104120093 -28954584063578 -10989273612524
1114262489461862 3553049934386222 3353014605349971 300985265695412 -286293651340625 -344969724671879 -29241225114835 -10699662181590
1105685735692857 3542675044104194 3352669693312644 300886812765652 -287562153424810 -348928006029341 -29528997232034 -10408917093600
1097083042837756 3532196958039611 3352316109289808 300796876753054 -288849984023683 -352929379648985 -29817914095479 -10117019384971
1088453884243839 3521614680094419 3351953847280791 300715471468884 -290157226588109 -356974274531300 -30107989289233 -9823949584287
1079797733019284 3510927205243212 3351582900871098 300642611248687 -291483953395168 -361063116590720 -30399236286296 -9529687703923
1071114062372620 3500133519673696 3351203263238339 300578310964613 -292830224877739 -365196327984702 -30691668433165 -9234213231551
1062402345970123 3489232600946473 3350814927158582 300522586037913 -294196088926747 -369374326399935 -30985298933759 -8937505121528
1053662058311835 3478223418175264 3350417885013138 300475452451604 -295581580165381 -373597524293721 -31280140832677 -8639541786190
1044892675126900 3467104932228794 3350012128795801 300436926763297 -296986719194579 -377866328088424 -31576206997798 -8340301087044
1036093673788935 3455876095955530 3349597650120551 300407026118199 -298411511809096 -382181137316879 -31873510102187 -8039760325873
1027264533752144 3444535854432595 3349174440229745 300385768262287 -299855948183516 -386542343716543 -32172062605297 -7737896235775
1018404737008914 3433083145240186 3348742490002807 300373171555651 -301320002027587 -390950330270141 -32471876733466 -7434684972146
1009513768569651 3421516898762886 3348301789965437 300369254986016 -302803629710277 -395405470190488 -32772964459670 -7130102103616
1000591116965594 3409836038519340 3347852330299355 300374038182428 -304306769352033 -399908125847089 -33075337482539 -6824122602978
991636274775381 3398039481521793 3347394100852600 300387541429118 -305829339884719 -404458647632102 -33379007204611 -6516720838116
982648739176144 3386126138667056 3346927091150396 300409785679535 -307371240078816 -409057372763161 -33683984709820 -6207870562965
973628012519895 3374094915160546 3346451290406616 300440792570544 -308932347537481 -413704624020519 -33990280740194 -5897544908540
964573602936008 3361944710975066 3345966687535838 300480584436792 -310512517657175 -418400708415932 -34297905671769 -5585716374055
955485024960550 3349674421346084 3345473271166044 300529184325235 -312111582554618 -423145915790653 -34606869489688 -5272356818176
946361800193265 3337282937305326 3344971029651957 300586616009814 -313729349959927 -427940517339885 -34917181762501 -4957437450454
937203457982989 3324769146254547 3344459951089031 300652904006286 -315365602075906 -432784764061000 -35228851615635 -4640928822979
928009536142243 3312131932581410 3343940023328139 300728073587193 -317020094403526 -437678885122818 -35541887704041 -4322800822304
918779581691792 3299370178319478 3343411233990950 300812150796963 -318692554533808 -442623086153243 -35856298184017 -4003022661703
909513151635907 3286482763854367 3342873570486030 300905162467131 -320382680906402 -447617547442537 -36172090684185 -3681562873818
900209813769053 3273468568678174 3342327020025674 301007136231667 -322090141535327 -452662422059521 -36489272275648 -3358389303766
890869147514729 3260326472194362 3341771569643503 301118100542401 -323814572702492 -457757833878045 -36807849441301 -3033469102774
881490744797123 3247055354575327 3341207206212828 301238084684517 -325555577619782 -462903875511078 -37127828044321 -2706768722431
872074210946254 3233654097674939 3340633916465802 301367118792115 -327312725060690 -468100606149842 -37449213295825 -2378253909628
862619165637202 3220121585998398 3340051687013392 301505233863802 -329085547962658 -473348049305479 -37772009721711 -2047889702304
853125243864009 3206456707731791 3339460504366166 301652461778299 -330873542001539 -478646190450845 -38096221128701 -1715640426063
843592096948781 3192658355833805 3338860354955930 301808835310033 -332676164139801 -483994974560117 -38421850569573 -1381469691804
834019393586449 3178725429192055 3338251225158220 301974388144687 -334492831150363 -489394303544068 -38748900307635 -1045340394461
824406820925623 3164656833846568 3337633101315666 302149154894677 -336322918118205 -494844033578994 -39077371780424 -707214712976
814754085685863 3150451484282970 3337005969762252 302333171114512 -338165756922223 -500343972327504 -39407265562682 -367054111651
805060915311643 3136108304797947 3336369816848470 302526473316006 -340020634700059 -505893876049572 -39738581328617 -24819343000
795327059163194 3121626230939597 3335724628967398 302729098983299 -341886792299013 -511493446602542 -40071317813488 319529547730
785552289744300 3107004211025278 3335070392581699 302941086587629 -343763422716471 -517142328329023 -40405472774551 666033216220
775736403967060 3092241207739568 3334407094251559 303162475601822 -345649669533648 -522840104831992 -40741042951392 1014733010763
765879224453448 3077336199814943 3333734720663576 303393306514420 -347544625346866 -528586295636751 -41078024025707 1365670961771
755980600873474 3062288183797776 3333053258660606 303633620843412 -349447330200975 -534380352739823 -41416410580565 1718889768940
746040411319510 3047096175902210 3332362695272561 303883461149486 -351356770029975 -540221657045325 -41756196059214 2074432785867
736058563716291 3031759213954432 3331663017748194 304142871048734 -353271875110344 -546109514689875 -42097372723484 2432344001914
726034997265890 3016276359429799 3330954213587834 304411895224736 -355191518533066 -552043153257651 -42439931611849 2792668021111
715969683926811 3000646699585221 3330236270577110 304690579439952 -357114514700835 -558021717887846 -42783862497224 3155450037866
705862629926173 2984869349689084 3329509176821638 304978970546309 -359039617857443 -564044267277452 -43129153844568 3520735809255
695713877303742 2968943455350908 3328772920782685 305277116494924 -360965520656882 -570109769583029 -43475792768368 3888571623651
685523505486394 2952868194952791 3328027491313786 305585066344830 -362890852780245 -576217098225972 -43823764990102 4259004265445
675291632891321 2936642782184552 3327272877698330 305902870270633 -364814179609072 -582365027606608 -44173054795760 4632080975599
665018418556111 2920266468684285 3326509069688091 306230579568955 -366734000964374 -588552228733471 -44523644993536 5007849407774
654704063793540 2903738546785860 3325736057542686 306568246663579 -368648749921144 -594777264775076 -44875516871790 5386357579764
644348813868682 2887058352374657 3324953832069958 306915925109142 -370556791708765 -601038586542647 -45228650157387 5767653819958
633952959695630 2870225267852570 3324162384667262 307273669593265 -372456422708319 -607334527913413 -45583022974539 6151786708566
623516839550885 2853238725213018 3323361707363621 307641535936972 -374345869558400 -613663301205366 -45938611804278 6538805013319
613040840800086 2836098209226386 3322551792862741 308019581093261 -376223288381626 -620022992515685 -46295391444680 6928757619368
602525401634523 2818803260735951 3321732634586849 308407863143665 -378086764144626 -626411557036460 -46653334971988 7321693453107
591971012813463 2801353480063962 3320904226721322 308806441292660 -379934310164846 -632826814362856 -47012413702779 7717661399645
581378219408041 2783748530527094 3320066564260072 309215375859748 -381763867778056 -639266443810400 -47372597157320 8116710213651
570747622542053 2765988142060029 3319219643051646 309634728269042 -383573306180972 -645727979759760 -47733853024278 8518888423314
560079881124678 2748072114945415 3318363459846002 310064561036192 -385360422463859 -652208807049053 -48096147126945 8924244227165
549375713569738 2730000323647864 3317498012341896 310504937752452 -387122941848441 -658706156435559 -48459443391145 9332825383515
538635899495737 2711772720749072 3316623299234852 310955923065722 -388858518146824 -665217100150515 -48823703815003 9744679092297
527861281400539 2693389340980472 3315739320265640 311417582658359 -390564734457427 -671738547572579 -49188888440755 10159851869081
517052766304139 2674850305349163 3314846076269199 311889983221568 -392239104114202 -678267241047505 -49554955328789 10578389411103
506211327352583 2656155825352086 3313943569223958 312373192426190 -393879071905562 -684799751883508 -49921860534091 11000336455136
495338005375720 2637306207272638 3313031802301458 312867278889657 -395482015579510 -691332476553822 -50289558085319 11425736627064
484433910391037 2618301856553074 3312110779916220 313372312138944 -397045247651416 -697861633139926 -50657999966670 11854632283086
473500223045492 2599143282235192 3311180507775766 313888362569297 -398566017530752 -704383258050898 -51027136102768 12287064342465
462538195986830 2579831101460795 3310240992930714 314415501398549 -400041513982772 -710893203056308 -51396914346756 12723072111825
451549155155556 2560366044022538 3309292243824858 314953800616804 -401468867940736 -717387132671955 -51767280471808 13162693101009
440534500988346 2540748956954682 3308334270345130 315503332931323 -402845155683644 -723860521939561 -52138178166257 13605962830587
429495709523382 2520980809152267 3307367083871352 316064171706391 -404167402393713 -730308654643253 -52509549032549 14052914631154
418434333397789 2501062696006100 3306390697325670 316636390897998 -405432586106894 -736726622007233 -52881332590223 14503579434599
407352002727078 2480995844039852 3305405125221565 317220064983146 -406637642068579 -743109321920458 -53253466283115 14957985557619
396250425856279 2460781615534401 3304410383712322 317815268883620 -407779467505313 -749451458735359 -53625885490986 15416158477802
385131389972234 2440421513123408 3303406490638840 318422077884055 -408854926821784 -755747543688592 -53998523545766 15878120602691
373996761566403 2419917184342908 3302393465576671 319040567544171 -409860857230584 -761991895992571 -54371311752594 16343891032301
362848486737426 2399270426116558 3301371329882144 319670813605028 -410794074820218 -768178644646862 -54744179415845 16813485315668
351688591322639 2378483189156964 3300340106737466 320312891889200 -411651381064612 -774301731018623 -55117053870301 17286915202070
340519180847798 2357557582262380 3299299821194640 320966878194780 -412429569774870 -780354912240888 -55489860517633 17764188387674
329342440284350 2336495876486906 3298250500218104 321632848183128 -413125434491318 -786331765476744 -55862522868345 18245308258434
318160633603740 2315300509161250 3297192172725904 322310877260342 -413735776310893 -792225693096163 -56234962589318 18730273630172
306976103118560 2293974087740018 3296124869629298 323001040452400 -414257412141765 -798029928810493 -56607099557058 19219078486868
295791268600600 2272519393450564 3295048623870632 323703412274016 -414687183373614 -803737544807286 -56978851916787 19711711718286
284608626166392 2250939384717486 3293963470459346 324418066591224 -415021964948388 -809341459925198 -57350136147433 20208156858141
273430746921272 2229237200336048 3292869446505964 325145076477774 -415258674812504 -814834448905165 -57720867132605 20708391824133
262260275353693 2207416162367135 3291766591253920 325884514065458 -415394283727450 -820209152749833 -58090958237608 21212388661259
251099927472201 2185479778725726 3290654946109082 326636450388495 -415425825411600 -825458090218339 -58460321392504 21720113289880
239952488678348 2163431745434484 3289534554666822 327400955222177 -415350406981757 -830573670477955 -58828867181245 22231525260156
228820811369766 2141275948513750 3288405462736490 328178096916001 -415165219658561 -835548206927809 -59196504936839 22746577514475
217707812268656 2119016465479185 3287267718363148 328967942221558 -414867549695534 -840373932202869 -59563142842516 23265216159648
206616469472145 2096657566418360 3286121371846436 329770556115494 -414454789487066 -845043014358705 -59928688038796 23787380250632
195549819222196 2074203714617947 3284966475756422 330586001617912 -413924448806319 -849547574229108 -60293046736383 24313001587651
184510952394160 2051659566713700 3283803084946308 331414339606619 -413274166119755 -853879703939614 -60656124334717 24842004528602
173503010704501 2029029972336185 3282631256561866 332255628627681 -412501719920903 -858031486550324 -61017825546045 25374305818651
162529182639813 2006319973226289 3281451050047498 333109924702780 -411605040022073 -861995016791179 -61378054524791 25909814438963
151592699110892 1983534801795828 3280262527148776 333977281133939 -410582218739166 -865762422842150 -61736715002004 26448431476489
140696828837323 1960679879110162 3279065751911389 334857748306192 -409431521901460 -869325889099697 -62093710424615 26990050016706
129844873469893 1937760812271600 3277860790676371 335751373488868 -408151399615416 -872677679859453 -62448944099201 27534555061188
119040162459907 1914783391184526 3276647712071542 336658200636149 -406740496709216 -875810163833451 -62802319339925 28081823471805
108286047686443 1891753584685608 3275426586999070 337578270187648 -405197662782931 -878715839408572 -63153739620287 28631723943280
97585897854428 1868677536025210 3274197488619090 338511618869762 -403521961788007 -881387360541282 -63503108728275 29184117005736
86943092678359 1845561557689079 3272960492329326 339458279498606 -401712681059250 -883817563172323 -63850330924501 29738855058713
76361016868392 1822412125552688 3271715675740662 340418280785359 -399769339722661 -885999492034038 -64195311102832 30295782438049
65843053937384 1799235872364132 3270463118648640 341391647144879 -397691696403426 -887926427712532 -64537954953049 30854735516777
55392579849293 1776039580555199 3269202903000858 342378398508476 -395479756160128 -889591913817114 -64878169124989 31415542841082
45012956531085 1752830174384245 3267935112860274 343378550141729 -393133776573824 -890989784100604 -65215861393624 31978025302083
34707525271961 1729614711418630 3266659834364409 344392112468272 -390654272924086 -892114189366280 -65550940824517 32541996344036
24479600035240 1706400373368755 3265377155680496 345419090900447 -388042022388366 -892959623990649 -65883317939031 33107262209277
14332460709647 1683194456290205 3264087166956598 346459485677753 -385298067206232 -893520951886048 -66212904878705 33673622219972
4269346327990 1660004360174937 3262789960268752 347513291713978 -382423716755958 -893793431723413 -66539615568147 34240869096475
-5706551717704 1636837577957031 3261485629564236 348580498453924 -379420548497739 -893772741233592 -66863365875806 34808789311813
-15592096434664 1613701683963007 3260174270601008 349661089740564 -376290407745333 -893455000405386 -67184073771980 35377163481507
-25384211930862 1590604321841186 3258855980883454 350755043693493 -373035406236119 -892836793400217 -67501659483392 35945766787669
-35079890028474 1567553192008912 3257530859594560 351862332599442 -369657919478392 -891915189006986 -67816045643699 36514369435992
-44676196758078 1544556038660656 3256199007524624 352982922815634 -366160582864054 -890687759466366 -68127157439261 37082737143984
-54170278702402 1521620636384006 3254860526996692 354116774686662 -362546286544636 -889152597501486 -68434922749560 37650631658474
-63559369158740 1498754776434252 3253515521788860 355263842475532 -358818169078622 -887308331401616 -68739272281617 38217811300165
-72840794089723 1475966252721745 3252164097053638 356424074309459 -354979609868365 -885154138017198 -69040139697824 38784031532737
-82011977832947 1453262847569199 3250806359234562 357597412140891 -351034220415138 -882689753537986 -69337461736596 39349045553738
-91070448541050 1430652317298857 3249442415980276 358783791724217 -346985834431184 -879915481941432 -69631178325300 39912604904307
-100013843325172 1408142377711617 3248072376056291 359983142608474 -342838496857599 -876832201015230 -69921232684941 40474460094531
-108839913076295 1385740689521994 3246696349254660 361195388146330 -338596451846643 -873441365876286 -70207571426120 41034361241085
-117546526940767 1363454843814085 3245314446301810 362420445519495 -334264129776241 -869745009927852 -70490144635842 41592058713661
-126131676428355 1341292347584404 3243926778764780 363658225780636 -329846133373080 -865745743217013 -70768905954760 42147303786553
-134593479133360 1319260609437692 3242533458956136 364908633911779 -325347223028581 -861446748175952 -71043812644539 42699849291721
-142930182051736 1297366925501447 3241134599837793 366171568899087 -320772301399078 -856851772752011 -71314825645030 43249450269577
-151140164479666 1275618465624026 3239730314924064 367446923823784 -316126397387637 -851965120953406 -71581909621040 43795864613761
-159221940481740 1254022259919719 3238320718184158 368734585968941 -311414649610058 -846791640859117 -71845032998509 44338853706183
-167174160919590 1232585185722242 3236905923944432 370034436941723 -306642289451592 -841336710162746 -72104167989988 44878183038683
-174995615034698 1211313955005566 3235486046790666 371346352810605 -301814623823760 -835606219340715 -72359290609358 45413622817769
-182685231581893 1190215102328041 3234061201470622 372670204256992 -296937017732391 -829606552554770 -72610380675801 45944948549024
-190242079512962 1169294973352344 3232631502797164 374005856740598 -292014876768452 -823344566417141 -72857421807087 46471941597941
-197665368212582 1148559713989876 3231197065552209 375353170677851 -287053629632608 -816827566763600 -73100401402301 46994389724164
-204954447291585 1128015260214058 3229758004391762 376712001632537 -282058710802600 -810063283594914 -73339310614211 47512087586324
-212108805945247 1107667328582374 3228314433752284 378082200517823 -277035543449599 -803059844360533 -73574144311494 48024837214922
-219128071886864 1087521407502193 3226866467758638 379463613808755 -271989522705673 -795825745769752 -73804901031149 48532448450991
-226012009869356 1067582749270347 3225414220133860 380856083764267 -266925999379554 -788369824324794 -74031582921416 49034739348560
-232760519809874 1047856362911233 3223957804110952 382259448657709 -261850264211980 -780701225777312 -74254195675626 49531536539241
-239373634534563 1028347007832870 3222497332346924 383673543014869 -256767532755248 -772829373714589 -74472748457395 50022675557592
-245851517162490 1009059188314987 3221032916839279 385098197858431 -251682930954238 -764763937484262 -74687253817676 50508001126232
-252194458149497 989997148837868 3219564668845126 386533240957814 -246601481498261 -756514799666688 -74897727604155 50987367399976
-258402872014208 971164870255352 3218092698803072 387978497083324 -241528091004684 -748092023302230 -75104188863564 51460638168643
-264477293769692 952566066810259 3216617116258078 389433788263534 -236467538086616 -739505819076842 -75306659737472 51927687018424
-270418375085317 934204183985446 3215138029789375 390898934044860 -231424462347992 -730766512663444 -75505165352152 52388397452088
-276226880204106 916082397178956 3213655546941605 392373751752269 -226403354340451 -721884512408959 -75699733703142 52842662968516
-281903681641527 898203611187115 3212169774159250 393858056750121 -221408546507403 -712870277547584 -75890395535110 53290387102400
-287449755691918 880570460475225 3210680816724470 395351662702144 -216444205131893 -703734287110175 -76077184217664 53731483425154
-292866177768936 863185310211518 3209188778698400 396854381829606 -211514323296282 -694487009687659 -76260135617728 54165875508334
-298154117606288 846050258036479 3207693762865972 398366025166774 -206622714853549 -685138874193407 -76439287969110 54593496851107
-303314834344729 829167136536366 3206195870684305 399886402812790 -201773009402184 -675700241755696 -76614681739887 55014290773451
-308349671530819 812537516386945 3204695202234674 401415324179175 -196968648249318 -666181378856975 -76786359498199 55428210276977
-313260052052326 796162710130963 3203191856178080 402952598232186 -192212881339979 -656592431821831 -76954365777052 55835217875391
-318047473034294 780043776550808 3201685929714414 404498033729347 -187508765124164 -646943402740550 -77118746938697 56235285396719
-322713500718921 764181525596129 3200177518545188 406051439449497 -182859161327868 -637244126900126 -77279551039128 56628393759528
-327259765351275 748576523824885 3198666716839807 407612624415795 -178266736589358 -627504251779739 -77436827693217 57014532725439
-331687956091739 733229100315341 3197153617205350 409181398111157 -173733962917707 -617733217653184 -77590627940995 57393700630242
-335999815974803 718139353006007 3195638310659771 410757570685670 -169263118927124 -607940239826722 -77741004115519 57765904096001
-340197136932518 703307155420238 3194120886608495 412340953155594 -164856291797667 -598134292527371 -77888009712775 58131157726463
-344281754899522 688732163732370 3192601432824298 413931357593619 -160515379910776 -588324094443962 -78031699264006 58489483788129
-348255545015164 674413824132627 3191080035430412 415528597310105 -156242096106393 -578518095911415 -78172128210832 58840911879262
-352120416936800 660351380448732 3189556778886742 417132487025086 -152037971507487 -568724467717635 -78309352783492 59185478589055
-355878310276897 646543881983104 3188031745979106 418742843030886 -147904359857330 -558951091502449 -78443429882506 59523227149146
-359531190175167 632990191525666 3186505017811400 420359483345233 -143842442314969 -549205551708853 -78574416964020 59854207079521
-363081043015509 619688993503662 3184976673800554 421982227854823 -139853232654892 -539495129038825 -78702371929051 60178473830810
-366529872296189 606638802231414 3183446791674178 423610898449325 -135937582817871 -529826795358879 -78827353016847 60496088424840
-369879694660315 593837970224652 3181915447470792 425245319145857 -132096188761361 -520207209994484 -78949418702506 60807117095203
-373132536092388 581284696545835 3180382715542482 426885316204021 -128329596559523 -510642717347396 -79068627598996 61111630929489
-376290428285479 568977035148802 3178848668559896 428530718231613 -124638208704952 -501139345765860 -79185038363671 61409705514702
-379355405182372 556912903193068 3177313377519430 430181356281154 -121022290566444 -491702807594402 -79298709609369 61701420587260
-382329499692949 545090089300114 3175776911752492 431837063937427 -117481976959555 -482338500327622 -79409699820117 61986859688839
-385214740589020 533506261726065 3174239338936710 433497677396236 -114017278789313 -473051508790872 -79518067271487 62266109829219
-388013149576845 522158976427254 3172700725108964 435163035534622 -110628089727152 -463846608269917 -79623869955588 62539261157149
-390726738546708 511045684997186 3171161134680114 436832979972794 -107314192886899 -454728268511621 -79727165510672 62806406640123
-393357506998081 500163742455520 3169620630451314 438507355128041 -104075267467489 -445700658518238 -79828011155314 63067641753863
-395907439638177 489510414871629 3168079273631765 440186008260945 -100910895332898 -436767652059004 -79926463627096 63323064182162
-398378504151014 479082886807312 3166537123857830 441868789514171 -97820567502580 -427932833824342 -80022579125735 63572773527657
-400772649133541 468878268565069 3164994239213357 443555551944164 -94803690528481 -419199506150027 -80116413260534 63816871033979
-403091802194825 458893603230240 3163450676251122 445246151546080 -91859592737377 -410570696241093 -80208021002082 64055459319636
-405337868213864 449125873496997 3161906490015280 446940447272268 -88987530319887 -402049163827973 -80297456638060 64288642123902
-407512727751183 439572008269887 3160361734064718 448638301044648 -86186693250028 -393637409190370 -80384773733044 64516524064876
-409618235609066 430228889034176 3158816460497209 450339577761298 -83456211021566 -385337681487530 -80470025092164 64739210409826
-411656219534980 421093355989745 3157270719974270 452044145297613 -80795158189666 -377151987336934 -80553262728476 64956806857828
-413628479062558 412162213944670 3155724561746638 453751874502327 -78202559708500 -369082099586880 -80634537833905 65169419334677
-415536784484324 403432237965928 3154178033680272 455462639188761 -75677396057432 -361129566231922 -80713900753609 65377153799954
-417382875950242 394900178785849 3152631182282798 457176316121584 -73218608150290 -353295719423697 -80791400963605 65580116066105
-419168462686101 386562767964070 3151084052730312 458892784999428 -70825102023908 -345581684533180 -80867087051508 65778411629327
-420895222325696 378416722805740 3149536688894484 460611928433647 -68495753303716 -337988389223919 -80941006700228 65972145512018
-422564800350800 370458751037657 3147989133369866 462333631923518 -66229411445569 -330516572499239 -81013206674461 66161422116505
-424178809632934 362685555244843 3146441427501365 464057783828179 -64024903754294 -323166793689740 -81083732809830 66346345089749
-425738830071014 355093837070819 3144893611411793 465784275335586 -61881039180617 -315939441350685 -81152630004519 66527017198677
-427246408319064 347680301185509 3143345724029460 467513000428740 -59796611899124 -308834742041971 -81219942213243 66703540215787
-428703057598267 340441659025279 3141797803115733 469243855849460 -57770404670858 -301852768966415 -81285712443413 66876014814654
-430110257587782 333374632310136 3140249885292532 470976741059943 -55801191994906 -294993450444902 -81349982753361 67044540474930
-431469454388904 326475956343561 3138702006069699 472711558202342 -53887743054049 -288256578209686 -81412794252456 67209215396451
-432782060557292 319742383100809 3137154199872200 474448212056588 -52028824460113 -281641815499667 -81474187103007 67370136422043
-434049455198192 313170684111842 3135606500067140 476186609996679 -50223202805120 -275148704943881 -81534200523800 67527398968606
-435272984119734 306757653145303 3134058938990516 477926661945617 -48469647024790 -268776676221677 -81592872795148 67681096966075
-436453960039600 300500108700153 3132511547973722 479668280329213 -46766930581189 -262525053490145 -81650241265335 67831322803837
-437593662840550 294394896311734 3130964357369732 481411380028903 -45113833471626 -256393062571291 -81706342358329 67978167284210
-438693339870479 288438890679144 3129417396578970 483155878333782 -43509144071008 -250379837893232 -81761211582661 68121719582573
-439754206282904 282628997620874 3127870694074812 484901694891982 -41951660815034 -244484429181324 -81814883541350 68262067213760
-440777445413953 276962155865667 3126324277428724 486648751661564 -40440193731607 -238705807896627 -81867391942791 68399296004323
-441764209192164 271435338685591 3124778173335004 488396972861050 -38973565827887 -233042873420446 -81918769612486 68533490070307
-442715618577565 266045555378254 3123232407635112 490146284919729 -37550614340355 -227494458984947 -81969048505547 68664731800151
-443632764026731 260789852605045 3121687005341570 491896616427848 -36170191855177 -222059337350909 -82018259719872 68793101842383
-444516705980686 255665315592178 3120141990661439 493647898086813 -34831167306048 -216736226234660 -82066433509912 68918679097751
-445368475372732 250669069201252 3118597387019328 495400062659482 -33532426856566 -211523793487135 -82113599300968 69041540715483
-446189074153428 245798278875857 3117053217079964 497153044920658 -32272874674014 -206420662028731 -82159785703916 69161762093338
-446979475830175 241050151470672 3115509502770288 498906781607863 -31051433601230 -201425414544308 -82205020530329 69279416881169
-447740626018984 236421935969311 3113966265301090 500661211372466 -29867045733078 -196536597943266 -82249330807897 69394576987701
-448473443006196 231910924097025 3112423525188158 502416274731239 -28718672903779 -191752727590110 -82292742796117 69507312590251
-449178818318088 227514450834177 3110881302272965 504171914018410 -27605297091169 -187072291311332 -82335282002175 69617692147133
-449857617296425 223229894836253 3109339615742876 505928073338258 -26525920743679 -182493753184774 -82376973196984 69725782412500
-450510679678197 219054678765962 3107798484150872 507684698518316 -25479567035641 -178015557117915 -82417840431327 69831648453392
-451138820177881 214986269542785 3106257925434802 509441737063215 -24465280056232 -173636130221748 -82457907052050 69935353668771
-451742829070750 211022178515158 3104717956936162 511199138109219 -23482124937163 -169353885987054 -82497195718294 70036959810331
-452323472775820 207159961560269 3103178595418404 512956852379480 -22529187923952 -165167227270004 -82535728417693 70136527004891
-452881494437192 203397219116230 3101639857084768 514714832140047 -21605576395381 -161074549094091 -82573526482534 70234113778194
-453417614502638 199731596151235 3100101757595662 516473031156658 -20710418835513 -157074241275425 -82610610605833 70329777079931
-453932531298383 196160782074080 3098564312085574 518231404652329 -19842864762400 -153164690878379 -82647000857306 70423572309834
-454426921599142 192682510590241 3097027535179536 519989909265769 -19002084617363 -149344284508608 -82682716699201 70515553344696
-454901441192575 189294559507529 3095491441009142 521748503010629 -18187269618542 -145611410450309 -82717777001987 70605772566163
-455356725437386 185994750495127 3093956043228113 523507145235600 -17397631582169 -141964460654586 -82752200059853 70694280889191
-455793389814390 182780948799668 3092421355027449 525265796585373 -16632402714792 -138401832585597 -82786003606026 70781127791022
-456212030469969 179651062921792 3090887389150132 527024418962451 -15890835379526 -134921930931093 -82819204827868 70866361340598
-456613224751356 176603044256484 3089354157905426 528782975489844 -15172201839144 -131523169183770 -82851820381763 70950028228282
-456997531733321 173634886700299 3087821673182755 530541430474623 -14475793978691 -128203971099733 -82883866407754 71032173795816
-457365492735826 170744626228435 3086289946465185 532299749372344 -13800923010090 -124962772040170 -82915358543940 71112842066415
-457717631832347 167930340444434 3084758988842504 534057898752343 -13146919161042 -121798020202200 -82946311940620 71192075774921
-458054456348537 165190148105169 3083228811023920 535815846263887 -12513131350370 -118708177744624 -82976741274164 71269916397951
-458376457351024 162522208623592 3081699423350374 537573560603187 -11898926851792 -115691721814188 -83006660760624 71346404183965
-458684110126132 159924721551593 3080170835806492 539331011481254 -11303690947948 -112747145477709 -83036084169059 71421578183201
-458977874648385 157395926045194 3078643058032166 541088169592600 -10726826576394 -109872958565269 -83065024834591 71495476277416
-459258196038679 154934100314147 3077116099333782 542845006584770 -10167753969117 -107067688429472 -83093495671170 71568135209389
-459525505012043 152537561057888 3075589968695116 544601495028688 -9625910287007 -104329880625571 -83121509184058 71639590612145
-459780218314951 150204662889685 3074064674787874 546357608389823 -9100749250615 -101658099517068 -83149077482025 71709877037855
-460022739152160 147933797750697 3072540225981920 548113321000139 -8591740768390 -99050928811219 -83176212289262 71779027986375
-460253457603101 145723394315542 3071016630355176 549868608030841 -8098370563514 -96506972028671 -83202924956999 71847075933407
-460472751027836 143571917390889 3069493895703220 551623445465877 -7620139800327 -94024852911280 -83229226474850 71914052358235
-460680984462658 141477867308461 3067972029548568 553377810076211 -7156564711260 -91603215771988 -83255127481860 71979987771031
-460878511005407 139439779313762 3066451039149672 555131679394827 -6707176225105 -89240725790437 -83280638277282 72044911739701
-461065672190581 137456222951742 3064930931509630 556885031692463 -6271519597356 -86936069257846 -83305768831066 72108852916250
-461242798354372 135525801450526 3063411713384618 558637845954058 -5849154043311 -84687953774500 -83330528794075 72171839062663
-461410208989738 133647151104256 3061893391292042 560390101855895 -5439652374519 -82495108403038 -83354927508024 72233897076280
-461568213091650 131818940656017 3060375971518444 562141779743423 -5042600639112 -80356283780568 -83378974015157 72295053014663
-461717109492660 130039870681731 3058859460127138 563892860609745 -4657597766504 -78270252192484 -83402677067644 72355332119933
-461857187188943 128308672975869 3057343862965606 565643326074760 -4284255216871 -76235807610716 -83426045136729 72414758842591
-461988725656985 126624109939714 3055829185672650 567393158364938 -3922196635781 -74251765698996 -83449086421615 72473356864809
-462111995161073 124984973972899 3054315433685314 569142340293704 -3571057514292 -72316963787584 -83471808858095 72531149123179
-462227257051782 123390086868845 3052802612245577 570890855242443 -3230484854799 -70430260819784 -83494220126937 72588157830942
-462334764055613 121838299214685 3051290726406828 572638687142078 -2900136842862 -68590537272419 -83516327662023 72644404499672
-462434760556000 120328489796222 3049779781040128 574385820455229 -2579682525209 -66796695052351 -83538138658249 72699909960443
-462527482865840 118859565008392 3048269780840262 576132240158922 -2268801494088 -65047657370987 -83559660079197 72754694384452
-462613159491763 117430458271672 3046760730331598 577877931727850 -1967183578084 -63342368598617 -83580898664570 72808777303134
-462692011390311 116040129454839 3045252633873748 579622881118157 -1674528539524 -61679794100312 -83601860937411 72862177627745
-462764252216235 114687564304429 3043745495667044 581367074751731 -1390545778531 -60058920055022 -83622553211100 72914913668435
-462830088563092 113371773881217 3042239319757828 583110499501002 -1114954043781 -58478753259400 -83642981596136 72967003152815
-462889720196338 112091794003994 3040734110043570 584853142674223 -847481150010 -56938320917802 -83663152006719 73018463244022
-462943340279104 110846684700904 3039229870277815 586594992001220 -587863702258 -55436670419816 -83683070167121 73069310558288
-462991135590855 109635529668545 3037726604074964 588336035619603 -335846826872 -53972869106591 -83702741617861 73119561182019
-463033286739104 108457435739036 3036224314914896 590076262061415 -91183909213 -52546004027156 -83722171721695 73169230688409
-463069968364389 107311532355209 3034723006147439 591815660240218 146363661933 -51155181685849 -83741365669406 73218334153567
-463101349338677 106196971054055 3033222680996684 593554219438592 377026743323 -49799527781894 -83760328485426 73266886172198
-463127592957391 105112924958552 3031723342565162 595291929296044 601028679646 -48478186942117 -83779065033266 73314900872820
-463148857125236 104058588277967 3030224993837877 597028779797304 818585539405 -47190322447690 -83797580020788 73362391932547
-463165294535999 103033175816687 3028727637686206 598764761261011 1029906344378 -45935115955779 -83815878005296 73409372591434
-463177052846495 102035922491658 3027231276871666 600499864328759 1235193292750 -44711767216869 -83833963398474 73455855666399
-463184274844844 101066082858447 3025735914049556 602234079954506 1434641975997 -43519493788521 -83851840471163 73501853564732
-463187098613222 100122930645966 3024241551772478 603967399394334 1628441589637 -42357530746233 -83869513357977 73547378297193
-463185657685275 99205758299849 3022748192493736 605699814196537 1816775137942 -41225130392058 -83886986061786 73592441490724
-463180081198343 98313876534479 3021255838570626 607431316192038 1999819632739 -40121561961559 -83904262458036 73637054400769
-463170494040652 97446613893653 3019764492267612 609161897485125 2177746286394 -39046111329659 -83921346298940 73681227923217
-463157016993634 96603316319842 3018274155759390 610891550444487 2350720699106 -37998080715888 -83938241217530 73724972605982
-463139766869520 95783346732007 3016784831133866 612620267694551 2518903040633 -36976788389500 -83954950731577 73768298660227
-463118856644360 94986084611928 3015296520395012 614348042107096 2682448226565 -35981568374892 -83971478247382 73811215971230
-463094395586600 94210925598968 3013809225465641 616074866793160 2841506089274 -35011770157724 -83987827063441 73853734108926
-463066489381368 93457281093223 3012322948190087 617800735095197 2996221543653 -34066758392103 -84004000373996 73895862338109
-463035240250605 92724577866968 3010837690336788 619525640579506 3146734747778 -33145912609179 -84020001272462 73937609628314
-463000747069161 92012257684321 3009353453600788 621249577028907 3293181258615 -32248626927448 -84035832754745 73978984663395
-462963105477001 91319776929043 3007870239606154 622972538435660 3435692182892 -31374309765049 -84051497722451 74019995850791
-462922407987634 90646606240369 3006388049908310 624694518994617 3574394323264 -30522383554316 -84066998985987 74060651330505
-462878744092893 89992230156780 3004906885996292 626415513096606 3709410319888 -29692284458809 -84082339267561 74100958983790
-462832200364188 89356146767616 3003426749294936 628135515322032 3840858787533 -28883462093046 -84097521204082 74140926441565
-462782860550333 88737867372412 3001947641166978 629854520434689 3968854448352 -28095379245117 -84112547349962 74180561092558
-462730805672080 88136916147861 3000469562915091 631572523375781 4093508260411 -27327511602358 -84127420179831 74219870091182
-462676114113452 87552829822286 2998992515783861 633289519258138 4214927542131 -26579347480233 -84142142091153 74258860365171
-462618861709983 86985157357506 2997516500961682 635005503360629 4333216092714 -25850387554572 -84156715406763 74297538622955
-462559121833975 86433459637978 2996041519582598 636720471122760 4448474308707 -25140144597264 -84171142377315 74335911360807
-462496965476864 85897309167107 2994567572728082 638434418139444 4560799296784 -24448143215543 -84185425183652 74373984869751
-462432461328796 85376289770591 2993094661428750 640147340155957 4670284982882 -23773919594927 -84199565939090 74411765242251
-462365675855504 84869996306685 2991622786666022 641859233063052 4777022217773 -23117021245917 -84213566691638 74449258378682
-462296673372567 84378034383273 2990151949373732 643570092892241 4881098879203 -22477006754504 -84227429426130 74486469993585
-462225516117166 83900020081607 2988682150439669 645279915811231 4982599970677 -21853445536556 -84241156066296 74523405621726
-462152264317386 83435579686609 2987213390707088 646988698119514 5081607717017 -21245917596128 -84254748476761 74560070623950
-462076976259173 82984349423604 2985745670976151 648696436244100 5178201656759 -20654013287721 -84268208464977 74596470192847
-461999708351018 82545975201358 2984278992005331 650403126735398 5272458731526 -20077333082543 -84281537783086 74632609358231
-461920515186435 82120112361317 2982813354512766 652108766263225 5364453372429 -19515487338767 -84294738129732 74668492992442
-461839449604325 81706425432899 2981348759177570 653813351612956 5454257583620 -18968096075820 -84307811151800 74704125815471
-461756562747285 81304587894745 2979885206641095 655516879681797 5541941023072 -18434788752697 -84320758446107 74739512399915
-461671904117932 80914281941789 2978422697508158 657219347475183 5627571080674 -17915204050300 -84333581561029 74774657175778
-461585521633322 80535198258038 2976961232348221 658920752103294 5711212953733 -17408989657808 -84346281998076 74809564435102
-461497461677513 80167035794941 2975500811696539 660621090777692 5792929719950 -16915802063055 -84358861213422 74844238336452
-461407769152345 79809501555228 2974041436055262 662320360808056 5872782407975 -16435306346900 -84371320619367 74878682909257
-461316487526497 79462310382107 2972583105894507 664018559599047 5950830065593 -15967175981577 -84383661585770 74912902057997
-461223658882879 79125184753703 2971125821653388 665715684647253 6027129825636 -15511092632995 -84395885441419 74946899566265
-461129323964409 78797854582616 2969669583741018 667411733538250 6101736969689 -15066745966955 -84407993475361 74980679100681
-461033522218246 78480057020508 2968214392537480 669106703943759 6174704989653 -14633833459261 -84419986938191 75014244214691
-460936291838520 78171536267583 2966760248394754 670800593618887 6246085647256 -14212060209681 -84431867043292 75047598352228
-460837669807606 77872043386871 2965307151637626 672493400399474 6315929031553 -13801138759729 -84443634968037 75080744851264
-460737691936014 77581336123194 2963855102564558 674185122199513 6384283614500 -13400788914222 -84455291854950 75113686947231
-460636392900912 77299178726716 2962404101448542 675875757008666 6451196304665 -13010737566564 -84466838812828 75146427776342
-460533806283358 77025341780977 2960954148537905 677565302889855 6516712499120 -12630718527724 -84478276917830 75178970378797
-460429964604261 76759602035293 2959505244057112 679253757976933 6580876133600 -12260472358858 -84489607214522 75211317701877
-460324899359138 76501742241433 2958057388207525 680941120472438 6643729730959 -11899746207516 -84500830716890 75243472602950
-460218641051688 76251550994480 2956610581168141 682627388645411 6705314448010 -11548293647404 -84511948409329 75275437852362
-460111219226230 76008822577754 2955164823096313 684312560829293 6765670120774 -11205874521626 -84522961247581 75307216136244
-460002662499057 75773356811729 2953720114128438 685996635419888 6824835308206 -10872254789382 -84533870159659 75338810059222
-459892998588723 75544958906831 2952276454380628 687679610873394 6882847334455 -10547206376042 -84544676046729 75370222147037
-459782254345309 75323439320035 2950833843949361 689361485704494 6939742329691 -10230507026565 -84555379783969 75401454849078
-459670455778712 75108613615164 2949392282912101 691042258484518 6995555269556 -9921940162195 -84565982221398 75432510540836
-459557628085975 74900302326800 2947951771327910 692721927839656 7050320013292 -9621294740383 -84576484184676 75463391526270
-459443795677694 74698330827734 2946512309238034 694400492449238 7104069340573 -9328365117887 -84586886475879 75494100040103
-459328982203551 74502529199844 2945073896666469 696077951044060 7156834987104 -9042950916982 -84597189874247 75524638250035
-459213210576976 74312732108345 2943636533620509 697754302404771 7208647679015 -8764856894739 -84607395136911 75555008258885
-459096502998990 74128778679308 2942200220091282 699429545360318 7259537166098 -8493892815307 -84617502999592 75585212106669
-458978880981245 73950512380379 2940764956054258 701103678786425 7309532253921 -8229873325147 -84627514177279 75615251772600
-458860365368294 73777780904611 2939330741469756 702776701604138 7358660834864 -7972617831168 -84637429364882 75645129177028
-458740976359116 73610436057346 2937897576283414 704448612778411 7406949918105 -7721950381697 -84647249237868 75674846183312
-458620733527921 73448333646048 2936465460426664 706119411316733 7454425658600 -7477699550243 -84656974452876 75704404599639
-458499655844258 73291333373042 2935034393817180 707789096267806 7501113385086 -7239698321992 -84666605648303 75733806180773
-458377761692458 73139298731064 2933604376359312 709457666720265 7547037627139 -7007783982983 -84676143444883 75763052629751
-458255068890422 72992096901559 2932175407944516 711125121801435 7592222141328 -6781798011905 -84685588446239 75792145599526
-458131594707786 72849598655660 2930747488451755 712791460676135 7636689936481 -6561585974473 -84694941239422 75821086694553
-458007355883486 72711678257784 2929320617747898 714456682545512 7680463298111 -6346997420323 -84704202395426 75849877472322
-457882368642731 72578213371763 2927894795688105 716120786645921 7723563812016 -6137885782371 -84713372469692 75878519444844
-457756648713418 72449084969466 2926470022116196 717783772247832 7766012387085 -5934108278594 -84722452002592 75907014080086
-457630211342002 72324177241836 2925046296865010 719445638654786 7807829277343 -5735525816177 -84731441519903 75935362803362
-457503071308840 72203377512280 2923623619756756 721106385202364 7849034103257 -5542002897973 -84740341533256 75963566998674
-457375242943024 72086576152365 2922201990603344 722766011257210 7889645872322 -5353407531231 -84749152540578 75991628010015
-457246740136728 71973666499739 2920781409206718 724424516216074 7929682998965 -5169611138542 -84757875026518 76019547142623
-457117576359079 71864544778245 2919361875359164 726081899504884 7969163323773 -4990488470955 -84766509462856 76047325664200
-456987764669572 71759110020149 2917943388843623 727738160577854 8008104132092 -4815917523215 -84775056308906 76074964806087
-456857317731036 71657263990445 2916525949433982 729393298916618 8046522171988 -4645779451074 -84783516011894 76102465764406
-456726247822186 71558911113174 2915109556895361 731047314029389 8084433671620 -4479958490632 -84791889007339 76129829701157
-456594566849751 71463958399702 2913694210984395 732700205450148 8121854356028 -4318341879668 -84800175719407 76157057745289
-456462286360206 71372315378921 2912279911449498 734351972737859 8158799463361 -4160819780900 -84808376561264 76184150993727
-456329417551126 71283894029305 2910866658031124 736002615475706 8195283760566 -4007285207149 -84816491935413 76211110512371
-456195971282155 71198608712785 2909454450462022 737652133270357 8231321558551 -3857633948352 -84824522234021 76237937337066
-456061958085630 71116376110392 2908043288467476 739300525751247 8266926726849 -3711764500385 -84832467839233 76264632474529
-455927388176849 71037115159618 2906633171765549 740947792569891 8302112707787 -3569577995657 -84840329123484 76291196903260
-455792271464005 70960746993462 2905224100067302 742593933399213 8336892530194 -3430978135432 -84848106449788 76317631574411
-455656617557797 70887194881099 2903816073077024 744238947932894 8371278822641 -3295871123834 -84855800172034 76343937412640
-455520435780727 70816384170143 2902409090492444 745882835884750 8405283826254 -3164165603508 -84863410635254 76370115316925
-455383735176099 70748242230465 2901003152004938 747525596988119 8438919407096 -3035772592887 -84870938175899 76396166161357
-455246524516716 70682698399506 2899598257299737 749167230995276 8472197068140 -2910605425030 -84878383122097 76422090795913
-455108812313303 70619683929069 2898194406056114 750807737676856 8505127960848 -2788579687999 -84885745793906 76447890047193
-454970606822655 70559131933533 2896791597947580 752447116821310 8537722896362 -2669613166735 -84893026503554 76473564719145
-454831916055520 70500977339468 2895389832642065 754085368234362 8569992356336 -2553625786393 -84900225555683 76499115593755
-454692747784226 70445156836589 2893989109802096 755722491738491 8601946503394 -2440539557111 -84907343247567 76524543431727
-454553109550062 70391608830051 2892589429084971 757358487172435 8633595191264 -2330278520169 -84914379869346 76549848973132
-454413008670428 70340273394005 2891190790142924 758993354390697 8664947974559 -2222768695513 -84921335704229 76575032938040
-454272452245740 70291092226423 2889793192623288 760627093263075 8696014118250 -2117938030606 -84928211028709 76600096027131
-454131447166127 70244008605132 2888396636168654 762259703674208 8726802606821 -2015716350572 -84935006112761 76625038922288
-453990000117905 70198967345027 2887001120417018 763891185523128 8757322153124 -1916035309610 -84941721220037 76649862287172
-453848117589846 70155914756452 2885606645001934 765521538722835 8787581206945 -1818828343640 -84948356608056 76674566767772
-453705805879243 70114798604690 2884213209552653 767150763199881 8817587963294 -1724030624153 -84954912528386 76699152992946
-453563071097787 70075568070553 2882820813694264 768778858893964 8847350370409 -1631579013235 -84961389226819 76723621574940
-453419919177247 70038173712034 2881429457047828 770405825757539 8876876137520 -1541412019741 -84967786943546 76747973109894
-453276355874978 70002567426991 2880039139230506 772031663755440 8906172742336 -1453469756579 -84974105913318 76772208178326
-453132386779246 69968702416846 2878649859855687 773656372864513 8935247438310 -1367693899098 -84980346365614 76796327345607
-452988017314389 69936533151258 2877261618533112 775279953073260 8964107261647 -1284027644523 -84986508524789 76820331162417
-452843252745806 69906015333754 2875874414868990 776902404381494 8992759038103 -1202415672443 -84992592610229 76844220165191
-452698098184800 69877105868284 2874488248466112 778523726800006 9021209389546 -1122804106300 -84998598836498 76867994876544
-452552558593254 69849762826691 2873103118923969 780143920350240 9049464740315 -1045140475870 -85004527413477 76891655805691
-452406638788167 69823945417050 2871719025838851 781762985063979 9077531323367 -969373680706 -85010378546502 76915203448846
-452260343446043 69799613952867 2870335968803960 783380920983043 9105415186230 -895453954517 -85016152436499 76938638289613
-452113677107146 69776729823113 2868953947409505 784997728158989 9133122196758 -823332830463 -85021849280111 76961960799366
-451966644179612 69755255463068 2867572961242807 786613406652831 9160658048701 -752963107344 -85027469269820 76985171437612
-451819248943440 69735154325955 2866193009888390 788227956534757 9188028267100 -684298816658 -85033012594074 77008270652347
-451671495554354 69716390855341 2864814092928078 789841377883865 9215238213499 -617295190503 -85038479437402 77031258880397
-451523388047542 69698930458283 2863436209941076 791453670787898 9242293090998 -551908630313 -85043869980523 77054136547756
-451374930341278 69682739479208 2862059360504072 793064835342993 9269197949139 -488096676396 -85049184400462 77076904069903
-451226126240437 69667785174496 2860683544191308 794674871653436 9295957688633 -425817978252 -85054422870656 77099561852118
-451076979439887 69654035687750 2859308760574668 796283779831425 9322577065941 -365032265673 -85059585561054 77122110289780
-450927493527788 69641460025742 2857935009223758 797891559996836 9349060697703 -305700320571 -85064672638220 77144549768668
-450777671988782 69630028035006 2856562289705984 799498212277002 9375413065024 -247783949546 -85069684265429 77166880665237
-450627518207080 69619710379068 2855190601586623 801103736806496 9401638517631 -191245957158 -85074620602763 77189103346898
-450477035469462 69610478516295 2853819944428900 802708133726921 9427741277889 -136050119897 -85079481807198 77211218172284
-450326226968174 69602304678338 2852450317794054 804311403186703 9453725444691 -82161160813 -85084268032700 77233225491508
-450175095803743 69595161849167 2851081721241413 805913545340895 9479594997223 -29544724820 -85088979430302 77255125646415
-450023644987699 69589023744675 2849714154328454 807514560350986 9505353798617 21832645373 -85093616148195 77276918970823
-449871877445216 69583864792825 2848347616610872 809114448384712 9531005599473 72003532699 -85098178331803 77298605790759
-449719796017672 69579660114351 2846982107642640 810713209615877 9556554041283 120999668571 -85102666123865 77320186424690
-449567403465122 69576385503969 2845617626976070 812310844224178 9582002659740 168851955116 -85107079664508 77341661183740
-449414702468711 69574017412106 2844254174161872 813907352395034 9607354887940 215590486842 -85111419091323 77363030371908
-449261695632991 69572532927123 2842891748749212 815502734319419 9632614059491 261244571737 -85115684539436 77384294286272
-449108385488189 69571909758019 2841530350285770 817096990193707 9657783411511 305842751823 -85119876141574 77405453217196
-448954774492386 69572126217606 2840169978317786 818690120219510 9682866087545 349412823170 -85123994028138 77426507448521
-448800865033646 69573161206139 2838810632390120 820282124603532 9707865140381 391981855399 -85128038327262 77447457257756
-448646659432063 69574994195395 2837452312046300 821873003557421 9732783534780 433576210669 -85132009164880 77468302916262
-448492159941762 69577605213179 2836095016828570 823462757297626 9757624150119 474221562176 -85135906664786 77489044689428
-448337368752825 69580974828251 2834738746277940 825051386045262 9782389782954 513942912165 -85139730948694 77509682836848
-448182287993168 69585084135668 2833383499934230 826638890025972 9807083149498 552764609479 -85143482136294 77530217612485
-448026919730354 69589914742520 2832029277336120 828225269469800 9831706888028 590710366649 -85147160345311 77550649264834
-447871265973358 69595448754047 2830676078021184 829810524611064 9856263561206 627803276536 -85150765691555 77570978037080
-447715328674268 69601668760150 2829323901525946 831394655688236 9880755658340 664065828539 -85154298288976 77591204167251
-447559109729947 69608557822249 2827972747385906 832977662943819 9905185597567 699519924391 -85157758249718 77611327888366
-447402610983635 69616099460512 2826622615135596 834559546624233 9929555727964 734186893525 -85161145684162 77631349428579
-447245834226506 69624277641426 2825273504308604 836140306979706 9953868331606 768087508057 -85164460700979 77651269011316
-447088781199178 69633076765699 2823925414437622 837719944264162 9978125625549 801241997367 -85167703407176 77671086855416
-446931453593178 69642481656508 2822578345054478 839298458735116 10002329763753 833670062303 -85170873908139 77690803175253
-446773853052362 69652477548046 2821232295690172 840875850653574 10026482838950 865390889013 -85173972307680 77710418180874
-446615981174292 69663050074393 2819887265874914 842452120283930 10050586884451 896423162423 -85176998708076 77729932078114
-446457839511573 69674185258686 2818543255138152 844027267893872 10074643875894 926785079349 -85179953210114 77749345068718
-446299429573146 69685869502581 2817200263008608 845601293754287 10098655732947 956494361279 -85182835913130 77768657350461
-446140752825551 69698089576007 2815858289014310 847174198139172 10122624320949 985568266818 -85185646915046 77787869117256
-445981810694142 69710832607191 2814517332682618 848745981325540 10146551452504 1014023603804 -85188386312410 77806980559263
-445822604564270 69724086072959 2813177393540264 850316643593343 10170438889026 1041876741110 -85191054200432 77825991863002
-445663135782434 69737837789296 2811838471113368 851886185225379 10194288342241 1069143620138 -85193650673022 77844903211446
-445503405657393 69752075902172 2810500564927476 853454606507218 10218101475630 1095839766013 -85196175822819 77863714784130
-445343415461247 69766788878604 2809163674507584 855021907727122 10241879905846 1121980298483 -85198629741231 77882426757242
-445183166430485 69781965497969 2807827799378164 856588089175965 10265625204069 1147579942531 -85201012518462 77901039303720
-445022659767003 69797594843556 2806492939063189 858153151147162 10289338897335 1172653038716 -85203324243549 77919552593343
-444861896639092 69813666294335 2805159093086162 859717093936597 10313022469813 1197213553239 -85205565004389 77937966792817
-444700878182395 69830169516963 2803826260970136 861279917842552 10336677364050 1221275087747 -85207734887768 77956282065865
-444539605500837 69847094457999 2802494442237738 862841623165640 10360304982176 1244850888878 -85209833979397 77974498573310
-444378079667528 69864431336336 2801163636411198 864402210208735 10383906687071 1267953857562 -85211862363930 77992616473152
-444216301725639 69882170635830 2799833843012360 865961679276915 10407483803499 1290596558069 -85213820124999 78010635920652
-444054272689252 69900303098138 2798505061562718 867520030677392 10431037619204 1312791226833 -85215707345239 78028557068404
-443891993544186 69918819715750 2797177291583422 869077264719458 10454569385979 1334549781031 -85217524106312 78046380066413
-443729465248795 69937711725199 2795850532595310 870633381714420 10478080320694 1355883826949 -85219270488932 78064105062164
-443566688734751 69956970600473 2794524784118922 872188381975548 10501571606301 1376804668123 -85220946572893 78081732200694
-443403664907792 69976588046589 2793200045674524 873742265818016 10525044392803 1397323313264 -85222552437087 78099261624658
-443240394648462 69996555993355 2791876316782121 875295033558850 10548499798197 1417450483987 -85224088159533 78116693474395
-443076878812818 70016866589291 2790553596961478 876846685516875 10571938909390 1437196622320 -85225553817395 78134027887996
-442913118233120 70037512195720 2789231885732138 878397222012663 10595362783079 1456571898034 -85226949487004 78151265001361
-442749113718506 70058485381021 2787911182613440 879946643368484 10618772446617 1475586215770 -85228275243882 78168404948262
-442584866055640 70079778915035 2786591487124533 881494949908260 10642168898845 1494249221983 -85229531162761 78185447860399
-442420376009347 70101385763622 2785272798784396 883042141957512 10665553110896 1512570311699 -85230717317600 78202393867463
-442255644323222 70123299083368 2783955117111850 884588219843324 10688926026988 1530558635105 -85231833781609 78219243097184
-442090671720233 70145512216436 2782638441625576 886133183894289 10712288565177 1548223103959 -85232880627266 78235995675389
-441925458903297 70168018685555 2781322771844127 887677034440473 10735641618101 1565572397829 -85233857926334 78252651726054
-441760006555839 70190812189147 2780008107285948 889219771813370 10758986053694 1582614970179 -85234765749879 78269211371352
-441594315342347 70213886596581 2778694447469384 890761396345862 10782322715881 1599359054285 -85235604168290 78285674731705
-441428385908894 70237235943563 2777381791912696 892301908372179 10805652425254 1615812669002 -85236373251292 78302041925832
-441262218883658 70260854427648 2776070140134076 893841308227863 10828975979726 1631983624377 -85237073067966 78318313070792
-441095814877423 70284736403873 2774759491651657 895379596249727 10852294155163 1647879527117 -85237703686760 78334488282034
-440929174484062 70308876380504 2773449845983529 896916772775822 10875607706006 1663507785909 -85238265175510 78350567673436
-440762298281013 70333269014912 2772141202647747 898452838145400 10898917365864 1678875616611 -85238757601450 78366551357351
-440595186829737 70357909109545 2770833561162346 899987792698880 10922223848097 1693990047293 -85239181031232 78382439444647
-440427840676163 70382791608019 2769526921045353 901521636777814 10945527846378 1708857923154 -85239535530934 78398232044748
-440260260351120 70407911591312 2768221281814794 903054370724856 10968830035240 1723485911311 -85239821166079 78413929265672
-440092446370764 70433264274062 2766916642988708 904585994883732 10992131070608 1737880505459 -85240038001643 78429531214069
-439924399236980 70458845000962 2765613004085162 906116509599204 11015431590312 1752048030410 -85240186102076 78445037995260
-439756119437783 70484649243261 2764310364622249 907645915217045 11038732214588 1765994646510 -85240265531304 78460449713271
-439587607447704 70510672595348 2763008724118112 909174212084008 11062033546565 1779726353947 -85240276352753 78475766470866
-439418863728166 70536910771438 2761708082090944 910701400547800 11085336172731 1793248996941 -85240218629351 78490988369586
-439249888727846 70563359602347 2760408438059002 912227480957050 11108640663396 1806568267824 -85240092423545 78506115509777
-439080682883033 70590015032346 2759109791540613 913752453661287 11131947573133 1819689711014 -85239897797312 78521147990625
-436342307494068 71041685359284 2738466716453324 938001657369240 11505584886415 2006735430430 -85227527506611 78748870899840
-433546285223414 71532736790718 2718076914475100 961968842034403 11881681518694 2161837398981 -85197893615338 78952750213376
-430693515650977 72054782105365 2697938430667238 985655502473125 12261369545437 2296881606202 -85151213886989 79133107684434
-427784578083192 72602476351429 2678049327385745 1009063155217276 12645355271659 2419694210043 -85087691157671 79290233449962
-424819851366541 73172447116708 2658407687191877 1032193329467082 13034062689443 2535440541985 -85007517332529 79424396889895
-421799592348621 73762603067317 2639011614607284 1055047561240645 13427725590107 2647540380870 -84910876072630 79535853742146
-418723987827604 74371686400795 2619859237108474 1077627389603186 13826447297597 2758267137678 -84797944637244 79624850811007
-415593189331049 74998982742583 2600948705615022 1099934354259904 14230239788531 2869140410032 -84668895176263 79691629112713
-412407336660727 75644132786941 2582278194637164 1121969994048879 14639049568165 2981183383305 -84523895661332 79736425995603
-409166574012282 76307009770374 2563845902191614 1143735846031031 15052774961963 3095091767576 -84363110577518 79759476580410
-405871061135817 76987639598393 2545650049557826 1165233444977273 15471277796635 3211344782836 -84186701454871 79761014744900
-402520981148254 77686148647012 2527688880923094 1186464323119844 15894391385779 3330278145195 -83994827292027 79741273799723
-399116546058669 78402729547287 2509960662949162 1207430010078500 16321926064426 3452132111197 -83787644906391 79700486952496
-395658000711406 79137618673403 2492463684282700 1228132032901106 16753673087775 3577083132060 -83565309233938 79638887624828
-392145625618757 79891081259663 2475196255025028 1248571916177373 17189407432752 3705264724076 -83327973594098 79556709665811
-388579739001375 80663401498326 2458156706171847 1268751182197381 17628889861055 3836781234239 -83075789930158 79454187491555
-384960698252538 81454875894517 2441343389030552 1288671351135262 18071868484294 3971716918179 -82808909032269 79331556171042
-381288900974063 82265808754150 2424754674620562 1308333941244420 18518079993775 4110141920302 -82527480747836 79189051472376
-377564785685620 83096509070545 2408388953060634 1327740469054746 18967250665444 4252116203330 -82231654182554 79026909879300
-373788832277993 83947288329116 2392244632946100 1346892449565208 19419097215532 4397692117994 -81921577894278 78845368585016
-369961562259470 84818458914960 2376320140718259 1365791396427170 19873327558813 4546916069191 -81597400081172 78644665468391
-366083538829951 85710332916245 2360613920027704 1384438822115274 20329641505184 4699829580605 -81259268765093 78425039056317
-362155366807303 86623221187077 2345124431092966 1402836238083730 20787731419219 4856469958057 -80907331970767 78186728475055
-358177692423472 87557432579942 2329850150055684 1420985154906634 21247282859639 5016870684663 -80541737901111 77929973392746
-354151203003113 88513273288382 2314789568333322 1438887082401469 21707975210243 5181061636490 -80162635108803 77655013954854
-350076626534109 89491046260663 2299941191970332 1456543529735396 22169482310119 5349069177998 -79770172664139 77362090713955
-345954731137083 90491050658574 2285303540988637 1473956005514237 22631473088191 5520916177079 -79364500319062 77051444555077
-341786324439422 91513581344283 2270875148738200 1491126017854304 23093612205302 5696621966546 -78945768667210 76723316617631
-337572252858269 92558928384133 2256654561248474 1508055074437439 23555560705600 5876202270332 -78514129299759 76377948214856
-333313400796244 93627376562164 2242640336581477 1524744682549752 24016976677984 6059669106918 -78069734956807 76015580751592
-329010689753203 94719204898844 2228831044187253 1541196349104700 24477515927643 6247030678699 -77612739674004 75636455641134
-324665077357087 95834686172284 2215225264262467 1557411580651214 24936832657123 6438291253423 -77143298924118 75240814221870
-320277556316781 96974086440476 2201821587112896 1573391883367698 25394580155977 6633451042158 -76661569753207 74828897674325
-315849153299858 98137664563930 2188618612520591 1589138763042749 25850411497711 6832506077082 -76167710911053 74400946939213
-311380927738100 99325671728707 2175614949116481 1604653725043512 26303980242519 7035448091614 -75661882975509 73957202637032
-306873970563791 100538350970290 2162809213759222 1619938274272636 26754941144088 7242264404915 -75144248470400 73497904989713
-302329402879810 101775936699025 2150200030921091 1634993915114780 27202950858637 7452937812409 -74614971976617 73023293744772
-297748374566750 103038654228144 2137786032081742 1649822151373683 27647668654238 7667446483761 -74074220236051 72533608102373
-293132062830361 104326719305505 2125565855130651 1664424486200776 28088757118385 7885763869550 -73522162248006 72029086645678
-288481670692766 105640337650398 2113538143779095 1678802422016340 28525882861719 8107858617800 -72958969357738 71509967274783
-283798425431061 106979704496802 2101701546982497 1692957460424188 28958717215776 8333694501394 -72384815336789 70976487144530
-279083576967013 108345004144628 2090054718374000 1706891102120838 29386936922609 8563230357374 -71799876454770 70428882606397
-274338396211720 109736409520524 2078596315710122 1720604846800119 29810224814120 8796420039018 -71204331542282 69867389154639
-269564173369222 111154081749868 2067325000329349 1734100193054114 30228270478934 9033212381578 -70598362044672 69292241376813
-264762216203151 112598169741650 2056239436624516 1747378638271316 30640770914668 9273551182477 -69982152066327 68703672908733
-259933848270648 114068809787939 2045338291529842 1760441678532820 31047431163479 9517375196704 -69355888405260 68101916393895
-255080407127831 115566125179668 2034620234023449 1773290808507346 31447964928799 9764618148116 -68719760577722 67487203447330
-250203242511206 117090225840486 2024083934646204 1785927521345795 31842095171210 10015208757248 -68073960832636 66859764623807
-245303714499484 118641207980403 2013728065037710 1798353308576037 32229554681477 10269070786196 -67418684155668 66219829390271
-240383191660323 120219153770948 2003551297490243 1810569659998520 32610086628805 10526123101039 -66754128262751 65567626102337
-235443049186540 121824131043543 1993552304521416 1822578063583264 32983445082470 10786279752200 -66080493582958 64903381984643
-230484667026408 123456193012751 1983729758466338 1834380005368712 33349395505054 11049450073037 -65397983230619 64227323114791
-225509428012632 125115378025999 1974082331089981 1845976969362860 33707715215582 11315538796879 -64706802966620 63539674410622
-220518715994623 126801709341332 1964608693220472 1857370437447018 34058193820992 11584446192614 -64007161148866 62840659620487
-215513913978663 128515194934680 1955307514403956 1868561889282472 34400633614441 11856068218825 -63299268671936 62130501316175
-210496402280541 130255827338023 1946177462581659 1879552802220277 34734849939077 12130296696375 -62583338895973 61409420888135
-205467556695181 132023583509759 1937217203789732 1890344651214305 35060671516031 12407019499209 -61859587564922 60677638542599
-200428746687733 133818424738470 1928425401882400 1900938908737652 35377940735493 12686120763055 -61128232714260 59935373300212
-195381333610529 135640296581169 1919800718278910 1911337044702410 35686513909896 12967481111550 -60389494568409 59182842995742
-190326668950213 137489128836971 1911341811734689 1921540526382750 35986261488342 13250977899230 -59643595428049 58420264278470
-185266092609236 139364835557017 1903047338137104 1931550818341246 36277068231572 13536485470696 -58890759547636 57647852612825
-180200931225830 141267315091310 1894915950326115 1941369382358246 36558833346925 13823875435144 -58131213003419 56865822278859
-175132496536386 143196450173007 1886946297940085 1950997677364116 36831470582894 14113016955331 -57365183552341 56074386372148
-170062083784063 145152108040500 1879137027286918 1960437159374083 37094908283024 14403777049955 -56592900482215 55273756802741
-164990970177262 147134140597509 1871486781240659 1969689281425401 37349089399103 14696020908304 -55814594453640 54464144292754
-159920413401437 149142384611189 1863994199163576 1978755493516500 37593971463717 14989612215923 -55030497334135 53645758372285
-154851650187531 151176661948122 1856657916853733 1987637242547759 37829526522438 15284413489981 -54240842025018 52818807373298
-149785894940107 153236779847858 1849476566517938 1996335972263517 38055741026077 15580286422900 -53445862281600 51983498421191
-144724338428049 155322531233500 1842448776769898 2004853123194925 38272615683593 15877092232752 -52645792527283 51140037423762
-139668146540479 157433695058653 1835573172653357 2013190132603199 38480165276430 16174692018857 -51840867662194 50288629057369
-134618459110296 159570036689876 1828848375689887 2021348434422863 38678418435204 16472947120964 -51031322867000 49429476750049
-129576388807519 161731308323605 1822273003950961 2029329459204534 38867417379848 16771719480328 -50217393402600 48562782661474
-124543020104330 163917249436337 1815845672153839 2037134634056828 39047217624446 17070872001006 -49399314406368 47688747659605
-119519408313510 166127587266703 1809564991780751 2044765382586951 39217887648173 17370268909624 -48577320685684 46807571293980
-114506578701629 168362037327913 1803429571220774 2052223124839574 39379508533888 17669776111901 -47751646509468 45919451765586
-109505525678153 170620303948877 1797438015933750 2059509277233585 39532173576056 17969261544206 -46922525398463 45024585893354
-104517212061299 172902080842200 1791588928635507 2066625252496346 39675987859828 18268595518434 -46090189914997 44123169077282
-99542568421249 175207051697082 1785880909503620 2073572459595114 39811067813200 18567651058539 -45254871452979 43215395258327
-94582492501003 177534890795072 1780312556402842 2080352303665296 39937540734304 18866304227095 -44416800028856 42301456875141
-89637848714940 179885263646484 1774882465129326 2086966185935246 40055544295956 19164434440321 -43576204074262 41381544817869
-84709467724839 182257827645212 1769589229672688 2093415503647366 40165226029702 19461924770078 -42733310231086 40455848379165
-79798146092852 184652232739604 1764431442494916 2099701649975290 40266742791638 19758662231424 -41888343149640 39524555202695
-74904646010698 187068122116969 1759407694825085 2105826013936960 40360260212368 20054538054412 -41041525290628 38587851229366
-70029695104031 189505132899256 1754516576968832 2111789980303492 40445952133474 20349447938923 -40193076731553 37645920641584
-65173986310739 191962896847429 1749756678631454 2117594929503706 40524000032946 20643292291431 -39343214978208 36698945805855
-60338177831665 194441041071996 1745126589253529 2123242237524299 40594592441981 20935976442726 -38492154781823 35747107214050
-55522893152041 196939188747199 1740624898357902 2128733275805639 40657924355591 21227410845749 -37640107962456 34790583423700
-50728721131662 199456959826349 1736250195906867 2134069411133218 40714196639444 21517511252814 -36787283239133 33829550997672
-45956216161694 201993971755845 1732001072668371 2139252005524852 40763615435304 21806198871653 -35933886067237 32864184443594
-41205898385752 204549840185430 1727876120590062 2144282416113733 40806391567425 22093400499832 -35080118483570 31894656153422
-36478253982769 207124179672331 1723873933179992 2149161995027510 40842739952166 22379048637257 -34226178959512 30921136343497
-31773735508977 209716604376960 1719993105892809 2153892089263572 40872879013041 22663081576599 -33372262262607 29943792995497
-27092762296199 212326728747984 1716232236520252 2158474040560783 40897030103311 22945443471632 -32518559326912 28962791798627
-22435720903529 214954168194621 1712589925584820 2162909185267922 40915416938170 23226084383609 -31665257132337 27978296093421
-17802965619362 217598539744163 1709064776735465 2167198854209118 40928265038404 23504960305923 -30812538593226 26990466817497
-13194819010638 220259462682823 1705655397144198 2171344372546613 40935801187365 23782033167436 -29960582456321 25999462453592
-8611572516115 222936559178146 1702360397902544 2175347059641182 40938252902905 24057270814992 -29109563208243 25005438980203
-4053487080403 225629454881326 1699178394416776 2179208228910577 40935847925830 24330646975717 -28259650992559 24008549825115
479206174522 228337779507963 1696108006800929 2182929187686386 40928813726279 24602141199842 -27411011536475 23008945822087
4986305243647 231061167395878 1693147860266607 2186511237069683 40917377029295 24871738784865 -26563806087124 22006775170959
9467636502411 233799258038798 1690296585508662 2189955671785899 40901763360700 25139430681970 -25718191357414 21002183401377
13923053942648 236551696594867 1687552819085846 2193263780039302 40882196614248 25405213385674 -24874319481330 19995313340357
18352438384289 239318134369061 1684915203795592 2196436843367512 40858898640896 25669088807780 -24032337978554 18986305083837
22755696666027 242098229268776 1682382389042150 2199476136496480 40832088860833 25931064136718 -23192389728238 17975295972369
27132760818159 244891646231997 1679953031197310 2202382927196328 40801983898837 26191151683464 -22354612951738 16962420571058
31483587220696 247698057627592 1677625793953034 2205158476138456 40768797243317 26449368715198 -21519141204052 15947810653838
35808155749783 250517143627431 1675399348665360 2207804036754350 40732738929292 26705737277936 -20686103373723 14931595192138
40106468915369 253348592550194 1673272374688986 2210320855096435 40694015245427 26960284009354 -19855623690913 13913900347979
44378550992969 256192101176822 1671243559702013 2212710169701388 40652828465097 27213039943057 -19027821743337 12894849471491
48624447152240 259047375037741 1669311600020348 2214973211456255 40609376601338 27464040305490 -18202812499730 11874563102852
52844222584991 261914128672098 1667475200901369 2217111203467719 40563853185424 27713324306736 -17380706340506 10853158978590
57037961635115 264792085859356 1665733076836458 2219125360934850 40516447068717 27960934926370 -16561609095247 9830752042191
61205766932792 267680979823727 1664083951832095 2221016891025638 40467342247293 28206918695541 -15745622086649 8807454458929
65347758535194 270580553412003 1662526559679230 2222786992757589 40416717708812 28451325476390 -14932842180556 7783375634809
69464073075778 273490559245464 1661059644210726 2224436856882662 40364747300968 28694208239892 -14123361841683 6758622239510
73554862924111 276410759846607 1659681959546696 2225967665776758 40311599620808 28935622843145 -13317269194663 5733298233186
77620295358038 279340927741525 1658392270327602 2227380593333993 40257437924121 29175627807071 -12514648089998 4707504896973
81660551749851 282280845538850 1657189351935038 2228676804865942 40202420054076 29414284095448 -11715578174559 3681340867055
85675826767990 285230305986197 1656071990700166 2229857457006003 40146698388185 29651654896123 -10920134966229 2654902172098
89666327595665 288189112005153 1655038984099790 2230923697619039 40090419802679 29887805405176 -10128389932315 1628282273890
93632273167638 291157076705843 1654089140940125 2231876665716389 40033725653328 30122802614779 -9340410571367 601572110992
97573893426292 294134023382183 1653221281528320 2232717491376357 39976751771699 30356715105369 -8556260498022 -425139854785
101491428597973 297119785488936 1652434237831867 2233447295670228 39919628475863 30589612842737 -7775999530542 -1451767589276
105385128490457 300114206601722 1651726853626009 2234067190593858 39862480594516 30821566980535 -6999683780681 -2478227434405
109255251812298 303117140361134 1651097984629349 2234578279004856 39805427503500 31052649668647 -6227365745577 -3504438054406
113102065514664 306128450402138 1650546498627837 2234981654565347 39748583173710 31282933867801 -5459094401326 -4530320379967
116925844156192 309148010269912 1650071275587362 2235278401690295 39692056229356 31512493170731 -4694915297959 -5555797550531
120726869291267 312175703323306 1649671207755209 2235469595501338 39635950015606 31741401630136 -3934870655524 -6580794854899
124505428882031 315211422627067 1649345199750626 2235556301786062 39580362674604 31969733593632 -3178999461002 -7605239670351
128261816734359 318255070833987 1649092168644811 2235539576962636 39525387228933 32197563545807 -2427337565810 -8629061400422
131996331957925 321306560058086 1648911044030596 2235420468049700 39471111671554 32424965957469 -1679917783640 -9652191411538
135709278450421 324365811739951 1648800768082167 2235200012641384 39417619061344 32652015142092 -936769988424 -10674562968631
139400964405919 327432756505311 1648760295605136 2234879238887330 39364987623345 32878785119443 -197921212206 -11696111169913
143071701847294 330507334017892 1648788594077310 2234459165477549 39313290852876 33105349486297 536604257254 -12716772880939
146721806182565 333589492827610 1648884643680507 2233940801631976 39262597622708 33331781294130 1266784779332 -13736486668079
150351595784983 336679190215071 1649047437323776 2233325147094510 39212972292519 33558152933630 1992601263995 -14755192731543
153961391596605 339776392033365 1649275980658385 2232613192131384 39164474819893 33784536025820 2714037076003 -15772832838044
157551516755111 342881072548097 1649569292084949 2231805917533641 39117160872162 34011001319567 3431077939984 -16789350253220
161122296243533 345993214276543 1649926402753066 2230904294623509 39071081938408 34237618595213 4143711846499 -17804689673888
164674056562575 349112807826826 1650346356553842 2229909285264469 39026285441016 34464456574040 4851928959180 -18818797160215
168207125425173 352239851737954 1650828210105682 2228821841874762 38982814846156 34691582833248 5555721523030 -19831620067872
171721831472920 355374352321522 1651371032733719 2227642907444116 38940709772635 34919063726111 6255083773954 -20843106980225
175218504013987 358516323505895 1651973906443272 2226373415553444 38900006098590 35146964306955 6950011849576 -21853207640604
178697472782149 361665786683615 1652635925887700 2225014290397242 38860736065514 35375348260571 7640503701371 -22861872884684
182159067716556 364822770562775 1653356198331038 2223566446808457 38822928379132 35604277835684 8326559008157 -23869054573003
185603618761860 367987311023089 1654133843605784 2222030790285519 38786608306695 35833813782058 9008179090952 -24874705523626
189031455688348 371159450977350 1654967994066214 2220408217021296 38751797770244 36064015290826 9685366829207 -25878779444940
192442907931745 374339240238966 1655857794537608 2218699613933667 38718515435469 36294939937604 10358126578408 -26881230868591
195838304452363 377526735396248 1656802402261738 2216905858697427 38686776795755 36526643627954 11026464089026 -27882015082525
199217973613308 380721999694118 1657800986839006 2215027819777240 38656594251065 36759180544740 11690386426791 -28881088064092
202582243077493 383925102923903 1658852730167586 2213066356461307 38627977181311 36992603096917 12349901894256 -29878406413191
205931439723235 387136121321870 1659956826379952 2211022318895468 38600932013865 37226961869276 13005019953603 -30873927285369
209265889578262 390355137477190 1661112481777140 2208896548117382 38575462284892 37462305572678 13655751150627 -31867608324837
212585917772010 393582240249998 1662318914761118 2206689876090478 38551568694177 37698680994276 14302107039846 -32859407597303
215891848506125 396817524700254 1663575355765642 2204403125737312 38529249153142 37936132947238 14944100110660 -33849283522534
219184005043179 400061092028138 1664881047185935 2202037110971986 38508498825719 38174704219452 15581743714467 -34837194806564
222462709713637 403313049526704 1666235243307593 2199592636731252 38489310161775 38414435520712 16215051992663 -35823100373410
225728283941217 406573510547625 1667637210235062 2197070499003912 38471672922767 38655365427839 16844039805410 -36806959296196
228981048286841 409842594480816 1669086225820078 2194471484858116 38455574199298 38897530327204 17468722661083 -37788730727528
232221322511479 413120426748862 1670581579590458 2191796372466134 38440998420225 39140964354096 18089116646266 -38768373828992
235449425658277 416407138817176 1672122572679603 2189045931126154 38427927352978 39385699328362 18705238356180 -39745847699598
238665676154452 419702868220924 1673708517757156 2186220921280640 38416340094721 39631764685730 19317104825414 -40721111303006
241870391933587 423007758609815 1675338738961184 2183322094530757 38406213053950 39879187404203 19924733458817 -41694123393342
245063890579034 426321959811952 1677012571832331 2180350193646331 38397519922132 40127991924902 20528141962403 -42664842439412
248246489489307 429645627918068 1678729363250377 2177305952570794 38390231634938 40378200066684 21127348274109 -43633226547083
251418506066484 432978925387559 1680488471373648 2174190096420506 38384316322595 40629830933880 21722370494244 -44599233379613
254580257928798 436322021177898 1682289265581777 2171003341477822 38379739248867 40882900816413 22313226815455 -45562820075684
257732063148778 439675090899140 1684131126422291 2167746395177221 38376462738108 41137423081570 22899935452011 -46523943164859
260874240518499 443038316995431 1686013445561579 2164419956083740 38374446089815 41393408056636 23482514568228 -47482558480200
264007109843724 446411888955603 1687935625740786 2161024713862943 38373645480049 41650862901580 24060982205811 -48438621067731
267130992268944 449796003555181 1689897080737237 2157561349241532 38374013849054 41909791470913 24635356209905 -49392085092435
270246210635607 453190865132350 1691897235332032 2154030533957683 38375500774329 42170194163827 25205654153618 -50342903740436
273353089876104 456596685900728 1693935525284491 2150432930700080 38378052328385 42432067761630 25771893260774 -51291029117006
276451957446414 460013686302090 1696011397314193 2146769193034538 38381610920312 42695405251485 26334090326643 -52236412140006
279543143800667 463442095402520 1698124309091397 2143039965316998 38386115120270 42960195635345 26892261636358 -53179002428343
282626982911273 466882151335875 1700273729236719 2139245882591584 38391499465878 43226423722976 27446422880763 -54118748185005
285703812838730 470334101798877 1702459137330996 2135387570472245 38397694249465 43494069907823 27996589069357 -55055596074209
288773976355705 473798204602598 1704680023936352 2131465645006410 38404625285014 43763109924457 28542774440023 -55989491092147
291837821630529 477274728285699 1706935890629597 2127480712518892 38412213653578 44033514586231 29084992365216 -56920376430801
294895702975868 480763952795333 1709226250049168 2123433369434118 38420375425820 44305249501684 29623255254226 -57848193334270
297947981669035 484266170242359 1711550625956950 2119324202074548 38429021360261 44578274768171 30157574451153 -58772880946980
300995026851138 487781685738224 1713908553316463 2115153786432962 38438056575705 44852544641073 30687960128188 -59694376153153
304037216513174 491310818321766 1716299578389016 2110922687915988 38447380196180 45128007176847 31214421173763 -60612613406834
307074938578094 494853901985133 1718723258849640 2106631461056037 38456884966646 45404603848087 31736965075144 -61527524551750
310108592088986 498411286809098 1721179163924751 2102280649188440 38466456837587 45682269128631 32255597794958 -62439038630228
313138588514734 501983340219276 1723666874553752 2097870784090286 38475974516463 45960930046650 32770323641178 -63347081680326
316165353185866 505570448376098 1726185983576979 2093402385577038 38485308983885 46240505703526 33281145130019 -64251576520323
319189326874894 509173017712981 1728736095952693 2088875961052588 38494322972213 46520906756209 33788062841187 -65152442519614
322210967537134 512791476638820 1731316829006092 2084292005007917 38502870404156 46802034860605 34291075264886 -66049595355026
325230752230035 516426277422961 1733927812713676 2079650998462973 38510795788771 47083782073420 34790178639958 -66942946751494
328249179231214 520077898282974 1736568690026664 2074953408345782 38517933572139 47366030209760 35285366782493 -67832404205992
331266770377953 523746845698129 1739239117237577 2070199686802081 38524107439793 47648650153638 35776630904226 -68717870693529
334284073653759 527433656974266 1741938764394607 2065390270428015 38529129567860 47931501118418 36263959419974 -69599244353953
337301666050843 531138903089043 1744667315768915 2060525579417527 38532799819662 48214429854094 36747337743369 -70476418158250
340320156741040 534863191850176 1747424470380616 2055606016615094 38534904884400 48497269798180 37226748070061 -71349279552928
343340190591909 538607171403496 1750209942589890 2050631966463325 38535217354349 48779840166861 37702169147588 -72217710081027
346362452069512 542371534132369 1753023462760480 2045603793833668 38533494736847 49061944982953 38173576031004 -73081584978182
349387669574815 546157020995477 1755864778003656 2040521842727027 38529478397191 49343372037147 38640939823388 -73940772742129
352416620266904 549964426356117 1758733653011813 2035386434829459 38522892428403 49623891778903 39104227400281 -74795134673914
355450135433287 553794603363240 1761629870991930 2030197867906244 38513442443704 49903256133345 39563401117089 -75644524389039
358489106475750 557648469952576 1764553234710482 2024956414015529 38500814287363 50181197240470 40018418498448 -76488787296644
361534491589559 561527015545403 1767503567662834 2019662317520328 38484672659525 50457426113024 40469231908552 -77327760044776
364587323224596 565431308533216 1770480715381856 2014315792874907 38464659650473 50731631209416 40915788201388 -78161269929708
367648716429364 569362504648746 1773484546902395 2008917022158467 38440393179766 51003476918231 41358028349856 -78989134267188
370719878193110 573321856337910 1776514956400490 2003466152325415 38411465335576 51272601950996 41795887052722 -79811159723435
373802117917840 577310723263504 1779571865028666 1997963292137447 38377440609613 51538617640193 42229292318370 -80627141603608
376896859171083 581330584090279 1782655222971611 1992408508737899 38337854022981 51801106139795 42658165024351 -81436863095439
380005652892483 585383049722805 1785765011749810 1986801823823428 38292209138412 52059618526084 43082418451758 -82240094465631
383130192253089 589469878192813 1788901246802561 1981143209361812 38239975954402 52313672797057 43501957793510 -83036592206599
386272329396273 593592991422098 1792063980386214 1975432582797432 38180588676945 52562751769466 43916679635716 -83826098131054
389434094324346 597754494121350 1795253304828576 1969669801677655 38113443364721 52806300873339 44326471411390 -84608338411937
392617716236067 601956695125324 1798469356186338 1963854657623632 38037895443858 53043725844953 44731210825925 -85383022565134
395825647668558 606202131511670 1801712318359253 1957986869557753 37953257088650 53274390320396 45130765253879 -86149842372424
399060591853978 610493595905843 1804982427722783 1952066076086886 37858794464899 53497613333394 45524991106888 -86908470742074
402325533768482 614834167439373 1808279978350266 1946091826925165 37753724832875 53712666722776 45913733172691 -87658560504478
405623775430486 619227246905391 1811605327906556 1940063573222132 37637213507172 53918772456967 46296823925640 -88399743140243
408958976099710 623676596746038 1814958904307882 1933980656640910 37508370670964 54115099885250 46674082809351 -89131627438075
412335198141070 628186386614157 1818341213257749 1927842297006178 37366248042308 54300762928175 47045315492637 -89853798079780
415756959452134 632761245380196 1821752846786446 1921647578312307 37209835390065 54474817222586 47410313100309 -90565814149606
419229293514431 637406320608864 1825194492942766 1915395432847067 37038056896689 54636257240121 47768851421053 -91267207564989
422757818323680 642127346714592 1828666946811542 1909084623144742 36849767364326 54784013401973 48120690095213 -91957481425543
426348815689475 646930723227034 1832171123060338 1902713721432788 36643748259324 54916949216968 48465571786095 -92636108276733
430009322681098 651823604866680 1835708070254341 1896281086176525 36418703587975 55033858474819 48803221339275 -93302528284089
433747237345074 656814005457111 1839278987221229 1889784835254490 36173255592906 55133462531647 49133344935358 -93956147312989
437571441247803 661910918098607 1842885241799504 1883222815210112 35905940254462 55214407730570 49455629242735 -94596334907772
441491941923120 667124454515792 1846528392366287 1876592565919597 35615202574206 55275263006270 49769740578128 -95222422162205
445520038956277 672466007092563 1850210212616784 1869891279886722 35299391607457 55314517729025 50075324084037 -95833699470827
449668518246195 677948437850637 1853932720160734 1863115755216531 34956755197654 55330579850485 50372002933717 -96429414147270
453951880001396 683586299551941 1857698209615721 1856262341123980 34585434345983 55321774420594 50659377575872 -97008767890833
458386607299665 689396095260201 1861509291018718 1849326874590239 34183457123316 55286342552188 50937025033038 -97570914076087
462991483654137 695396584149199 1865368934553223 1842304606475390 33748731995835 55222440916843 51204498269361 -98114954831217
467787970081534 701609143181674 1869280522809285 1835190115014040 33279040387658 55128141862230 51461325645402 -98639937858624
472800654798854 708058196619539 1873247912070546 1827977204136722 32772028239126 55001434247235 51707010479429 -99144852934489
478057792068632 714771728318662 1877275504472984 1820658783443514 32225196232550 54840225095997 51941030736480 -99628628001219
483591951122723 721781895619698 1881368333327160 1813226725864796 31635888240483 54642342175259 52162838868025 -100090124735459
489440801867747 729125768656266 1885532164470176 1805671698019920 31001277394262 54405537600404 52371861826318 -100528133431654
495648071693233 736846225455031 1889773617257274 1797982956948244 30318348958070 54127492573318 52567501278067 -100941366982361
502264717839226 744993041841566 1894100309773741 1790148105128178 29583878905221 53805823348702 52749134041608 -101328453655339
509350373384170 753624226648525 1898521034125879 1782152793363505 28794406699563 53438088513087 52916112769703 -101687928254539
516975143341618 762807668116059 1903045969368038 1773980357981920 27946200243363 53021797640615 53067766895549 -102018221094015
525221852559556 772623178197449 1907686941901035 1765611374542330 27035210202633 52554421358489 53203403851217 -102317643990411
534188881945894 783165049919278 1912457746265494 1757023104424718 26057009870788 52033402808561 53322310553518 -102584372161160
543993778195524 794545282168192 1917374543485607 1748188802602360 25006715246896 51456170422664 53423755129026 -102816420456460
554777890932075 806897680947155 1922456359985576 1739076843560190 23878877880753 50820151826564 53506988812448 -103011611683577
555488135293396 807705491956633 1922779945671246 1738497304636913 23805677194398 50778390252047 53511568899573 -103022533733554
556202907361741 808517761217096 1923104268558612 1737916526499935 23732148236708 50736388418640 53516074683145 -103033301859975
556922253845597 809334532447942 1923429334714785 1737334498985755 23658289386802 50694145705001 53520505974708 -103043915435572
557646222039761 810155849895352 1923755150273679 1736751211815400 23584099009700 50651661490257 53524862585608 -103054373828527
558374859834213 810981758339909 1924081721436897 1736166654592822 23509575456101 50608935154020 53529144326996 -103064676402399
559108215723152 811812303104360 1924409054474640 1735580816803267 23434717062145 50565966076395 53533351009831 -103074822516059
559846338814190 812647530061490 1924737155726633 1734993687811616 23359522149181 50522753638003 53537482444877 -103084811523614
560589278837716 813487485642152 1925066031603055 1734405256860698 23283989023527 50479297219988 53541538442710 -103094642774342
561337086156421 814332216843418 1925395688585496 1733815513069578 23208115976219 50435596204033 53545518813715 -103104315612614
562089811775002 815181771236881 1925726133227925 1733224445431809 23131901282765 50391649972374 53549423368088 -103113829377822
562847507350037 816036196977098 1926057372157671 1732632042813660 23055343202885 50347457907814 53553251915841 -103123183404298
563610225200043 816895542810174 1926389412076426 1732038293952309 22978439980253 50303019393737 53557004266796 -103132377021241
564378018315714 817759858082504 1926722259761256 1731443187454009 22901189842227 50258333814119 53560680230595 -103141409552634
565150940370350 818629192749657 1927055922065642 1730846711792220 22823590999578 50213400553546 53564279616693 -103150280317166
565929045730469 819503597385423 1927390405920524 1730248855305708 22745641646215 50168218997222 53567802234365 -103158988628142
566712389466620 820383123191014 1927725718335370 1729649606196614 22667339958897 50122788530987 53571247892702 -103167533793408
567501027364398 821267822004428 1928061866399262 1729048952528486 22588684096945 50077108541326 53574616400618 -103175915115253
568295015935651 822157746309978 1928398857282001 1728446882224277 22509672201947 50031178415386 53577907566844 -103184131890331
569094412429904 823052949247985 1928736698235227 1727843383064311 22430302397459 49984997540986 53581121199936 -103192183409563
569899274845995 823953484624646 1929075396593562 1727238442684211 22350572788691 49938565306631 53584257108268 -103200068958046
570709661943917 824859406922079 1929414959775766 1726632048572788 22270481462199 49891881101523 53587315100039 -103207787814963
571525633256894 825770771308540 1929755395285923 1726024188069899 22190026485559 49844944315577 53590294983272 -103215339253480
572347249103673 826687633648826 1930096710714637 1725414848364259 22109205907045 49797754339430 53593196565812 -103222722540652
573174570601055 827610050514861 1930438913740252 1724804016491220 22028017755289 49750310564453 53596019655330 -103229936937320
574007659676649 828538079196479 1930782012130094 1724191679330512 21946460038943 49702612382767 53598764059320 -103236981698009
574846579081883 829471777712388 1931126013741736 1723577823603931 21864530746330 49654659187248 53601429585102 -103243856070822
575691392405246 830411204821343 1931470926524276 1722962435873005 21782227845087 49606450371545 53604016039822 -103250559297334
576542164085788 831356420033510 1931816758519650 1722345502536601 21699549281803 49557985330089 53606523230450 -103257090612480
577398959426879 832307483622048 1932163517863954 1721727009828495 21616492981644 49509263458103 53608950963780 -103263449244445
578261844610223 833264456634889 1932511212788802 1721106943814901 21533056847981 49460284151613 53611299046435 -103269634414546
579130886710147 834227400906738 1932859851622696 1720485290391951 21449238761995 49411046807461 53613567284860 -103275645337120
580006153708157 835196379071292 1933209442792428 1719862035283128 21365036582286 49361550823313 53615755485325 -103281481219397
580887714507781 836171454573679 1933559994824502 1719237164036656 21280448144471 49311795597670 53617863453925 -103287141261383
581775638949692 837152691683130 1933911516346585 1718610662022839 21195471260764 49261780529880 53619890996579 -103292624655735
582669997827127 838140155505877 1934264016088978 1717982514431355 21110103719563 49211505020142 53621837919028 -103297930587626
583570862901602 839133911998296 1934617502886118 1717352706268491 21024343285016 49160968469522 53623704026835 -103303058234622
584478306918936 840134027980287 1934971985678102 1716721222354338 20938187696579 49110170279957 53625489125387 -103308006766545
585392403625580 841140571148904 1935327473512244 1716088047319925 20851634668570 49059109854267 53627193019889 -103312775345335
586313227785278 842153610092237 1935683975544657 1715453165604307 20764681889711 49007786596161 53628815515365 -103317363124909
587240855196038 843173214303555 1936041501041855 1714816561451589 20677327022655 48956199910246 53630356416658 -103321769251022
588175362707450 844199454195709 1936400059382400 1714178218907904 20589567703509 48904349202034 53631815528426 -103325992861118
589116828238342 845232401115809 1936759660058564 1713538121818328 20501401541346 48852233877952 53633192655142 -103330033084178
590065330794776 846272127360171 1937120312678032 1712896253823737 20412826117703 48799853345343 53634487601094 -103333889040573
591020950488413 847318706189553 1937482026965624 1712252598357608 20323838986069 48747207012479 53635700170377 -103337559841898
591983768555238 848372211844667 1937844812765061 1711607138642754 20234437671364 48694294288562 53636830166897 -103341044590821
592953867374656 849432719561996 1938208680040751 1710959857688001 20144619669406 48641114583734 53637877394366 -103344342380914
593931330488968 850500305589906 1938573638879619 1710310738284802 20054382446363 48587667309077 53638841656299 -103347452296486
594916242623248 851575047205059 1938939699492961 1709659763003779 19963723438195 48533951876622 53639722756014 -103350373412410
595908689705607 852657022729150 1939306872218337 1709006914191206 19872640050089 48479967699349 53640520496625 -103353104793952
596908758887870 853746311545957 1939675167521499 1708352173965419 19781129655868 48425714191196 53641234681041 -103355645496584
597916538566674 854842994118715 1940044595998351 1707695524213163 19689189597402 48371190767055 53641865111965 -103357994565809
598932118404988 855947152007833 1940415168376951 1707036946585857 19596817183996 48316396842781 53642411591884 -103360151036964
599955589354079 857058867888943 1940786895519543 1706376422495797 19504009691769 48261331835190 53642873923074 -103362113935032
600987043675910 858178225571306 1941159788424634 1705713933112278 19410764363014 48205995162061 53643251907586 -103363882274447
602026574966016 859305310016566 1941533858229106 1705049459357642 19317078405552 48150386242136 53643545347252 -103365455058887
603074278176832 860440207357877 1941909116210367 1704382981903249 19222948992062 48094504495122 53643754043670 -103366831281070
604130249641510 861583004919397 1942285573788544 1703714481165364 19128373259402 48038349341687 53643877798209 -103368009922544
605194587098226 862733791236163 1942663242528719 1703043937300970 19033348307915 47981920203462 53643916411996 -103368989953468
606267389714984 863892656074359 1943042134143203 1702371330203488 18937871200712 47925216503033 53643869685916 -103369770332392
607348758114938 865059690451977 1943422260493858 1701696639498422 18841938962950 47868237663947 53643737420603 -103370350006030
608438794402245 866234986659889 1943803633594460 1701019844538908 18745548581085 47810983110698 53643519416436 -103370727909028
609537602188450 867418638283333 1944186265613108 1700340924401174 18648697002106 47753452268729 53643215473530 -103370902963725
610645286619424 868610740223824 1944570168874680 1699659857879920 18551381132765 47695644564424 53642825391732 -103370874079911
611761954402873 869811388721502 1944955355863334 1698976623483588 18453597838772 47637559425102 53642348970616 -103370640154576
612887713836415 871020681377924 1945341839225065 1698291199429543 18355343943981 47579196279009 53641786009468 -103370200071658
614022674836260 872238717179306 1945729631770295 1697603563639164 18256616229561 47520554555307 53641136307287 -103369552701775
615166948966490 873465596520241 1946118746476534 1696913693732822 18157411433136 47461633684070 53640399662770 -103368696901966
616320649468963 874701421227882 1946509196491078 1696221567024756 18057726247916 47402433096270 53639575874309 -103367631515407
617483891293850 875946294586620 1946900995133764 1695527160517859 17957557321800 47342952223764 53638664739978 -103366355371140
618656791130832 877200321363250 1947294155899782 1694830450898333 17856901256466 47283190499284 53637666057525 -103364867283774
619839467440949 878463607832660 1947688692462539 1694131414530254 17755754606430 47223147356420 53636579624366 -103363166053202
621032040489151 879736261804026 1948084618676581 1693430027450011 17654113878091 47162822229608 53635405237566 -103361250464287
622234632377536 881018392647554 1948481948580570 1692726265360634 17551975528753 47102214554108 53634142693837 -103359119286562
623447367079310 882310111321756 1948880696400328 1692020103626003 17449335965615 47041323765994 53632791789524 -103356771273907
624670370473484 883611530401291 1949280876551930 1691311517264938 17346191544751 46980149302127 53631352320592 -103354205164226
625903770380320 884922764105373 1949682503644870 1690600480945156 17242538570052 46918690600137 53629824082614 -103351419679112
627147696597555 886243928326767 1950085592485286 1689886968977113 17138373292157 46856947098401 53628206870761 -103348413523511
628402280937407 887575140661378 1950490158079244 1689170955307701 17033691907342 46794918236018 53626500479785 -103345185385362
629667657264400 888916520438457 1950896215636104 1688452413513826 16928490556400 46732603452786 53624704704010 -103341733935251
630943961534016 890268188751432 1951303780571934 1687731316795835 16822765323480 46670002189171 53622819337311 -103338057826030
632231331832197 891630268489372 1951712868513014 1687007637970816 16716512234906 46607113886279 53620844173107 -103334155692452
633529908415721 893002884369124 1952123495299394 1686281349465738 16609727257964 46543937985826 53618779004339 -103330026150776
634839833753474 894386162968103 1952535676988536 1685552423310462 16502406299663 46480473930105 53616623623456 -103325667798376
636161252568638 895780232757781 1952949429859025 1684820831130580 16394545205463 46416721161951 53614377822398 -103321079213332
637494311881816 897185224137877 1953364770414363 1684086544140120 16286139757971 46352679124702 53612041392581 -103316258954016
638839161055123 898601269471267 1953781715386834 1683349533134076 16177185675612 46288347262165 53609614124874 -103311205558663
640195951837269 900028503119632 1954200281741453 1682609768480782 16067678611260 46223725018569 53607095809583 -103305917544932
641564838409649 901467061479859 1954620486679996 1681867220114117 15957614150838 46158811838524 53604486236429 -103300393409461
642945977433473 902917083021221 1955042347645118 1681121857525541 15846987811885 46093607166976 53601785194532 -103294631627404
644339528097966 904378708323344 1955465882324552 1680373649755954 15735795042088 46028110449155 53598992472384 -103288630651958
645745652169655 905852080114987 1955891108655400 1679622565387372 15624031217775 45962321130529 53596107857830 -103282388913881
647164514042783 907337343313651 1956318044828511 1678868572534422 15511691642372 45896238656744 53593131138043 -103275904820991
648596280790863 908834645066043 1956746709292960 1678111638835652 15398771544825 45829862473572 53590062099504 -103269176757660
650041122219420 910344134789406 1957177120760607 1677351731444630 15285266077976 45763192026851 53586900527971 -103262203084291
651499210919943 911865964213746 1957609298210772 1676588817020867 15171170316904 45696226762418 53583646208458 -103254982136778
652970722325066 913400287424968 1958043260894994 1675822861720516 15056479257223 45628966126049 53580298925205 -103247512225960
654455834765038 914947260908956 1958479028341902 1675053831186871 14941187813336 45561409563384 53576858461651 -103239791637051
655954729525484 916507043596608 1958916620362188 1674281690540652 14825290816648 45493556519859 53573324600408 -103231818629066
657467590906522 918079796909849 1959356057053684 1673506404370062 14708783013730 45425406440629 53569697123226 -103223591434223
658994606283239 919665684808662 1959797358806556 1672727936720625 14591659064438 45356958770484 53565975810963 -103215108257333
660535966167589 921264873839146 1960240546308606 1671946251084789 14473913539987 45288212953771 53562160443556 -103206367275173
662091864271736 922877533182624 1960685640550689 1671161310391287 14355540920973 45219168434301 53558250799983 -103197366635845
663662497572886 924503834705850 1961132662832256 1670373076994263 14236535595344 45149824655262 53554246658229 -103188104458115
665248066379636 926143953012311 1961581634767009 1669581512662134 14116891856320 45080181059118 53550147795254 -103178578830736
666848774399902 927798065494677 1962032578288688 1668786578566207 13996603900262 45010237087509 53545953986948 -103168787811753
668464828810444 929466352388412 1962485515656982 1667988235269023 13875665824484 44939992181147 53541665008098 -103158729427788
670096440328044 931148996826585 1962940469463576 1667186442712435 13754071625004 44869445779707 53537280632346 -103148401673308
671743823282382 932846184895901 1963397462638328 1666381160205403 13631815194247 44798597321704 53532800632147 -103137802509873
673407195690647 934558105693992 1963856518455583 1665572346411507 13508890318678 44727446244380 53528224778722 -103126929865365
675086779333934 936284951387991 1964317660540638 1664759959336162 13385290676383 44655991983573 53523552842020 -103115781633191
676782799835481 938026917274433 1964780912876340 1663943956313540 13261009834574 44584233973584 53518784590666 -103104355671473
678495486740775 939784201840500 1965246299809847 1663124293993172 13136041247044 44512171647043 53513919791913 -103092649802208
680225073599611 941557006826661 1965713846059525 1662300928326238 13010378251543 44439804434758 53508958211594 -103080661810413
681971798050122 943345537290729 1966183576722021 1661473814551534 12884014067089 44367131765569 53503899614067 -103068389443240
683735901904851 945150001673379 1966655517279480 1660642907181097 12756941791212 44294153066185 53498743762166 -103055830409071
685517631238928 946970611865159 1967129693606944 1659808159985491 12629154397115 44220867761026 53493490417139 -103042982376589
687317236480386 948807583275037 1967606131979906 1658969525978737 12500644730771 44147275272040 53488139338594 -103029842973821
689134972502693 950661134900520 1968084859082046 1658126957402885 12371405507935 44073375018533 53482690284437 -103016409787157
690971098719560 952531489399381 1968565902013149 1657280405712207 12241429311078 43999166416974 53477143010813 -103002680360343
692825879182072 954418873163045 1969049288297197 1656429821557010 12110708586239 43924648880800 53471497272037 -102988652193444
694699582678220 956323516391669 1969535045890662 1655575154767062 11979235639791 43849821820212 53465752820532 -102974322741780
696592482834902 958245653170962 1970023203190980 1654716354334603 11847002635123 43774684641958 53459909406753 -102959689414832
698504858222441 960185521550788 1970513789045236 1653853368396952 11714001589231 43699236749111 53453966779126 -102944749575125
700436992461718 962143363625598 1971006832759042 1652986144218680 11580224369212 43623477540834 53447924683961 -102929500537065
702389174333962 964119425616744 1971502364105637 1652114628173353 11445662688668 43547406412136 53441782865386 -102913939565762
704361697893298 966113957956716 1972000413335191 1651238765724820 11310308104011 43471022753617 53435541065262 -102898063875808
706354862582108 968127215375348 1972501011184340 1650358501408040 11174152010664 43394325951201 53429199023100 -102881870630026
708368973349299 970159456988068 1973004188885941 1649473778809440 11037185639160 43317315385860 53422756475978 -102865356938186
710404340771545 972210946386203 1973509978179064 1648584540546777 10899400051133 43239990433324 53416213158451 -102848519855682
712461281177598 974281951729440 1974018411319228 1647690728248508 10760786135198 43162350463774 53409568802459 -102831356382175
714540116775745 976372745840462 1974529521088876 1646792282532640 10621334602716 43084394841533 53402823137234 -102813863460199
716641175784504 978483606301833 1975043340808109 1645889142985055 10481035983447 43006122924731 53395975889199 -102796037973726
718764792566642 980614815555186 1975559904345679 1644981248137291 10339880621067 42927534064961 53389026781868 -102777876746692
720911307766629 982766661002780 1976079246130251 1644068535443762 10197858668582 42848627606923 53381975535738 -102759376541487
723081068451586 984939435111475 1976601401161936 1643150941258416 10054960083592 42769402888047 53374821868183 -102740534057396
725274428255873 987133435519203 1977126405024115 1642228400810786 9911174623435 42689859238102 53367565493339 -102721345929000
727491747529374 989348965143990 1977654293895544 1641300848181458 9766491840188 42609995978786 53360206121987 -102701808724534
729733393489619 991586332295598 1978185104562766 1640368216276900 9620901075533 42529812423303 53352743461430 -102681918944201
731999740377829 993845850789863 1978718874432828 1639430436803660 9474391455466 42449307875916 53345177215369 -102661673018431
734291169619004 996127840065785 1979255641546310 1638487440241910 9326951884868 42368481631485 53337507083774 -102641067306105
736608069986165 998432625305456 1979795444590689 1637539155818316 9178571041916 42287332974978 53329732762745 -102620098092717
738950837768874 1000760537556898 1980338322914022 1636585511478209 9029237372328 42205861180972 53321853944376 -102598761588494
741319876946142 1003111913859875 1980884316538990 1635626433857054 8878939083456 42124065513118 53313870316607 -102577053926459
743715599363860 1005487097374778 1981433466177281 1634661848251184 8727664138196 42041945223597 53305781563078 -102554971160446
746138424916876 1007886437514645 1981985813244348 1633691678587788 8575400248730 41959499552541 53297587362971 -102532509263054
748588781735854 1010310290080409 1982541399874529 1632715847394123 8422134870086 41876727727434 53289287390848 -102509664123546
751067106379040 1012759017399455 1983100268936566 1631734275765942 8267855193508 41793628962487 53280881316489 -102486431545700
753573844029094 1015232988467576 1983662464049508 1630746883335102 8112548139636 41710202457984 53272368804716 -102462807245583
756109448695114 1017732579094410 1984228029599026 1629753588236346 7956200351488 41626447399598 53263749515212 -102438786849281
758674383420005 1020258172052464 1984797010754144 1628754307073220 7798798187232 41542362957682 53255023102344 -102414365890558
761269120493357 1022810157229798 1985369453484412 1627748954883122 7640327712747 41457948286524 53246189214964 -102389539808453
763894141669967 1025388931786488 1985945404577503 1626737445101436 7480774693975 41373202523573 53237247496211 -102364303944812
766549938394183 1027994900314949 1986524911657288 1625719689524746 7320124589032 41288124788625 53228197583311 -102338653541754
769237012030235 1030628475004228 1987108023202363 1624695598273106 7158362540093 41202714182983 53219039107358 -102312583739067
771955874098710 1033290075808376 1987694788565071 1623665079751316 6995473365043 41116969788572 53209771693096 -102286089571538
774707046519365 1035980130618985 1988285257991018 1622628040609221 6831441548867 41030890667017 53200394958693 -102259165966201
777491061860437 1038699075442029 1988879482639098 1621584385700960 6666251234794 40944475858685 53190908515498 -102231807739527
780308463594657 1041447354579095 1989477514602052 1620534018043181 6499886215169 40857724381675 53181311967802 -102204009594526
783159806362144 1044225420813131 1990079406927562 1619476838772161 6332329922058 40770635230777 53171604912582 -102175766117779
786045656240375 1047033735598826 1990685213639913 1618412747099834 6163565417563 40683207376371 53161786939237 -102147071776391
788966591021438 1049872769257745 1991294989762221 1617341640268670 5993575383856 40595439763290 53151857629317 -102117920914865
791923200496772 1052743001178339 1991908791339260 1616263413505402 5822342112903 40507331309623 53141816556240 -102088307751892
794916086749603 1055644920020951 1992526675460892 1615177959973555 5649847495882 40418880905474 53131663285002 -102058226377062
797945864455299 1058579023927958 1993148700286137 1614085170724762 5476073012278 40330087411656 53121397371871 -102027670747491
801013161189860 1061545820739173 1993774925067875 1612984934648822 5300999718648 40240949658339 53111018364075 -101996634684357
804118617746780 1064545828212644 1994405410178221 1611877138422491 5124608237044 40151466443627 53100525799478 -101965111869359
807262888462507 1067579574250988 1995040217134590 1610761666456952 4946878743082 40061636532082 53089919206242 -101933095841077
810446641550751 1070647597133397 1995679408626456 1609638400843960 4767790953648 39971458653175 53079198102479 -101900579991253
813670559445888 1073750445753464 1996323048542852 1608507221300610 4587324114220 39880931499673 53068361995892 -101867557560972
816935339155694 1076888679862976 1996971202000606 1607368005112716 4405456985815 39790053725954 53057410383398 -101834021636762
820241692623699 1080062870321819 1997623935373356 1606220627076753 4222167831518 39698823946246 53046342750740 -101799965146592
823590347101403 1083273599354150 1998281316321361 1605064959440351 4037434402606 39607240732789 53035158572091 -101765380855783
826982045530632 1086521460810994 1998943413822117 1603900871841295 3851233924244 39515302613916 53023857309632 -101730261362826
830417546936318 1089807060439411 1999610298201832 1602728231245016 3663543080728 39423008072049 53012438413125 -101694599095102
833897626829986 1093131016158424 2000282041167757 1601546901880530 3474338000286 39330355541602 53000901319467 -101658386304512
837423077624230 1096493958341826 2000958715841416 1600356745174812 3283594239394 39237343406804 52989245452226 -101621615063008
840994709058488 1099896530108082 2001640396792752 1599157619685560 3091286766607 39143969999407 52977470221162 -101584277258041
844613348636410 1103339387617454 2002327160075227 1597949381032339 2897389945897 39050233596309 52965575021734 -101546364587901
848279842075137 1106823200376544 2003019083261890 1596731881826069 2701877519455 38956132417063 52953559234583 -101507868556979
851995053766800 1110348651550423 2003716245482458 1595504971596836 2504722589967 38861664621278 52941422225004 -101468780470928
855759867252560 1113916438282514 2004418727461430 1594268496719999 2305897602335 38766828305906 52929163342390 -101429091431741
859575185709527 1117527272022420 2005126611557260 1593022300340582 2105374324821 38671621502409 52916781919664 -101388792332740
863441932450882 1121181878861860 2005839981802643 1591766222295911 1903123829603 38576042173800 52904277272686 -101347873853479
867361051439537 1124880999878917 2006558923945916 1590500099036510 1699116472725 38480088211556 52891648699645 -101306326454567
871333507815697 1128625391490753 2007283525493636 1589223763545206 1493321873410 38383757432388 52878895480417 -101264140372416
875360288438644 1132415825814994 2008013875754348 1587937045254453 1285708892727 38287047574884 52866016875915 -101221305613908
879442402443126 1136253091039961 2008750065883592 1586639769961868 1076245611592 38189956295983 52853012127403 -101177811951002
883580881810682 1140137991803935 2009492188930181 1585331759743952 864899308071 38092481167318 52839880455795 -101133648915273
887776781956293 1144071349583636 2010240339883785 1584012832868026 651636433969 37994619671377 52826621060924 -101088805792397
892031182330690 1148054003092101 2010994615723866 1582682803702348 436422590692 37896369197514 52813233120784 -101043271616585
896345187038716 1152086808686147 2011755115469992 1581341482624457 219222504334 37797727037773 52799715790751 -100997035164981
"""
CURRENT = float.fromhex("0x1.90a91a901f593p+2")
PERIOD = float.fromhex("0x1.3e52e7ece546ap+4")

def certify():
    np.seterr(over="raise", divide="raise", invalid="raise", under="ignore")
    if np.finfo(np.float64).nmant != 52 or np.nextafter(0.0, 1.0) == 0:
        raise ArithmeticError("the certificate requires IEEE binary64 with subnormals")
    nodes = np.loadtxt(io.StringIO(SEED), dtype=np.int64)
    if np.any(np.abs(nodes) >= 2**53) or nodes.shape != (1460, 8):
        raise ValueError("bad dyadic seed dimensions or magnitude")
    nodes = np.ldexp(nodes.astype(np.float64), -52)
    durations = np.r_[np.full(1024, 1/256), np.full(244, 1/16), np.full(192, 1/256)]
    if sum(map(Fraction.from_float, durations)) != 20:
        raise ValueError("the normalized shooting times must sum to 20")
    if not (nodes[0, 0] > 0 and nodes[0, 4] == 0):
        raise ValueError("the seed must fix the voltage phase and its tangent")
    data = np.column_stack((nodes, np.full(len(nodes), CURRENT),
                            np.full(len(nodes), PERIOD), durations))
    box, derivative, ranges, velocities, parameters = fold_enclosure(data, 2**-34, 16)
    waveform = measure(globals(), box, ranges, velocities, durations, 16)
    fold_curvature(box, derivative)
    prove_least_period(box, ranges, velocities)
    velocity = series(box[:1], 1)[0][1][0]
    spectra = verify_other_multipliers(derivative, velocity, ranges, durations, box[:, 9])
    current, period = [exact_bounds(parameter) for parameter in parameters]
    lower, upper = Fraction("6.26032127451056"), Fraction("6.26032127451700")
    if not (6 < lower <= current[0] <= current[1] <= upper < Fraction(13, 2)):
        raise ArithmeticError("the validated root is outside the requested current interval")
    print("least period (ms)", outward_decimals(period))
    print("firing frequency (Hz)", outward_decimals((1000/period[1], 1000/period[0])))
    for name, bounds in spectra.items():
        print(name, outward_scientific(bounds))
    print("waveform", json.dumps(waveform))
    print(json.dumps({"interval": outward_decimals(current)}))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    certify()
