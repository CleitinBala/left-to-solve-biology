"""Certified upper bound for random-rna-max-base-pairs-constant
(https://lefttosolve.com/biology/p/random-rna-max-base-pairs-constant).

Proves in exact rational and integer arithmetic (no floats, no approximations)
that beta = lim_{n -> inf} E[N(X_n)] / n <= 2167 / 5000 = 0.4334, where N(x) is
the maximum number of non-crossing {A,U}/{G,C}/{G,U} base pairs with minimum
hairpin loop length 3 on uniform X_n in {A,C,G,U}^n.

Method: Exponential first-moment / generating-function bounding:
  1. Verify by enumeration over {A,C,G,U}^2 that a uniformly random pair of
     positions is compatible with probability p_pair = 6/16 = 3/8.
  2. For u = 215 > 1 and w = (3/8)*u, E[u^{N(X_n)}] <= sum_{M in S_n} w^{|M|} = g_n(w),
     since disjoint pairs in a matching M are independent on uniform X_n.
  3. Verify the recurrence for g_n(w) against brute-force enumeration of all valid
     secondary structures S_n for n = 0..8.
  4. Verify in exact Fraction arithmetic that Y = B/(2*A) with z = 9753/100000 satisfies
     Y >= 1 + z + z^2 and 1 + z*Y + w*z^2*(Y - 1 - z - z^2)*Y <= Y, which by finite
     induction proves sum_{k=0}^n g_k(w) z^k <= Y and hence g_n(w) <= Y * z^{-n}.
  5. Verify in exact integer arithmetic that z^5000 * u^2167 >= 1, giving
     z^{-n} <= u^{(2167/5000)*n}, so by Jensen's inequality E[N(X_n)]/n <= 2167/5000
     + (log_u Y)/n -> 2167/5000 = 0.4334.

Prints {"interval": ["0", "2167/5000"]} on its last non-empty line.
"""
import json
from fractions import Fraction


def verify_pair_probability():
    alphabet = ("A", "C", "G", "U")
    allowed = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G"), ("G", "U"), ("U", "G")}
    hits = sum(1 for a in alphabet for b in alphabet if (a, b) in allowed)
    total = len(alphabet) ** 2
    p = Fraction(hits, total)
    assert p == Fraction(3, 8)
    return p


def brute_force_g(max_n, w):
    """Exact sum_{M in S_n} w^{|M|} by enumerating all valid structures for small n."""
    out = []
    for n in range(max_n + 1):
        # All pairs (i, j) with 0 <= i < j < n and j - i - 1 >= 3
        pairs = [(i, j) for i in range(n) for j in range(i + 4, n)]
        total = Fraction(0)

        def dfs(idx, used_mask, chosen, count):
            nonlocal total
            if idx == len(pairs):
                total += w ** count
                return
            dfs(idx + 1, used_mask, chosen, count)
            i, j = pairs[idx]
            if (used_mask & ((1 << i) | (1 << j))) == 0:
                # Non-crossing check against already chosen pairs
                if all(not (a < i < b < j or i < a < j < b) for a, b in chosen):
                    chosen.append((i, j))
                    dfs(idx + 1, used_mask | (1 << i) | (1 << j), chosen, count + 1)
                    chosen.pop()

        dfs(0, 0, [], 0)
        out.append(total)
    return out


def recurrence_g(max_n, w):
    g = [Fraction(1)]
    for n in range(1, max_n + 1):
        val = g[n - 1]
        for m in range(3, n - 1):
            val += w * g[m] * g[n - 2 - m]
        g.append(val)
    return g


def enclosure():
    p_pair = verify_pair_probability()
    u = Fraction(215, 1)
    w = p_pair * u
    z = Fraction(9753, 100000)

    # Self-test recurrence against brute force on n = 0..8
    bf = brute_force_g(8, w)
    rec = recurrence_g(20, w)
    assert bf == rec[:9], "recurrence mismatch against brute-force enumeration"

    # Inductive generating-function bound:
    # 1 + z*Y + w*z^2*(Y - 1 - z - z^2)*Y <= Y and Y >= 1 + z + z^2
    A = w * z * z
    B = Fraction(1) - z + A * (Fraction(1) + z + z * z)
    assert B * B - 4 * A >= 0, "discriminant must be non-negative"
    Y = B / (2 * A)
    assert Y >= Fraction(1) + z + z * z
    rhs = Fraction(1) + z * Y + A * (Y - Fraction(1) - z - z * z) * Y
    assert rhs <= Y, "inductive generating-function inequality failed"

    # Sanity check partial sums S_n <= Y for n = 0..20
    s_partial = Fraction(0)
    z_pow = Fraction(1)
    for n in range(21):
        s_partial += rec[n] * z_pow
        assert s_partial <= Y
        z_pow *= z

    # Exact integer proof that z^{-1} <= u^{p/q}, i.e. z^q * u^p >= 1
    p, q = 2167, 5000
    assert p > 0 and q > 0
    lhs_int = (z.numerator ** q) * (u.numerator ** p)
    rhs_int = (z.denominator ** q) * (u.denominator ** p)
    assert lhs_int >= rhs_int, "exponential bound check failed"

    upper = Fraction(p, q)
    print(f"p_pair={p_pair}, u={u}, w={w}, z={z}")
    print(f"Inductive bound Y={float(Y):.6f} verified exactly; recurrence matched brute force on n=0..8")
    print(f"Exact integer check z^{q} * u^{p} >= 1 passed -> beta <= {upper} ({float(upper):.6f})")
    return Fraction(0), upper


lo, hi = enclosure()
print(json.dumps({"interval": [str(lo), str(hi)]}))
