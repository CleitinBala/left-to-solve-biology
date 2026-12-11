# Note: how the 389/1000 certificate was found, and a search program for larger shapes

This note goes with `evidence/contact-process-z2-critical-rate-lower-bound/SpicyTrading-1/`. Nothing in it is
part of the proof: the proof is what `run.py` checks. It is here so that anyone with more memory and time can
try larger shapes. The program at the end may be used, changed and redistributed freely.

## Using the search program

1. Save the code block at the end of this note as `cp_search.py`, in a folder that also holds a copy of
   `run.py` from the evidence folder. The search takes the text of the checking program from `run.py` and
   replaces only its data.
2. `pip install numpy scipy highspy`
3. `python cp_search.py` runs a self-test on the 3 x 3 block (seconds) and then the 3 x 4 block. Other shapes:
   `python cp_search.py 4x4`, and so on; the names are in `SHAPES` near the end of the program.
4. Progress goes to the screen and to `log_u.txt`. Certificate programs are written to
   `out_u/run_<shape>_<P>_<Q>.py`, and each is run once. The log line "its exact check: exit 0" means that the
   certificate in that file passes the exact check; with the argument in the README (and the standard facts it
   cites) this proves lambda_c >= P/Q. Every improvement is certified as soon as it is found. A stopped run
   continues from its last finished step when started again.
5. To submit a better bound: the file `out_u/run_<shape>_<P>_<Q>.py` is a complete `run.py`.

Tested only on Linux, with Python 3.13, numpy 2.5.3, scipy 1.18.1 and highspy 1.16.1. The certificate programs
themselves need only the standard library and were also run under Python 3.12.

## What was measured

Certificates found with this program on a machine with two slow cores (rates on a grid of 1/10000):

| Shape | Sites | Classes of sets | Certified | Time | Size of the certificate program |
| --- | --- | --- | --- | --- | --- |
| 3 x 3 block | 9 | 614 | 0.3820 | 1 s | 14 KB |
| 3 x 3 block plus one site | 10 | 2,666 | 0.3863 | 30 s | 25 KB |
| 3 x 4 block | 12 | 9,341 | 0.3890 | 7.5 min | 49 KB |
| 13 sites within distance 2 of a site | 13 | 11,496 | 0.3878 | 19 min | 62 KB |

The classes are counted with the empty set, so the unknowns are one fewer. For comparison, an earlier
certificate program of another kind (a non-negative function on each window, that is, full positivity of the
window probabilities, with an exactly repaired identity; not posted) gave 0.3865 for the 10-site shape; for
the 3 x 4 block a certificate at 0.389, and none found at 0.390 (the solver ended with status Unknown); for the
13-site shape one at 0.388, and none found at 0.389 or 0.390 (status Unknown). Its programmes are much larger
(about 430,000 rows for the 3 x 4 block) and its certificates about five times as long. So the cheaper
inequalities used here lose little or nothing at these sizes.

What the linear programmes showed:

- With all rows of order 1 and 2 present for the 3 x 3 block, no monotonicity row (|T| = 1) carried weight,
  and every row that did was a pair of sites at distance at least 3, mostly the largest distance in A + T.
- A skeleton of the |T| = 2 rows on pairs within 1 of the largest distance gives the same threshold as all
  |T| = 2 rows on the five shapes tried (up to 10 sites).
- Rows with |T| = 3 matter: on the 10-site shape the threshold moves from about 0.3855 to about 0.3865.
- In the 0.3878 certificate for the 13-site shape, about 95% (94.7%) of the weight of the f_B (the sum of
  their absolute values) is on sets B of at most 8 sites.

## What to try

- **The 4 x 4 block** (`python cp_search.py 4x4`). 110,274 classes, 7,625 equations, 600,048 skeleton rows. It
  was not run to the end. The first programme (110,270 by 607,670, 3.2 million non-zeros) needed about 100 s to
  build a starting basis and then 85 to 95 s per interior-point iteration for iterations 4 to 7; iterations 8
  and 9 took 185 s and 730 s while other jobs were competing for the two cores. It was lost after 9 iterations
  (23 minutes) when the machine restarted. The 13-site skeleton programme needed 57 iterations, and later steps
  are larger. Memory was 2.5 GB during that step and 4 GB at the start of a programme of the later size; about
  10 GB and several hours are estimates, not measurements. Because every row of the 3 x 4 model is a row of the
  4 x 4 model, its threshold is at least that of the 3 x 4 block (estimated at 0.3891).
- **17 sites** (`d17`: the 13-site shape plus four sites): 329,355 classes, about three times the 4 x 4 block.
  An 18-site shape with a symmetry group of order 2 had 1.3 million classes.
- **A faster solver.** The programme has few rows (one per class) and many columns. In the trials made,
  HiGHS's interior-point method was the fastest of its three methods: the simplex method did not finish a
  13-site programme in 9 minutes, and the first-order method was 3 to 6 times slower (10 and 13 sites).
- **Equations for small sets only.** Since the weight sits on small sets B, using the equations H_B only for
  sets of at most 7 or 8 sites inside a larger region might give more per unknown. Not tried.
- **Rows with |T| = 4.** Not tried.

The checking program does not care how a certificate was found: any integers f_B for non-empty sets B inside
S, and a_k > 0 for pairs (A, T) with A and T disjoint, T non-empty, inside windows S + {one site outside S},
with Gamma negative, prove the bound (given the argument in the README and the facts it cites).

## The search program

```python
"""Contact process on Z^2: a search for certificates of lower bounds on the critical rate.

THIS IS NOT A PROOF AND NOT PART OF ONE.  It is the floating-point search that produced the certificate in run.py of
this contribution.  Only the exact check made by a certificate program counts.

Run:      python cp_search.py              self-test on the 3x3 block (seconds), then the 3x4 block (minutes)
          python cp_search.py 4x4          a named shape; the names are in SHAPES near the end of this file
          options:  start=0.3885 (first rate tried)   max_lp=8 (most steps)   order=3 (order=2 is cheaper and weaker)
Needs:    Python 3.12 or later, numpy, scipy, highspy (pip install numpy scipy highspy), and a copy of run.py beside
          this file: the text of the checking program is taken from it, and only its data are replaced.
Writes:   log_u.txt (progress); out_u/run_<shape>_<P>_<Q>.py (certificate programs; each one is run once here, and
          "exact check: exit 0" in the log means that P/Q is a rigorous lower bound); out_u/checkpoint_<shape>.npz
          (if the program is stopped, starting it again continues from the last finished step).

WHAT IS COMPUTED.  For the upper invariant measure mu at rate lambda let u(A) = mu(some site of A is infected), one
unknown per class of finite sets A modulo translations and the 8 lattice symmetries.  Facts:
  (H)  for every finite non-empty B:   sum_{x in B} [u(B-x) - u(B)] + lambda sum_{x in B} sum_{y ~ x, y not in B} [u(B+y) - u(B)] = 0
  (G)  for disjoint A, T, T non-empty: g_{A,T}(u) = mu(A healthy, T infected) = sum_{R subset T} (-1)^(|R|+1) u(A+R) >= 0
  (N)  0 <= u(A) <= |A| rho,  rho = u(single site).
A shape S is fixed; (H) is used for all B inside S, and (G) for sets inside the windows S+{y}, y a boundary site,
with |T| = 2 or 3.  A certificate is a combination  s = sum_B f_B (H)_B + sum_k a_k (G)_k,  a_k > 0,  whose
coefficients satisfy  Gamma := s_single + sum_{other classes with s_c > 0} s_c |c| < 0;  then  0 <= s <= Gamma rho
forces rho = 0, i.e. lambda <= lambda_c.  The combination is found by linear programming in floating point:
      minimize s_single  subject to  s_c <= 0 for every class c with at least 2 sites,  sum_k a_k = 1,  a >= 0
(optimal value t*; t* < 0 means a certificate exists for the rows (G) in the pool).  Rows are generated as needed:
a skeleton (|T| = 2 on pairs of sites at nearly maximal distance in A+T), then all rows of order <= 3 that the
current solution violates.  The multipliers are rounded to integers and written into a copy of the checking
program, which is then run.  The search moves the rate up towards the threshold of the shape, certifying each
improvement at once."""
import os, sys, time, math, json, re, zlib, base64, textwrap, subprocess, itertools
import numpy as np, scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'out_u')
os.makedirs(OUT, exist_ok=True)
def log(*a):
    line = time.strftime('%Y-%m-%d %H:%M:%S ') + ' '.join(str(x) for x in a)
    print(line, flush=True)
    with open(os.path.join(HERE, 'log_u.txt'), 'a', encoding='utf-8') as fh: fh.write(line + '\n')

def template_text():
    """The checking program with placeholders for its data: run_template_u.py if it is here, else derived from run.py."""
    p = os.path.join(HERE, 'run_template_u.py')
    if os.path.exists(p): return open(p, encoding='ascii').read()
    p = os.path.join(HERE, 'run.py')
    if not os.path.exists(p): sys.exit('put run.py (the certificate program of this contribution) beside this file: its program text is the template')
    s = open(p, encoding='ascii').read().replace('\r\n', '\n')
    for pat, rep in ((r'(?m)^P, Q = \d+, \d+', 'P, Q = @@P@@, @@Q@@'), (r'(?m)^S = \[[^\]\n]*\]', 'S = @@S@@'),
                     (r'(?m)^EXTRA = \[[^\]\n]*\]', 'EXTRA = @@EXTRA@@'), (r'(?m)^A_UNIT = \d+', 'A_UNIT = @@AUNIT@@'),
                     (r'(?m)^F_DATA = \(\n(?:    "[^"\n]*"\n)*\)', '@@FDATA@@'), (r'(?m)^G_DATA = \(\n(?:    "[^"\n]*"\n)*\)', '@@GDATA@@')):
        s, n = re.subn(pat, rep, s)
        if n != 1: sys.exit('run.py does not look like a certificate program of this kind')
    return s
TEMPLATE = None                       # filled in by main

# =========================================================================================================
#  the model: classes of sets, equations (H), pool of rows (G)
# =========================================================================================================
G = 8                                    # canonical keys live on an 8 x 8 grid, one uint64
NB = ((1, 0), (-1, 0), (0, 1), (0, -1))
SYMS = ((1, 0, 0, 1), (-1, 0, 0, 1), (1, 0, 0, -1), (-1, 0, 0, -1), (0, 1, 1, 0), (0, -1, 1, 0), (0, 1, -1, 0), (0, -1, -1, 0))
ROW0 = np.uint64(0xFF); COL0 = np.uint64(0x0101010101010101)

def rect(a, b): return [(r, c) for r in range(a) for c in range(b)]
def ball(k): return [(r, c) for r in range(-k, k+1) for c in range(-k, k+1) if abs(r)+abs(c) <= k]
def apply(s, p): return (s[0]*p[0] + s[1]*p[1], s[2]*p[0] + s[3]*p[1])

def keys_of(sites, masks):
    """canonical uint64 key of the subset `mask` of `sites`, for every mask in `masks` (vectorized)."""
    best = None
    for s in SYMS:
        img = [apply(s, p) for p in sites]
        r0 = min(p[0] for p in img); c0 = min(p[1] for p in img)
        assert max(p[0] for p in img) - r0 < G and max(p[1] for p in img) - c0 < G, 'shape too wide for the 8 x 8 key grid'
        T = np.zeros(len(masks), dtype=np.uint64)
        for k, p in enumerate(img):
            bit = np.uint64((p[0]-r0)*G + (p[1]-c0))
            T |= ((masks >> np.uint64(k)) & np.uint64(1)) << bit
        for _ in range(G-1):                              # push to row 0
            z = ((T & ROW0) == 0) & (T != 0)
            if not z.any(): break
            T = np.where(z, T >> np.uint64(8), T)
        for _ in range(G-1):                              # push to column 0
            z = ((T & COL0) == 0) & (T != 0)
            if not z.any(): break
            T = np.where(z, T >> np.uint64(1), T)
        best = T if best is None else np.minimum(best, T)
    return best

def popcount(a):
    a = a.copy(); c = np.zeros(len(a), dtype=np.int64)
    while True:
        nz = a != 0
        if not nz.any(): return c
        c += (a & np.uint64(1)).astype(np.int64); a >>= np.uint64(1)

def stabilizer_orbits(S, boundary):
    """orbits of the boundary sites under the symmetries (with translation) that map S onto itself."""
    Sset = set(S); maps = []
    for s in SYMS:
        img = [apply(s, p) for p in S]
        dr = min(p[0] for p in S) - min(p[0] for p in img); dc = min(p[1] for p in S) - min(p[1] for p in img)
        if set((p[0]+dr, p[1]+dc) for p in img) == Sset: maps.append((s, dr, dc))
    seen = set(); reps = []
    for y in boundary:
        if y in seen: continue
        reps.append(y)
        for (s, dr, dc) in maps:
            q = apply(s, y); seen.add((q[0]+dr, q[1]+dc))
    return reps, len(maps)

class Model:
    def __init__(self, S, log=lambda *a: None):
        t0 = time.time()
        S = list(S); n = len(S); self.S = S; self.n = n; Sset = set(S)
        boundary = sorted(set((x[0]+d[0], x[1]+d[1]) for x in S for d in NB) - Sset)
        self.boundary = boundary
        masks = np.arange(1 << n, dtype=np.uint64)
        kS = keys_of(S, masks)
        kY = {y: keys_of(S + [y], masks | np.uint64(1 << n)) for y in boundary}
        allk = np.unique(np.concatenate([kS] + [kY[y] for y in boundary]))
        assert allk[0] == 0 and allk[1] == 1
        self.keys = allk; self.ncls = len(allk); self.size = popcount(allk)
        self.clsS = np.searchsorted(allk, kS).astype(np.int32)
        self.clsY = {y: np.searchsorted(allk, kY[y]).astype(np.int32) for y in boundary}
        del kS, kY
        # equations (H), one per class of non-empty subsets of S, at the first mask of the class
        cl, first = np.unique(self.clsS[1:], return_index=True); reps = (first + 1).astype(np.int64)
        self.eq_masks = reps; self.neq = len(reps); row = np.arange(self.neq)
        r0 = []; c0 = []; v0 = []; r1 = []; c1 = []; v1 = []
        idx = {p: i for i, p in enumerate(S)}
        for xi, x in enumerate(S):
            sel = (reps >> xi) & 1 == 1; B = reps[sel]; rw = row[sel]
            r0 += [rw, rw]; c0 += [self.clsS[B ^ (1 << xi)], self.clsS[B]]; v0 += [np.ones(len(B)), -np.ones(len(B))]
            for d in NB:
                y = (x[0]+d[0], x[1]+d[1])
                if y in idx:
                    s2 = (B >> idx[y]) & 1 == 0; B2 = B[s2]; rw2 = rw[s2]
                    r1 += [rw2, rw2]; c1 += [self.clsS[B2 | (1 << idx[y])], self.clsS[B2]]
                    v1 += [np.ones(len(B2)), -np.ones(len(B2))]
                else:
                    r1 += [rw, rw]; c1 += [self.clsY[y][B], self.clsS[B]]; v1 += [np.ones(len(B)), -np.ones(len(B))]
        mk = lambda r, c, v: sp.csr_matrix((np.concatenate(v), (np.concatenate(r), np.concatenate(c))), shape=(self.neq, self.ncls))
        self.H0 = mk(r0, c0, v0); self.H1 = mk(r1, c1, v1)
        # windows for the inequalities
        self.win_sites, self.nsym = stabilizer_orbits(S, boundary)
        self.N = n + 1
        self.clsW = [np.concatenate([self.clsS, self.clsY[y]]) for y in self.win_sites]
        # pool of generated rows: provenance (window, base mask A, mask T) and class columns
        self.pool_prov = np.zeros((0, 3), dtype=np.int64); self.pool_hash = np.zeros(0, dtype=np.uint64)
        self.pool_A = None
        log('model: %d sites, symmetry group of order %d, %d boundary sites, %d windows of %d sites, %d classes, %d equations (%.1f s)'
            % (n, self.nsym, len(boundary), len(self.win_sites), self.N, self.ncls, self.neq, time.time()-t0))

    # ---- inequality rows ---------------------------------------------------------------------
    def add_rows(self, w, A, Tbits):
        """rows g_{A,T} in window w for base masks A (int64 array); Tbits: tuple of bit positions, each an int or an array."""
        cls = self.clsW[w]; k = len(Tbits); cols = []; vals = []; A = np.asarray(A, dtype=np.int64)
        tb = [np.left_shift(np.int64(1), np.broadcast_to(np.asarray(b, dtype=np.int64), A.shape)) for b in Tbits]
        for R in range(1 << k):
            m = A.copy(); sign = 1.0 if (bin(R).count('1') % 2 == 1) else -1.0
            for q in range(k):
                if R >> q & 1: m = m | tb[q]
            cols.append(cls[m]); vals.append(np.full(len(A), sign))
        cols = np.stack(cols, axis=1).astype(np.int64); vals = np.stack(vals, axis=1)
        h = np.zeros(len(A), dtype=np.uint64)           # hash of the row as a multiset of (class, sign)
        with np.errstate(over='ignore'):
            for q in range(cols.shape[1]):
                x = cols[:, q].astype(np.uint64) * np.uint64(2) + (vals[:, q] > 0).astype(np.uint64)
                x = (x + np.uint64(0x9E3779B97F4A7C15)) * np.uint64(0xBF58476D1CE4E5B9)
                x ^= x >> np.uint64(31); x *= np.uint64(0x94D049BB133111EB); x ^= x >> np.uint64(29)
                h += x * x + x
        Tm = np.zeros(len(A), dtype=np.int64)
        for b in tb: Tm = Tm | b
        return cols, vals, h, np.stack([np.full(len(A), w, dtype=np.int64), A, Tm], axis=1)

    def push(self, blocks, base=False):
        """blocks: list of (cols, vals, hash, prov); deduplicate against the pool and each other; returns number added."""
        if not blocks: return 0
        width = max([b[0].shape[1] for b in blocks] + ([self.pool_cols.shape[1]] if hasattr(self, 'pool_cols') else []))
        pad = lambda a, fill: np.concatenate([a, np.full((a.shape[0], width - a.shape[1]), fill, dtype=a.dtype)], axis=1) if a.shape[1] < width else a
        cols = np.concatenate([pad(b[0], 0) for b in blocks]); vals = np.concatenate([pad(b[1], 0.0) for b in blocks])
        h = np.concatenate([b[2] for b in blocks]); prov = np.concatenate([b[3] for b in blocks])
        _, first = np.unique(h, return_index=True); first.sort()
        keep = first[~np.isin(h[first], self.pool_hash)]
        if len(keep) == 0: return 0
        if not hasattr(self, 'pool_cols'):
            self.pool_cols = np.zeros((0, width), dtype=np.int32); self.pool_vals = np.zeros((0, width), dtype=np.int8); self.pool_base = np.zeros(0, dtype=bool)
        self.pool_cols = np.concatenate([pad(self.pool_cols, 0), cols[keep].astype(np.int32)])
        self.pool_vals = np.concatenate([pad(self.pool_vals, 0), vals[keep].astype(np.int8)])
        self.pool_base = np.concatenate([self.pool_base, np.full(len(keep), bool(base))])
        self.pool_hash = np.concatenate([self.pool_hash, h[keep]]); self.pool_prov = np.concatenate([self.pool_prov, prov[keep]]); self.pool_A = None
        return len(keep)

    def purge(self, keep):
        """keep: boolean array over the pool; base rows are always kept.  Returns the number removed."""
        keep = np.asarray(keep, dtype=bool) | self.pool_base; gone = int((~keep).sum())
        if gone:
            self.pool_cols = self.pool_cols[keep]; self.pool_vals = self.pool_vals[keep]; self.pool_base = self.pool_base[keep]
            self.pool_hash = self.pool_hash[keep]; self.pool_prov = self.pool_prov[keep]; self.pool_A = None
        return gone

    def load_pool(self, prov, base):
        """rebuild the pool from saved provenance (window, mask A, mask T) and the permanent flags."""
        prov = np.asarray(prov, dtype=np.int64); base = np.asarray(base, dtype=bool)
        for flag in (True, False):
            p = prov[base == flag]; blocks = []
            for w in np.unique(p[:, 0]):
                pw = p[p[:, 0] == w]
                for tm in np.unique(pw[:, 2]):
                    Tb = tuple(i for i in range(self.N) if (int(tm) >> i) & 1)
                    blocks.append(self.add_rows(int(w), pw[pw[:, 2] == tm][:, 1], Tb))
            self.push(blocks, base=flag)

    def pool_matrix(self):
        if self.pool_A is None:
            K, wd = self.pool_cols.shape
            A = sp.csr_matrix((self.pool_vals.ravel().astype(np.float64), (np.repeat(np.arange(K), wd), self.pool_cols.ravel())), shape=(K, self.ncls))
            A.sum_duplicates(); A.eliminate_zeros(); self.pool_A = A
        return self.pool_A

    def pair_tables(self, w):
        """for window w: list of (i, j, distance) over pairs of bits, and the diameter of every mask (int8 array)."""
        if not hasattr(self, '_pt'): self._pt = {}
        if w not in self._pt:
            W = self.S + [self.win_sites[w]]; N = self.N
            pairs = sorted(((abs(W[i][0]-W[j][0]) + abs(W[i][1]-W[j][1]), i, j) for i in range(N) for j in range(i+1, N)))
            masks = np.arange(1 << N, dtype=np.int64); diam = np.zeros(1 << N, dtype=np.int8)
            for d, i, j in pairs:                                   # ascending distance: later pairs overwrite
                both = ((masks >> i) & (masks >> j) & 1) == 1
                diam[both] = d
            self._pt[w] = ([(i, j, d) for d, i, j in pairs], diam)
        return self._pt[w]

    def initial_pool(self, slack=1, dmin=2):
        """skeleton: for every class E with at least 2 sites, the submodular rows u(E) <= u(E-i) + u(E-j) - u(E-i-j) on the
        pairs i, j of E whose distance is within `slack` of the diameter of E (and at least dmin, unless it is the diameter).
        The rows on diametral pairs are 'base' rows: they are never purged (they keep the programme bounded)."""
        total = 0
        for sl, base in ((0, True), (slack, False)):
            blocks = []
            for w in range(len(self.win_sites)):
                pairs, diam = self.pair_tables(w)
                _, first = np.unique(self.clsW[w], return_index=True); E = first.astype(np.int64)
                E = E[diam[E] > 0]
                for (i, j, d) in pairs:
                    sel = (((E >> i) & (E >> j) & 1) == 1) & (diam[E] - d <= sl)
                    if d < dmin: sel &= (diam[E] == d)
                    if sel.any(): blocks.append(self.add_rows(w, E[sel] ^ (1 << i) ^ (1 << j), (i, j)))
            total += self.push(blocks, base=base)
            if slack == 0: break
        return total

    def separate(self, u, thresh, max_add, order=2, per_class=None):
        """find rows with g(u) < thresh.  per_class = r: keep, for every class E = A + T and every order, only the r lowest
        rows; then add the lowest max_add of what is left.  Returns (number found, number added, lowest value)."""
        N = self.N; cand = []; nviol = 0; worst = np.inf
        for w in range(len(self.win_sites)):
            U = u[self.clsW[w]].reshape((2,)*N)
            def view(fix):                                  # fix: dict bit -> value
                ix = [slice(None)]*N
                for b, val in fix.items(): ix[N-1-b] = val
                return U[tuple(ix)].ravel()
            for k in range(1, order+1):
                for Tb in itertools.combinations(range(N), k):
                    g = np.zeros(1 << (N-k))
                    for R in range(1 << k):
                        sgn = 1.0 if bin(R).count('1') % 2 == 1 else -1.0
                        g += sgn * view({Tb[q]: (R >> q) & 1 for q in range(k)})
                    bad = np.nonzero(g < thresh)[0]
                    if len(bad) == 0: continue
                    nviol += len(bad); worst = min(worst, float(g[bad].min()))
                    A = bad.astype(np.int64)                # reduced index -> base mask: insert a 0 at each bit of T (ascending)
                    Tm = 0
                    for b in Tb: A = (A & ((1 << b) - 1)) | ((A >> b) << (b+1)); Tm |= 1 << b
                    cand.append((np.full(len(A), w, dtype=np.int64), A, np.full(len(A), Tm, dtype=np.int64), g[bad],
                                 self.clsW[w][A | Tm].astype(np.int64) * 8 + k))
        if not cand: return 0, 0, 0.0
        W = np.concatenate([c[0] for c in cand]); A = np.concatenate([c[1] for c in cand]); Tm = np.concatenate([c[2] for c in cand])
        gv = np.concatenate([c[3] for c in cand]); key = np.concatenate([c[4] for c in cand]); del cand
        if per_class:
            o = np.lexsort((gv, key)); ks = key[o]
            start = np.r_[0, np.nonzero(ks[1:] != ks[:-1])[0] + 1]; rank = np.arange(len(o)) - np.repeat(start, np.diff(np.r_[start, len(o)]))
            sel = o[rank < per_class]; W, A, Tm, gv = W[sel], A[sel], Tm[sel], gv[sel]
        if len(gv) > max_add:
            sel = np.argpartition(gv, max_add)[:max_add]; W, A, Tm, gv = W[sel], A[sel], Tm[sel], gv[sel]
        blocks = []
        for w in np.unique(W):
            for tm in np.unique(Tm[W == w]):
                sel = (W == w) & (Tm == tm); Tb = tuple(i for i in range(N) if (int(tm) >> i) & 1)
                blocks.append(self.add_rows(int(w), A[sel], Tb))
        return nviol, self.push(blocks), worst

def solve_dual(m, lam, rows=None, crossover=False, threads=None, time_limit=None, verbose=False, solver='ipm', pdlp_tol=1e-6):
    """The programme in its dual form (it has far fewer rows than the primal form):
         minimize s_single   s.t.  s = (H0 + lam H1)^T f + Pool^T a,   s_c <= 0 for every class c with >= 2 sites,   sum a = 1,  a >= 0.
       Its optimal value t* is the largest t with  g_i(u) >= t  for all pool rows i  for some u >= 0 with (H) and rho = 1; so t* < 0
       exactly when the pool rows exclude rho > 0, and then (f, a) is the certificate.  The row duals give u, used for the separation.
       rows: optional index array restricting the pool.  Returns status, t, u, f, a (a has full pool length), slope = dt*/dlam."""
    import highspy
    t0 = time.time(); P = m.pool_matrix(); nc = m.ncls
    if rows is not None: P = P[rows]
    K = P.shape[0]
    H = (m.H0 + lam * m.H1).tocsr()
    M = sp.vstack([H, P]).T.tocsr()[1:, :]                  # rows: classes 1..nc-1 ; columns: f (neq), a (K)
    nvar = m.neq + K
    A = sp.vstack([M, sp.csr_matrix((np.ones(K), (np.zeros(K, dtype=int), np.arange(m.neq, nvar))), shape=(1, nvar))]).tocsc()
    nr = nc; inf = highspy.kHighsInf
    c = np.asarray(M[0, :].todense()).ravel()               # objective: s_single
    lb = np.concatenate([np.full(m.neq, -inf), np.zeros(K)]); ub = np.full(nvar, inf)
    rl = np.full(nr, -inf); ru = np.zeros(nr); ru[0] = inf  # the row of the single-site class is free (it is the objective)
    rl[nr-1] = ru[nr-1] = 1.0
    h = highspy.Highs(); h.setOptionValue('output_flag', bool(verbose))
    lp = highspy.HighsLp(); lp.num_col_ = nvar; lp.num_row_ = nr; lp.col_cost_ = c; lp.col_lower_ = lb; lp.col_upper_ = ub
    lp.row_lower_ = rl; lp.row_upper_ = ru
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = A.indptr; lp.a_matrix_.index_ = A.indices; lp.a_matrix_.value_ = A.data
    h.passModel(lp); h.setOptionValue('solver', solver); h.setOptionValue('run_crossover', 'on' if crossover else 'off')
    if solver == 'pdlp': h.setOptionValue('pdlp_optimality_tolerance', float(pdlp_tol)); h.setOptionValue('kkt_tolerance', float(pdlp_tol))
    if threads: h.setOptionValue('threads', int(threads))
    if time_limit: h.setOptionValue('time_limit', float(time_limit))
    h.run()
    st = h.modelStatusToString(h.getModelStatus()); sol = h.getSolution(); info = h.getInfo()
    x = np.array(sol.col_value); y = np.array(sol.row_dual)
    u = np.zeros(nc); u[1] = 1.0
    if len(y) == nr: u[2:] = -y[1:nr-1]
    f = x[:m.neq] if len(x) == nvar else np.zeros(m.neq)
    a = np.zeros(m.pool_matrix().shape[0])
    if len(x) == nvar:
        if rows is None: a = x[m.neq:]
        else: a[rows] = x[m.neq:]
    return dict(status=st, t=float(info.objective_function_value), u=u, f=f, a=a, rows=nr, cols=nvar, secs=time.time()-t0,
                slope=float(f @ (m.H1 @ u)))

# =========================================================================================================
#  from the float multipliers to an exact certificate and its checking program
# =========================================================================================================
def exact_form(m, P, Q, eq_idx, f_int, row_idx, a_int):
    """class coefficients (Python ints) of  sum f_B (Q R_B + P I_B) + sum a_k g_k."""
    s = [0] * m.ncls
    for Hm, mult in ((m.H0, Q), (m.H1, P)):
        ip, ix, dt = Hm.indptr, Hm.indices, Hm.data
        for B, fB in zip(eq_idx, f_int):
            for p in range(ip[B], ip[B+1]): s[ix[p]] += mult * int(round(dt[p])) * fB
    PA = m.pool_matrix(); ip, ix, dt = PA.indptr, PA.indices, PA.data
    for k, a in zip(row_idx, a_int):
        for p in range(ip[k], ip[k+1]): s[ix[p]] += int(round(dt[p])) * a
    return s

def gamma_of(m, s):
    g = s[1]; pos = 0
    for c in range(2, m.ncls):
        if s[c] > 0: g += s[c] * int(m.size[c]); pos += 1
    return g, pos

def a_unit(Q):
    u = 1
    while u * 8 <= Q: u *= 2                      # largest power of two <= Q/4
    return u

def extract(m, r, P, Q, log=lambda *a: None, drop=0.0, scales=(10**6, 10**7, 10**8, 10**9, 10**10, 10**11, 10**12, 10**13)):
    """r: result of solve_dual at lambda = P/Q with t* < 0.  Integers f_B = round(D f), a_k = A_UNIT * round(D Q a / A_UNIT);
    the scale D is the first for which Gamma < 0 with at least half of the float margin left.  Returns a dict or None."""
    f = np.asarray(r['f'], dtype=float); a = np.asarray(r['a'], dtype=float); M = a_unit(Q)
    keep = np.nonzero(a > drop)[0]; eq_idx = np.arange(m.neq)
    for D in scales:
        f_int = [int(round(float(v) * D)) for v in f]
        b_int = [int(round(float(v) * D * Q / M)) for v in a[keep]]
        rows = [k for k, v in zip(keep.tolist(), b_int) if v > 0]; b_pos = [v for v in b_int if v > 0]
        eqs = [B for B, v in zip(eq_idx.tolist(), f_int) if v != 0]; f_nz = [v for v in f_int if v != 0]
        s = exact_form(m, P, Q, eqs, f_nz, rows, [v * M for v in b_pos]); g, pos = gamma_of(m, s)
        rel = g / (D * Q)
        log('   scale 1e%d: %d rows, %d equations, Gamma/scale = %.3e (t* = %.3e), classes with s_c > 0: %d'
            % (round(np.log10(D)), len(rows), len(eqs), rel, r['t'], pos))
        if g < 0 and rel < 0.5 * r['t']:          # comfortably negative: at least half of the float margin survives
            return dict(P=P, Q=Q, D=D, M=M, eqs=eqs, f=f_nz, rows=rows, b=b_pos, gamma=g)
    return None

def pack(ints):
    return base64.b85encode(zlib.compress(' '.join(str(int(v)) for v in ints).encode('ascii'), 9)).decode('ascii')
def wrap(s, name):
    return name + ' = (\n' + '\n'.join('    "%s"' % ln for ln in textwrap.wrap(s, 110)) + '\n)'

def write_run(m, cert, path, template, log=lambda *a: None, check=True):
    fd = sorted((int(m.eq_masks[B]), v) for B, v in zip(cert['eqs'], cert['f']))
    flist = []; prev = 0
    for mask, v in fd: flist += [mask - prev, v]; prev = mask
    gd = sorted((int(m.pool_prov[k][0]), int(m.pool_prov[k][2]), int(m.pool_prov[k][1]), v) for k, v in zip(cert['rows'], cert['b']))   # (window, T, A, b)
    glist = []; i = 0
    while i < len(gd):
        j = i
        while j < len(gd) and gd[j][:2] == gd[i][:2]: j += 1
        glist += [gd[i][0], gd[i][1], j - i]; prev = 0
        for (_, _, A, v) in gd[i:j]: glist += [A - prev, v]; prev = A
        i = j
    sub = {'P': str(cert['P']), 'Q': str(cert['Q']), 'S': repr([tuple(int(v) for v in p) for p in m.S]),
           'EXTRA': repr([tuple(int(v) for v in p) for p in m.win_sites]), 'AUNIT': str(cert['M']),
           'FDATA': wrap(pack(flist), 'F_DATA'), 'GDATA': wrap(pack(glist), 'G_DATA')}
    text = template if '@@P@@' in template else open(template, encoding='ascii').read()     # the template's text, or a path to it
    code = re.sub(r'@@([A-Z]+)@@', lambda mo: sub[mo.group(1)], text)   # one pass over the template
    with open(path, 'w', encoding='ascii', newline='\n') as fh: fh.write(code)
    if not check: return True
    t0 = time.time(); r = subprocess.run([sys.executable, '-I', path], capture_output=True, text=True)
    log('   wrote %s (%d bytes); its exact check: exit %d in %.0f s, output %s %s'
        % (os.path.basename(path), len(code), r.returncode, time.time()-t0, r.stdout.strip()[-60:], r.stderr.strip()[-80:]))
    return r.returncode == 0

# =========================================================================================================
#  the search for one shape
# =========================================================================================================
def floor_grid(x, q): return math.floor(x * q + 1e-9)

def make_exact(m, r, lam_p, q, outdir, name):
    cert = extract(m, r, lam_p, q, log)
    if cert is None: return False
    return write_run(m, cert, os.path.join(outdir, 'run_%s_%d_%d.py' % (name, lam_p, q)), TEMPLATE, log)

def certify_restricted(m, lam_p, q, r, outdir, name):
    """re-solve on the rows that carry weight, with crossover (a basic solution has few rows), then make it exact."""
    a = r['a']; ncand = min(len(a), max(3 * m.ncls, 1000))
    cand = np.sort(np.argsort(-a)[:ncand]); cand = cand[a[cand] > 1e-11]
    log('   re-solving on the %d heaviest rows, with crossover ...' % len(cand))
    r2 = solve_dual(m, lam_p / q, rows=cand, crossover=True)
    log('   status %s, t* = %.4e, %d rows carry weight (%.0f s)' % (r2['status'], r2['t'], int((r2['a'] > 1e-13).sum()), r2['secs']))
    if r2['status'] != 'Optimal' or r2['t'] >= 0: return False
    return make_exact(m, r2, lam_p, q, outdir, name)

def save_ckpt(path, m, state):
    tmp = path + '.tmp.npz'
    np.savez(tmp, prov=m.pool_prov, base=m.pool_base, S=np.array(m.S, dtype=np.int64), state=np.array(json.dumps(state)))
    os.replace(tmp, path)

def run_shape(name, S, lam0, outdir, order=3, slack=1, margin=5e-5, q=10000, tol=1e-7, keep1=3e-3, keep2=3e-4, max_lp=8, bonus=6e-4,
              max_add_factor=12):
    """lam0: a rate at which the skeleton alone is expected to certify (an early certificate is written if it does).
    Then: add every row of order <= `order` that lies below t*, move to the estimated threshold, repeat.  Every rate
    that improves on the best one so far is made exact at once (re-solve on the heaviest rows with crossover, round,
    write the certificate program, run it)."""
    os.makedirs(outdir, exist_ok=True); ckpt = os.path.join(outdir, 'checkpoint_%s.npz' % name)
    m = Model(S, log)
    st = dict(it=0, lam_p=floor_grid(lam0, q), best=None, okfloat={}, fails={}, done=False)
    if os.path.exists(ckpt):
        z = np.load(ckpt, allow_pickle=False)
        if z['S'].tolist() == [list(p) for p in m.S]:
            st = json.loads(str(z['state'])); m.load_pool(z['prov'], z['base'])
            st['okfloat'] = {int(k): v for k, v in st['okfloat'].items()}; st['fails'] = {int(k): v for k, v in st['fails'].items()}
            log('resumed from %s: %d LPs done, pool %d rows, next rate %d/%d, best certified so far %s' % (os.path.basename(ckpt), st['it'], len(m.pool_hash), st['lam_p'], q, st['best']))
    if st['it'] == 0:
        k = m.initial_pool(slack, 2); log('skeleton: %d rows (%d of them permanent)' % (k, int(m.pool_base.sum())))
    while not st['done'] and st['it'] < max_lp:
        it = st['it'] + 1; lam_p = st['lam_p']
        log('LP %d at lambda = %d/%d = %.4f (%d classes, %d rows) ...' % (it, lam_p, q, lam_p / q, m.ncls, len(m.pool_hash)))
        r = solve_dual(m, lam_p / q)
        log('   status %s, t* = %.4e, slope %.3f, %.0f s' % (r['status'], r['t'], r['slope'], r['secs']))
        if r['status'] != 'Optimal': log('   the solver did not finish; stopping the search for this shape'); break
        slope = max(r['slope'], 1e-6); thr = lam_p / q - r['t'] / slope; good = r['t'] < -margin
        if good and (st['best'] is None or lam_p > st['best']):          # make it exact at once: every improvement is certified
            if certify_restricted(m, lam_p, q, r, outdir, name): st['best'] = lam_p; log('   CERTIFIED %d/%d = %.4f' % (lam_p, q, lam_p / q))
            else: good = False; log('   no exact certificate at %d/%d' % (lam_p, q))
        if good: st['okfloat'][lam_p] = r['t']
        else: st['fails'][lam_p] = st['fails'].get(lam_p, 0) + 1
        # drop rows far from active at this solution, then add the rows of order <= `order` that lie below t*
        sl = m.pool_matrix() @ r['u'] - r['t']; gone = m.purge((r['a'] > 1e-9) | (sl < (keep1 if it == 1 else keep2)))
        t0 = time.time(); nv, na, worst = m.separate(r['u'], r['t'] - tol, int(max_add_factor * m.ncls), order=order)
        log('   dropped %d slack rows; %d rows lie below t*, %d added (%.0f s); pool %d rows; threshold estimate %.5f' % (gone, nv, na, time.time()-t0, len(m.pool_hash), thr))
        nxt = floor_grid(thr + bonus, q) if it == 1 else floor_grid(thr - margin / slope, q)
        top = max(st['okfloat']) if st['okfloat'] else None
        if nxt == lam_p and not good: nxt = lam_p - 1
        while nxt in st['fails'] and (st['fails'][nxt] >= 2 or na == 0) and (top is None or nxt > top): nxt -= 1
        st['it'] = it
        if top is not None and nxt <= top: st['done'] = True
        else: st['lam_p'] = nxt
        save_ckpt(ckpt, m, st)
    log('SHAPE %s done: best certified %s' % (name, ('%d/%d = %.4f' % (st['best'], q, st['best'] / q)) if st['best'] else 'none'))
    return st['best']

# =========================================================================================================
#  main
# =========================================================================================================
SHAPES = {                                 # name: (sites, starting rate)
    '3x3':  (rect(3, 3), 0.3810),          # self-test, a few seconds
    '3x3m': (rect(3, 3) + [(1, 3)], 0.3852),
    'd13':  (ball(2), 0.3868),
    '3x4':  (rect(3, 4), 0.3875),
    '3x5':  (rect(3, 5), 0.3875),
    '4x4':  (rect(4, 4), 0.3885),
    'd17':  (ball(2) + [(3, 0), (-3, 0), (0, 3), (0, -3)], 0.3885),
}

if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if '=' not in a]; opts = dict(a.split('=', 1) for a in sys.argv[1:] if '=' in a)
    names = args or ['3x3', '3x4']
    for nm in names:
        if nm not in SHAPES: sys.exit('unknown shape %r; known: %s' % (nm, ', '.join(SHAPES)))
    import highspy, scipy
    TEMPLATE = template_text()
    log('START', names, 'python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__, 'highspy ok')
    for nm in names:
        S, lam0 = SHAPES[nm]
        try:
            best = run_shape(nm, S, float(opts.get('start', lam0)), OUT, order=int(opts.get('order', 3)), max_lp=int(opts.get('max_lp', 8)),
                             keep2=float(opts.get('keep2', 3e-4)), tol=float(opts.get('tol', 1e-7)))
            if nm == '3x3' and len(names) > 1 and (best is None or best < 3815):
                log('the self-test did not reach 0.3815; stopping'); break
        except MemoryError as e: log('OUT OF MEMORY in', nm, repr(e))
        except Exception as e:
            import traceback; log('ERROR in', nm, repr(e)); log(traceback.format_exc())
    log('END')
```
