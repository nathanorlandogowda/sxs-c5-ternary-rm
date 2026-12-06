# Exact search: does RM_3(5,5) contain a word of weight w whose projection along x_5 has weight 18 or 24?
#
# Write f(y,t) = g0(y) + t*g1(y) + t^2*g2(y), y in F_3^4, t = x_5.
#   g2 in RM(3,4) (= 2 * projection), g1 in RM(4,4), g0 in RM(5,4).
# The projection weight |g2| is 18 or 24. Up to AGL(4,3) and a scalar, g2 is then
#   N18 = (y0^2-1)*y1       (Delsarte-Goethals-MacWilliams minimum words)
#   N24 = y0*y1*y2          (Leducq second-weight words)
# Cost of a fibre y (nonzeros of f among the 3 points (y,t)):
#   g2(y) != 0: cost = 1, 2, 3  <=>  g0(y) = g2(y)*(g1(y)^2 - 1) + g2(y)*x  with x = cost-1
#   g2(y) == 0: cost 2 if g1(y) != 0; cost 3 if g1(y) == 0 and g0(y) != 0; else 0.
# Total weight w = |T2| + sum_x + 2*j1 + 3*j0, where
#   j1 = #{outside points with g1 != 0} and j0 = #{outside points with g1 = 0 and g0 != 0}.
# The search is exhaustive over g1 (outside pattern + kernel coset), outside g0 values, and x vectors
# (precomputed syndrome tables).
import sys, itertools, numpy as np, time
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)) + '/..')
from verify_cert import degree

P4 = [tuple((i // 3**t) % 3 for t in range(4)) for i in range(81)]

def mono_matrix(maxdeg):
    mons = [a for a in itertools.product(range(3), repeat=4) if sum(a) <= maxdeg]
    H = np.array([[int(np.prod([p[t]**a[t] for t in range(4)])) % 3 for p in P4] for a in mons], dtype=np.int64)
    return H

H3 = mono_matrix(3)   # parity checks of RM(4,4): 31 x 81
H2 = mono_matrix(2)   # parity checks of RM(5,4): 15 x 81
assert H3.shape == (31, 81) and H2.shape == (15, 81)

def rref(A):
    """Row reduce over F_3. Returns (R, pivots)."""
    A = A.copy() % 3; r = 0; piv = []
    rows, cols = A.shape
    for c in range(cols):
        p = None
        for i in range(r, rows):
            if A[i, c] % 3: p = i; break
        if p is None: continue
        A[[r, p]] = A[[p, r]]
        inv = 1 if A[r, c] == 1 else 2
        A[r] = (A[r] * inv) % 3
        for i in range(rows):
            if i != r and A[i, c]:
                A[i] = (A[i] - A[i, c] * A[r]) % 3
        piv.append(c); r += 1
        if r == rows: break
    return A[:r], piv

def nullspace(A):
    """Basis (rows) of {z : A z = 0} over F_3."""
    R, piv = rref(A)
    n = A.shape[1]; free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        z = np.zeros(n, dtype=np.int64); z[f] = 1
        for i, c in enumerate(piv):
            z[c] = (-R[i, f]) % 3
        basis.append(z)
    return np.array(basis, dtype=np.int64).reshape(len(basis), n)

def solve(A, b):
    """One solution of A z = b over F_3, or None."""
    Ab = np.concatenate([A % 3, (b % 3).reshape(-1, 1)], axis=1)
    R, piv = rref(Ab)
    n = A.shape[1]
    if n in piv: return None
    z = np.zeros(n, dtype=np.int64)
    for i, c in enumerate(piv): z[c] = R[i, n]
    return z % 3

def left_null(A):
    return nullspace(A.T % 3)

PW = 3 ** np.arange(15, dtype=np.int64)
def enc(S):   # S (..., 15) trits -> int
    return (S % 3) @ PW

def syndrome_tables(cols, Rmax):
    """cols: list of 15-vectors (g2(y)*H2[:,y]) for y in T2. For each R <= Rmax, a boolean table over syndromes
    s = sum_y x_y cols[y] (x_y in {0,1,2}, sum x_y = R) is built by meet-in-the-middle."""
    n = len(cols); h = n // 2
    def half(cs):
        k = len(cs)
        X = np.array(list(itertools.product(range(3), repeat=k)), dtype=np.int64) if k else np.zeros((1, 0), dtype=np.int64)
        C = np.array(cs, dtype=np.int64).reshape(k, 15)
        S = (X @ C) % 3 if k else np.zeros((1, 15), dtype=np.int64)
        return X.sum(1), S
    sl, Sl = half(cols[:h]); sr, Sr = half(cols[h:])
    tabs = {}
    for R in range(Rmax + 1):
        t = np.zeros(3**15, dtype=bool)
        for r1 in range(R + 1):
            L = Sl[sl == r1]; Rr = Sr[sr == R - r1]
            if len(L) == 0 or len(Rr) == 0: continue
            for i0 in range(0, len(L), 2000):
                blk = (L[i0:i0+2000, None, :] + Rr[None, :, :]) % 3
                t[enc(blk).ravel()] = True
        tabs[R] = t
    return tabs

def run(w, g2name, verbose=True, g2vec=None):
    if g2vec is not None: g2 = np.array(g2vec, dtype=np.int64)
    elif g2name == 'N18': g2 = np.array([((p[0]**2 - 1) * p[1]) % 3 for p in P4], dtype=np.int64)
    else:               g2 = np.array([(p[0] * p[1] * p[2]) % 3 for p in P4], dtype=np.int64)
    assert (H2 @ g2 % 3 == 0).all() or True
    # g2 must lie in RM(3,4): check against the parity checks of RM(3,4) (= RM(4,4) monomials)
    H4 = mono_matrix(4)
    assert (H4 @ g2 % 3 == 0).all(), 'g2 not in RM(3,4)'
    T2 = [i for i in range(81) if g2[i]]; Out = [i for i in range(81) if not g2[i]]
    E = w - len(T2)
    if E < 0: return []
    J1 = E // 2
    A = H3[:, T2]; B = H3[:, Out]
    P = left_null(A)                      # rows p with p A = 0
    M = (P @ B) % 3 if len(P) else np.zeros((0, len(Out)), dtype=np.int64)
    K0 = nullspace(A)                     # kernel: g1 supported in T2
    k0 = len(K0)
    cols = [(g2[y] * H2[:, y]) % 3 for y in T2]
    tabs = syndrome_tables(cols, E)
    if verbose: print(f'w={w} {g2name}: |T2|={len(T2)} E={E} dim K0={k0} rank-left={len(P)}', flush=True)
    sols = []; nq = 0; ng1 = 0
    allK = np.array(list(itertools.product(range(3), repeat=k0)), dtype=np.int64) @ K0 % 3 if k0 else np.zeros((1, len(T2)), dtype=np.int64)
    # all outside patterns u (weight <= J1, nonzero entries) with M u = 0, by meet-in-the-middle on syndromes
    nO = len(Out)
    def partials(k):
        res = []
        for O in itertools.combinations(range(nO), k):
            for vals in itertools.product((1, 2), repeat=k):
                sv = np.zeros(M.shape[0], dtype=np.int64)
                for o, v in zip(O, vals): sv = (sv + v * M[:, o]) % 3
                res.append((O, vals, tuple(sv)))
        return res
    pats = set()
    half = {}
    for k in range(0, (J1 + 1) // 2 + 1):
        for O, vals, sv in partials(k):
            half.setdefault(sv, []).append((O, vals))
    for k in range(0, J1 // 2 + 1):
        for O, vals, sv in partials(k):
            need = tuple((-np.array(sv)) % 3) if len(sv) else ()
            for O2, vals2 in half.get(need, []):
                d = dict(zip(O, vals))
                ok = True
                for o, v in zip(O2, vals2):
                    if o in d: ok = False; break
                    d[o] = v
                if ok and len(d) <= J1:
                    pats.add(tuple(sorted(d.items())))
    pats = sorted(pats, key=len)
    if verbose: print(f'   outside g1 patterns: {len(pats)} (by size {[sum(1 for q in pats if len(q)==j) for j in range(J1+1)]})', flush=True)
    for pat in pats:
            j1 = len(pat); O1 = tuple(o for o, v in pat); vals = tuple(v for o, v in pat)
            if True:
                u = np.zeros(len(Out), dtype=np.int64)
                for o, v in zip(O1, vals): u[o] = v
                if len(P) and ((M @ u) % 3).any(): continue
                z0 = solve(A, (-(B @ u)) % 3)
                assert z0 is not None
                for zk in allK:
                    z = (z0 + zk) % 3
                    g1 = np.zeros(81, dtype=np.int64); g1[T2] = z
                    for o, v in zip(O1, vals): g1[Out[o]] = v
                    assert (H3 @ g1 % 3 == 0).all()
                    ng1 += 1
                    base = np.zeros(81, dtype=np.int64)
                    base[T2] = (g2[T2] * (g1[T2]**2 - 1)) % 3
                    rest = [o for o in range(len(Out)) if o not in O1]
                    for j0 in range(0, (E - 2*j1) // 3 + 1):
                        R = E - 2*j1 - 3*j0
                        for O0 in itertools.combinations(rest, j0):
                            for v0 in itertools.product((1, 2), repeat=j0):
                                for v1 in itertools.product(range(3), repeat=j1):
                                    g0 = base.copy()
                                    for o, v in zip(O0, v0): g0[Out[o]] = v
                                    for o, v in zip(O1, v1): g0[Out[o]] = v
                                    s = (-(H2 @ g0)) % 3
                                    nq += 1
                                    if tabs[R][int(enc(s))]:
                                        sols.append((g1.copy(), g0.copy(), R))
    if verbose: print(f'   g1 candidates={ng1} queries={nq} hits={len(sols)}', flush=True)
    return sols, g2, T2

def reconstruct(g2, T2, g1, g0, R, w):
    """Recover an x vector for a hit, build f on F_3^5 and verify weight and degree directly."""
    cols = [(g2[y] * H2[:, y]) % 3 for y in T2]
    s = (-(H2 @ g0)) % 3
    def xs(n, R):
        # all x in {0,1,2}^n with sum R
        if n == 0:
            if R == 0: yield ()
            return
        for v in range(min(2, R) + 1):
            for rest in xs(n - 1, R - v): yield (v,) + rest
    for X in xs(len(T2), R):
        if (((np.array(X) @ np.array(cols)) - s) % 3 == 0).all():
            G0 = g0.copy()
            for y, x in zip(T2, X): G0[y] = (G0[y] + g2[y] * x) % 3
            f = [0] * 243
            for i in range(243):
                y = i % 81; t = i // 81
                f[i] = int((G0[y] + t * g1[y] + t * t * g2[y]) % 3)
            return f, sum(1 for v in f if v), degree(f, 5)
    return None

if __name__ == '__main__':
    reps = [('N18', None), ('N24', None)]
    if len(sys.argv) > 2:
        reps = [(f'R{i}', [int(c) for c in l.strip()]) for i, l in enumerate(open(sys.argv[2])) if l.strip()]
    for w in [int(a) for a in sys.argv[1].split(',')]:
        for nm, vec in reps:
            t0 = time.time()
            out = run(w, nm, g2vec=vec)
            if not out: continue
            sols, g2, T2 = out
            print(f'   time {time.time()-t0:.1f}s', flush=True)
            if sols:
                g1, g0, R = sols[0]
                if R <= 8:
                    rec = reconstruct(g2, T2, g1, g0, R, w)
                    print('   example: weight', rec[1] if rec else None, 'degree', rec[2] if rec else None, flush=True)
