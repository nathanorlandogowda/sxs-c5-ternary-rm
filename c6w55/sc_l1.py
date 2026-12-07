# Second check of L1 (independent of l1.c): (1) weight distribution of RM_3(3,4) from slices in RM_3(3,3)
# (numpy, ternary FFT mod three primes, CRT), (2) A_w of RM_3(4,4) = dual, by MacWilliams (exact integers),
# (3) stabiliser orders of the l1 reps by a level-wise frame search (numpy), (4) orbit sums == A_w for w <= 22.
import sys, itertools, numpy as np
from math import comb
reps_file = sys.argv[1]
pts3 = np.array(list(itertools.product(range(3), repeat=3)))[:, ::-1]          # index i -> digits (x1,x2,x3) little endian
mons = [e for e in itertools.product(range(3), repeat=3)]
def ev(e, P): return np.prod([P[:, t] ** e[t] for t in range(3)], axis=0) % 3
low = [e for e in mons if sum(e) <= 1]; m2 = [e for e in mons if sum(e) == 2]; m3 = [e for e in mons if sum(e) == 3]
assert len(low) == 4 and len(m2) == 6 and len(m3) == 7
V2 = np.array([ev(e, pts3) for e in m2], dtype=np.int64); V3 = np.array([ev(e, pts3) for e in m3], dtype=np.int64)
VL = np.array([ev(e, pts3) for e in low], dtype=np.int64)
D2 = np.array(list(itertools.product(range(3), repeat=6)))[:, ::-1]; D3 = np.array(list(itertools.product(range(3), repeat=7)))[:, ::-1]
DL = np.array(list(itertools.product(range(3), repeat=4)))
L = (DL @ VL) % 3                                                             # 81 words of RM(1,3)
W3 = (D3 @ V3) % 3; W2 = (D2 @ V2) % 3
# n[t3, u2, w]: number of RM(3,3) words with deg-3 digits t3, deg-2 digits u2, weight w
n = np.zeros((2187, 729, 28), dtype=np.int64)
for t3 in range(2187):
    base = (W3[t3][None, :] + W2) % 3                                        # 729 x 27
    allw = (base[:, None, :] + L[None, :, :]) % 3                            # 729 x 81 x 27
    wt = (allw != 0).sum(2)
    for w in range(28): n[t3, :, w] = (wt == w).sum(1)
assert n.sum() == 3 ** 17
# index of u in D2 order: u = sum d_j 3^j with d_j = D2[u][j]; negation / FFT over the 6 digits
primes = [2147483629, 2147483587, 2147483563]                               # all = 1 mod 3
def fft_count(p):
    assert p % 3 == 1
    g = 2
    while True:
        om = pow(g, (p - 1) // 3, p)
        if om != 1: break
        g += 1
    F = n.copy() % p                                                         # shape (2187, 729, 28)
    F = F.reshape(2187, *([3] * 6)[::-1], 28)                                # axes: t3, d5..d0, w  (C order: last digit fastest = d0)
    for ax in range(1, 7):
        x0 = np.take(F, 0, axis=ax); x1 = np.take(F, 1, axis=ax); x2 = np.take(F, 2, axis=ax)
        y0 = (x0 + x1 + x2) % p; y1 = (x0 + om * x1 % p + om * om % p * x2) % p; y2 = (x0 + om * om % p * x1 + om * x2) % p
        F = np.stack([y0, y1, y2], axis=ax)
    F = F.reshape(-1, 28)
    acc = np.zeros(82, dtype=object)
    for c0 in range(0, F.shape[0], 40000):
        P = F[c0:c0 + 40000]
        sq = np.zeros((P.shape[0], 55), dtype=np.int64)
        for a in range(28):
            sq[:, a:a + 28] = (sq[:, a:a + 28] + (P[:, a:a + 1] * P) % p) % p
        cu = np.zeros((P.shape[0], 82), dtype=np.int64)
        for a in range(28):
            cu[:, a:a + 55] = (cu[:, a:a + 55] + (P[:, a:a + 1] * sq) % p) % p
        s = cu.sum(0) % p
        acc = (acc + s.astype(object)) % p
    inv = pow(729, p - 2, p)
    return [int(x) * inv % p for x in acc]
res = [fft_count(p) for p in primes]
Mod = primes[0] * primes[1] * primes[2]
B = []
for w in range(82):
    x = 0
    for p, r in zip(primes, res):
        q = Mod // p; x += r[w] * q * pow(q, p - 2, p)
    B.append(x % Mod)
assert sum(B) == 3 ** 31 and B[0] == 1 and all(B[w] == 0 for w in range(1, 18)), "RM(3,4) distribution check failed"
def K(w, j, nn=81, q=3): return sum((-1) ** s * (q - 1) ** (w - s) * comb(j, s) * comb(nn - j, w - s) for s in range(w + 1))
A = []
for w in range(82):
    t = sum(B[j] * K(w, j) for j in range(82)); assert t % 3 ** 31 == 0; A.append(t // 3 ** 31)
assert sum(A) == 3 ** 50
print("RM(3,4) distribution (w<=27):", {w: B[w] for w in range(28) if B[w]})
print("A_w RM(4,4) by MacWilliams (w<=22):", {w: A[w] for w in range(23) if A[w]})
# stabilisers
pts4 = np.array(list(itertools.product(range(3), repeat=4)))[:, ::-1]
def idx(P): return (P * np.array([1, 3, 9, 27])).sum(-1)
def gl(k):
    r = 1
    for i in range(k): r *= 3 ** k - 3 ** i
    return r
def stab(f):
    S = np.nonzero(f)[0]; k = len(S)
    if k == 0: return 2 * 81 * gl(4)
    # frame
    fr = [S[0]]; basis = []
    for s in S:
        v = (pts4[s] - pts4[fr[0]]) % 3
        M = np.array(basis + [v]) if basis else v[None]
        # rank mod 3
        A_ = M.copy() % 3; r = 0
        for c in range(4):
            piv = [i for i in range(r, len(A_)) if A_[i, c]]
            if not piv: continue
            A_[[r, piv[0]]] = A_[[piv[0], r]]; A_[r] = A_[r] * A_[r, c] % 3
            for i in range(len(A_)):
                if i != r and A_[i, c]: A_[i] = (A_[i] - A_[i, c] * A_[r]) % 3
            r += 1
        if r > len(basis): basis.append(v); fr.append(s)
    d = len(basis)
    # rows: images of frame points; level-wise extension with flat checks
    rows = np.array([[s] for s in S]); c = (f[S] * f[fr[0]]) % 3
    for lev in range(1, d + 1):
        m = len(rows); R = np.repeat(rows, k, 0); Cc = np.repeat(c, k); newp = np.tile(S, m)
        R = np.concatenate([R, newp[:, None]], 1)
        ok = np.ones(len(R), bool)
        # all points of the flat with a_lev != 0: x = q0 + sum a_j (q_j - q0), image = p0 + sum a_j (p_j - p0)
        prev = [a for a in itertools.product(range(3), repeat=lev - 1)]
        for a in prev:
            x_prev = (pts4[fr[0]] + sum(a[j] * (pts4[fr[j + 1]] - pts4[fr[0]]) for j in range(lev - 1))) % 3
            ip = (pts4[R[:, 0]] + sum(a[j] * (pts4[R[:, j + 1]] - pts4[R[:, 0]]) for j in range(lev - 1))) % 3
            ok &= idx(ip) != R[:, lev]                                      # independence: new point not in old flat
            for al in (1, 2):
                x = (x_prev + al * (pts4[fr[lev]] - pts4[fr[0]])) % 3
                im = (ip + al * (pts4[R[:, lev]] - pts4[R[:, 0]])) % 3
                ok &= f[idx(im)] == (Cc * f[idx(x)]) % 3
        rows = R[ok]; c = Cc[ok]
    return len(rows) * 3 ** (d * (4 - d)) * gl(4 - d)
G4 = 2 * 81 * gl(4)
osum = {}; nr = 0; bad = 0
for line in open(reps_file):
    w, st, s = line.split(); f = np.frombuffer(s.encode(), dtype=np.uint8).astype(np.int64) - 48
    assert (f != 0).sum() == int(w)
    # degree <= 4 check by coefficient transform
    c = f.reshape([3] * 4).copy()
    for ax in range(4):
        a0, a1, a2 = [np.take(c, i, axis=ax) for i in range(3)]
        b1 = (a2 - a1) % 3; b2 = (a1 - a0 - b1) % 3; c = np.stack([a0, b1, b2], axis=ax)
    degs = np.array([sum(i) for i in itertools.product(range(3), repeat=4)]).reshape([3] * 4)
    if (c[degs > 4] != 0).any(): bad += 1
    sz = stab(f)
    if sz != int(st): print("stabiliser differs from l1.c:", w, sz, st)
    assert G4 % sz == 0; osum[int(w)] = osum.get(int(w), 0) + G4 // sz; nr += 1
ok = all(osum.get(w, 0) == A[w] for w in range(23))
print(f"reps={nr} degree>4: {bad}  orbit sums == MacWilliams A_w for all w<=22: {ok}")
