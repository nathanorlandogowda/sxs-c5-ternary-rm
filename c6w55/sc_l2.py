# Second check of L2 (independent of l2.c; uses only the L1 reps as data):
# GL(4,3) sweep in numpy -> Lambda(r0) for every r0 rep, translation classes, key2 buckets, generated G per r0
# (counts compared with l2.c), and an independent AGL-invariant (line-type histograms over the 121 directions) of
# every generated G compared with the same invariant of the l2.c reps.   Usage: sc_l2.py l1_reps l2_reps l2_log l2_lambda
import sys, itertools, numpy as np
from multiprocessing import Pool
P4 = np.array(list(itertools.product(range(3), repeat=4)))[:, ::-1]
w3 = np.array([1, 3, 9, 27])
ADD = ((P4[:, None, :] + P4[None, :, :]) % 3 @ w3).astype(np.int16)            # 81 x 81
SM = np.array([[0] * 81, list(range(81)), list(((2 * P4) % 3) @ w3)], dtype=np.int16)
def coeffs(f, n):
    c = f.reshape([3] * n).copy()                                               # axis 0 = last coordinate (C order)
    for ax in range(n):
        a0, a1, a2 = [np.take(c, i, axis=ax) for i in range(3)]
        b1 = (a2 - a1) % 3; b2 = (a1 - a0 - b1) % 3; c = np.stack([a0, b1, b2], axis=ax)
    return c.reshape(-1)
deg4 = np.array([sum(p) for p in P4])
D4 = np.nonzero(deg4 == 4)[0]; D34 = np.nonzero((deg4 == 3) | (deg4 == 4))[0]
def kap(e, x): return (1 - x * x) if e == 0 else (-x if e == 1 else -1)
Kv = np.array([[np.prod([kap(P4[e][i], P4[x][i]) for i in range(4)]) % 3 for e in D4] for x in range(81)], dtype=np.int64)
Klo = (Kv[:, :10] << (6 * np.arange(10))).sum(1); Khi = (Kv[:, 10:] << (6 * np.arange(9))).sum(1)
Kv2 = (2 * Kv) % 3; Klo2 = (Kv2[:, :10] << (6 * np.arange(10))).sum(1); Khi2 = (Kv2[:, 10:] << (6 * np.arange(9))).sum(1)   # digit sums <= 2*22 < 64
def top4key(f): c = coeffs(f, 4); return int((c[D4] * 3 ** np.arange(19)).sum())
def gl4():
    out = []
    for c1 in range(1, 81):
        sp1 = {0, c1, int(SM[2][c1])}
        for c2 in range(1, 81):
            if c2 in sp1: continue
            sp2 = {int(ADD[a, b]) for a in sp1 for b in (0, c2, int(SM[2][c2]))}
            c3s = [c for c in range(1, 81) if c not in sp2]
            for c3 in c3s:
                sp3 = {int(ADD[a, b]) for a in sp2 for b in (0, c3, int(SM[2][c3]))}
                c4 = np.array([c for c in range(1, 81) if c not in sp3], dtype=np.int16)
                out.append(np.stack([np.full(len(c4), c1), np.full(len(c4), c2), np.full(len(c4), c3), c4], 1).astype(np.int16))
    return np.concatenate(out)
def work(args):
    ri, f, targets = args
    GL = np.load('gl4.npy', mmap_mode='r'); S = np.nonzero(f)[0]; res = {}
    for c0 in range(0, len(GL), 2_000_000):
        C = np.asarray(GL[c0:c0 + 2_000_000]); lo = np.zeros(len(C), np.int64); hi = np.zeros(len(C), np.int64); imgs = []
        for q in S:
            d = P4[q]; im = SM[d[0]][C[:, 0]]
            for i in range(1, 4): im = ADD[im, SM[d[i]][C[:, i]]]
            imgs.append(im)
            if f[q] == 1: lo += Klo[im]; hi += Khi[im]
            else: lo += Klo2[im]; hi += Khi2[im]
        key = np.zeros(len(C), np.int64)
        for i in range(10): key += (((lo >> (6 * i)) & 63) % 3) * 3 ** i
        for i in range(9): key += (((hi >> (6 * i)) & 63) % 3) * 3 ** (10 + i)
        for j, (tk, c) in targets.items():
            for cc, kk in ((1, tk), (2, c)):
                hit = np.nonzero(key == kk)[0]
                if len(hit):
                    H = np.zeros((len(hit), 81), np.int8)
                    for a, q in enumerate(S): H[np.arange(len(hit)), np.array(imgs[a])[hit]] = (cc * f[q]) % 3
                    res.setdefault(j, set()).update(map(bytes, np.unique(H, axis=0)))
    return ri, [(j, np.array([np.frombuffer(x, np.int8) for x in v])) for j, v in res.items()]
def neg3(k): # negate a base-3 encoded vector of 19 digits
    d = [(k // 3 ** i) % 3 for i in range(19)]; return sum(((-x) % 3) * 3 ** i for i, x in enumerate(d))
if __name__ == '__main__':
    reps = [(int(l.split()[0]), np.frombuffer(l.split()[2].encode(), np.uint8).astype(np.int64) - 48) for l in open(sys.argv[1])]
    wset = {w for w, _ in reps} | {0}
    tri = []
    for n in (48, 51, 54):
        b = 40 * n * (n - 1) // 2 // 121
        for w0 in range(n + 1):
            for w1 in range(w0, n + 1):
                w2 = n - w0 - w1
                if w2 >= w1 and {w0, w1, w2} <= wset and w0 * (w0 - 1) // 2 + w1 * (w1 - 1) // 2 + w2 * (w2 - 1) // 2 <= b: tri.append((w0, w1, w2))
    tri = set(tri); w0s = {t[0] for t in tri}; wmin = min(w0s); wmax = max(t[2] for t in tri)
    r0 = [i for i, (w, f) in enumerate(reps) if w in w0s]
    print('triples', sorted(tri), 'r0 reps', len(r0), flush=True)
    import os
    if not os.path.exists('gl4.npy'): G = gl4(); assert len(G) == 24261120; np.save('gl4.npy', G)
    tk = {j: top4key(reps[i][1]) for j, i in enumerate(r0)}
    jobs = []
    for ri, (w, f) in enumerate(reps):
        if wmin <= w <= wmax:
            targ = {j: (tk[j], neg3(tk[j])) for j, i in enumerate(r0) if w >= reps[i][0]}
            jobs.append((ri, f, targ))
    raw = [set() for _ in r0]; nhit = 0
    with Pool(int(sys.argv[5]) if len(sys.argv) > 5 else 6) as pool:
        for ri, res in pool.imap_unordered(work, jobs):
            for j, H in res:
                nhit += len(H); raw[j].update(map(bytes, np.unique(H, axis=0)))
    print('hits', nhit, flush=True)
    TR = np.array([[int(ADD[x, b]) for x in range(81)] for b in range(81)])       # translate: o[x+b] = h[x]
    clog = [l for l in open(sys.argv[4])]
    gen_c = [int(l.split('generated so far ')[1].split(',')[0]) for l in open(sys.argv[3]) if 'generated so far' in l]
    gen_c = [gen_c[0]] + [gen_c[i] - gen_c[i - 1] for i in range(1, len(gen_c))]
    # invariant: per direction histogram of line types
    P5 = np.array(list(itertools.product(range(3), repeat=5)))[:, ::-1]; w5 = 3 ** np.arange(5)
    dirs = [np.array(v) for v in itertools.product(range(3), repeat=5) if any(v) and next(x for x in v if x) == 1]
    LI = np.array([[P5 @ w5, ((P5 + v) % 3) @ w5, ((P5 + 2 * v) % 3) @ w5] for v in dirs])   # 121 x 3 x 243
    def inv(Gs):
        A = Gs[:, LI[:, 0]]; B = Gs[:, LI[:, 1]]; C = Gs[:, LI[:, 2]]
        nz = (A > 0).astype(np.int64) + (B > 0) + (C > 0); s = (A + B + C) % 3
        t2e = ((nz == 2) & (s != 0)).sum(2); t2o = ((nz == 2) & (s == 0)).sum(2); t3e = ((nz == 3) & (A == B) & (B == C)).sum(2)
        t1 = (nz == 1).sum(2); t3 = (nz == 3).sum(2)
        code = (((t1 * 300 + t2e) * 300 + t2o) * 300 + t3e) * 300 + t3
        return [bytes(np.sort(r).astype('<i8').tobytes()) for r in code]
    allinv = set(); ok = True; totgen = 0
    for j, i in enumerate(r0):
        R0 = reps[i][1].astype(np.int8); w0 = reps[i][0]
        W = np.array([np.frombuffer(x, np.int8) for x in raw[j]])
        T = set()
        for a in range(0, len(W), 20000):
            Wa = W[a:a + 20000]; tr = np.zeros((len(Wa), 81, 81), np.int8)
            for b in range(81): tr[:, b, TR[b]] = Wa
            best = tr[:, 0]
            for b in range(1, 81):
                x = tr[:, b]; diff = (x != best); first = diff.argmax(1); less = diff.any(1) & (x[np.arange(len(x)), first] < best[np.arange(len(x)), first])
                best = np.where(less[:, None], x, best)
            T.update(map(bytes, best))
        Tl = np.array([np.frombuffer(x, np.int8) for x in sorted(T)])
        Lam = set()
        for b in range(81):
            Y = np.zeros_like(Tl); Y[:, TR[b]] = Tl; Lam.update(map(bytes, Y))
        La = np.array([np.frombuffer(x, np.int8) for x in Lam]).astype(np.int64)
        K = np.array([coeffs(x, 4)[D34] for x in La]); kid = {}
        for idx, k in enumerate(map(bytes, K.astype(np.int8))): kid.setdefault(k, []).append(idx)
        k0 = coeffs(R0.astype(np.int64), 4)[D34]; wl = (La != 0).sum(1)
        cl = clog[j].split(); ct, cla, ck = int(cl[3].split('=')[1]), int(cl[4].split('=')[1]), int(cl[5].split('=')[1])
        g = 0; Gs = []
        for r1 in Tl.astype(np.int64):
            w1 = int((r1 != 0).sum())
            if w1 < w0: continue
            kt = bytes(((-(k0 + coeffs(r1, 4)[D34])) % 3).astype(np.int8))
            for l in kid.get(kt, []):
                w2 = int(wl[l])
                if w2 >= w1 and (w0, w1, w2) in tri:
                    g += 1; Gs.append(np.concatenate([R0.astype(np.int64), r1, La[l]]))
        for a in range(0, len(Gs), 2000): allinv.update(inv(np.array(Gs[a:a + 2000])))
        same = (len(T), len(Lam), len(kid), g) == (ct, cla, ck, gen_c[j]); ok &= same; totgen += g
        print(f'r0 {j}: w0={w0} classes={len(T)} lambda={len(Lam)} keys={len(kid)} generated={g}  (l2.c: {ct} {cla} {ck} {gen_c[j]}) {"OK" if same else "DIFF"}', flush=True)
    Rinv = inv(np.array([np.frombuffer(l.split()[2].encode(), np.uint8).astype(np.int64) - 48 for l in open(sys.argv[2])]))
    print(f'L2 second check: counts identical for all r0: {ok}; generated G={totgen}; distinct invariants among generated G: {len(allinv)}; '
          f'l2.c reps: {len(Rinv)} with {len(set(Rinv))} distinct invariants; generated-invariant set == reps-invariant set: {allinv == set(Rinv)}')
