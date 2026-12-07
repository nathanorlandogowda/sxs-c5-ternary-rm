# Second check of L3+L4 (independent of l3.c / comp.h): for every L2 rep G, enumerate g2 = A + tB + t^2 G of weight
# 53/54 with <= 3 pairs on e6-lines (B mod shears l*G, first outside value of B = 1), count per G, and run an
# independent numpy completion test to weight 55 on every g2.   Usage: sc_l3.py l2_reps.txt l3_log.txt
import sys, itertools, numpy as np
def pts(n): return np.array(list(itertools.product(range(3), repeat=n)))[:, ::-1]
def monrows(n, dmax):
    P = pts(n); return np.array([np.prod(P ** np.array(e), axis=1) % 3 for e in pts(n) if sum(e) <= dmax], dtype=np.int64)
H4, H3 = monrows(5, 4), monrows(5, 3); C4, C3 = monrows(6, 4), monrows(6, 3)
assert H4.shape[0] == 96 and H3.shape[0] == 51 and C4.shape[0] == 168 and C3.shape[0] == 78
P5, P6 = pts(5), pts(6)
def rref(M):
    M = M.copy() % 3; piv = []; r = 0
    for c in range(M.shape[1]):
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0: continue
        p = r + nz[0]; M[[r, p]] = M[[p, r]]; M[r] = M[r] * M[r, c] % 3
        f = M[:, c].copy(); f[r] = 0; M = (M - np.outer(f, M[r])) % 3; piv.append(c); r += 1
        if r == M.shape[0]: break
    return M, piv
def nullspace(M):
    R, piv = rref(M); n = M.shape[1]; free = [c for c in range(n) if c not in piv]; out = []
    for fc in free:
        v = np.zeros(n, np.int64); v[fc] = 1
        for i, pc in enumerate(piv): v[pc] = (-R[i, fc]) % 3
        out.append(v)
    return np.array(out).reshape(-1, n)
def solve(M, b):  # one solution of M x = b or None
    A = np.concatenate([M, b[:, None]], 1); R, piv = rref(A)
    if M.shape[1] in piv: return None
    x = np.zeros(M.shape[1], np.int64)
    for i, pc in enumerate(piv): x[pc] = R[i, -1]
    return x
def complement(S, K):  # basis of span(K) mod span(S)
    out = []; cur = S.copy()
    for v in K:
        if np.linalg.matrix_rank(cur) if False else None: pass
        new = np.concatenate([cur, v[None]]) if len(cur) else v[None]
        if len(rref(new)[1]) > len(rref(cur)[1] if len(cur) else []): out.append(v); cur = new
    return np.array(out).reshape(-1, K.shape[1] if len(K) else 0)
def combos(base, V):
    d = len(V)
    if d == 0: return base[None, :] % 3
    Z = np.array(list(itertools.product(range(3), repeat=d))).reshape(-1, d)
    return (base[None, :] + (Z @ V if d else 0)) % 3
def complete(g):  # True if some weight-55 completion exists
    T = np.nonzero(g)[0]; k = len(T); NB = nullspace(C4[:, T])
    SH = np.array([g[T] * (np.ones(k, np.int64) if l == 0 else P6[T, l - 1]) % 3 for l in range(7)])
    CB = complement(SH, NB); C3T = C3[:, T]; hits = 0
    if k == 54:
        for G1 in np.array_split(combos(np.zeros(k, np.int64), CB), max(1, 3 ** len(CB) // 20000)):
            g0 = g[T] * (G1 * G1 - 1) % 3; s = (g0 @ C3T.T) % 3                     # (m, 78)
            for j in range(k):
                hits += int((((s + g[T[j]] * C3T[:, j]) % 3) == 0).all(1).sum())
    elif k == 53:
        for ys in np.nonzero(g == 0)[0]:
            p = solve(C4[:, T], (-C4[:, ys]) % 3)
            if p is None: continue
            G1 = combos(p, CB); g0 = g[T] * (G1 * G1 - 1) % 3; s = (g0 @ C3T.T) % 3
            for c in range(3): hits += int((((s + c * C3[:, ys]) % 3) == 0).all(1).sum())
    return hits
Gs = [np.frombuffer(l.split()[2].encode(), np.uint8).astype(np.int64) - 48 for l in open(sys.argv[1])]
clog = [l for l in open(sys.argv[2]) if l.startswith('G ')]
allok = True; tot = [0, 0]; tothits = 0
for gi, G in enumerate(Gs):
    T = np.nonzero(G)[0]; k = len(T); out = np.nonzero(G == 0)[0]
    K = nullspace(H4[:, T]); SH = np.array([G[T] * (np.ones(k, np.int64) if l == 0 else P5[T, l - 1]) % 3 for l in range(6)])
    CB = complement(SH, K)
    ny = {54: [0], 51: [0, 1], 48: [2, 3]}[k]; cfgs = []
    LN = nullspace(H4[:, T].T); SY = {int(y): tuple((LN @ H4[:, y]) % 3) for y in out}
    byS = {}
    for y in out: byS.setdefault(SY[int(y)], []).append(int(y))
    def neg(v, c): return tuple((-c * a) % 3 for a in v)
    cand = []                                   # (Y, b) with sum b_i s_{y_i} = 0 (exactly the solvable ones)
    for m in ny:
        if m == 0: cand.append(((), ())); continue
        if m == 1: cand += [((int(y),), (1,)) for y in out if not any(SY[int(y)])]; continue
        for i1, y1 in enumerate(out):
            s1 = SY[int(y1)]
            if m == 2:
                for b2 in (1, 2):
                    cand += [((int(y1), y2), (1, b2)) for y2 in byS.get(neg(s1, b2), []) if y2 > y1]
                continue
            for y2 in out[i1 + 1:]:
                s2 = SY[int(y2)]
                for b2 in (1, 2):
                    t = tuple((s1[j] + b2 * s2[j]) % 3 for j in range(len(s1)))
                    for b3 in (1, 2):
                        cand += [((int(y1), int(y2), y3), (1, b2, b3)) for y3 in byS.get(neg(t, b3), []) if y3 > y2]
    for Y, b in cand:
            m = len(Y)
            if True:
                rhs = (-sum(bi * H4[:, y] for bi, y in zip(b, Y))) % 3 if m else np.zeros(96, np.int64)
                x = solve(H4[:, T], rhs)
                assert x is not None; cfgs.append((Y, b, x))
    found = {53: 0, 54: 0}; hits = 0
    for Y, b, x in cfgs:
        for BT in combos(x, CB):
            B = np.zeros(243, np.int64); B[T] = BT
            for y, bi in zip(Y, b): B[y] = bi
            A0 = np.zeros(243, np.int64); A0[T] = G[T] * (B[T] ** 2 - 1) % 3
            # free values: at Y any a; corrections c_y in T (+G equal pair, -G mixed triple); E3 outside: v != 0
            opts = []
            for y in range(243):
                if y in Y: opts.append([])
                elif G[y]: opts.append([(0, 0, 0), (G[y], 1, 1), ((-G[y]) % 3, 3, 2)])     # (delta, pairs, weight increment)
                else: opts.append([(0, 0, 0), (1, 3, 3), (2, 3, 3)])
            budget = 3 - len(Y); wbud = 54 - k - 2 * len(Y); s0 = (H3 @ A0) % 3
            # enumerate deviations from the default at <= budget-limited positions (each non-default costs >=1 pair)
            nondef = [(y, dv, pc, wi) for y in range(243) if y not in Y for dv, pc, wi in opts[y] if pc > 0 and wi <= wbud]
            Yvals = list(itertools.product(range(3), repeat=len(Y)))
            def rec(start, used, wu, s, chosen):
                for yv in Yvals:
                    ss = (s + sum(a * H3[:, y] for a, y in zip(yv, Y))) % 3 if Y else s
                    if not ss.any():
                        A = A0.copy()
                        for y, dv in chosen: A[y] = (A[y] + dv) % 3
                        for a, y in zip(yv, Y): A[y] = a
                        g = np.concatenate([A, (A + B + G) % 3, (A + 2 * B + G) % 3])
                        w = int((g != 0).sum())
                        if w in (53, 54):
                            found[w] += 1; hits_local.append(complete(g))
                for i in range(start, len(nondef)):
                    y, dv, pc, wi = nondef[i]
                    if used + pc > budget or wu + wi > wbud or any(y == c[0] for c in chosen): continue
                    rec(i + 1, used + pc, wu + wi, (s + dv * H3[:, y]) % 3, chosen + [(y, dv)])
            hits_local = []; rec(0, 0, 0, s0, []); hits += sum(hits_local)
    c = clog[gi]; c53 = int(c.split('53:')[1].split()[0]); c54 = int(c.split('54:')[1].split()[0])
    same = (found[53], found[54]) == (c53, c54); allok &= same; tot[0] += found[53]; tot[1] += found[54]; tothits += hits
    print(f'G {gi} w={k} configs={len(cfgs)} dc={len(CB)} g2 53:{found[53]} 54:{found[54]} (l3.c {c53} {c54}) {"OK" if same else "DIFF"} completions={hits}', flush=True)
print(f'L3/L4 second check: g2 53:{tot[0]} 54:{tot[1]} counts identical: {allok}; weight-55 completions: {tothits}')
