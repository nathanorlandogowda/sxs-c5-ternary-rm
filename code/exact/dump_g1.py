# Writes the g2 word and all g1 candidates (outside pattern of size <= E//2, plus kernel coset) for g0search.c.
# Usage: python -I dump_g1.py w {N18|N24|file:line} out.txt
import sys, itertools, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import slicecost as sc

w = int(sys.argv[1]); nm = sys.argv[2]; out = sys.argv[3]
P4 = sc.P4
if nm == 'N18': g2 = np.array([((p[0]**2 - 1) * p[1]) % 3 for p in P4], dtype=np.int64)
elif nm == 'N24': g2 = np.array([(p[0] * p[1] * p[2]) % 3 for p in P4], dtype=np.int64)
else:
    fn, k = nm.split(':'); g2 = np.array([int(c) for c in open(fn).read().split()[int(k)]], dtype=np.int64)
H3, H2 = sc.H3, sc.H2
T2 = [i for i in range(81) if g2[i]]; Out = [i for i in range(81) if not g2[i]]
E = w - len(T2); J1 = E // 2
A = H3[:, T2]; B = H3[:, Out]
P = sc.left_null(A); M = (P @ B) % 3 if len(P) else np.zeros((0, len(Out)), dtype=np.int64)
K0 = sc.nullspace(A); k0 = len(K0)
allK = np.array(list(itertools.product(range(3), repeat=k0)), dtype=np.int64) @ K0 % 3 if k0 else np.zeros((1, len(T2)), dtype=np.int64)
nO = len(Out)
def partials(k):
    for O in itertools.combinations(range(nO), k):
        for vals in itertools.product((1, 2), repeat=k):
            sv = np.zeros(M.shape[0], dtype=np.int64)
            for o, v in zip(O, vals): sv = (sv + v * M[:, o]) % 3
            yield O, vals, tuple(sv)
half = {}
for k in range(0, (J1 + 1) // 2 + 1):
    for O, vals, sv in partials(k): half.setdefault(sv, []).append((O, vals))
pats = set()
for k in range(0, J1 // 2 + 1):
    for O, vals, sv in partials(k):
        need = tuple((-np.array(sv, dtype=np.int64)) % 3) if len(sv) else ()
        for O2, vals2 in half.get(need, []):
            d = dict(zip(O, vals)); ok = True
            for o, v in zip(O2, vals2):
                if o in d: ok = False; break
                d[o] = v
            if ok and len(d) <= J1: pats.add(tuple(sorted(d.items())))
pats = sorted(pats, key=len)
n = 0
with open(out, 'w') as fh:
    fh.write(''.join(str(int(v)) for v in g2) + '\n')
    for pat in pats:
        u = np.zeros(nO, dtype=np.int64)
        for o, v in pat: u[o] = v
        assert not len(P) or not ((M @ u) % 3).any()
        z0 = sc.solve(A, (-(B @ u)) % 3); assert z0 is not None
        for zk in allK:
            g1 = np.zeros(81, dtype=np.int64); g1[T2] = (z0 + zk) % 3
            for o, v in pat: g1[Out[o]] = v
            assert not (H3 @ g1 % 3).any()
            fh.write(''.join(str(int(v)) for v in g1) + '\n'); n += 1
print(f'w={w} {nm}: |T2|={len(T2)} E={E} patterns={len(pats)} by size {[sum(1 for q in pats if len(q)==j) for j in range(J1+1)]} g1={n}', flush=True)
