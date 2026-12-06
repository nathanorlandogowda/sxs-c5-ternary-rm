# Completion check: given g2 on F_3^n (a word of C_5(n)), decide whether some f = g0 + t g1 + t^2 g2 in C_5(n+1) has
# weight |g2| + E with E in {0, 1}, i.e. every fibre over supp(g2) costs 1 except (E = 1) one fibre y* of cost 2, and
# every fibre outside supp(g2) costs 0 (so g1 = g0 = 0 there).
#   g1 in RM(2n-4, n): parity checks = monomials of degree <= 3;  g0 in RM(2n-3, n): parity checks = degree <= 2.
#   cost 1 at y: g0 = g2 (g1^2 - 1);  cost 2 at y: g0 = g2 g1^2.
# Usage: python -I d6check.py n E words.txt      (each line: 3^n digits, the word g2)
import sys, itertools, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import slicecost as sc

n = int(sys.argv[1]); E = int(sys.argv[2]); fn = sys.argv[3]
N = 3 ** n
PTS = [tuple((i // 3**t) % 3 for t in range(n)) for i in range(N)]
def checks(maxdeg):
    mons = [a for a in itertools.product(range(3), repeat=n) if sum(a) <= maxdeg]
    return np.array([[int(np.prod([p[t]**a[t] for t in range(n)])) % 3 for p in PTS] for a in mons], dtype=np.int64)
C3 = checks(3); C2 = checks(2)
dirs = [v for v in PTS if any(v) and v[next(i for i in range(n) if v[i])] == 1]
IDX = {p: i for i, p in enumerate(PTS)}
lines = []
for v in dirs:
    seen = set(); L = []
    for p in PTS:
        if p in seen: continue
        ln = [tuple((p[k] + t * v[k]) % 3 for k in range(n)) for t in range(3)]
        seen.update(ln); L.append([IDX[q] for q in ln])
    lines.append(np.array(L))
def maxproj(g):
    return max(int(((g[L].sum(1)) % 3 != 0).sum()) for L in lines)

tot = 0; nsol = 0; nfilt = 0; ksizes = {}
for line in open(fn):
    line = line.strip()
    if len(line) != N: continue
    g2 = np.array([int(c) for c in line], dtype=np.int64)
    tot += 1
    mp = maxproj(g2)
    if mp <= g2.astype(bool).sum() - 3: nfilt += 1
    T = np.flatnonzero(g2)
    K = sc.nullspace(C3[:, T] % 3)
    k = len(K); ksizes[k] = ksizes.get(k, 0) + 1
    G1 = (np.array(list(itertools.product(range(3), repeat=k)), dtype=np.int64) @ K % 3) if k else np.zeros((1, len(T)), dtype=np.int64)
    gT = g2[T]
    base = (gT[None, :] * (G1**2 - 1)) % 3                  # g0 on T for all-cost-1 fibres
    S = (C2[:, T] @ base.T) % 3                              # syndromes, one column per g1
    if E == 0:
        hits = int((S == 0).all(0).sum())
    else:
        hits = 0
        for j, y in enumerate(T):                            # fibre y* gets cost 2: g0(y*) += g2(y*)
            c = (C2[:, y] * gT[j]) % 3
            hits += int((((S + c[:, None]) % 3) == 0).all(0).sum())
    nsol += hits
    if hits and nsol == hits: print('   first solution for word', tot, 'count', hits, flush=True)
print(f'n={n} E={E}: words={tot} (with all projections <= w-3: {nfilt}) kernel dims {dict(sorted(ksizes.items()))} solutions={nsol}', flush=True)
