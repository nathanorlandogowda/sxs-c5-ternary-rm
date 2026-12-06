# Program B (independent of c4low.c): does RM_3(4,4) = C_4(4) contain words of weight 10, 11, 13 or 14?
# No symmetry is used: g2 runs over EVERY word of RM(2,3) with |g2| <= 14.
# f = g0 + t g1 + t^2 g2;  weight >= |supp g2| + 2 #{y notin supp g2 : g1(y) != 0}.
# g1 in RM(3,3) is found by linear algebra from its values outside supp g2 (pattern of size <= (14-|g2|)//2);
# g0 in RM(4,3) is handled by a batched DP over (syndrome against RM(1,3)) x (weight so far).
# Case g2 = 0 separately: f = g0 + t g1 has weight 2|g1| + 3j, and the weights of RM(3,3) below 8 are computed here.
import sys, itertools, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from slicecost import rref, nullspace, solve
P3 = [tuple((i // 3**t) % 3 for t in range(3)) for i in range(27)]
def monos(maxdeg): return [a for a in itertools.product(range(3), repeat=3) if sum(a) <= maxdeg]
def mat(ms): return np.array([[int(np.prod([p[t]**a[t] for t in range(3)])) % 3 for p in P3] for a in ms], dtype=np.int64)
G2 = mat(monos(2))          # generator of RM(2,3) (10 x 27); also parity checks of RM(3,3)
G1 = mat(monos(1))          # generator of RM(1,3); parity checks of RM(4,3)
G3 = mat(monos(3))          # generator of RM(3,3) (17 x 27)
assert G2.shape == (10, 27) and G1.shape == (4, 27) and G3.shape == (17, 27)
TARGET = (10, 11, 13, 14); WMAX = 14

# weights of RM(3,3) below 8 (for the g2 = 0 case): enumerate all 3^17 words in chunks
low = set()
C_lo = np.array(list(itertools.product(range(3), repeat=10)), dtype=np.int64) @ G3[:10] % 3
for hi in itertools.product(range(3), repeat=7):
    v = (C_lo + np.array(hi, dtype=np.int64) @ G3[10:]) % 3
    wts = (v != 0).sum(1); low.update(int(x) for x in np.unique(wts[wts < 8]))
print('weights of RM(3,3) below 8:', sorted(low), flush=True)
zero_case = sorted({2*a + 3*j for a in low for j in range(0, 6) if 2*a + 3*j <= WMAX})
print('g2 = 0: weights lie in the SUPERSET 2|g1|+3j (j unconstrained):', zero_case, flush=True)

PERM = {}
for p in range(27):
    for a in range(3):
        sh = (a * G1[:, p]) % 3
        PERM[(p, a)] = np.array([sum(((s // 3**i) % 3 + sh[i]) % 3 * 3**i for i in range(4)) for s in range(81)])
def dp_weights(cost):            # cost: (G, 27, 3) ints -> (G, WMAX+1) bool of achievable weights with syndrome 0
    G = cost.shape[0]; dp = np.zeros((G, 81, WMAX + 1), dtype=bool); dp[:, 0, 0] = True
    for p in range(27):
        nd = np.zeros_like(dp)
        for a in range(3):
            perm = PERM[(p, a)]
            for c in range(4):
                m = cost[:, p, a] == c
                if not m.any(): continue
                src = dp[m][:, :, :WMAX + 1 - c]
                tmp = np.zeros((m.sum(), 81, WMAX + 1), dtype=bool); tmp[:, perm, c:] = src
                nd[m] |= tmp
        dp = nd
    return dp[:, 0, :]

allg2 = np.array(list(itertools.product(range(3), repeat=10)), dtype=np.int64) @ G2 % 3
found = set(zero_case); nchecked = 0
for g2 in allg2:
    T = np.flatnonzero(g2); O = np.flatnonzero(g2 == 0); n2 = len(T)
    if n2 == 0 or n2 > WMAX: continue
    J = (WMAX - n2) // 2
    A = G2[:, T]; B = G2[:, O]; K = nullspace(A); k = len(K)
    allK = (np.array(list(itertools.product(range(3), repeat=k)), dtype=np.int64) @ K % 3) if k else np.zeros((1, n2), dtype=np.int64)
    g1s = []
    for j in range(J + 1):
        for S in itertools.combinations(range(len(O)), j):
            for vals in itertools.product((1, 2), repeat=j):
                u = np.zeros(len(O), dtype=np.int64); u[list(S)] = vals
                z0 = solve(A, (-(B @ u)) % 3)
                if z0 is None: continue
                Z = (z0[None, :] + allK) % 3
                g1 = np.zeros((len(Z), 27), dtype=np.int64); g1[:, T] = Z; g1[:, O] = u
                g1s.append(g1)
    if not g1s: continue
    g1 = np.concatenate(g1s); assert not (g1 @ G2.T % 3).any()
    t = np.arange(3)
    vals = (np.arange(3)[None, None, :, None] + t[None, None, None, :] * g1[:, :, None, None] + (t**2)[None, None, None, :] * g2[None, :, None, None]) % 3
    cost = (vals != 0).sum(3)
    W = dp_weights(cost)
    for w in range(WMAX + 1):
        if W[:, w].any(): found.add(w)
    nchecked += len(g1)
print('g1 candidates checked:', nchecked)
print('superset of the weights <= 14 of RM_3(4,4) (exact for g2 != 0):', sorted(found))
print('forbidden targets present:', [w for w in TARGET if w in found])
