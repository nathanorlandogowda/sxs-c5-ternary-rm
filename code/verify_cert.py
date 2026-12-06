# Independent certificate check: each line "w digits" (values of f on F_3^m, index i = sum x_t 3^t).
# Degree via Lagrange coefficients: delta_b(x) = (1-b^2) + 2b x - x^2, contracted axis by axis (numpy, mod 3).
import sys, numpy as np
K=np.array([[1,0,0],[1,2,2],[0,1,2]])  # K[b][a] = coef of x^a in delta_b = [(1-b^2)%3, (2b)%3, (-1)%3]
K=np.array([[(1-b*b)%3,(2*b)%3,2] for b in range(3)])
def degree(vals,m):
    T=np.array(vals,dtype=np.int64).reshape([3]*m)   # C-order: last axis = x_0 since index = sum x_t 3^t
    for ax in range(m):
        T=np.tensordot(T,K,axes=([ax],[0]))%3  # contracted axis moves to the end
        T=np.moveaxis(T,-1,ax)
    nz=np.argwhere(T!=0)
    return -1 if len(nz)==0 else int(nz.sum(axis=1).max())
def main(path,m,c):
    r=2*m-c; ok=set(); bad=0
    for line in open(path):
        w,dig=line.split(); w=int(w); v=[int(ch) for ch in dig]
        if len(v)!=3**m: continue
        if sum(1 for x in v if x)!=w or degree(v,m)>r: bad+=1; print('BAD',w); continue
        ok.add(w)
    print(path,'m=%d c=%d verified weights:'%(m,c),len(ok),'bad',bad)
    return ok
if __name__=='__main__':
    ok=set()
    m=int(sys.argv[1]); c=int(sys.argv[2])
    for p in sys.argv[3:]: ok|=main(p,m,c)
    N=3**m; print('missing in [33,%d]:'%N,[w for w in range(33,N+1) if w not in ok][:40])
    print('present below 33:',sorted(w for w in ok if w<33))
