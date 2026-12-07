# quick look: random words of RM_3(4,5) of weight 48/51/54, invariant classes and balanced-slice weights
import numpy as np, itertools, sys
from collections import Counter
m=5; N=3**m
P=np.array(list(itertools.product(range(3),repeat=m)))[:,::-1]; pw=3**np.arange(m)
dirs=[np.array(v) for v in itertools.product(range(3),repeat=m) if any(v) and next(x for x in v if x)==1]
L=[(P@pw, ((P+v)%3)@pw, ((P+2*v)%3)@pw) for v in dirs]
rng=np.random.default_rng(int(sys.argv[1]))
def aff(): 
    a=rng.integers(0,3,m)
    while not a.any(): a=rng.integers(0,3,m)
    return (P@a+rng.integers(0,3))%3
def prod(r):
    f=np.full(N,rng.integers(1,3)); d=0
    while d<r:
        l=aff()
        if d+2<=r and rng.random()<0.5: f=f*(1+2*l*l)%3; d+=2
        else: f=f*l%3; d+=1
    return f
def inv(g):
    out=[]
    for a,b,c in L:
        A,B,C=g[a],g[b],g[c]; nz=(A>0).astype(int)+(B>0)+(C>0); s=(A+B+C)%3
        out.append(((nz==1).sum(),((nz==2)&(s!=0)).sum(),((nz==2)&(s==0)).sum(),((nz==3)&(A==B)&(B==C)).sum()))
    return tuple(sorted(out))
def slices(g):
    best=None
    for v in dirs:
        h=(P@v)%3; w=sorted(int((g[h==i]>0).sum()) for i in range(3)); s=sum(x*(x-1)//2 for x in w)
        if best is None or s<best[0]: best=(s,w)
    return best
pool=[prod(rng.integers(2,5)) for _ in range(400)]
cls={}
for it in range(int(sys.argv[2])):
    k=rng.integers(1,4); g=sum(rng.integers(1,3)*pool[rng.integers(len(pool))] for _ in range(k))%3
    w=int((g>0).sum())
    if w in (48,51,54):
        I=inv(g)
        if I not in cls: cls[I]=(w,slices(g))
print(Counter(v[0] for v in cls.values()))
for I,(w,s) in sorted(cls.items(),key=lambda x:x[1][0]): print(w,s)
