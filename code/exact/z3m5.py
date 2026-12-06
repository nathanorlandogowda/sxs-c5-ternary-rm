# Exact: does RM_3(2m-5, m) contain a word of weight w? Full-span normalisation: 0, e_1..e_m in S, f(0)=1.
# (Words not spanning F_3^m live in a smaller m; check those separately.)
import sys, itertools, time
from z3 import *
m=int(sys.argv[1]); w=int(sys.argv[2]); full=(len(sys.argv)<=3 or sys.argv[3]!='nofull')
N=3**m; pts=[tuple((i//3**t)%3 for t in range(m)) for i in range(N)]
mons=[a for a in itertools.product(range(3),repeat=m) if sum(a)<=4]   # dual code RM(4,m) basis
s=Solver()
f=[Int('f%d'%i) for i in range(N)]
nz=[Bool('n%d'%i) for i in range(N)]
for i in range(N):
    s.add(f[i]>=0, f[i]<=2, nz[i]==(f[i]!=0))
for a in mons:
    coef=[]
    for i,p in enumerate(pts):
        v=1
        for t in range(m): v*=p[t]**a[t]
        v%=3
        if v: coef.append((v,f[i]))
    k=Int('k_'+''.join(map(str,a)))
    s.add(Sum([c*x for c,x in coef])==3*k)
s.add(PbEq([(b,1) for b in nz],w))
if full:
    s.add(f[0]==1)
    for t in range(m): s.add(nz[3**t])
t0=time.time(); r=s.check(); print('m=%d w=%d full=%s ->'%(m,w,full),r,'%.1fs'%(time.time()-t0),flush=True)
if r==sat:
    mod=s.model(); print(''.join(str(mod.evaluate(x)) for x in f))
