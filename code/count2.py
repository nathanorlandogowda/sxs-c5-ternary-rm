# Two-moment hyperplane counting test for full-span words of weight w in RM_3(2D-5, D).
# Each parallel class of hyperplanes splits S=supp(f) into three slices.
#  - all three nonzero: each slice is a nonzero word of RM_3(2(D-1)-3, D-1) -> size in W3+ = {6,8,9,10,...}
#  - one slice zero: the other two are nonzero words of RM_3(2(D-1)-4, D-1) -> sizes in W4+ = {9,12,15,16,...}
#  - two slices zero impossible (S would lie in a hyperplane; D is minimal = full span)
# Counting: sum over classes of sum k = wP, sum of sum k(k-1) = w(w-1)(3^(D-1)-1)/2, P=(3^D-1)/2.
import sys
from math import gcd
from functools import reduce
W3=lambda k: k==6 or k>=8
W4=lambda k: k in (9,12) or k>=15
def parts(w):
    out=[]
    for a in range(0,w+1):
        for b in range(a,w+1):
            c=w-a-b
            if c<b: continue
            if a==0:
                if b>0 and W4(b) and W4(c): out.append((a,b,c))
            elif W3(a) and W3(b) and W3(c): out.append((a,b,c))
    return out
def feasible(w,D):
    P=(3**D-1)//2; pairs=(3**(D-1)-1)//2
    Q=w*(w-1)*pairs + w*P            # sum over all hyperplanes of k^2
    ps=parts(w)
    if not ps: return False,'no partitions'
    s=[sum(k*k for k in p) for p in ps]; smin=min(s); d=[x-smin for x in s]
    R=Q-P*smin
    if R<0 or R>P*max(d): return False,'range R/P=%.4f in [0,%d]'%(R/P,max(d))
    g=reduce(gcd,[x for x in d if x],0)
    if g==0: return (R==0),'single'
    if R%g: return False,'gcd %d does not divide R'%g
    # exact coin check with <=P coins (DP on R/g if small; else assume representable, flagged)
    if R//g<=10**6:
        dd=[x//g for x in d if x]; T=R//g; INF=10**18; best=[INF]*(T+1); best[0]=0
        for t in range(1,T+1):
            for x in dd:
                if x<=t and best[t-x]+1<best[t]: best[t]=best[t-x]+1
        return best[T]<=P, 'DP min coins %s vs P=%d'%(best[T],P)
    return True,'large (gcd/range ok) R/P=%.3f'%(R/P)
for w in range(19,33):
    res=[]
    for D in range(3,w):
        ok,why=feasible(w,D)
        if ok: res.append((D,why))
    print(w, 'parts:',parts(w)[:6], '\n   feasible D:', [D for D,_ in res][:12], res[:1])
