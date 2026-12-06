# Blocking case only: every parallel class splits S into three NONZERO slices with sizes in W3+ = {6,8,9,...}.
# Needs 2D+1 <= w (Brouwer-Schrijver). Exact integer test of the two moment equations (gcd + range + DP).
from math import gcd, comb
from functools import reduce
W3=lambda k:k==6 or k>=8
def parts(w): return [(a,b,w-a-b) for a in range(6,w) for b in range(a,w) if w-a-b>=b and W3(a) and W3(b) and W3(w-a-b)]
def feas(w,D):
    P=(3**D-1)//2; Q=w*(w-1)*(P-1)//3+w*P; ps=parts(w)
    s=sorted(set(sum(k*k for k in p) for p in ps)); m0=s[0]; d=[x-m0 for x in s if x>m0]; R=Q-P*m0
    if R<0: return False
    if not d: return R==0
    if R>P*max(d): return False
    g=reduce(gcd,d)
    if R%g: return False
    T=R//g; dd=[x//g for x in d]
    if T>2*10**5: return 'big(R/P=%.2f of max %d)'%(R/P,max(d))
    best=[10**9]*(T+1); best[0]=0
    for t in range(1,T+1):
        for x in dd:
            if x<=t and best[t-x]+1<best[t]: best[t]=best[t-x]+1
    return best[T]<=P
for w in [24,25,26,27,28,29,30,31,32]:
    Ds=[(D,feas(w,D)) for D in range(3,(w-1)//2+1)]; Ds=[x for x in Ds if x[1]]
    print(w,'blocking-case feasible D:',Ds)
