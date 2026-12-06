# Two-moment counting with the multiply-by-linear constraint: for a hyperplane H, |S \ H| is a weight of C4 (or 0).
# Split (k1,k2,k3) admissible iff [all k in W3+ ] or [one zero, others in W4+], AND every w - k_j in W4 u {0}.
from math import gcd
from functools import reduce
W3=lambda k:k==6 or k>=8
W4=lambda k:k in(9,12) or k>=15
def parts(w,block=False):
    out=[]
    for a in range(0,w+1):
        for b in range(a,w+1):
            c=w-a-b
            if c<b: continue
            t=(a,b,c)
            if a==0:
                if block or not(b>0 and W4(b) and W4(c)): continue
            elif not(W3(a) and W3(b) and W3(c)): continue
            if all((w-k==0) or W4(w-k) for k in t): out.append(t)
    return out
def feas(w,D,block=False):
    ps=parts(w,block)
    if not ps: return False
    P=(3**D-1)//2; Q=w*(w-1)*(P-1)//3+w*P
    s=sorted(set(sum(k*k for k in p) for p in ps)); m0=s[0]; d=[x-m0 for x in s if x>m0]; R=Q-P*m0
    if R<0: return False
    if not d: return R==0
    if R>P*max(d): return False
    g=reduce(gcd,d)
    if R%g: return False
    T=R//g; dd=[x//g for x in d]
    if T>2*10**5: return True
    best=[10**9]*(T+1); best[0]=0
    for t in range(1,T+1):
        for x in dd:
            if x<=t and best[t-x]+1<best[t]: best[t]=best[t-x]+1
    return best[T]<=P
for w in range(19,33):
    print(w,'splits',parts(w),'| feasible D (all):',[D for D in range(3,w) if feas(w,D)][:6],'| blocking D:',[D for D in range(3,(w-1)//2+1) if feas(w,D,True)][:6])
