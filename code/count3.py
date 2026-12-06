# Three-moment test: adds triples. L = number of affine lines (3 collinear points) inside S.
# sum_H C(k,3) = L*(3^(D-1)-1)/2 + (C(w,3)-L)*(3^(D-2)-1)/2.
# Feasibility (real relaxation): per-class average point (s2bar, s3bar) must lie in conv{(s2(p),s3(p))}.
from fractions import Fraction as F
from math import comb
import sys
c=int(sys.argv[1]) if len(sys.argv)>1 else 5
SETS={ # nonzero weights, superset valid for all m (SXS theorems / known)
 1:lambda k:k>=2, 2:lambda k:k>=3, 3:lambda k:k==6 or k>=8, 4:lambda k:k in(9,12) or k>=15}
Wall=SETS[c-2]; Wzero=SETS[c-1]
def parts(w):
    out=[]
    for a in range(0,w+1):
        for b in range(a,w+1):
            cc=w-a-b
            if cc<b: continue
            if a==0:
                if b>0 and Wzero(b) and Wzero(cc): out.append((a,b,cc))
            elif Wall(a) and Wall(b) and Wall(cc): out.append((a,b,cc))
    return out
def cross(o,a,b): return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
def hull(pts):
    pts=sorted(set(pts))
    if len(pts)<=2: return pts
    lo=[];up=[]
    for p in pts:
        while len(lo)>=2 and cross(lo[-2],lo[-1],p)<=0: lo.pop()
        lo.append(p)
    for p in reversed(pts):
        while len(up)>=2 and cross(up[-2],up[-1],p)<=0: up.pop()
        up.append(p)
    return lo[:-1]+up[:-1]
def inside(h,q):
    if len(h)==1: return h[0]==q
    if len(h)==2:
        a,b=h; return cross(a,b,q)==0 and min(a[0],b[0])<=q[0]<=max(a[0],b[0]) and min(a[1],b[1])<=q[1]<=max(a[1],b[1])
    return all(cross(h[i],h[(i+1)%len(h)],q)>=0 for i in range(len(h)))
def test(w,D):
    P=(3**D-1)//2; p1=(3**(D-1)-1)//2; p2=(3**(D-2)-1)//2
    ps=parts(w)
    if not ps: return []
    pts=[(sum(k*k for k in p), sum(comb(k,3) for k in p)) for p in ps]; h=hull(pts)
    Q=w*(w-1)*p1+w*P; ok=[]
    for L in range(0, w*(w-1)//6+1):
        T=L*p1+(comb(w,3)-L)*p2
        if inside(h,(F(Q,P),F(T,P))): ok.append(L)
    return ok
lo=2*c-3 if c>=3 else 1
d={3:6,4:9,5:18}[c]
for w in range(d+1,2*d-3):
    feas=[]
    for D in range(3,w):
        if 2*D-c<0: continue
        L=test(w,D)
        if L: feas.append((D,min(L),max(L)))
    print('c=%d w=%d'%(c,w), 'feasible (D,Lmin,Lmax):', feas[:4], '...' if len(feas)>4 else '', 'count',len(feas))
