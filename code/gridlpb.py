# Pencil (codim-2 direction) LP: per pencil, 9 codim-2 cosets with sizes (0 or >=2), 4 hyperplane classes admissible.
# Totals over all pencils:  sum A = Q * g(D-1,1)   (each hyperplane direction contains g(D-1,1) codim-2 subspaces)
#                           sum B = w*g(D,2) + w(w-1)*g(D-1,2)
# where g(n,k) = Gaussian binomial [n,k]_3. Test (Abar,Bbar) in conv{(A,B)} exactly, then integer feasibility.
import subprocess, sys
from fractions import Fraction as F
def gb(n,k):
    if k<0 or k>n: return 0
    num=1;den=1
    for i in range(k): num*=3**(n-i)-1; den*=3**(i+1)-1
    return num//den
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
    if len(h)==0: return False
    if len(h)==1: return h[0]==q
    if len(h)==2:
        a,b=h; return cross(a,b,q)==0 and min(a[0],b[0])<=q[0]<=max(a[0],b[0]) and min(a[1],b[1])<=q[1]<=max(a[1],b[1])
    return all(cross(h[i],h[(i+1)%len(h)],q)>=0 for i in range(len(h)))
for w in range(int(sys.argv[1]),int(sys.argv[2])+1):
    out=subprocess.run(['./gridb',str(w),'b'],capture_output=True,text=True).stdout.split('\n')
    pts=[tuple(map(int,l.split())) for l in out if l.strip()]
    h=hull(pts); feas=[]
    for D in range(3,(w-1)//2+1):
        P=(3**D-1)//2; Q=w*(w-1)*(P-1)//3+w*P   # sum of k^2 over hyperplanes
        NP=gb(D,2)
        SA=Q*gb(D-1,1); SB=w*gb(D,2)+w*(w-1)*gb(D-1,2)
        if inside(h,(F(SA,NP),F(SB,NP))): feas.append(D)
    print(w,'grid (A,B) types',len(pts),'LP-feasible D:',feas[:8],'...' if len(feas)>8 else '',flush=True)
