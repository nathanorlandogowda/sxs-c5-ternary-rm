# 3x3 grids: S split by the 9 cosets of a codim-2 subspace; piece sizes in {0} u [2,inf) (C1 has d=2).
# The 4 parallel classes of lines of AG(2,3) = the 4 hyperplane classes through that codim-2 direction;
# each must give an admissible triple. Also: a piece is all of S only if S lies in a codim-2 flat (excluded: full span).
import itertools, sys
W3=lambda k:k==6 or k>=8
W4=lambda k:k in(9,12) or k>=15
def adm(t):
    z=sum(1 for k in t if k==0)
    if z==0: return all(W3(k) for k in t)
    if z==1: return all(W4(k) for k in t if k)
    return False
pts=[(i,j) for i in range(3) for j in range(3)]
dirs=[(0,1),(1,0),(1,1),(1,2)]
classes=[]
for d in dirs:
    # lines with direction d: group points by the value of the normal functional
    n=(d[1],(-d[0])%3)
    cl=[[p for p in pts if (n[0]*p[0]+n[1]*p[1])%3==v] for v in range(3)]
    classes.append(cl)
def grids(w):
    res=[]
    vals=[0]+list(range(2,w+1))
    def rec(i,cur,s):
        if i==9:
            if s!=w: return
            g=dict(zip(pts,cur))
            if all(adm(tuple(sum(g[p] for p in line) for line in cl)) for cl in classes): res.append(tuple(cur))
            return
        for v in vals:
            if s+v>w: break
            # prune: row sums partial
            rec(i+1,cur+[v],s+v)
    rec(0,[],0)
    return res
for w in range(int(sys.argv[1]),int(sys.argv[2])+1):
    g=grids(w); print(w,'grids:',len(g), g[:2], flush=True)
