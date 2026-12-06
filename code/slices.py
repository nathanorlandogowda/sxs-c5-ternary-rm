# For words of a given weight, examine slices in every direction: report slice weights and whether (0,u,-u) / (0,u,v).
import sys, os, itertools, numpy as np; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys_path_fix=__import__("sys").path.insert(0,__import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from verify_cert import degree
m=int(sys.argv[2]); N=3**m; target=set(int(x) for x in sys.argv[3].split(','))
pts=np.array([[ (i//3**t)%3 for t in range(m)] for i in range(N)])
dirs=[a for a in itertools.product(range(3),repeat=m) if any(a) and a[next(i for i in range(m) if a[i])]==1]
for line in open(sys.argv[1]):
    w,dig=line.split(); w=int(w)
    if w not in target or len(dig)!=N: continue
    f=np.array([int(ch) for ch in dig])
    print('weight',w,'deg',degree(list(f),m))
    seen=set()
    for a in dirs:
        lv=(pts@np.array(a))%3
        sl=[f[lv==k] for k in range(3)]
        ws=tuple(int((s!=0).sum()) for s in sl)
        tag=''
        for k in range(3):
            if ws[k]==0:
                o=[j for j in range(3) if j!=k]
                # align points of the two other slices by translation along a vector with lv difference
                tag='zero-slice'
        seen.add((tuple(sorted(ws)),tag))
    for s in sorted(seen): print('  ',s)
