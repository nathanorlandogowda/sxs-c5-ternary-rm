import sys, os, numpy as np
K=np.array([[(1-b*b)%3,(2*b)%3,2] for b in range(3)])
def coeffs(vals,m):
    T=np.array(vals,dtype=np.int64).reshape([3]*m)
    for ax in range(m):
        T=np.tensordot(T,K,axes=([ax],[0]))%3; T=np.moveaxis(T,-1,ax)
    return T
m=int(sys.argv[2]); N=3**m
for line in open(sys.argv[1]):
    w,dig=line.split()
    if int(w)!=int(sys.argv[3]) or len(dig)!=N: continue
    T=coeffs([int(c) for c in dig],m)
    nz=np.argwhere(T!=0)
    # array axis order: index i = sum x_t 3^t with C-order reshape => axis 0 is x_{m-1}
    terms=[]
    for idx in nz:
        e=list(idx)[::-1]  # exponent of x_0..x_{m-1}
        terms.append((sum(e),int(T[tuple(idx)]),''.join('x%d^%d'%(t,e[t]) if e[t]>1 else ('x%d'%t if e[t]==1 else '') for t in range(m))))
    terms.sort(reverse=True)
    print('weight',w,'#terms',len(terms),'top degree',terms[0][0])
    print([ (d,c,s) for d,c,s in terms if d>=5][:40])
    break
