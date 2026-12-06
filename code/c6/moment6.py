# Hyperplane second-moment test for c = 6 weights. Slices k in W4∪{0}; w-k in W5∪{0} (f*l in C5).
import sys
from math import gcd
W4=lambda k: k==0 or k in (9,12) or k>=15
W5=lambda k: k==0 or k in (18,24,27,30) or k>=32
for w in [55,56,58,65, 52,53,59,61,62,64]:
    trip=set()
    for a in range(w+1):
        for b in range(a,w+1-a):
            c=w-a-b
            if c<b: continue
            if all(W4(k) and W5(w-k) for k in (a,b,c)) and sum(1 for k in (a,b,c) if k==0)<=1: trip.add((a,b,c))
    sq=sorted({a*a+b*b+c*c for a,b,c in trip})
    res=[]
    for D in (6,7):
        P=(3**D-1)//2; R=w*(w-1)*(P-1)+3*w*P
        if R%3: res.append((D,'R not div 3')); continue
        R//=3
        # feasible: P values from sq summing to R? reachable sums with exactly P terms: min*P..max*P with gcd steps
        g=0
        for q in sq: g=gcd(g,q-sq[0])
        ok = sq and sq[0]*P<=R<=sq[-1]*P and (g==0 and R==sq[0]*P or g and (R-sq[0]*P)%g==0)
        res.append((D,'feasible' if ok else 'INFEASIBLE', 'g=%d'%g))
    print(w, len(trip), 'sqmin',sq[0] if sq else None, res)
