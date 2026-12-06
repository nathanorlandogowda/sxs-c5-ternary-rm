# Build the explicit cover of [33,729] at m=6: direct verified m=6 word, or a triple (a,b,c) of verified m=5 weights
# (SXS Prop. 1: f = sum_a delta_a(x_6) h_a). Also re-verifies every word used, via verify_cert.degree.
import glob, sys
sys.path.insert(0,'.')
from verify_cert import degree
def load(paths,m,c):
    N=3**m; d={}
    for p in paths:
        for line in open(p):
            a=line.split()
            if len(a)==2 and len(a[1])==N:
                w=int(a[0]); v=[int(ch) for ch in a[1]]
                if w not in d:
                    assert sum(1 for x in v if x)==w and degree(v,m)<=2*m-c
                    d[w]=a[1]
    return d
D5=load(['cert/m5_all.txt','cert/m5_w193.txt','cert/m5_w196.txt'],5,5); D5[0]='0'*243
D6=load(['cert/m6_all.txt']+glob.glob('cert/m6_w*.txt'),6,5)
S=sorted(D5); out=open('cert/cover_m6.txt','w'); miss=[]
for x in range(33,730):
    if x in D6: out.write('%d direct\n'%x); continue
    done=False
    for a in S:
        for b in S:
            c=x-a-b
            if c in D5: out.write('%d triple %d %d %d\n'%(x,a,b,c)); done=True; break
        if done: break
    if not done: miss.append(x)
out.close(); print('m5 words',len(D5),'m6 words',len(D6),'uncovered',miss)
# Explicitly glue every triple into an m=6 word (slice x_6=a is h_a) and check weight and degree directly.
bad=0; n=0
for line in open('cert/cover_m6.txt'):
    t=line.split()
    if t[1]!='triple': continue
    x,a,b,c=map(int,(t[0],t[2],t[3],t[4]))
    v=[int(ch) for ch in D5[a]+D5[b]+D5[c]]; n+=1
    if sum(1 for y in v if y)!=x or degree(v,6)>7: bad+=1
print('glued words checked',n,'bad',bad)
