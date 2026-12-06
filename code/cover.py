import sys
def load(paths,N):
    s={0}
    for p in paths:
        for line in open(p):
            a=line.split()
            if len(a)==2 and len(a[1])==N: s.add(int(a[0]))
    return s
S5=load(['cert/m5_all.txt','cert/m5_w193.txt','cert/m5_w196.txt']+sys.argv[1:2] if len(sys.argv)>1 and sys.argv[1]!='-' else ['cert/m5_all.txt','cert/m5_w193.txt','cert/m5_w196.txt'],243)
import glob
S6=load(['cert/m6_all.txt']+glob.glob('cert/m6_w*.txt'),729)
S=sorted(S5); T=set(a+b for a in S for b in S); T3=set(t+c for t in T for c in S)
print('uncovered in [33,729]:',[x for x in range(33,730) if x not in T3 and x not in S6])
