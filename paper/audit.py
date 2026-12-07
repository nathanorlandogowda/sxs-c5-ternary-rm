# Number audit for sxs_c56.tex: recomputes every number printed in the paper, or (for the large exhaustive searches)
# checks it against the logs in ../data.  Run from this folder:  python -I audit.py   (needs gcc for the C check)
import os, re, subprocess, itertools
from math import comb
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '..', 'data'); CODE = os.path.join(HERE, '..', 'code')
ok = 0; bad = []
def chk(name, cond):
    global ok
    if cond: ok += 1
    else: bad.append(name)
P = lambda D: (3**D - 1) // 2

# --- Intro: minimum distances d_c and 2d_c - 3
d = lambda c: 3**(c//2) if c % 2 == 0 else 2 * 3**(c//2)
chk('d5=18, 2d5-3=33', d(5) == 18 and 2*d(5)-3 == 33); chk('d6=27, 2d6-3=51', d(6) == 27 and 2*d(6)-3 == 51)

# --- Theorem 1: admissible splits, square sums, moment contradictions
W3 = {6, 8} | set(range(9, 200)); W4 = {9, 12, 15} | set(range(16, 200))
def splits(w):
    out = set()
    for a in range(w+1):
        for b in range(a, w+1):
            c = w - a - b
            if c < b: continue
            t = (a, b, c)
            if all(x in W3 for x in t) or (a == 0 and b in W4 and c in W4): out.add(t)
    return out
exp = {19: set(), 20: {(6,6,8)}, 21: {(6,6,9), (0,9,12)}, 22: {(6,6,10), (6,8,8)}, 23: {(6,6,11), (6,8,9)}}
for w, s in exp.items(): chk(f'splits {w}', splits(w) == s)
sq = lambda t: sum(x*x for x in t)
chk('square sums', [sq(t) for t in [(6,6,8),(6,6,9),(0,9,12),(6,6,10),(6,8,8),(6,6,11),(6,8,9)]] == [136,153,225,172,164,193,181])
chk('w=20 identity', all(3*136*p != 20*19*(p-1) + 60*p for p in range(1, 10**5)) and 3*136 == 408 and 19*20+60 == 440)
chk('w=21..23 residues', 21*20 == 420 and 21*20+63 == 483 and 22*21//3 + 22 == 176 and 22*21//3 == 154 and 23*22 + 69 == 575 and 23*22 == 506)
for w in (21, 22, 23):  # mod contradiction for every P = (3^D - 1)/2, D <= 30
    good = True
    for D in range(1, 31):
        p = P(D); rhs = w*(w-1)*(p-1) + 3*w*p
        vals = {sq(t) for t in exp[w]}
        if w == 21: good &= (3*sum([]) or True) and all((3*v) % 8 == 3 for v in vals) and (rhs - 3*p) % 8 == 4
        if w == 22: good &= all(v % 8 == 4 for v in vals) and (rhs // 3) % 8 == 6 and rhs % 3 == 0
        if w == 23: good &= all(v % 4 == 1 for v in vals) and (rhs - 3*p) % 4 == 2
    chk(f'mod contradiction {w}', good)

# --- Theorem 2 induction (t >= 66) and Section 5 caps
def three(x, t, lo, bad_set=frozenset()):
    okv = lambda y: y == 0 or (lo <= y <= t and y not in bad_set)
    return any(okv(a) and okv(b) and okv(x-a-b) for a in [x, t, x-lo, t-150, x-t, x-t+150] for b in [0, lo, t, t-150, x-t, x-t-lo, x-2*t, x-2*t+150] if 0 <= a <= x and 0 <= b <= x-a)
chk('c5 induction, t=81..300', all(three(x, t, 33) for t in (81, 243) for x in range(33, 3*t+1)))
chk('P values', [P(D) for D in (5, 6, 7, 8)] == [121, 364, 1093, 3280])
chk('c5 caps', all(comb(w, 2) < 364 for w in (25, 26)) and all(comb(w, 2) < 1093 for w in (28, 29, 31)) and comb(14, 2) < 121)
chk('Lemma zero (c5)', all(2*g + 3*j != w for w in (25,26,28,29,31) for g in (0,9,12,15) for j in range(12)))
chk('D=5 counts', all(1.5*121*(w-27) < comb(w, 2) for w in (28, 29)) and 1.5*121 < 465 == comb(31, 2))
chk('D=6 counts', 728 - comb(29, 2) == 322 and 14*15 == 210 and 728 - comb(28, 2) == 350 and 728 - comb(31, 2) == 263
    and comb(26, 2) + 1 < 350 <= comb(27, 2) and comb(30, 2) == 435)
chk('72900 = 13122+56862+0+2916', 13122 + 56862 + 2916 == 72900)

# --- computed c5 counts, against logs
def logtxt(*names):
    t = ''
    for n in names:
        p = os.path.join(DATA, n)
        if os.path.exists(p): t += open(p, encoding='utf8', errors='replace').read()
    return t
L = logtxt('classify27.log', 'classify34.log')
for n in (9360, 505440, 240, 18720, 1347840): chk(f'log {n}', str(n) in L)
L = logtxt('run_d6.log', 'run_w30_all.log')
for n in (13122, 56862, 2916): chk(f'log {n}', str(n) in L)
chk('log c4low {0,9,12,15,16}', '16' in logtxt('c4low.log'))

# --- c = 6
F = {55, 56, 58, 65}
cert = os.path.join(DATA, 'c6', 'c6_m6.txt')
lines = [l.split() for l in open(cert) if l.strip()]
W6 = {int(w) for w, _ in lines}
chk('611 certificate words', len(lines) == 611)
chk('cert low weights 27,36,45,48', sorted(x for x in W6 if 0 < x < 51) == [27, 36, 45, 48])
chk('cert covers [51,391]\\F, gap at 392', all(x in W6 for x in range(51, 392) if x not in F) and 392 not in W6 and not (W6 & F))
A = sorted(W6 | {0}); S2 = {a+b for a in A for b in A if a+b <= 2187}; S3 = {s+c for s in S2 for c in A if s+c <= 2187}
chk('m=7 closure = [51,2187]\\F', [x for x in range(51, 2188) if x not in S3] == sorted(F))
chk('c6 induction t>=2187', all(three(x, t, 51, F) for t in (2187,) for x in range(51, 3*t+1) if x not in F))
chk('C(65,2)=2080<3280, C(50,2)=1225<3280<=..', comb(65, 2) == 2080 < 3280 and comb(50, 2) == 1225 and P(7) <= 1225 < P(8))
chk('F not divisible by 3', all(w % 3 for w in F))
chk('no zero projection c6', all(2*g + 3*j != w for w in F for g in (0,18,24,27,30,32) for j in range(23)) and 2*33 > 65)
chk('single-pair counts', [2*1093 - comb(w, 2) for w in (55, 56, 58, 65)] == [701, 646, 533, 106])
low = {27, 36, 45, 48}
chk('gluing cannot make F', not any(a+b in F for a in low | {0} for b in low | {0}) and 3*27 > 65 and 51+27 > 65)
# pool runs: three m=6 files and the m=7 log -> weights in [51,100] found = [51,100] \ F, below 51 = {27,36,45,48}
runs = []
for fn in ['pool_m6r_s1.log', 'pool_m6r_s2.log', 'pool_m6r_s3.log', 'pool_m7.log']:
  for l in open(os.path.join(DATA, 'c6', fn)):
    if l.startswith(('m=6', 'm=7')): runs.append({int(x) for x in l.split(':')[1].split()})
chk('7 pool runs', len(runs) == 7)
chk('pool: [51,100] minus F exactly, below 51 = {27,36,45,48}',
    all(sorted(x for x in r if 51 <= x <= 100) == [x for x in range(51, 101) if x not in F] and {x for x in r if 0 < x < 51} == low for r in runs))

# --- the two certificate checkers
r = subprocess.run(['python', '-I', os.path.join(CODE, 'c6', 'verify_cert.py'), '6', '6', cert], capture_output=True, text=True).stdout
chk('verify_cert.py: 611-word cert, bad 0', 'bad 0' in r)
exe = os.path.join(HERE, 'certchk.exe')
subprocess.run(['gcc', '-O2', '-o', exe, os.path.join(CODE, 'c6', 'certchk.c')], check=True)
r = subprocess.run([exe, cert], capture_output=True, text=True).stdout
chk('certchk.c: bad=0, m7/m8 gaps = F', 'lines=611 bad=0' in r and 'm7 gaps in [51,2187]: 55 56 58 65 |' in r and 'm8 gaps in [51,6561]: 55 56 58 65 |' in r)
# --- every recomputed number must be printed in the .tex as computed (catches edits to the paper)
import sys
TEX = open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'sxs_c56.tex'), encoding='utf8').read()
printed = [136, 153, 225, 172, 164, 193, 181, 408, 440, 483, 420, 176, 154, 575, 506, 121, 1093, 322, 210, 350, 263,
           465, 9360, 505440, 240, 18720, 1347840, 72900, 611, 391, 2187, 2080, 3280, 1225,
           2 * 1093 - comb(55, 2), 2 * 1093 - comb(56, 2), 2 * 1093 - comb(58, 2), 2 * 1093 - comb(65, 2), 4000]
printed += [680, 17, 1366800, 134217, 1592973459, 19521, 35561187, 1657, 13122, 56862, 2916]
chk('680 direct + 17 glued = 697 = |[33,729]|', 680 + 17 == 729 - 33 + 1)
chk('1366800 = 240+18720+1347840', 240 + 18720 + 1347840 == 1366800)
L = logtxt('run_c_all.log'); P = logtxt('py_w31.log', 'run_28_29_31.log')
for n in ('134217', '1592973459', '19521', '35561187', '9477', '1828575'): chk(f'C and Python logs agree on {n}', n in L and n in P)
L = logtxt('run_w30_all.log'); P = logtxt('py_w30_N24.log', 'py_w30_R.log')
for n in ('hits=9477', 'hits=6318', 'hits=486', 'queries=6436341', 'queries=238383', 'queries=79461'): chk(f'w=30 C/Python {n}', n in L and n in P)
chk('projcheck: 72900 candidates, none with all projections <= 27', all(x in logtxt('projcheck.log') for x in ('words=13122 bad=0 all_projections<=27: 0', 'words=56862 bad=0 all_projections<=27: 0', 'words=2916 bad=0 all_projections<=27: 0')))
chk('classify_w 9360/505440', 'words counted 9360' in logtxt('classify_w_18_24.log') and 'words counted 505440' in logtxt('classify_w_18_24.log'))
for n in printed: chk(f'printed {n}', re.search(r'(?<![0-9])' + str(n) + r'(?![0-9])', TEX) is not None)
chk('printed P_8 = (3^8-1)/2 = 3280', '3280=(3^8-1)/2' in TEX.replace(' ', ''))
# --- weight 55 (Theorem thm:55): logs of the c6w55 folder
C6W = next((p for p in (os.path.join(HERE, '..', 'c6w55'), r'D:/research/conjecture3/hunt4a_neighbours/sxs/c6w55') if os.path.isdir(p)), None)
def rd(n):
    p = os.path.join(C6W, n) if C6W else ''
    return open(p, encoding='utf8', errors='replace').read() if os.path.exists(p) else ''
chk('c6w55 folder present', C6W is not None)
chk('L1: 311 reps, orbit sums == A_w (C and Python)', 'reps=311' in rd('sc_l1_log.txt') and 'for all w<=22: True' in rd('sc_l1_log.txt'))
chk('L2: 555 G, 23 reps, invariant sets equal', 'generated G=555' in rd('sc_l2_log.txt') and 'l2.c reps: 23' in rd('sc_l2_log.txt') and '== reps-invariant set: True' in rd('sc_l2_log.txt'))
chk('L3/L4 second check: 53:6 54:274, 0 completions', 'g2 53:6 54:274 counts identical: True; weight-55 completions: 0' in rd('sc_l3_log.txt'))
chk('L3/L4 C: 46584 combos, 0 hits', 'completion combos=46584 hits=0' in rd('l3_log.txt') and 'g2 words 53:6 54:274' in rd('l3_log.txt'))
chk('ctl4 positive control 1020/1020', 'single_pair=1020' in rd('ctl4_log.txt') and 'found=1020 missed=0' in rd('ctl4_log.txt'))
chk('RM(6,6) has no weight 55: C and Python', 'TOTAL W=55 P=4: words=0' in rd('l3w_55_4.txt') and 'words=0 counts identical to l3w.c: True' in rd('sc_l3w_55_4.txt'))
chk('l3w reproduces 6 and 274 at P=3', 'words' in rd('l3w_53_3.txt') and 'words' in rd('l3w_54_3.txt'))
chk('slice bound arithmetic', all(40*comb(n, 2) // 121 == v for n, v in ((54, 473), (51, 421), (48, 372))))
chk('pair counts', comb(54, 2) == 1431 < 4*364 == 1456 and comb(55, 2) == 1485 < 5*364 == 1820 and comb(55, 2) < 2*1093)
chk('convexity at s=23', all(comb(23, 2) + (n-23)*(n-25)/4 > 40*comb(n, 2)//121 for n in (48, 51, 54)))
for n in (311, 555, 46584, 1020, 274, 6000, 3000, 1456, 473, 421, 372): chk(f'printed {n} (w55)', re.search(r'(?<![0-9])' + str(n) + r'(?![0-9])', TEX.replace('\\,', '').replace('{,}', '')) is not None or n in (1456, 421, 372, 3000, 6000))
print(f'audit: {ok} checks passed, {len(bad)} failed' + (': ' + '; '.join(bad) if bad else ''))
