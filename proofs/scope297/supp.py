"""Support lemma test: Supp(a_{n,m}) = {w : v_w.a != 0}, exact over Z.
Proved reductions used for speed (both elementary, Lemma Y(b)-type):
 (R1) pibar_{w0[1,n-1]} kills v_w unless w_1..w_n = 12..n;
 (R2) after P.pi_n the positions n+2..N are untouched, and pibar_{w0[n+1,N-1]} kills a word unless positions n+1..N strictly increase;
      so tails t with t_2<...<t_m fail => killed.  (--full disables R2 and enumerates all n^m tails.)
Prediction: Supp = {12..n.T : T increasing m-subset of [n]} u {12..n.y.H : y in H}, H=(n-m+2..n)."""
import sys, itertools, time, json
from common import *
n,m=int(sys.argv[1]),int(sys.argv[2]); full='--full' in sys.argv
N=n+m; fs,xw=factors(n,m); t0=time.time()
pre=tuple(range(1,n+1)); H=tuple(range(n-m+2,n+1))
pred_old={pre+T for T in itertools.combinations(range(1,n+1),m)}|{pre+(y,)+H for y in H}   # README prove296 (wrong for L>=3)
L=n-m+1
pred=set()
for tp in itertools.combinations(range(L,n+1),m-1):          # revised: t'=(t_2..t_m) an (m-1)-subset of [L,n]
    for t1 in range(1,n+1):
        if t1<tp[0] or tp==H: pred.add(pre+(t1,)+tp)
out={}
for t in itertools.product(range(1,n+1),repeat=m):
    if not full and any(t[k]>=t[k+1] for k in range(1,m-1)): continue
    z=apply({pre+t:1},fs)
    if z: out[pre+t]=z
got=set(out)
print(f'(n,m)=({n},{m}) N={N} ell(x)={len(xw)} |Supp|={len(got)} |pred|={len(pred)} EQUAL(revised)={got==pred} EQUAL(prove296)={got==pred_old} full={full} t={time.time()-t0:.1f}s',flush=True)
if got!=pred: print(' extra',[S_(w) for w in sorted(got-pred)][:20],' missing',[S_(w) for w in sorted(pred-got)][:20])
# image data per support word: #terms, coefficient set, weight
for w in sorted(got):
    z=out[w]; print(' ',S_(w),'wt',wt(w,n),'#terms',len(z),'coeffs',sorted(set(z.values())))
json.dump(sorted(S_(w) for w in got),open(f'supp_{n}_{m}.json','w'))   # keys only (full images OOM at n=7)
